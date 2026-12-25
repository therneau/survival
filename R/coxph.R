# The parent routine for Cox models.  Do all the work to set them
# up, let coxfit/agfit will do the heavy lifting, then put the results back
# together

coxph <- function(formula, data, weights, subset, na.action,
                  init, control, ties= c("efron", "breslow", "exact"),
                  singular.ok =TRUE,  robust,
                  model=FALSE, x=FALSE, y=TRUE,  tt, method=ties, 
                  id, cluster, istate, statedata, nocenter=c(-1, 0, 1), ...) {

    missing.ties <- missing(ties) & missing(method) #see later multistate sect
    ties <- match.arg(ties)
    Call <- match.call()
    if (missing(formula)) stop("a formula argument is required")
    
    ## We want to pass any ... args to coxph.control, but not pass things
    ##  like "dats=mydata" where someone just made a typo.  The use of ...
    ##  is simply to allow things like "eps=1e6" with easier typing
    extraArgs <- list(...)
    if (length(extraArgs)) {
        controlargs <- names(formals(coxph.control)) #legal arg names
        indx <- pmatch(names(extraArgs), controlargs, nomatch=0L)
        if (any(indx==0L))
            stop(gettextf("Argument %s not matched", 
                          names(extraArgs)[indx==0L]), domain = NA)
    }
    
    # Gather any leftover arguments into a coxph.control call
    # If there is a control argument, force a call to coxph.control to both
    #  fill it out with all the elements and do sanity checks
    if (missing(control)) control <- coxph.control(...) 
    else if (is.list(control)) control <- do.call(coxph.control, control)
    else stop("control argument must be a list")

    # make Surv(), strata() etc in a formula resolve to the survival namespace
    # see  
    if (is.list(formula)) {
        newform <- removeDoubleColonSurv(formula[[1]])
        if (!is.null(newform)) {
            formula[[1]] <- newform$formula
            if (newform$newcall) Call$formula <- newform$formula
        }
    } else {
        newform <- removeDoubleColonSurv(formula)
        if (!is.null(newform)) {
            formula <- newform$formula
            if (newform$newcall) Call$formula <- formula  #save the nicer version
        }
    }
    # Move any cluster() term out of the formula, and make it an argument
    #  instead.  This makes everything easier.  But, I can only do that with
    #  a local copy, doing otherwise messes up future use of update() on
    #  the model object for a user stuck in "+ cluster()" mode.
    ss <- "cluster"
    if (is.list(formula))
        Terms <- if (missing(data)) terms(formula[[1]], specials=ss) else
                 terms(formula[[1]], specials=ss, data=data)
    else Terms <- if (missing(data)) terms(formula, specials=ss) else
                 terms(formula, specials=ss, data=data)

    tcl <- attr(Terms, 'specials')$cluster
    if (length(tcl) > 1) stop("a formula cannot have multiple cluster terms")

    if (length(tcl) > 0) { # there is one
        factors <- attr(Terms, 'factors')
        if (any(factors[tcl,] >1)) stop("cluster() cannot be in an interaction")
        if (attr(Terms, "response") ==0)
            stop("formula must have a Surv response")

        if (is.null(Call$cluster))
            Call$cluster <- attr(Terms, "variables")[[1+tcl]][[2]]
        else warning("cluster appears both in a formula and as an argument, formula term ignored")

        # [.terms is broken at least through R 4.1; use our
        #  local drop.special() function instead. 
        Terms <- drop.special(Terms, tcl)  
        formula <- Call$formula <- formula(Terms)
    }
    
    # create a call to model.frame() that contains the formula (required)
    #  and any other of the relevant optional arguments
    #  but don't evaluate it just yet
    indx <- match(c("formula", "data", "weights", "subset", "na.action",
                    "cluster", "id", "istate"),
                  names(Call), nomatch=0) 
    tform <- Call[c(1,indx)]  # only keep the arguments we wanted
    tform[[1L]] <- quote(stats::model.frame)  # change the function called
    tform$na.action <- na.pass  # defer any missing value work to later

    #checks on statedata
    if (!missing(statedata)) {
        if (!inherits(statedata, "data.frame"))
                stop("statedata must be a data frame")
        if (is.null(statedata$state)) 
                stop("statedata data frame must contain a 'state' variable")
    }

    # if the formula is a list, do the first level of processing on it.
    if (is.list(formula)) {
        multiform <- TRUE
        dformula <- formula[[1]]   # the default formula for transitions   
        covlist <- parsecovar1(formula[-1])
        
        # create the master formula, used for model.frame
        # the term.labels + reformulate + environment trio is used in [.terms;
        #  if it's good enough for base R it's good enough for me
        tlab <- unlist(lapply(covlist$rhs, function(x) 
            attr(terms.formula(x$formula), "term.labels")))
        tlab <- c(attr(terms.formula(dformula), "term.labels"), tlab)
        newform <- reformulate(tlab, dformula[[2]])
        environment(newform) <- environment(dformula)
        formula <- newform
    }
    else {
        multiform <- FALSE   # formula is not a list of expressions
        covlist <- NULL
        dformula <- formula
    }

    # add specials to the formula
    special <- c("strata", "tt", "frailty", "ridge", "pspline")
    tform$formula <- if(missing(data)) terms(formula, special) else
                                      terms(formula, special, data=data)

    # okay, now evaluate the formula
    mf <- eval(tform, parent.frame())
    Terms <- terms(mf)
    Y <- model.response(mf)
    if (!(is.Surv(Y) || inherits(Y, "Surv2")))
        stop("response must be a survival object")

    # is this timeline data?  True if either the user typed Surv2 (deprecated)
    #  or [ids with multiple rows and not (time, time2) form]
    id <- model.extract(mf, "id")
    if (inherits(Y, "Surv2")) {
        # timeline data, convert to regular
        mf <- surv2counting(mf)
        Y <- model.response(mf)
        Surv2 <- TRUE
    }  else Surv2 <- FALSE                   

    type <- attr(Y, "type")
    multi <- FALSE
    if (type=="mright" || type == "mcounting") multi <- TRUE
    else if (type!='right' && type!='counting')
        stop(paste("Cox model doesn't support \"", type,
                          "\" survival data", sep=''))

    if (!multi && multiform)
        stop("formula is a list but the response is not multi-state")
    if (multi) {
        if (length(attr(Terms, "specials")$frailty) >0)
            stop("multi-state models do not currently support frailty terms")
        if (length(attr(Terms, "specials")$pspline) >0)
            stop("multi-state models do not currently support pspline terms")
        if (length(attr(Terms, "specials")$ridge) >0)
            stop("multi-state models do not currently support ridge penalties")
        if (missing.ties) method <- ties <- "breslow"
    }
    
    # Dealing with NA has been deferred; either timeline
    #  data or multiple formulas forces this delay
    if (missing(na.action)) {   #use the same na.action model.frame would have
        nafun <- getOption("na.action")
        if (is.character(nafun)) nafun <- get(nafun, pos="package:stats")
    }
    else if (is.function(na.action)) nafun <- na.action
    else nafun <- get(na.action)
    if (!multiform && !Surv2) {
        # surv2counting has already dealt with individual columns
        mf <- copyMostAttribNoTs(mf, nafun(mf))
        Y <- model.response(mf) # get a new copy
    }

    n <- nrow(mf)
    if (n==0) stop("No (non-missing) observations")
    data.n <- n    #remember this before any time transforms
    id <- model.extract(mf, "id")
    if (length(id) >0) n.id <- length(unique(id))
    istate <- model.extract(mf, "istate")

    # the code was never designed for multiple fraily terms, but of course
    #  someone tried it
    if (length(attr(Terms, "specials")$frailty) >1)
            stop("multiple frailty terms are not supported")

    if (control$timefix) Y <- aeqSurv(Y)
    if (length(attr(Terms, 'variables')) > 2) { # a ~1 formula has length 2
        ytemp <- innerterms(formula[1:2])
        suppressWarnings(z <- as.numeric(ytemp)) # are any of the elements numeric?
        ytemp <- ytemp[is.na(z)]  # toss numerics, e.g. Surv(t, 1-s)
        xtemp <- innerterms(formula[-2])
        if (any(!is.na(match(xtemp, ytemp))))
            warning("a variable appears on both the left and right sides of the formula")
    }
        
    # The time transform will expand the data frame mf.  To do this
    #  it needs Y and the strata.  Everything else (cluster, offset, weights)
    #  should be extracted after the transform
    #
    strats <- attr(Terms, "specials")$strata
    hasinteractions <- FALSE
    dropterms <- NULL
    if (length(strats)) {
        stemp <- untangle.specials(Terms, 'strata', 1)
        if (length(stemp$vars)==1) strata.keep <- mf[[stemp$vars]]
        else strata.keep <- strata(mf[,stemp$vars], shortlabel=TRUE)
        istrat <- as.integer(strata.keep)

        for (i in stemp$vars) {  #multiple strata terms are allowed
            # The factors attr has one row for each variable in the frame, one
            #   col for each term in the model.  Pick rows for each strata
            #   var, and find if it participates in any interactions.
            if (any(attr(Terms, 'order')[attr(Terms, "factors")[i,] >0] >1))
                hasinteractions <- TRUE  
        }
        if (!hasinteractions) dropterms <- stemp$terms 
    } else istrat <- NULL

    timetrans <- attr(Terms, "specials")$tt
    if (missing(tt)) tt <- NULL
    if (length(timetrans)) {
        if (multi) stop("the tt() transform is not implemented for multi-state models")
        # begin tt() preprocessing
        timetrans <- untangle.specials(Terms, 'tt')
        ntrans <- length(timetrans$terms)

        if (is.null(tt)) {
            tt <- function(x, time, riskset, weights){ #default to O'Brien's logit rank
                obrien <- function(x) {
                    r <- rank(x)
                    (r-.5)/(.5+length(r)-r)
                }
                unlist(tapply(x, riskset, obrien))
            }
        }
        if (is.function(tt)) tt <- list(tt)  #single function becomes a list
            
        if (is.list(tt)) {
            if (any(!sapply(tt, is.function))) 
                stop("The tt argument must contain function or list of functions")
            if (length(tt) != ntrans) {
                if (length(tt) ==1) {
                    temp <- vector("list", ntrans)
                    for (i in 1:ntrans) temp[[i]] <- tt[[1]]
                    tt <- temp
                }
                else stop("Wrong length for tt argument")
            }
        }
        else stop("The tt argument must contain a function or list of functions")

        if (ncol(Y)==2) {
            if (length(strats)==0) {
                sorted <- order(-Y[,1], Y[,2])
                newstrat <- rep.int(0L, nrow(Y))
                newstrat[1] <- 1L
                }
            else {
                sorted <- order(istrat, -Y[,1], Y[,2])
                #newstrat marks the first obs of each strata
                newstrat <-  as.integer(c(1, 1*(diff(istrat[sorted])!=0))) 
                }
            if (storage.mode(Y) != "double") storage.mode(Y) <- "double"
            counts <- .Call(Ccoxcount1, Y[sorted,], 
                            as.integer(newstrat))
            tindex <- sorted[counts$index]
        }
        else {
            if (length(strats)==0) {
                sort.end  <- order(-Y[,2], Y[,3])
                sort.start<- order(-Y[,1])
                newstrat  <- c(1L, rep(0, nrow(Y) -1))
            }
            else {
                sort.end  <- order(istrat, -Y[,2], Y[,3])
                sort.start<- order(istrat, -Y[,1])
                newstrat  <- c(1L, as.integer(diff(istrat[sort.end])!=0))
            }
            if (storage.mode(Y) != "double") storage.mode(Y) <- "double"
            counts <- .Call(Ccoxcount2, Y, 
                            as.integer(sort.start -1L),
                            as.integer(sort.end -1L), 
                            as.integer(newstrat))
            tindex <- counts$index
        }
        Y <- Surv(rep(counts$time, counts$nrisk), counts$status)
        type <- 'right'  # new Y is right censored, even if the old was (start, stop]

        mf <- mf[tindex,]
        istrat <- rep(1:length(counts$nrisk), counts$nrisk)
        weights <- model.weights(mf)
        if (!is.null(weights) && any(!is.finite(weights)))
            stop("weights must be finite") 
        id <- model.extract(mf, "id")   # update the id and/or cluster, if present
        cluster <- model.extract(mf, "cluster")

        tcall <- attr(Terms, 'variables')[timetrans$terms+2]
        pvars <- attr(Terms, 'predvars')
        pmethod <- sub("makepredictcall.", "", as.vector(methods("makepredictcall")))
        for (i in 1:ntrans) {
            newtt <- (tt[[i]])(mf[[timetrans$var[i]]], Y[,1], istrat, weights)
            mf[[timetrans$var[i]]] <- newtt
            nclass <- class(newtt)
            if (any(nclass %in% pmethod)) { # It has a makepredictcall method
                dummy <- as.call(list(as.name(class(newtt)[1]), tcall[[i]][[2]]))
                ptemp <- makepredictcall(newtt, dummy)
                pvars[[timetrans$terms[i]+2]] <- ptemp
            }
        }
        attr(Terms, "predvars") <- pvars
    }
    # end of the tt() section of code, which will have expanded mf and etc.
   
    xlevels <- .getXlevels(Terms, mf)
    # grab the cluster, if present.  Using cluster() in a formula is no
    #  longer encouraged
    cluster <- model.extract(mf, "cluster")
    weights <- model.weights(mf)
    # The user can call with cluster, id, robust, or any combination
    # Default for robust: if cluster or any id with > 1 event or 
    #  any weights that are not 0 or 1, then TRUE
    # If only id, treat it as the cluster too
    has.cluster <- !(missing(cluster) || length(cluster)==0) 
    has.id <-      !(missing(id) || length(id)==0)
    has.rwt<-      (!is.null(weights) && any(weights != floor(weights)))
    #has.rwt<- FALSE  # we are rethinking this
    has.robust <-  (!missing(robust) && !is.null(robust))  # arg present
#    if (has.id) id <- as.factor(id)

    if (missing(robust) || is.null(robust)) {
        if (has.cluster || has.rwt ||
                 (has.id && (multi || anyDuplicated(id[Y[,ncol(Y)]==1]))))
            robust <- TRUE else robust <- FALSE
    }
    if (!is.logical(robust)) stop("robust must be TRUE/FALSE")

    if (has.cluster) {
        if (!robust) {
            warning("cluster specified with robust=FALSE, cluster ignored")
            ncluster <- 0
        }
        else {
            if (is.factor(cluster)) {
                cluster <- as.integer(cluster)
            } else {
                cluster <- match(cluster, unique(cluster))
            }
            ncluster <- max(cluster)
        }
    } else {
        if (robust && has.id) {
            # treat the id as both identifier and clustering
            cluster <- match(id, unique(id))
            ncluster <- max(cluster)
        }
        else {
            ncluster <- 0  # has neither
        }
    }

    # if the user said "robust", (time1,time2) data, and no cluster or
    #  id, complain about it
    if (robust && is.null(cluster)) {
        if (ncol(Y) ==2 || !has.robust) cluster <- seq.int(1, nrow(mf))
        else stop("one of cluster or id is needed") 
    }
    
    contrast.arg <- NULL  #due to shared code with model.matrix.coxph
    attr(Terms, "intercept") <- 1  # always have a baseline hazard

    if (multi) {
        if (length(id)==0) 
            stop("an id statement is required for multi-state models")

        # There is a bit of a dance here.  If there are multiple formulas
        #  (multiform=TRUE), then missing have not yet been dealt with.
        # They fall into 2 parts: a. missing values in Y, id, istate, wt, 
        #  cluster are like missing for any other model: toss em before going
        #  further. (And, survcheck2 isn't expecting missings). 
        #  b. Say that a covariate is used for only the 2:4 transition, then for
        #  a row of data that is not at risk for that transitions, istate=1 for
        #  instance, whether that covariate is missing is immaterial.  Rule: any
        #  data row that would be not NA for at least one transition is kept.
        #
        # 1. Call covlist2 to get the transitions map 'tmap', which tells us
        #  which terms are used by each transition.
        # 2. Call multimiss to mark any observations that would generate no 
        #   non-NA linear predictors; these are removed from the model.frame.
        #   Also update the transitions table
        # 3. Fix up the na.action attribute of mf, istate, Y, etc
        # 4. The stacker routine called further below tosses out an NA linear
        #  predictors, i.e. from a row of data that generates NA for some 
        #  transitions but not all, and thus was retained at this step.
        if (multiform) {
            # Do the first step of NA: any missing Y, id, or istate
            # will cause survcheck2 to fail, but further removed lines due
            # to missing covariates can give a false positive from survcheck
            drop <- (is.na(Y) | is.na(id))
            if (!is.null(weights)) drop <- drop | is.na(weights)
            if (!is.null(istate)) drop | missing(istate)
            if (!is.null(cluster)) drop | missing(cluster)
            if (all(drop)) stop("all observations deleted due to missing")
            if (any(drop)) {
                names(drop) <- rownames(mf) # needed for na.action, later
                Y <- Y[!drop,,drop=FALSE]
                id <- id[!drop]
                istate <- istate[!drop]
                mf <- mf[!drop,, drop=FALSE]
            }
        } 
        mcheck <- survcheck2(Y, id, istate) # istate might be NULL
        # look at mcheck error messages, if any
        temp <- mcheck$flag[-match(control$survcheckallow,
                                   names(mcheck$flag), nomatch=0)]
        if (length(temp) & any(temp>0))
            stop("data set fails survcheck for one or more subjects")
        transitions <- mcheck$transitions  # needed for parsecovar2
        states <- mcheck$states
        # if istate was missing, mcheck fills it in. If not missing then
        # mcheck will have aligned to to match states (the input may have
        # been a factor with fewer levels)
        istate <- mcheck$istate

        #  build tmap, which has one row per term, one column per transition
        if (missing(statedata))
            covlist2 <- parsecovar2(covlist, NULL, dformula= dformula,
                                Terms, transitions, states)
        else covlist2 <- parsecovar2(covlist, statedata, dformula= dformula,
                                Terms, transitions, states)
 
        tmap <- covlist2$tmap
        
        # check if there are shared hazards of the A:B + A:C form, the
        #  nasty case
        stackertype <- 1
        if (any(duplicated(tmap[1,]))) {
            mapid <- covlist2$mapid
            for (i in 1:ncol(tmap)) {
                bad <- which(tmap[1,] == tmap[1,i]  & mapid[1,]== mapid[1,i])
                if (length(bad) >1) {
                    # a suspect set
                    # we can deal with it if all share the same coefs
                    for (j in bad) {
                        stackertype <- 2
                        if (covlist2$phbaseline[j] !=0 ||
                            any(tmap[,j] != tmap[,bad[1]])) {
                            stackertype <- 1
                            warning("formula has a shared hazard of A:B + A:C ",
                                    "type, See the 'common starting starting ",
                                    "state' section in the 'Shared ",
                                    "coefficients and shared baselines' ",
                                    "vignette")
                            break
                        }
                    }
                }
            }
        }

        if (multiform){
            #  Finish processing missing values, for which we needed tmap
            mdrop <- multimiss(mf, Y, istate, tmap, states)
            if (any(mdrop$omit)) { # missings were found
                if (all(mdrop$omit))
                    stop("all observations deleted due to missing values")
                jj <- which(mdrop$omit)
                mf <- mf[-jj,]
                Y  <- Y[-jj]
                istate <- istate[-jj]
                id <- id[-jj]
                n <- data.n <- nrow(mf) # reset n
                n.id <- length(unique(id))
                # update the transitions table, for the printout
                #  only update row/cols which appear in both
                indx1 <- match(rownames(mdrop$count), rownames(transitions),
                               nomatch=0)
                indx2 <- match( colnames(mdrop$count),colnames(transitions), 
                               nomatch=0)
                transitions[indx1, indx2] <- transitions[indx1, indx2] -
                    mdrop$count[indx1>0, indx2>0]
            }
            if (any(drop) || any(mdrop$omit)) {
                # update the na.action, which is a list of rows relative to
                #  the original mf
                if (any(mdrop$omit)) drop[which(!drop)[mdrop$omit]] <- TRUE
                dindex <- attr(nafun(ifelse(drop, NA, 0)), "na.action")
                # why not just "dindex <- which(drop)"?  I want the na.action
                #  object to have the proper class, the one it would have had
                #  were model.frame used to remove missings
                attr(mf, "na.action") <- dindex
            }
        }
    }

    if (length(dropterms)) {
        Terms2 <- Terms[-dropterms]
        X <- model.matrix(Terms2, mf, constrasts.arg=contrast.arg)
        # we want to number the terms wrt the original model matrix
        temp <- attr(X, "assign")
        shift <- sort(dropterms)
        for (i in seq(along.with=shift))
            temp <- temp + 1*(shift[i] <= temp)
        attr(X, "assign") <- temp 
    }
    else X <- model.matrix(Terms, mf, contrasts.arg=contrast.arg)

    # drop the intercept after the fact, and also drop strata if necessary
    Xatt <- attributes(X) 
    if (hasinteractions) adrop <- c(0, untangle.specials(Terms, "strata")$terms)
    else adrop <- 0
    xdrop <- Xatt$assign %in% adrop  #columns to drop (always the intercept)
    X <- X[, !xdrop, drop=FALSE]
    attr(X, "assign") <- Xatt$assign[!xdrop]
    attr(X, "contrasts") <- Xatt$contrasts

    offset <- model.offset(mf)
    if (is.null(offset) || all(offset==0)) {
        offset <- rep(0., nrow(mf))
        meanoffset <- 0
    } else if (any(!is.finite(offset) | !is.finite(exp(offset)))) 
        stop("offsets must lead to a finite risk score")
    else {
        meanoffset <- mean(offset)
        offset <- offset - meanoffset  # this can help stability of exp()
    }
        
    weights <- model.weights(mf)
    if (!is.null(weights) && any(!is.finite(weights)))
        stop("weights must be finite")   

    assign <- attrassign(X, Terms)
    contr.save <- attr(X, "contrasts")
    if (sum(Y[, ncol(Y)]) == 0) {
        # No events in the data!
        ncoef <- ncol(X)
        ctemp <- rep(NA, ncoef)
        names(ctemp) <- colnames(X)
        concordance= c(concordant=0, discordant=0, tied.x=0, tied.y=0, tied.xy=0,
                       concordance=NA, std=NA, timefix=FALSE)
        rval <- list(coefficients= ctemp,
                     var = matrix(0.0, ncoef, ncoef),
                     loglik=c(0,0),
                     score =0,
                     iter =0,
                     linear.predictors = offset,
                     residuals = rep(0.0, data.n),
                     means = colMeans(X), method=method,
                     n = data.n, nevent=0, terms=Terms, assign=assign,
                     concordance=concordance,  wald.test=0.0,
                     y = Y, call=Call)
        class(rval) <- "coxph"
        return(rval)
    }
    if (multi) {
        if (method=="exact") stop("ties='exact' not supported for multistate")
        if (length(strats) >0) {
            # tmap starts with a "(Baseline)" row, which we want
            # strats is indexed off the data frame, which includes the response,
            #  so turns out to be correct for the remaining rows of tmap
            smap <- tmap[c(1L, strats),] 
            smap[-1,] <- ifelse(smap[-1,] >0, 1L, 0L)
        }
        else smap <- tmap[1,,drop=FALSE]
        cmap <- parsecovar3(tmap, colnames(X), attr(X, "assign"), 
                            covlist2$phbaseline)
        xstack <- stacker(cmap, smap, as.integer(istate), X, Y, mf = mf,
                          states=states, type=stackertype)
        Xsave <- X  # the originals will be needed later
        Ysave <- Y
        X <- xstack$X
        Y <- xstack$Y
        istrat <- xstack$strata
        if (length(offset)) offset <- offset[xstack$rindex]
        if (length(weights)) weights <- weights[xstack$rindex]
        if (length(cluster)) cluster <- cluster[xstack$rindex]
    }
 
    # infinite covariates are not screened out by the na.omit routines
    #  But this needs to be done after the multi-X part
    if (!all(is.finite(X)))
        stop("data contains an infinite predictor")

   
    # init is checked after the final X matrix has been made
    if (missing(init)) init <- NULL
    else {
        if (length(init) != ncol(X)) stop("wrong length for init argument")
        temp <- X %*% init - sum(colMeans(X) * init) + offset
        # it's okay to have a few underflows, but if all of them are too
        #   small we get all zeros
        if (any(exp(temp) > .Machine$double.xmax) || all(exp(temp)==0))
        stop("initial values lead to overflow or underflow of the exp function")
    }
    
    pterms <- sapply(mf, inherits, 'coxph.penalty')
    if (any(pterms)) {
        pattr <- lapply(mf[pterms], attributes)
        pname <- names(pterms)[pterms]
        if (robust) {
            warning("the robust variance is not defined for a penalized model, option ignored")
            robust <- FALSE
        }
        # 
        # Check the order of any penalty terms
        ord <- attr(Terms, "order")[match(pname, attr(Terms, 'term.labels'))]
        if (any(ord>1)) stop ('Penalty terms cannot be in an interaction')
        pcols <- assign[match(pname, names(assign))] 
        
        fit <- coxpenal.fit(X, Y, istrat, offset, init=init,
                            control,
                            weights=weights, method=method,
                            row.names(mf), pcols, pattr, assign, 
                            nocenter= nocenter)
    }
    else {
        rname <- row.names(mf)
        if (multi) rname <- rname[xstack$rindex]
        if( method=="breslow" || method =="efron") {
            if (grepl('right', type))  
                fit <- coxph.fit(X, Y, istrat, offset, init, control, 
                                 weights=weights, method=method, 
                                 rname, nocenter=nocenter)
            else  fit <- agreg.fit(X, Y, istrat, offset, init, control, 
                                   weights=weights, method=method, 
                                   rname, nocenter=nocenter)
        }
        else if (method=='exact') {
            if (type== "right")  
                fit <- coxexact.fit(X, Y, istrat, offset, init, control, 
                                    weights=weights, method=method, 
                                    rname, nocenter=nocenter)
            else fit <- agexact.fit(X, Y, istrat, offset, init, control, 
                                    weights=weights, method=method, 
                                    rname, nocenter=nocenter)
        }
        else stop(paste ("Unknown method to ties", method))
    }
    if (is.character(fit)) {
        fit <- list(fail=fit)
        class(fit) <- 'coxph'
    }
    else {
        if (!is.null(fit$coefficients) && any(is.na(fit$coefficients))) {
           vars <- (1:length(fit$coefficients))[is.na(fit$coefficients)]
           msg <-paste("X matrix deemed to be singular; variable",
                           paste(vars, collapse=" "))
           if (!singular.ok) stop(msg)
           # else warning(msg)  # stop being chatty
        }
        fit$n <- data.n
        fit$nevent <- sum(Y[,ncol(Y)])
        if (length(id)>0) fit$n.id <- n.id
        fit$terms <- Terms
        fit$assign <- assign
        class(fit) <- fit$class
        fit$class <- NULL

        # don't compute a robust variance if there are no coefficients
        if (robust && !is.null(fit$coefficients) && !all(is.na(fit$coefficients))) {
            fit$naive.var <- fit$var
            # a little sneaky here: by calling resid before adding the
            #   na.action method, I avoid having missings re-inserted
            # I also make sure that it doesn't have to reconstruct X and Y
            fit2 <- c(fit, list(x=X, y=Y, weights=weights))
            if (length(istrat)) fit2$strata <- istrat
            if (length(cluster)) {
                temp <- residuals.coxph(fit2, type='dfbeta', collapse=cluster,
                                          weighted=TRUE)
                # get score for null model
                if (is.null(init))
                        fit2$linear.predictors <- 0*fit$linear.predictors
                else fit2$linear.predictors <- c(X %*% init)
                temp0 <- residuals.coxph(fit2, type='score', collapse=cluster,
                                         weighted=TRUE)
            }
            else {
                temp <- residuals.coxph(fit2, type='dfbeta', weighted=TRUE)
                fit2$linear.predictors <- 0*fit$linear.predictors
                temp0 <- residuals.coxph(fit2, type='score', weighted=TRUE)
            }
            fit$var <- crossprod(temp)
            u <- apply(as.matrix(temp0), 2, sum)
            fit$rscore <- coxph.wtest(t(temp0)%*%temp0, u, control$toler.chol)$test
        }

        #Wald test
        if (length(fit$coefficients) && is.null(fit$wald.test)) {  
            #not for intercept only models, or if test is already done
            nabeta <- !is.na(fit$coefficients)
            # The init vector might be longer than the betas, for a sparse term
            if (is.null(init)) temp <- fit$coefficients[nabeta]
            else temp <- (fit$coefficients - 
                          init[1:length(fit$coefficients)])[nabeta]
            fit$wald.test <-  coxph.wtest(fit$var[nabeta,nabeta], temp,
                                          control$toler.chol)$test
        }

        # Concordance.  Done here so that we can use cluster if it is present
        # The returned value is a subset of the full result, partly because it
        #  is all we need, but more for backward compatability with survConcordance.fit
        if (length(cluster))
            temp <- concordancefit(Y, fit$linear.predictors, istrat, weights,
                                   cluster=cluster, reverse=TRUE,
                                   timefix= FALSE)
        else temp <- concordancefit(Y, fit$linear.predictors, istrat, weights,
                                        reverse=TRUE, timefix= FALSE)
        if (is.matrix(temp$count))
            fit$concordance <- c(colSums(temp$count), concordance=temp$concordance,
                                     std=sqrt(temp$var))
        else fit$concordance <- c(temp$count, concordance=temp$concordance, 
                                      std=sqrt(temp$var))

        na.action <- attr(mf, "na.action")
        if (length(na.action)) fit$na.action <- na.action
        if (model) {
            if (length(timetrans)) {
                stop("'model=TRUE' not supported for models with tt terms")
            }
            fit$model <- mf
        }
        if (x)  {
            if (multi) fit$x <- Xsave 
            else fit$x <- X

            if (length(timetrans)) fit$strata <- istrat
            else if (length(strats)) fit$strata <- strata.keep
        }
        if (y)  {
            if (multi) fit$y <- Ysave else fit$y <- Y
        }
        fit$timefix <- control$timefix  # remember this option
    }
    if (!is.null(weights) && any(weights!=1)) fit$weights <- weights
    if (multi) {
        fit$transitions <- transitions
        fit$states <- states
        fit$cmap <- cmap
        fit$smap <- smap   # why not 'stratamap'?  Confusion with fit$strata
        fit$rmap <- matrix(c(xstack$rindex, xstack$shared), 
                           ncol=2, dimnames= list(NULL, c("row", "transition")))
        # add a suffix to each coefficent name.  Those that map to multiple 
        #  transitions get the first transition they map to
        single <- apply(cmap, 1, function(x) all(x %in% c(0, max(x)))) #only 1 coef
        cindx <- col(cmap)[match(1:length(fit$coefficients), cmap)]
        rindx <- row(cmap)[match(1:length(fit$coefficients), cmap)]
        suffix <- ifelse(single[rindx], "", paste0("_", colnames(cmap)[cindx]))
        newname <- paste0(names(fit$coefficients), suffix)
        if (any(covlist2$phbaseline > 0)) {
            # for proportional baselines, use a better name
            base  <- colnames(tmap)[covlist2$phbaseline]
            child <- colnames(tmap)[which(covlist2$phbaseline >0)]
            indx <- 1 + length(newname) - length(base):1 # coefs are the last ones
            newname[indx] <-  paste0("ph(", child, "/", base, ")")
            phrow <- apply(cmap, 1, function(x) all(x[x>0] %in% indx))
            matcoef <- cmap[!phrow,,drop=FALSE ] # ph() terms exluded 
            }
        else matcoef <- cmap   
        names(fit$coefficients) <- newname
        
        # Add information about covariates linked to a shared hazard. In my
        #  documentation these are called \gamma coefs with fixed covariates Z.
        # Say that we had 4 states, 1:4, 2:4, and 3:4 have a shared baseline
        #  hazard, and the values of some variable 'zed' exactly align within
        #  each sub-hazard, i.e., all 1:4 rows have the same value of zed, 
        #  all 2:4 have the same value (normally different from 1:4 rows),
        #  and ditto for 3:4.  Then we assume that this coef is a gamma not a 
        #  beta.
        # The xtran$hazard variable contains the sub-transition identifier
        if (any(duplicated(smap[1,]))) {
            # There are shared baselines, see if there are special coefs
            # See the section on "shared hazards" in the methods document
            # 1. only time-dependent variables are elibible (or phbaseline)
            tdvar <- apply(Xsave, 2, function(x)
                any(tapply(x, id, function(z) {
                    zz <- z[!is.na(z)]
                    any(zz!=zz[1])})))
            # next 2 lines for "ph(a:b)" terms, which are in cmap but not X
            tdvar2 <- rep(TRUE, nrow(cmap))            
            tdvar2[match(names(tdvar), rownames(cmap))] <- tdvar

            nhaz  <- ncol(smap)  # number of underlying hazards
            zgamma  <- rep(0, nhaz) # the vector of gamma coefficients
            from.state <- as.numeric(sub(":.*$", "", colnames(cmap)))
            xtran <- xstack$hazard # transition number, for each xstack$X row
            isgamma <- tdvar2  # inital: which vars could be a gamma
            # 2. Which variables are constant across sub-transitions?
            if (any(tdvar2)) { # might be none
                # stackertype=2 corresponds to a particular canonical case
                #  that informed the code, but which I now see as an
                #  edge case.  Two shared hazards have the same starting state,
                #  1:5 and 1:6, for instance, but no if the input data 
                #  appears more than once in the stacker(...)$X data set.
                # If 1:5, 1:7, 1:9 and 2:3 were shared hazards, for 
                #  instance, then 1:5 is the 'representative' for the first
                #  three, and its result appears in all 3 zgamma elements
                if (stackertype==1) htemp <- 1:nhaz
                else {
                    hash <- nhaz*smap[1,] + from.state
                    htemp <- match(hash, hash)
                }
                for (j in unique(htemp)) {
                    irow <- (xstack$hazard == j) # rows for this haz
                    for (k in which(isgamma & cmap[,j]>0)) {
                        xcol <- cmap[k, j] # X has a col for each coefficient
                        temp <- X[irow, xcol]
                        # Any single j:k hazard can be part of only one shared
                        #  baseline. 
                        if (!all(temp==0)) { # ignore an unused variable
                            if (all(temp== temp[1])) 
                              zgamma[htemp==j] <- temp[1]*fit$coefficients[xcol]
                            else isgamma[k] <- FALSE
                        }
                    }
                }
            } 

            # Last check: if variables are part of a single term, it is
            #  all or none.
            if (any(tdvar2)) {
                temp <- isgamma
                j <- which(tdvar) # don't test manufactured ph() covariates
                temp[j] <- unlist(tapply(isgamma[j], 
                                            attr(Xsave, "assign")[j],
                                     function(i) i & all(i)))
                if (any(temp!= isgamma & isgamma)) {
                    # One column of a term, e.g., the dummy variable for a
                    #  factor, was marked as isgamma but not all of them.
                    # I don't think this should ever happen, but if it does we
                    #  need to redo the compuation of phhaz from scratch.
                    isgamma <- temp
                    zgamma <- rep(0, ncol(tmap))
                    for (j in 1:nhaz) {
                        irow <- (xstack$hazard == j) # rows for this haz
                        for (k in which(isgamma & cmap[,j]>0)) {
                            xcol <- cmap[k, j]
                            temp <- X[irow, xcol]
                            if (all(temp== temp[1])) 
                                zgamma[k] <- zgamma[]+ 
                                    temp[1]*fit$coefficients[xcol]
                            else isgamma[k] <- FALSE
                        }   
                    }
                }
            }
            if (any(isgamma)) {
                vtype <- tdvar2+isgamma  # 0, 1 (TD) or 2 (isgamma)
                fit$share <- list(vtype=vtype, zgamma = zgamma)
            }
        }


        # means needs to refer to the original X
        tfun <- function(x) {
            xx <- x[!is.na(x)]  # there might be some
            if (all(xx %in% nocenter)) 0 else mean(xx)
        }
        fit$means <- apply(Xsave, 2, tfun)

        class(fit) <- c("coxphms", class(fit))
    }
    else names(fit$means) <- names(fit$coefficients)
     
    fit$formula <- formula(Terms)
    if (length(xlevels) >0) fit$xlevels <- xlevels
    fit$contrasts <- contr.save
    if (meanoffset !=0) fit$linear.predictors <- fit$linear.predictors + meanoffset
    if (x & any(offset !=0)) fit$offset <- offset

    fit$call <- Call
    fit
    }
