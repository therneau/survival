#
# Curves from a coxphms object
#
survfit.coxphms <-
function(formula, newdata, se.fit=FALSE, conf.int=.95,
         individual= FALSE, stype=2, ctype, 
         conf.type=c("log", "log-log", "plain", "none", "logit", "arcsin"),
         censor=TRUE, start.time, id, influence=FALSE,
         na.action=na.pass, type, p0=NULL, time0=FALSE, ...) {

    if (!inherits(formula, "coxphms"))
        stop("argument must be a coxphms object")
    Call <- match.call()
    Call[[1]] <- as.name("survfit")  #nicer output for the user
    object <- formula     #'formula' because it has to match survfit
    se.fit <- FALSE   #still to do
    if (missing(newdata))
        stop("multi-state survival requires a newdata argument")
    if (!missing(id) || individual)
        stop("using a covariate path is not supported for multi-state")
    missid <- TRUE
    individual <- FALSE
    if (se.fit || !missing(conf.type) ||
        (!missing(conf.int) && is.numeric(conf.int))) {
        warning("se.fit not yet implemented for multistate coxph models")
        se.fit <- FALSE
    }
    
    if (nrow(object$smap) >1 && any(object$smap[-1,] ==0)) {
        stop("survfit method not yet available for a coxphms fit that has ",
             "per-transition strata() terms")
    }

    # process options
    if (!missing(type)) {  # old style argument
        if (!missing(stype) || !missing(ctype))
            warning("type argument ignored")
        else {
            temp1 <- c("kalbfleisch-prentice", "aalen", "efron",
                       "kaplan-meier", "breslow", "fleming-harrington",
                       "greenwood", "tsiatis", "exact")
            
            survtype <- match(match.arg(type, temp1), temp1)
            stype <- c(1,2,2,1,2,2,2,2,2)[survtype]
            if (stype!=1) ctype <-c(1,1,2,1,1,2,1,1,1)[survtype]
        }
    }
    if (missing(ctype)) {
        # Use the appropriate one from the model
        temp1 <- match(object$method, c("exact", "breslow", "efron"))
        ctype <- c(1,1,2)[temp1]
    }
    else if (!(ctype %in% 1:2)) stop ("ctype must be 1 or 2")
    if (!(stype %in% 1:2)) stop("stype must be 1 or 2")

    if (!se.fit) conf.type <- "none"
    else conf.type <- match.arg(conf.type)

    Terms  <- terms(object)
    tfac <- attr(Terms, 'factors')
    temp <- attr(Terms, 'specials')$strata 
    has.strata <- !is.null(temp)
    if (has.strata) {
        # there is a particular type of strata term I can't handle, avoid it
        stangle = untangle.specials(Terms, "strata")  #used later
        # Toss out strata terms in tfac before doing the test 1 line below, as
        #  strata end up in the model with age:strat(grp) terms or *strata() 
        #  terms  (There might be more than one strata term)
        for (i in temp) tfac <- tfac[,tfac[i,] ==0]  # toss out strata terms
        if (any(tfac >1))
            stop("not able to create a curve for models that contain an interaction without the lower order effect")
        temp <- attr(Terms, "specials")$strata
        factors <- attr(Terms, "factors")[temp,]
        strata.interaction <- any(t(factors)*attr(Terms, "order") >1)
    } else strata <- NULL

    n <- object$n[1]

    # We need the model frame, regardless of what was saved in the fit.
    mf <- model.frame(object) 
    weights <- model.weights(mf)
    offset <- model.offset(mf)
    if (is.null(offset)) offset.mean <- 0
    else {
        # I have never used offset in a multistate model, so any code
        #  is speculative
        warning("survfit for a multistate model with offset is untested")
        if (is.null(weights)) offset.mean <- mean(offset)
        else offset.mean <- sum(offset * (weights/sum(weights)))
    }
    X <- model.matrix(object, data=mf)
    Y <- object[['y']]
    if (is.null(Y)) {
        Y <- model.response(mf)
        if (is.null(object$timefix) || object$timefix) Y <- aeqSurv(Y)
    }
    if (nrow(X) != object$n[1]) 
        stop("Failed to reconstruct the original data set")
 
    istate <- model.extract(mf, "istate")
    oldid <- model.extract(mf, "id")
    if (length(oldid) && ncol(Y)==3) position <- survflag(Y, oldid)
    else position <- NULL

    if (has.strata) {
        if (length(stangle$vars) ==1) strata <- mf[[stangle$vars]]
        else strata <- strata(mf[, stangle$vars], shortlabel=TRUE)
    } else strata <- NULL

    #deal with start time, by throwing out observations that end before then
    if (!missing(start.time)) {
        if (!is.numeric(start.time) || length(start.time) !=1
            || !is.finite(start.time))
            stop("start.time must be a single numeric value")
        toss <- which(Y[,ncol(Y)-1] <= start.time)
        if (length(toss)) {
            n <- nrow(Y)
            if (length(toss)==n) stop("start.time has removed all observations")
            Y <- Y[-toss,,drop=FALSE]
            X <- X[-toss,,drop=FALSE]
            weights <- weights[-toss]
            oldid <- oldid[-toss]
            istate <- istate[-toss]
            if (!is.null(strata)) strata <- strata[-toss]
        }
    }
    
    # Rebuild istate using the survcheck routine, and double check
    # that the data set hasn't been modified
    mcheck <- survcheck2(Y, oldid, istate)
    transitions <- mcheck$transitions
    if (!identical(object$states, mcheck$states))
        stop("failed to rebuild the data set")
    istate <- mcheck$istate
    states <- object$states
    nstate <- length(states)

    #
    # Build the X matrix for the prototype subject(s), i.e. from newdata
    #
    if (missing(newdata)) {
        stop("a newdata argument is required for multistate model predictions")
    }
    Terms2 <- delete.response(Terms)

    # A named vector or list is allowed, sometimes used for a "1 row" newdata
    #  in my own code. (But I never should have done that, and make sure to
    #  never mention it's legality to users.)
    if (!inherits(newdata, "data.frame")) {
        if (is.list(newdata)) newdata <- data.frame(newdata)
        else if (is.numeric(newdata)) {
            if (is.null(names(newdata))) {
                stop("Newdata argument must be a data frame")
            }
            newdata <- data.frame(as.list(newdata), stringsAsFactors=FALSE)
        }  
    }

    # Now we have a valid newdata --- almost.  If there are shared
    #  hazards, then X variables moved to the Zgamma term may have been omitted
    #  from newdata by the user (if they were not, the values won't be used), 
    #  but the model.frame and model.matrix routines will be unhappy without it.
    # However, it turns out to be tricky to create a sensible covariate when you
    #  have the terms and model frame, but not the original data: imagine
    #  ns(df=5, x=zed).  The code below works for simple names or factors,
    #  all.vars() even works for the ns example above, but not if the df arg
    #  were also a variable name.  Users may still need to put in a dummy.
    if (!is.null(object$share)) {
        # Zindex = which rows of cmap = cols of final X, are "Z" variables?
        Zindex <- which(object$share$vtype ==2)
        # this code works for simple variables and factors
        vname <- all.vars(Terms2)
        # covert from Splus style assign to R style assign
        asn  <- rep(seq(along=object$assign), sapply(object$assign, length))
        Zname <- unique((names(object$assign))[asn[Zindex]])
        # Zname = list of variables we hope is in newdata
        for (k in 1:length(Zname)) {
            if (is.na(match(Zname[k], names(newdata)))) {
                # the name isn't there
                if (!is.null(object$xlevels) && 
                    !is.na(kk <- match(Zname[k], names(object$xlevels)))){
                    temp <- object$xlevels[[kk]]
                    dummy <- data.frame(x= factor(temp[1], temp))
                    names(dummy) <- Zname[k]
                    newdata <- cbind(newdata, dummy)
                }
                else if (!is.na(kk <- match(Zname[k], names(object$means)))) {
                    dummy <- data.frame(x= unname(object$means[kk]))
                    names(dummy) <- Zname[k]
                    newdata <- cbind(newdata, dummy)
                }
            }
        }
    }

    if (has.strata) {
        # did the user include the strata in their newdata data set?
        #  if not, remove that from Terms2, or else model.frame will squawk
        found.strata <- TRUE
        tempenv <- new.env(, parent=emptyenv())
        assign("strata", function(..., na.group, shortlabel, sep)
            list(...), envir=tempenv)
        assign("list", list, envir=tempenv)
        for (svar in stangle$vars) {
            temp <- try(eval(parse(text=svar), newdata, tempenv),
                        silent=TRUE)
            if (!is.list(temp) || 
                any(unlist(lapply(temp, class))== "function"))
                found.strata <- FALSE
        }
        
        if (!found.strata) {
            ss <- untangle.specials(Terms2, "strata")
            Terms2 <- Terms2[-ss$terms]
        }
    }
        
    # create a model frame and X matrix for the new data
    tcall <- Call[c(1, match(c("formula", "na.action"), 
                                     names(Call), nomatch=0))]
    tcall$data <- newdata
    tcall$formula <- Terms2
    tcall$xlev <- object$xlevels[match(attr(Terms2,'term.labels'),
                                       names(object$xlevels), nomatch=0)]
    tcall[[1L]] <- quote(stats::model.frame)
 
    mf2 <- eval(tcall)
    if (nrow(mf2) ==0)
        stop("all rows of newdata have missing values")
    x2 <- model.matrix(object, mf2)

    offset2 <- model.offset(mf2)
    if (length(offset2)==0 ) offset2 <- 0

    if (has.strata && found.strata) { #pull them off
        # If the user included strata in newdata, often the intention is to
        #   get fewer curves.  With covariate x1 and strata of group= A/B/C,
        #   a 2 row newdata will normally generate a pstate object with
        #   strata, data, and state as dimensions = 6 curves
        # If that newdata were cbind(x1=c(2,4), group=c('A','C')) they should
        #   get only 2 curves.  But first we need to check that the data
        #   given to us is valid.
        temp <- untangle.specials(Terms2, 'strata')
        strata2 <- strata(mf2[temp$vars], shortlabel=TRUE)
        strata2 <- factor(strata2, levels=levels(strata))
        if (any(is.na(strata2)))
            stop("New data set has strata levels not found in the original")
        # An expression like age:strata(sex) will have temp$vars= "strata(sex)"
        #  and temp$terms = integer(0).  This does not work as a subscript
        if (length(temp$terms) >0) Terms2 <- Terms2[-temp$terms]
    }
    else strata2 <- factor(rep(0, nrow(mf2)))

    # the next 2 lines are "maybe use someday".  Offsets in multistate coxph
    #  have not been worked out
    offset2 <- model.offset(mf2)
    if (length(offset2)==0 ) offset2 <- 0

    # Let the survfitAJ routine do the work of creating the
    #  overall counts (n.risk, etc).  The rest of this code then
    #  replaces the surv and hazard components.
    if (missing(start.time)) start.time <- min(Y[,2], 0)

    if (is.null(weights)) weights <- rep(1.0, nrow(Y))
    if (is.null(strata))  tempstrat <- rep(1L, nrow(Y))
    else                  tempstrat <- strata
    nstrat <- length(unique(strata))

    cifit <- survfitAJ(as.factor(tempstrat), Y, weights, 
                        id= oldid, istate = istate, se.fit=FALSE, 
                        start.time=start.time, p0=p0, time0= time0)
    # if the user did not provide p0, survfitAJ fills one in for us
    #  if there are strata it wll be a matrix, one row per stratum
    p0 <- cifit$p0

    # With shared baselines it is possible for the coxph model to
    # have transitions that are not in cifit. If so, add zero cols to 
    # cifit$n.transition, so that it will match the cumhaz generated
    # by this routine, further below
    cmap <- object$cmap
    if (ncol(cmap) > ncol(cifit$n.transition)) {
        index <- match(colnames(cifit$n.transition), colnames(cmap))
        temp <- matrix(0, nrow= length(cifit$time), ncol= ncol(cmap),
                       dimnames = list(NULL, colnames(cmap)))
        temp[,index] < cifit$n.transition
        cifit$n.transition <- temp
    }

    # Afill is a helper function that creates the A matrix given
    #  a vector of hazards.  We set it to know which hazards are in
    #  our model (from:to) to make fill-in painless
    baseline <- object$smap[1,, drop=FALSE]
    from.state <- as.numeric(sub(":[0-9]*$", "", colnames(baseline)))
    to.state   <- as.numeric(sub("^[0-9]*:", "", colnames(baseline)))
    hindex <- cbind(from.state, to.state)
    Afill <- function(lambda, hindex, nstate) {
        # create the A matrix from a set of hazards
        A <- matrix(0, nstate, nstate)
        A[hindex] <- lambda
        diag(A) <- -rowSums(A)
        A
    }
    # this is a trick that sets the defaults for Afill, so that I don't
    #  have to pass the parameters to multihaz
    temp <- formals(Afill)
    temp$hindex <- hindex
    temp$nstate <- nstate
    formals(Afill) <- temp

    # Create the matrix of scale factors, one row per row of newdata,
    #  one col per transition. 
    if (is.null(object$share)) {
        # no shared baselines, simple case, the predicted eta= X beta for each
        scale <- x2 %*% coef(object, matrix=TRUE)  
    } else {
        # the gamma variables are special. Don't include them in eta, then
        #   add in the zgamma offset
        k <- which(object$share$vtype==2)
        scale <- x2[, -k, drop=FALSE] %*% (coef(object, matrix=TRUE))[-k,]
        scale <- scale + rep(object$share$zgamma, each= nrow(scale))
    }
        
    ndata <- nrow(x2)  # number of curves to generate
 
   # The rest of the code is done once per stratum (if there are strata)
    iistate <- match(istate, states) # change to numeric
    if (is.null(cifit$strata)) {
        # no strata (we could check lots of other variables BTW)
        mfit <- multihaz(Y, X,  position, weights, iistate, ctype, stype,
                         Afill, p0, cifit$time, cmap, baseline, states,
                         object$coefficients, scale)
        cumhaz <- mfit$cumhaz
        pstate <- mfit$pstate
    } else {
        # create the overall cumhaz and pstate matrices, then fill in the
        # necessary bits
        cumhaz <- array(0, dim=c(length(cifit$time), ndata, ncol(cmap)))
        pstate <- array(0, dim=c(length(cifit$time), ndata, nstate))
        temp <- cifit$strata
        # a list, first element = rows of cifit for strata1, etc
        cirow <- split(seq(along=cifit$time), rep(1:length(temp), temp))
        istrat <- as.integer(strata)  
        nstrat <- max(istrat)
        for (ii in unique(istrat)) {
            # if p0 was created by survfitAJ it will be a matrix with one
            #  row per strata, otherwise a vector
            if (is.matrix(p0)) p00 <- p0[ii,] else p00 <- p0
            i1 <- which(istrat== ii)
            i2 <- cirow[[ii]]
            mfit <- multihaz(Y[i1,, drop=FALSE], X[i1,,drop=FALSE], 
                             position[i1], weights[i1], iistate[i1],
                             ctype, stype, Afill, p00, cifit$time[i2], 
                             cmap, baseline, states, object$coefficients, scale)
            cumhaz[i2,,] <- mfit$cumhaz
            pstate[i2,,] <- mfit$pstate
        }
    }
    dimnames(cumhaz) <- list(NULL, NULL, colnames(cmap))
    dimnames(pstate) <- list(NULL, NULL, states)
    cifit$cumhaz <- cumhaz
    cifit$pstate <- pstate
    cifit$newdata <- newdata

    cifit$call <- Call
    class(cifit) <- c("survfitcoxms", "survfitms", "survfit")
    cifit
}

# Next, multihaz, which does the real work. It can only do one stratum at
#  a time (strata from strata() statements
#
# The hazard for a given newdata row, time point $t$ and hazard j will be 
#   essentially exp(eta_zj)/ [sum_i Y_i(t) exp(eta_ij)], where eta_zj is
#   the linear predictor for row z of the new data and hazard j, and the
#   denominator is a similar sum over the original data.
# We want to avoid blowing up exp(eta) if there were large X values, so
#   in survfit.coxph I subtract the covariate vector of the newdata row
#   from the X matrix before forming the denominator; works great.
# But for multistate with shared hazards that trick doesn't work. To get the
#   right denominator for those, we want the return values from stacker,
#   and will sum eta= Xbeta within its returned 'share' variable.
multihaz <- function(y, x, position, weight, istate, ctype, stype, 
                     Afill, p0, utime, cmap, baseline, states, beta, scale) {
    # stacker can deal with strata, which it picks up from lines 2,3, etc
    #  of smap, and uses mf to fetch data.  But we only feed it the first row
    #  of smap, i.e., baseline
    xstack <- stacker(cmap, baseline, istate, x, y, mf=NULL, states,
                      type=1, allhaz=TRUE)
    ny <- ncol(y)
    sort2 <- order(xstack$share, xstack$Y[,ny-1]) -1L  #sort by event time
    ntime <- length(utime)
    storage.mode(weight) <- "double"  #failsafe

    eta <- xstack$X %*% beta
    # subtracting the mean from all the eta values avoid crazy args to exp()
    emean <- mean(eta, trim=.05)  # be a bit robust
 
    # this returns all of the counts we might desire
    ii <- xstack$rindex
    if (ny ==2) {
        fit <- .Call(Ccoxsurv1, utime, xstack$Y, weight[ii], sort2, 
                     xstack$share, xstack$X, exp(eta- emean))
        cn <- fit$count  
        dim(cn) <- c(length(utime), fit$ntrans, 10) 
    }
    else {    
        sort1 <- order(xstack$share, xstack$Y[,1]) -1L
        fit <- .Call(Ccoxsurv2, utime, xstack$Y, weight[ii], sort1, sort2, 
                     position[ii], xstack$share, xstack$X, exp(eta-emean))
        cn <- fit$count  
        dim(cn) <- c(length(utime), fit$ntrans, 12) 
    }

    # cn is returned as a matrix since there is an allocMatrix C macro, but
    #  no allocArray macro.  So we first reset the dimensions.
    # The first dimension is time
    # Second is the transition
    # Third is the count type: 1-3 = at risk (unweighted, case weight,
    #   casewt * risk wt), 4-6 = events (unweighted, case wt, risk), 
    #  7-8 = censored, 9-10 = Efron, 11-12= see C code

    # We will use events/(at risk) = cn[,,5]/cn[,,3] a few lines below; but
    #  avoid 0/0. (Assume hazard=0 when there is no one at risk)
    zero <- (cn[,,5] ==0)
    if (ctype==1) basehaz <- ifelse(zero, 0, cn[,,5]/cn[,,3])
    else          basehaz <- ifelse(zero, 0, cn[,,5]/cn[,,9])
    #edge case, we want to drop the third dimension but not the second if
    #  there happens to be only 1 shared transition (fit2 in tests/mstrata.R)
    if (fit$ntrans==1) basehaz <- matrix(basehaz, ncol=1) 

    ndata <- nrow(scale)
    nstate <- length(states)
    cumhaz <- array(0, dim=c(length(utime), ndata, ncol(cmap)))
    pstate <- array(0, dim=c(length(utime), ndata, nstate))

    # if there are shared hazards then basehaz has 1 col per unique value in
    #  the baseline vector, but hazard will have one col per transition
    # iterate over the rows of share
    for (k in 1:ndata) {
        temp <- exp(scale[k,] - emean)
        hazard <- basehaz[,baseline] * rep(temp, each=nrow(basehaz))
        cumhaz[, k, ] <- apply(hazard, 2, cumsum)

        phat <- p0
        for (i in 1:length(utime)) {
            if (all(hazard[i,] ==0)) pstate[i, k,] <- phat
            else {
                amat <- Afill(hazard[i,])
                if (stype==1) phat <- phat %*% (diag(nstate) + amat)
                else phat <- phat %*% survexpm(amat)
                pstate[i, k,] <- phat
            }
        }
    }
    list(cumhaz = cumhaz, pstate=pstate)
}
