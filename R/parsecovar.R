# These routines are used for a multistate coxph model that has a list
#  of formulas.
# See the methods vignette for a longer explanation of many of the
#  details of how this function works.
#
# First routine: simply split the list of formulas into a set of
#  left hand sides, and right hand sides.  The rhs part is used to
#  in coxph to create a dummy "overall formula", that is used in the
#  call to model.frame.  That is, so that the model.frame will have all
#  the variables that were mentioned.
# Because the data hasn't been fetched, we don't yet know the set of states.
#  Further parsing has to wait for that information
#  
parsecovar1 <- function(flist) {
    if (any(sapply(flist, function(x) !inherits(x, "formula"))))
        stop("an element of the formula list is not a formula")
    if (any(sapply(flist, length) != 3))
        stop("all formulas must have a left and right side")
    
    # split the formulas into a right hand and left hand side
    lhs <- lapply(flist, function(x) x[[2]])  # don't keep the ~
    rhs <- lapply(flist, function(x) x[[3]])  # don't keep the ~
    
    list(lhs=lapply(lhs, pcut), rhs =  parse_rightside(rhs))
}

# cut up the set of formulas on the left hand side at '+' signs
pcut <- function(form) {
    if (length(form)==3) {
        if (form[[1]] == '+') 
            c(pcut(form[[2]]), pcut(form[[3]]))
        else if (form[[1]] == '~') pcut(form[[2]])
        else list(form)
    }
    else list(form)
}
   
# For the right-hand side, we first need to separate out the options
#  e.g.,  a formula like  1:3 + 2:3 ~ male /common.  "common" is not a
#  variable name.  Cut at the rightmost / if there is more than one, and
#  return a list with two elements: before the / and after the /
# Explicitly do NOT look inside ().  I have not yet had a formula where I
#  wanted nested variables such as x1/group, but if someone did, and had no
#  options, they could then use (x1/group).
rightslash <- function(x) {
    if (!inherits(x, 'call')) return(x)
    else {
        if (x[[1]] == as.name('/')) return(list(x[[2]], x[[3]]))
        else if (x[[1]]==as.name('+') || (x[[1]]==as.name('-') && length(x)==3)||
                 x[[1]]==as.name('*') || x[[1]]==as.name(':')  ||
                 x[[1]]==as.name('%in%')) {
                     temp <- rightslash(x[[3]])
                     if (is.list(temp)) {
                         x[[3]] <- temp[[1]]
                         return(list(x, temp[[2]]))
                     } else {
                         temp <- rightslash(x[[2]])
                         if (is.list(temp)) {
                             x[[2]] <- temp[[2]]
                             return(list(temp[[1]], x))
                         } else return(x)
                     }
                 }
        else return(x)
    }
}

# Replace each rhs formula with a list whose elements are
#  formula: the non-options part
#  common:  TRUE if there is a 'common' option
#  shared:  TRUE if there is a 'shared' option
#  init:    optional list of initial values.  The initial values is an
#   option added for some future case where I might need separate initial
#   values. That hasn't happened yet, and coxph hasn't been updated to use them
parse_rightside <- function(rhs) {
    parts <- lapply(rhs, rightslash)
    new <- lapply(parts, function(opt) {
        tform <- ~ x    # a skeleton, "x" will be replaced
        if (!is.list(opt)) { # no options for this line
            tform[[2]] <- opt
            list(formula = tform, ival = NULL, common = FALSE,
                 allhaz= FALSE, shared = FALSE)
        }
        else{
            # treat the option list as though it were a formula
            temp <- ~ x
            temp[[2]] <- opt[[2]]
            optterms <- terms(temp)
            ff <- rownames(attr(optterms, "factors"))
            index <- match(ff, c("common", "shared", "allhaz", "init"))
            if (any(is.na(index)))
                stop("option not recognized in a covariates formula: ",
                     paste(ff[is.na(index)], collapse=", "))
            common <- any(index==1)
            shared  <- any(index==2)
            allhaz  <- any(index==3)
            if (any(index==4)) {
                optatt <- attributes(optterms)
                j <- optatt$variables[1 + which(index==4)]
                j[[1]] <- as.name("list")
                ival <- unlist(eval(j, parent.frame()))
            } 
            else ival <- NULL
            tform[[2]] <- opt[[1]] 
            list(formula= tform, ival= ival, common= common, 
                 allhaz=allhaz, shared=shared)
        }
    })
    new
}

# The primary job of the parsecovar2 routine is to create the tmap matrix
# This has one row for each term, such as "age" or "ns(bilirubin, 3)",
#  and one column for each transition.
# A value of tmap[i,j] =0 means term i is not used in transition j, otherwise
#  an integer > 0
# If tmap[i,j] = tmap[i,k] = 5, for instance, transitions j and k share the
#  same coefficients for term i

# One nuisance is that the terms function sometimes inverts things.  For 
# example in the formula
#   "terms(~ x1 + x1:iage + x2 + x2:iage)" the label for the second
# interaction becomes "iage:x2".  
# I'm guessing it is because the variables first appear in the order x1, iage, 
#  x2 and labels make use of that order. 
# But when we look at the formula fragment \code{~ x2 + x2:iage} the terms
#   will be in the other order.  
# A way out of this is to use the simple \code{termmatch} function below,
#  which keys off of the factors attribute instead of the names. 

termmatch <- function(f1, f2) {
    # look for f1 in f2, each the factors attribute of a terms object
    if (length(f1)==0) return(NULL)   # a formula with only ~1
    irow <- match(rownames(f1), rownames(f2))
    if (any(is.na(irow))) stop ("termmatch failure 1") 
    hashfun <- function(j) sum(ifelse(j==0, 0, 2^(seq(along.with=j))))
    hash1 <- apply(f1, 2, hashfun)
    hash2 <- apply(f2[irow,,drop=FALSE], 2, hashfun)
    index <- match(hash1, hash2)
    if (any(is.na(index))) stop("termmatch failure 2")
    index
}

# covar1:    returned value from parsecovar1
# statedata: optional data frame containing aliases for the state
# dformula:  the default formula for each transition, we build off that
# transitions: transitions matrix from the survcheck call
# states: the set of states
parsecovar2 <- function(covar1, statedata, dformula, Terms, transitions,
                        states) {
    # If there is a statedata data frame, verify that it is legal.  If not
    #  make one with a single column
    if (missing(statedata) || is.null(statedata))
        statedata <- data.frame(state = states, stringsAsFactors=FALSE)
    else {
        if (is.null(statedata$state)) 
            stop("the statedata data set must contain a variable 'state'")
        indx1 <- match(states, statedata$state, nomatch=0)
        if (any(indx1==0))
            stop("statedata does not contain all the possible states: ", 
                 states[indx1==0])
        statedata <- statedata[indx1,]   # put it in order
    }
    # Statedata might have rows for states that are not in the data set,
    #  for instance if the coxph call had used a subset argument.  Any of
    #  those were eliminated above, however.

    # Make a copy of the transitions table that is exactly nstate by nstate.
    # Some states might not appear as a row and/or col in transitons, and we
    #  don't want the (censor) column at all
    nstate <- length(states)
    trans2 <- matrix(0L, nstate, nstate)
    indx1 <- match(rownames(transitions), states, nomatch=0)
    indx2 <- match(colnames(transitions), states, nomatch=0)
    trans2[indx1, indx2] <- transitions[indx1>0, indx2>0]

    # Create a set of dummy functions.  If statedata had a column named "zed"
    #  then a formula might have zed(1,4):death, and we want the first part
    #  of that to become the index of all rows in statedata for which zed==1
    #  or zed==3, i.e., the indices of the states implied by zed(1,4)
    # Put these in a separate environment so that if a user had a column "rep"
    #  say, it doesn't replace rep() for the routine's normal use
    # See 'parse a multistate formula, transitions in the methods vignette
    state <- function(..., values= statedata[["state"]]) {
        x <- c(...)
        # this function should be local, as I call it further below myself
        indx <- match(x, values)
        if (any(is.na(indx))) 
            stop("invalid state(s):", paste(unique(x[is.na(indx)]))) 
        else sort(unique(indx))
    }
    env1 <- new.env()
    if (ncol(statedata) > 1) {
        dummy <- function(..., values, xname) {
            x <- c(...)
            indx <- match(x, values)    
            if (any(is.na(indx))) {
                stop("value(s) not found in statedata variable ", 
                     paste0(xname, ":"), 
                     paste(unique(x[is.na(indx)])))
                }
            else which(values %in% x)
        } 
        # create a version of dummy with the correct names and arguments,
        #  save it under the proper function name
        i <- names(statedata)
        for (j in i[i != "state"]) { # all cols except "state"
            formals(dummy)$values <- statedata[[j]]
            formals(dummy)$xname  <- j
            assign(j, dummy, envir=env1)
        }
    }
    # One more nicety: if a user has a state "charle", let them type type it
    #  without quotes.  But ignore any state name that isn't a valid  R name.
    temp <- statedata$state
    for (i in which(temp == make.names(temp))) assign(temp[i], i, envir= env1)

    # Function to create a matrix with columns of state1 and state2, from a 
    #  state1:state2 or (set of states):(set of states) expression
    # A formula like N(2,3):death uses the functions and variable just defined
    # It would be nice to treat (1,2) as a substitute for state(1,2), but that
    #  construct doesn't make it past the formula parser
    # However, "A-N-":(death + dementia) does make it past the parser, and it
    #   would be a kindness to replace the right hand with c(death, dementia)
    #   (I don't intend to ever advertise this as legal, BTW)
    # 
    fixbadplus <- function(x) {
        if (is.call(x) && x[[1]]== '+') {
            x[[1]] <- as.name("c")
            # recur, just in case it was (a + b + c)
            x[[2]] <- fixbadplus(x[[2]])
            x[[3]] <- fixbadplus(x[[3]])
            x
        }
        else if (class(x) == "(") fixbadplus(x[[2]])
        else x
    }
    fromto <- function(z) {
        if (length(z) ==3 && z[[1]]==':') {
            left <-  eval(fixbadplus(z[[2]]), envir=env1)
            if (is.character(left)) left <- state(left)
            if (any(left==0)) left <- 1:nstate

            right <- eval(fixbadplus(z[[3]]), envir=env1)
            if (is.character(right)) right <- state(right)
            if (any(right==0)) right <- 1:nstate

            temp <- cbind(state1= rep(left, length(right)),
                          state2= rep(right, each=length(left)))
            # A user might type a weird number, like 1:4.5
            bad <- (temp!= floor(temp) | temp <1 | temp > length(states))
            if (any(bad))
                stop("invalid numeric state", unique(temp[bad]))
            temp
        }
        else stop("invalid term: ", deparse(z))
    }

    # Create a map for every transition, even ones that are not used.
    # It starts out 3 dimensional: [term, from, to], 
    #   including a first term for the "intercept" or baseline hazard
    # The baseline matrix is 1 for every transition that will be in the
    #  model.  This includes all A:B transitions that have a postive
    #  count in the transitions matrix. An "allhaz" modifier might
    #  add to this during processing.
    # See 'parse a multistate formula, tmap' in the methods document
    allterm <- attr(Terms, 'factors')
    nterm <- ncol(allterm)
    nstate <- length(states)
    tmap <- array(0L, dim=c(nterm+ 1L, nstate, nstate))
    # dmap is a set of unique integers
    dmap <- array(seq_len(length(tmap)), dim=c(nterm+1L, nstate, nstate)) 

    # Keep track of which transitions are in the model. By default all those
    #  state1:state2 pairs for which a transiton was observed.  User input
    #  might add to this later.
    baseline <- ifelse(trans2 >0, 1L, 0L)

    # default formula is applied to all transitions
    tmap[1,,] <- dmap[1,,]
    dterm <- termmatch(attr(terms(dformula), "factors"), allterm)
    tmap[dterm+1,,] <- dmap[dterm+1,,]
    inits <- NULL

    # Now modify that map.  covar1 is NULL if the formula was not a list
    if (!is.null(covar1)) {
        for (i in 1:length(covar1$rhs)) {  
            rhs <- covar1$rhs[[i]]
            lhs <- covar1$lhs[[i]]  # one rhs and one lhs per formula
            state1 <- state2 <- NULL

            # Find transition pairs to which this formula applies
            pairs <- do.call(rbind, lapply(lhs, fromto))
            if (!(rhs$allhaz)) {
                # only keep pairs that appear in the transitions matrix
                #  with a value > 0. 
                tcount <- trans2[pairs]
                pairs <- pairs[!is.na(tcount) & tcount>0,, drop=FALSE]
            }
            else baseline[pairs] <- 1L #something may have been added
            npair <- nrow(pairs)  # number of state:state pairs for this line
            if (npair==0) next;   # odd case: line applies to nothing

            # update tmap for this set of transitions
            # first, what variables are mentioned
            rterm <- terms(rhs$formula)
            rindex <- 1L + termmatch(attr(rterm, "factors"), allterm)

            # the update.formula function is good at identifying changes
            # formulas that start with  "- x" have to be pasted on carefully
            temp <- substring(deparse(rhs$formula, width.cutoff=500), 2)
            if (substring(temp, 1,1) == '-') dummy <- formula(paste("~ .", temp))
            else dummy <- formula(paste("~. +", temp))

            rindex1 <- termmatch(attr(terms(dformula), "factors"), allterm)
            rindex2 <- termmatch(attr(terms(update(dformula, dummy)),"factors"),
                             allterm)
            dropped <- 1L + rindex1[is.na(match(rindex1, rindex2))] # intercept
            if (length(dropped) >0) {
                for (k in 1:npair) tmap[dropped, pairs[k,1], pairs[k,2]] <- 0
            }

            # grab initial values but don't check them
            #  we don't yet know how many columns each term will become
            if (length(rhs$ival)) 
                inits <- c(inits, list(term=rindex, states=pairs, 
                                       init= rhs$ival))
            
            # -1 on the front is a trick, to check if there is a "+1" term
            dummy <- ~ -1 + x
            dummy[[2]][[3]] <- rhs$formula
            if (attr(terms(dummy), "intercept") ==1) rindex <- c(1L, rindex)
         
            # an update of "- sex" won't generate anything to add
            # dmap is simply an indexed set of unique values to pull from, 
            #  so that no value is used twice
            if (length(rindex) > 0) {  # rindex = things to add
                if (rhs$common) {
                    for (k in 1:npair)
                     tmap[rindex, pairs[k,1], pairs[k,2]] <- 
                         dmap[rindex, pairs[1,1], pairs[1,2]] 
                }
                else {
                    for (k in 1:npair)
                        tmap[rindex, pairs[k,1], pairs[k,2]] <- 
                            dmap[rindex, pairs[k,1], pairs[k,2]]
                }
            }   

            # Deal with the shared argument, using a negative integer in tmap
            #  to mark such a 'constructed by the code' shared coef
            # It will later get a special name "ph(a:b)" to distinguish such
            if (rhs$shared && npair>1) {
                j <- dmap[1, pairs[1,1], pairs[1,2]]
                for (k in 2:npair) 
                    tmap[1, pairs[k,1], pairs[k,2]] <- -j
            }
        }
    }

    # Remove hazards that are unused
    for (i in 1:(nterm+1))
        tmap[i,,] <- tmap[i,,]* baseline

    # Now fold the 3 dimensional tmap array into a matrix with one column
    #  for each non-zero (from,to) pair
    ntran <- sum(baseline)
    tmap2 <- matrix(nrow=1 + nterm, ncol=ntran)
    indx1 <- row(baseline)[baseline==1]
    indx2 <- col(baseline)[baseline==1]
    for (j in 1:ntran) 
        tmap2[,j] <- tmap[, indx1[j], indx2[j]]
    dimnames(tmap2) <- list(c("(Baseline)", colnames(allterm)),
                                paste(indx1, indx2, sep=':')) 

    # Relabel hazards as 1,2,... and remember which had a /shared modifier
    # If tmap2[1, 7:8] = -5 this means that transitions 5,7,8 have a shared
    #  baseline, and that cmap will need a special dummy variable ph(a:b) where
    #  a:b is the first transition in shared baseline '5'.  
    #  Set phbaseline[7:8] will to 5

    # If the hazard for colum 6 is proportional to the hazard for column 2,
    # then tmap2[1,2] = tmap[1,6], and phbaseline[6] =2
    temp <- tmap2[1,] 
    tmap2[1,] <- match(abs(temp), unique(abs(temp))) # unique strata 1,2,...
    index <- match(abs(temp), temp)  # where each neg element of temp points
    phbaseline <- ifelse(temp<0, index, 0)    # for parsecovar3   
                      
    # Renumber other nonzero elements of tmap2 as 1,2,3,...
    tmap2[-1,] <- match(tmap2[-1,], unique(c(0, unique(tmap2[-1,])))) -1L

    # mapid gives the from,to for each realized state
    list(tmap = tmap2, inits=inits, 
         mapid= rbind(from=indx1, to=indx2),
         phbaseline = phbaseline)
}

# create the cmap matrix
# a row for each column in the X matrix, a column for each transition
parsecovar3 <- function(tmap, Xcol, Xassign, phbaseline=NULL) {
    # sometime X will have an intercept, sometimes not; cmap never does
    hasintercept <- (Xassign[1] ==0)
    ph.coef <- (phbaseline !=0)  # any proportional baselines?
    ph.rows <- length(unique(phbaseline[ph.coef])) #extra rows to add to cmap
    cmap <- matrix(0L, length(Xcol) + ph.rows -hasintercept, ncol(tmap))
    uterm <- unique(Xassign[Xassign != 0L])  # terms that will have coefficients
    
    xcount <- table(factor(Xassign, levels=1:max(Xassign)))
    mult <- 1L+ max(xcount)  # temporary scaling

    ii <- 0
    for (i in uterm) {
        k <- seq_len(xcount[i])
        for (j in 1:ncol(tmap)) 
            cmap[ii+k, j] <- if(tmap[i+1,j]==0) 0L else tmap[i+1,j]*mult +k
        ii <- ii + max(k)
    }

    if (ph.rows > 0) {
        temp <- phbaseline[ph.coef] # where each points
        for (i in unique(temp)) {
            # for each baseline that forms a reference
            j <- which(phbaseline ==i)  # the others that are proportional to it
            k <- seq_len(length(j))
            ii <- ii +1   # row of cmat for this baseline
            cmap[ii, j] <- max(cmap) + k  # fill in elements
        }
        newname <- paste0("ph(", colnames(tmap)[unique(temp)], ")")
    } else newname <- NULL

    # renumber coefs as 1, 2, 3, ...
    cmap[,] <- match(cmap, sort(unique(c(0L, cmap)))) -1L
    
    colnames(cmap) <- colnames(tmap)
    if (hasintercept) rownames(cmap) <- c(Xcol[-1], newname)
    else rownames(cmap) <- c(Xcol, newname)

#    Two lines that I've gone back and forth on.  Should cmap contain
#      columns for transitions that have no covaraiates?  Currenty: yes
#    nonzero <- colSums(cmap) > 0  # there is at least one covariate
#    if (!all(nonzero)) cmap <- cmap[, nonzero, drop=FALSE]
    cmap
}
