#
# This routine creates a stacked data set.
# The key input is the cmap (coefficient map) matrix, which has one row for 
#  each X covariate and one column per transition.  It may have extra rows if
#  there are proportional baseline hazards, corresponding to variables that 
#  stacker will be required to manufacture
# The first row of smap (strata map) contains enumerates the baseline hazards,
#  a duplicated value denotes a shared hazard. Further rows, if present,
#  correspond to strata() statements in the model itself.
# Input data is X, Y, and initial state (integer).
# The model.frame is used only for strata, currently a rare case in multistate
# States is the vector of states
# Type: 1 or 2 determines risk sets, see the methods vignette for more 
# allhaz: for a coxph call, any transitions with no covariates are omitted
#   from the output X matrix, but survfit.coxphms wants all the hazards
#
# smap is almost always a single row. Further strata are rare in multistate
#  models (in our experience so far).
#
stacker <- function(cmap, smap, istate, X, Y, mf, states, type=1, 
                    allhaz=FALSE){
    cmstate  <- colnames(cmap)
    from.state <- as.numeric(sub(":.*$", "", cmstate))
    to.state   <- as.numeric(sub("^.*:", "", cmstate))

    # attr(Y, 'states') may have fewer elements than 'states'
    temp <- match(attr(Y, "states"), states)
    ny <- ncol(Y)
    endpoint <- c(0, temp)[1L + Y[,ny]]  # 0 = censored
    # transition =0 for censored obs, column of cmat for an event
    transition <- match(paste(istate, endpoint, sep=':'), cmstate, nomatch=0)

    # 
    # Dec 2026: delete an entire block of comments describing our back and 
    #  forth dance wrt the proper consequence of shared hazards, finally
    #  resolved by consideration of extended examples in the "shared
    #  coefficients and shared baselines" vignette.
    if (!allhaz) {
        # called by coxph to create the data for computing the partial 
        #  likelihood, beta, var(beta), etc.
        # a. Create output for any transition set that has covariates
        # b. The risk set for any set has at most one copy of any row
        keepcol <- apply(cmap>0, 2, any)
    } else { #called by survfit to create absolute risks, all transitions count
        keepcol <- rep(TRUE, ncol(cmap))
    }
    baseline <- smap[1,]
    ugrp <- unique(baseline[keepcol])  # the shared strata
    nblock <- length(ugrp)  # total number of "blocks" of data to create
    n.perblock <- integer(nblock)

    # Pass 1, precompute how many rows are in the final X and Y matrices
    cgrp <- vector("list", nblock)
    icount <- table(istate)
    for (i in 1:nblock) {
        k <- which(baseline == ugrp[i]) 
        cgrp[[i]] <- k
        # cgrp[[i]] will be a vector, 99% of the time there are no shared
        #  baseline hazards and it will be of length 1
        #
        if (type==2) n.perblock[i] <- sum(istate %in% from.state[k])
        else n.perblock[i] <- sum(icount[from.state[k]])
    }
    
    # The constructed X matrix has a block of rows for each stratum
    n2 <- sum(n.perblock)  # number of rows in new data
    newX <- matrix(0, nrow=n2, ncol=max(cmap))
    rindex <- integer(n2)   # original row for each new row of data
    # Often there are no shared baseline hazards (do duplicates in baseline)
    #  and in that case shared and subshare will be identical, and every
    #  element of submap a list of length 1
    shared   <- rep(1:nblock, n.perblock) # the shared baseline number
    subshare <- integer(n2) # willl be filled in
    newstat <- integer(n2)  # 0/1 status in the new Y
    Xcols <- 1:ncol(X)
    hasph <- (nrow(cmap) > ncol(X))  # there are constructed PH variables
    kk <- 0

    # Case 1: The simple case: create a separate block for each transtition.
    #   at risk: all those with istate== from[k]
    #   status: (endpoint== to[k])
    #   shared = shared strata number (value in baseline variable)
    #   subshare= transition number
    if (type==1) {
        for (i in 1:nblock) {
            for (j in cgrp[[i]]) {
                # the transitions in this block
                subject <- which(istate == from.state[j])
                nr <- kk + seq(along.with =subject)  # rows for this block
                newstat[nr]  <- 1L*(endpoint[subject] == to.state[j])
                rindex[nr] <- subject
                subshare[nr] <- j
                nc <- cmap[Xcols,j] # coefficients for this subshare
                newX[nr, nc] <- X[subject, which(nc>0)]

                if (hasph && any(cmap[-Xcols,j]>0)) {
                    # constructed PH variables aren't in X, but act like x=1
                    newX[nr, cmap[-Xcols,j]] <- 1
                } 
                kk <- max(nr) # move the index forward
            }
        }
    }
    #
    #  Type=2 can arise with crossed hazards, see the 'shared hazard, disjoint
    #    disjoint pairs' section of the "Shared coefficients and shared
    #    baseline vignette for a the relevant example; it is uncommon.
    #  The particular case rises when a. there is an A:B and A:C pair of
    #    states with a shared baseline, but that baseline stratum should not
    #    have 2 copies of the any observations, which is not what will occur
    #    with type =1.
    #  At risk: all at risk for any one of the transitions in the set
    #  Event: observation whose istate:event combo is in the set
    #  Algorithm: say that A:B, A:C and A:D were the three transitions in this
    #    set that are transitons from A.  The output will have a single
    #    sub-transtion labeled A:B that contains all those at risk who started
    #    in A.  The calling routine will have ensured that the A:B, A:C, and 
    #    A:D columns of cmap are identical
    else {  #type =2
        for (i in 1:nblock) {
            btran <- cgrp[[i]] # the transitions in this block (cols of cmap)
            # b2 are the chosen representatives
            b2 <- btran[unique(match(from.state[btran], from.state[btran]))]
            for (j in b2) {
                subject <- which(istate == from.state[j])
                nr <- kk + seq(along.with =subject)  # rows for this block
                newstat[nr]  <- 1L*(transition[subject] %in% btran)
                # transition[] will be istate:0 for censored obs
                rindex[nr] <- subject
                nc <- cmap[Xcols,j] # coefficients for this subshare
                newX[nr, nc] <- X[subject, which(nc>0)]
                subshare[nr] <- j
                kk <- max(nr)
            }
        }
    }

    # newstrat is the strata the the coxph maximizer will use
    newstrat <- shared 
    if (nrow(smap) >1) {
        # there are strata in the call as well, so expand the strata to
        #  "strata from the model".1:2, etc
        sstrat <- function(...) strata(..., shortlabel=TRUE)
        tmap <- smap[-1,, drop=FALSE]  #ignore (Baseline) row
        # rtemp will be list, row numbers for subshare 1, rows for 2,..
        rtemp <- split(rindex, rep(1:nblock, n.perblock)) #rows per trans
        temp <- vector("list", nblock) # one per subshare
        for (i in 1:nblock){
            j <- (tmap[,i]>0) # which stata vars for this subshare?
            if (sum(j) ==1) {
                zz <- mf[[(rownames(tmap))[j]]] # the strata
                temp[[i]] <- zz[rtemp[[i]]]         
            } else if (sum(j)>1) { 
                zz <- mf[rtemp[[i]], (rownames(tmap))[j]] 
                temp[[i]] <- do.call(sstrat, zz)
            } else temp[[i]] <- rep(0, n.perblock[i]) #no prior strata    
        }
        newstrat <- do.call(sstrat, list(newstrat, unlist(temp)))
    } 

    # remove any rows where X or strata is missing
    #  these arise when a variable is used only for some subshares
    #  the row of data needs to be tossed for the given ones, but will be
    #  okay for other subshares which do not use the offending variable.
    keep <- !apply(is.na(newX), 1, any) & !is.na(newstrat)
    if (!all(keep)) {
        newX <- newX[keep,, drop=FALSE]
        rindex <- rindex[keep]
        newstat <- newstat[keep]
        subshare <- subshare[keep]
        shared <- shared[keep]
        newstrat <- newstrat[keep]
    }

    if (ncol(Y) ==2) newY <- Surv(Y[rindex,1], newstat)
    else newY <- Surv(Y[rindex,1], Y[rindex,2], newstat)

    #
    # give variable names to the new data  (some names get used more than once)
    #
    first <- match(sort(unique(cmap[cmap>0])), cmap) #first instance of each 
    vname <- rownames(cmap)[row(cmap)[first]]
    colnames(newX) <- vname
    #  There is a block for each transition (hazard), but if there are
    #  shared hazards they are not necessarily in the order 1, 2, 3, ...
    #  If there are no shared transtions hazard never gets used.
    list(X=newX, Y=newY, strata=as.integer(newstrat), rindex=rindex,
         shared = shared,  hazard=subshare)
}
