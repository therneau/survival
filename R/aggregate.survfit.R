#
# Aggregate function for survfit objects, used to create population
#  averages or to add up states
# This function collapses a set of survival curves to fewer groups, or
#  fewer states
# (An apply.survfit() function makes a bit more sense perhaps, but apply is 
#   not a method, so we can't use that name)

aggregate.survfit <- function(x, formula, fun, data,
                              weights, by, ...) {
    Call <- match.call()
    # we labeled this as a survfit method rather than survfitcox, so that
    #  users get this message if that apply the method to an ordinary KM,
    #  rather than an opaque one from aggregate.default
    if (!inherits(x, "survfitcox")) 
        stop("x must be a survfit object from a coxph model")
    dd <- dim(x)
    
    # if x contains only a single curve there is nothing to collapse
    if (is.null(dd["data"]) || dd["data"] ==1) return (x)
    ndata <- dd["data"]  # number of rows in newdata = cols in x$surv

    if (missing(formula)) {
        if (!missing(by)) {  # support for an older non-formula version
            mf <- stats::model.frame(formula= ~ group,
                                     data = data.frame(group = as.factor(by)))
            }
        else stop("a formula argument is required")
    } else {
        if (!inherits(formula, "formula")) 
            stop("formula argument is not a formula")
        index <- match(c("formula", "data", "weights"), names(Call), nomatch=0)
        tcall <- Call[c(1, index)]
        tcall[[1]] <- quote(stats::model.frame)
        if (missing(data)) tcall$data <- x$newdata
        mf <- eval.parent(tcall)
    }

    if (nrow(mf) != ndata) stop("wrong length for grouping variable")
    weights <- model.extract(mf, "weights")
    if (is.null(weights)) weights <- rep(1, ndata)
    if (any(is.na(weights) | weights <0)) stop("NA or negative weight")
   
    Terms <- terms(mf)
    tlab <- attr(Terms, "term.labels")
    # special case is a model of ~1
    if (length(tlab) ==0)  X <- as.matrix(weights/sum(weights))
    else {
        # create a single factor with all combinations of levels
        #  if the covariate were an integer, strata treats it as a factor
        group <- do.call(survival::strata, list(mf[tlab], shortlabel=TRUE))
        X <- model.matrix(~group -1)
        colnames(X) <- levels(group)  # ditch the "group:" part of the name
        # to create means, scale each element X[i,j] by weight[i] /
        #   sum of nonzero weights for that column
        Xsum <- colSums(weights %*% X)
        scale <- rep(weights, ncol(X)) * rep(1/Xsum, each= nrow(X))
        X <- X * scale
    }

    # The n, time, n.risk, n.event, n.censor components will be unchanged
    # The std.err, logse, std.chaz, lower, upper, conf.type, and conf.int
    #  are dropped, because we as yet don't have methods to recompute the se
    # The cumulative hazard of a mixture is not the average of cumulative
    #  hazards, so that is let go as well.  (There is a formula, implement?)
    # x$surv will be a matrix with one row per time point and one column
    #  per row of newdata.  Create averages via matrix multiplication.
    newsurv <- x$surv %*% X
    # unclass, to force use of [.list, not [.surv
    newx <-unclass(x)[names(x) %in% 
                      c("n", "time", "n.risk", "n.event", "n.censor","surv")]
    newx$surv <- newsurv
    newx$newdata <- data.frame(group=1:ncol(X))
    newx$call <- Call
    class(newx) <- c("aggregate.survfit", "survfitcoxph", "survfit")
    newx
}

# multistate curves have both data and state dimensions
aggregate.survfitcoxms <- function(x, formula, data, weights,
                                   margin="data", by, ...) {
    Call <- match.call()
    if (!inherits(x, "survfitcoxms")) 
        stop("x must be a survfit object from a multi-state coxph model")
    dd <- dim(x)

    if (length(margin) != 1) stop("must select a single margin")
    if (is.numeric(margin)) {
        if (margin <1 || margin > length(dd)) stop("margin out of bounds")
        margin <- names(dd)[margin]
    }
    if (!(margin %in% c("data", "states")))
        stop("margin must be one of 'data' or 'states'")

    if (missing(formula)) {
        if (!missing(by)) {  # support for an older non-formula version
            mf <- stats::model.frame(formula= ~ group,
                                     data = data.frame(group = as.factor(by)))
            }
        else stop("a formula argument is required")
    } else {
        if (!inherits(formula, "formula")) 
            stop("formula argument is not a formula")
        index <- match(c("formula", "data", "weights"), names(Call), nomatch=0)
        tcall <- Call[c(1, index)]
        tcall[[1]] <- quote(stats::model.frame)
        if (missing(data)) tcall$data <- x$newdata
        mf <- eval.parent(tcall)
    }

    if (nrow(mf) != dd[margin]) stop("wrong length for grouping variable")
    weights <- model.extract(mf, "weights")
    if (is.null(weights)) weights <- rep(1, nrow(mf))
    else if (any(is.na(weights) | weights <0)) stop("NA or negative weight")

    Terms <- terms(mf)
    tlab <- attr(Terms, "term.labels")
    if (length(tlab) ==0) X <- matrix(1, nrow=nrow(mf), ncol=1) #Intercept only
    else {
        # create a single factor with all combinations of levels
        #  if the covariate were an integer, strata treats it as a factor
        group <- do.call(survival::strata, list(mf[tlab], shortlabel=TRUE))
        X <- model.matrix(~group -1)
        colnames(X) <- levels(group)  # ditch the "group:" part of the name
    }
            
    if (margin== "data") {
        if (dd["data"] ==1) return(x)  # nothing to do
        # Essentially the same code as aggregate.survfit, except that
        #  pstate has 3 dimensions, and we want to collapse on the
        #  middle one.
        # Scale X to create means
        Xsum <- colSums(weights %*% X)
        scale <- rep(weights, ncol(X)) * rep(1/Xsum, each= nrow(X))
        X <- X * scale

        # one state at a time
        dtemp <- dim(x$pstate)
        dtemp[2] <- ncol(X)
        newp <- array(0, dim= dtemp)
        for (state in 1:dtemp[3]) 
            newp[,,state] <- x$pstate[,,state] %*% X
        newx <-unclass(x)[names(x) %in% 
                      c("n", "time", "n.risk", "n.event", "n.censor","pstate",
                        "n.id", "p0", "start.time", "states", "type", "t0")]
        newx$pstate <- newp
        newx$newdata <- data.frame(group=1:ncol(X))
    } else {
        # Collapse over states, by summing probabilities
        #  (any weight argument is ignored)
        if (ncol(X) ==1) stop("cannot collapse to a single state")

        newstate <- colnames(X)
        # update pstate
        dtemp <- dim(x$pstate)
        if (length(dtemp) ==2) {
            # x$pstate has had the "data" dimension dropped
            #  (I don't think this is possible ?)
            newp <- x$pstate %*% X
        } else {
            # use matrix multiplication, by temporarily making pstate
            #  look like a matrix
            newp <- matrix(x$pstate, ncol=dtemp[3]) %*% X
            newp <- array(newp, dim=c(dtemp[1:2], length(newstate)),
                      dimnames= c(dimnames(x$pstate)[1:2], list(newstate)))
            # The above often trips me up, c(a, b) where a and b are lists
            #   leads to a single list with 3, but list(a,b) to a nested list
        }
      
        # Create the rest of the object
        newx <- with(x, list(n=n, time=time, 
                             n.risk = n.risk %*% X,
                             n.event= n.event %*% X,
                             n.censor=n.censor %*% X,
                             pstate = newp,
                             n.id = n.id, 
                             p0 = p0 %*% X,
                             start.time = start.time, states=newstate,
                             type=type, t0= t0, newdata=newdata))
    }
                     
    newx$call <- Call
    class(newx) <- c("aggregate.survfit", class(x))
    newx
}                        
