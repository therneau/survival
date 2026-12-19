ridge <- function(..., theta, df=nvar/2, eps=.1, scale=TRUE, all.levels=TRUE) {
    # A factor variable passed in to ridge needs to first be expanded into
    #  its set of indicators, and those coefficients shrunk. 
    # To do that we need to invoke model.matrix.  I think that in this case a
    #  factor with 4 levels should become 4 dummy variables, all shrunk to
    #  zero. This is how a random institution effect is handled in a linear 
    #  mixed model. Someone might disagree, in which case set all.levels=FALSE
    # We have to explicity call model.frame in order to include na.action.
    #  na.pass is required, because this call happens before the main 
    #  na.action of the coxph model.frame call, and we can't have two
    tempdf <- data.frame(...)
    mf <- model.frame(~., data=tempdf, na.action=na.pass)
    if (all.levels) x  <- model.matrix(~. -1, mf)
    else x <- model.matrix(~., mf)[, -1]

    nvar <- ncol(x)
    xname <- colnames(x)
    vars <- apply(x, 2, function(z) var(z[!is.na(z)]))
    class(x) <- 'coxph.penalty'

    if (!missing(theta) && !missing(df))
	    stop("Only one of df or theta can be specified")

    if (scale) 
	    pfun <- function(coef,theta, ndead, scale) {
		list(penalty= sum(coef^2 *scale)*theta/2,
		     first  = theta*coef*scale,
		     second = theta*scale,
		     flag=FALSE)
		}
    else
	    pfun <- function(coef,theta, ndead, scale) {
		list(penalty= sum(coef^2)*theta/2,
		     first  = theta*coef,
		     second = theta,
		     flag=FALSE)
		}


    if (!missing(theta)) {
	temp <- list(pfun=pfun,
		     diag=TRUE,
		     cfun=function(parms, iter, history) {
				list(theta=parms$theta, done=TRUE) }, 
		     cparm=list(theta= theta),
		     pparm= vars,
		     varname=paste('ridge(', xname, ')', sep=''))
	}
    else {
	temp <- list(pfun=pfun,
		     diag=TRUE,
		     cfun=frailty.controldf,
		     cargs = 'df',
		     cparm=list(df=df, eps=eps, thetas=0, dfs=nvar,
		         guess=1),
		     pparm= vars,
		     varname=paste('ridge(', xname, ')', sep=''))
	}
	
    attributes(x) <- c(attributes(x), temp)
    x
    }
