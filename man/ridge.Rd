\name{ridge}
\alias{ridge}
\title{ Ridge regression}
\usage{
ridge(..., theta, df=nvar/2, eps=0.1, scale=TRUE, all.levels=TRUE)
}
\arguments{
 \item{\dots}{predictors to be ridged }
 \item{theta}{penalty is \code{theta}/2 time sum of squared coefficients }
 \item{df}{Approximate degrees of freedom }
 \item{eps}{ Accuracy required for \code{df} }
 \item{scale}{ Scale variables before applying penalty?}
 \item{all.levels}{represent factors using all levels}
}
\description{
 When used in a \link{coxph} or \link{survreg} model formula,
specifies a ridge regression term.  The likelihood is penalised by
\code{theta}/2 time the sum of squared coefficients. If \code{scale=T}
the penalty is calculated for coefficients based on rescaling the
predictors to have unit variance. If \code{df} is specified then
\code{theta} is chosen based on an approximate degrees of freedom.

If the argument is a factor variable with k levels, then if
\code{all.levels = TRUE} it is expanded into k 0/1 dummy variables and
the shrinkage is applied to these.  If \code{all.levels = FALSE} it will
become k-1 dummy variables using the default contrasts option.  If all
the variables are factors and \code{scale} was not specified, it will
default to FALSE in this case.
} 
\note{
  If the expression \code{ridge(x1, x2, x3, ...)} is too many characters
  long then the
 internal terms() function will add newlines to the variable name and
 then the coxph routine simply gets lost.  (Some labels will have the newline
 and some won't.)
 One solution is to bundle all of the variables into a single matrix and
 use that matrix as the argument to \code{ridge} so as to shorten the call,
 e.g. \code{mdata$many <- as.matrix(mydata[,5:53])}.
}

\value{
 An object of class \code{coxph.penalty} containing the data and
control functions.  } 

\references{
Gray (1992) "Flexible methods of analysing survival data using splines, with applications to breast cancer prognosis" JASA 87:942--951
 }
\seealso{ \code{\link{coxph}},\code{\link{survreg}},\code{\link{pspline}},\code{\link{frailty}} }

\examples{

coxph(Surv(futime, fustat) ~ rx + ridge(age, ecog.ps, theta=1),
	      ovarian)

lfit0 <- survreg(Surv(time, status) ~1, lung)
lfit1 <- survreg(Surv(time, status) ~ age + ridge(ph.ecog, theta=5), lung)
lfit2 <- survreg(Surv(time, status) ~ sex + ridge(age, ph.ecog, theta=1), lung)
lfit3 <- survreg(Surv(time, status) ~ sex + age + ph.ecog, lung)

}
\keyword{survival }%-- one or more ...
