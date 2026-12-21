\name{aggregate.survfit}
\alias{aggregate.survfit}
\alias{aggregate.survfitcoxms}
\title{Average Survival Curves}
\description{
From a survfit object containing multiple curves, create average curves
over a grouping.
}
\usage{
\method{aggregate}{survfit}(x, formula, data, weights, by, ...)
\method{aggregate}{survfitcoxphms}(x, formula, data, weights, 
    margin="data", by, ...)
}
\arguments{
  \item{x}{a \code{survfitcox} or \code{survfitcoxms} object.}
  \item{formula}{a formula referring to variables in \code{data}}
  \item{data}{data frame in which to interpret the formula. The default
   is to use the \code{newdata} component of \code{x}}
  \item{weights}{optional weighting variable, or a vector of weights}
  \item{margin}{the dimension of x that will be collapsed,
    one of "data", "states", or an integer}
  \item{by}{the grouping variable as a vector, an alternative to formula
    and data}
  \item{\dots}{further arguments}
}
\details{
  A primary use of this is to take an average over multiple survival
  curves that were created from a modeling function.  That is, a
  marginal estimate of the survival. In the example below, for instance,
  males have a slightly higher distribution of hemoglobin (hgb) than
  females, and a slightly lower average age at diagnosis.
  Since survival is a non-linear function of fitted covariates,
  a direct, albeit brute force way to get a male and female curves that
  are adjusted for this difference is to create a hypothetical
  population of n males and n females that is perfectly balanced on age and
  hgb, compute all 2n predicted survival curves, then take the average of
  the n male curves and the average of the n female curves to create
  adjusted male and female curves.

  A second use is to sum curves over several states, i.e., from a
  multistate hazard (coxph) model. In this case the formula
  argument will often be a simple vector.

  The \code{by} argument exists for backwards compatability with an
  older version of the function that did not have the data, formula,
  and weights arguments.
}
\value{a \code{survfit} object of lower dimension. It will not have
  standard errors or confidence intervals.}
\seealso{\code{\link{survfit}}}
\examples{
cfit <- coxph(Surv(futime, death) ~ sex + age*hgb, data=mgus2)
# marginal effect of sex, after adjusting for age and hemoglobin
#  get curves for a population of 1371 males + 1371 females, exactly
#  balanced on age and hgb (don't include missing hgb in our 'population')
temp  <- na.omit(subset(mgus2, select=c(sex, age, hgb))) 
dummy <- rbind(temp, temp)  # two copies
dummy$sex <- rep(c("F", "M"), each=nrow(temp))
csurv <- survfit(cfit, newdata=dummy)
dim(csurv)  # 2 * 1371 survival curves
csurv2 <- aggregate(csurv, ~sex)
\dontrun{
 plot(csurv2, col=1:2, lwd=2, xscale=12, xmax= 15*12,
    xlab="Years from MGUS diagnosis", ylab="Survival")
 km <- survfit(Surv(futime, death) ~ sex, mgus2)
 lines(km, lty=2, col=1:2)
 legend("topright", c("marginal f", "marginal m", "KM, female", "KM, male"), 
        col=1:2, lty=c(1,1,2,2), bty='n')
}
}
\keyword{ survival }
