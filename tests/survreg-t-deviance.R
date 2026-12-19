library(survival)

# The saturated model places the t density at an exact observation, or at
# the midpoint of an interval. A singly censored observation can attain
# probability one in the limit.
df <- 5
scale <- 2
y <- rbind(c(4, 0, 1), c(1, 2, 3), c(3, 0, 0), c(-1, 0, 2))
sat <- survreg.distributions$t$deviance(y, scale, df)
halfwidth <- (y[2, 2] - y[2, 1]) / (2 * scale)
stopifnot(all.equal(sat$center, c(4, 1.5, 3, -1)),
          all.equal(sat$loglik, c(dt(0, df, log = TRUE) - log(scale),
                                log(pt(halfwidth, df) - pt(-halfwidth, df)),
                                0, 0)))

set.seed(360)
x <- rep(c(0, 1), 60)
time <- 3 + x + rt(length(x), df)
exact <- seq_along(time) %% 3 != 0
lower <- ifelse(exact, time, floor(time))
upper <- ifelse(exact, time, lower + 1)
fit <- survreg(Surv(lower, upper, type = "interval2") ~ x,
               dist = "t", parms = df)

# Check the model's residuals directly against the fitted t likelihood.
z1 <- (lower - fit$linear.predictors) / fit$scale
z2 <- (upper - fit$linear.predictors) / fit$scale
loglik <- ifelse(exact, dt(z1, df, log = TRUE) - log(fit$scale),
                log(pt(z2, df) - pt(z1, df)))
halfwidth <- (upper - lower) / (2 * fit$scale)
saturated <- ifelse(exact, dt(0, df, log = TRUE) - log(fit$scale),
                    log(pt(halfwidth, df) - pt(-halfwidth, df)))
stopifnot(all.equal(unname(residuals(fit, type = "deviance")^2),
                    2 * (saturated - loglik)),
          all.equal(unname(residuals(fit, type = "response")),
                    (lower + upper) / 2 - fit$linear.predictors))

# The deviance is zero when the fitted location is the saturated center.
scale <- 10^-3.75
time <- 0.1 * scale * (-3:3)
fit <- survreg(Surv(time) ~ 1, dist = "t", scale = scale, parms = df)
stopifnot(all.equal(unname(residuals(fit, type = "deviance")[4]), 0))

lower <- upper <- time
halfwidth <- 0.00034916010408535432
lower[4] <- -halfwidth * scale
upper[4] <- halfwidth * scale
fit <- survreg(Surv(lower, upper, type = "interval2") ~ 1,
               dist = "t", scale = scale, parms = df)
stopifnot(all.equal(unname(residuals(fit, type = "deviance")[4]), 0))
