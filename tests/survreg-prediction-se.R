library(survival)

# A small full covariance matrix is a reference for the rowwise calculation.
fit <- survreg(Surv(time, status) ~ age + factor(sex), lung)
d <- lung[c(5, 2, 2, 8), ]
d$age[4] <- NA
for (i in list(1L, seq_len(nrow(d)))) {
    new <- d[i, , drop=FALSE]
    mf <- model.frame(~ age + factor(sex), new, xlev=fit$xlevels,
                      na.action=na.pass)
    x <- model.matrix(~ age + factor(sex), mf)
    v <- vcov(fit)[colnames(x), colnames(x), drop=FALSE]
    se <- sqrt(diag(x %*% v %*% t(x)))
    lp <- predict(fit, new, type="lp", se.fit=TRUE)
    response <- predict(fit, new, type="response", se.fit=TRUE)
    stopifnot(all.equal(lp$se.fit, se),
              all.equal(response$se.fit, exp(lp$fit) * se))
}
