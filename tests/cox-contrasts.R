library(survival)

# Predictions must use the factor coding from the fit, even in a new session.
d <- transform(lung, group=factor(age > 60), older=as.integer(age > 60))
nd <- d[c(1, 11), ]
old <- options(contrasts=c("contr.treatment", "contr.poly"))
for (stratified in c(FALSE, TRUE)) {
    options(contrasts=c("contr.treatment", "contr.poly"))
    f <- if (stratified) Surv(time, status) ~ group + strata(sex)
         else Surv(time, status) ~ group
    fit <- coxph(f, d)
    x <- model.matrix(fit)
    curve <- survfit(fit, newdata=nd)
    options(contrasts=c("contr.sum", "contr.poly"))
    other <- survfit(fit, newdata=nd)
    stopifnot(all.equal(curve$surv, other$surv),
              all.equal(curve$std.err, other$std.err),
              all.equal(x, model.matrix(fit)))
}
options(old)

# Equivalent encodings must yield the same curves for both factor levels.
contrasts(d$group) <- contr.sum(2)
a <- coxph(Surv(time, status) ~ group, d, x=TRUE)
b <- coxph(Surv(time, status) ~ older, d, x=TRUE)
stopifnot(all.equal(survfit(a, newdata=nd)$surv, survfit(b, newdata=nd)$surv))

# A stratum in an interaction must be present during factor coding.
contrasts(d$group) <- NULL
a <- coxph(Surv(time, status) ~ group * strata(sex), d)
b <- coxph(Surv(time, status) ~ older * strata(sex), d)
stopifnot(all.equal(survfit(a, newdata=nd)$surv, survfit(b, newdata=nd)$surv))
