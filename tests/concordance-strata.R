library(survival)

# Compare the same stratified models via fitted objects and their risk scores.
dat <- na.omit(mgus2[, c("ptime", "pstat", "sex", "age", "mspike", "hgb", "creat")])
fit1 <- coxph(Surv(ptime, pstat) ~ strata(sex) + age + mspike, dat)
fit2 <- coxph(Surv(ptime, pstat) ~ strata(sex) + age + hgb + creat, dat)
dat$p1 <- -predict(fit1)
dat$p2 <- -predict(fit2)
ref <- concordance(fit1, fit2)
both <- concordance(Surv(ptime, pstat) ~ strata(sex) + p1 + p2, dat)
stopifnot(identical(rownames(both$count), c("p1", "p2")))
for (part in c("count", "concordance", "var", "cvar"))
    stopifnot(isTRUE(all.equal(unname(both[[part]]), unname(ref[[part]]))))
