# The predictions from a coxph model should not change, if in the interim
#  between the fit and the curve the user changed contrasts. (Github pull
#  request 377; I had forgotton contrasts.arg in a call to model.frame.)
library(survival)
options(contrasts=c("contr.treatment", "contr.poly"))

lung$ph2 <- pmin(lung$ph.ecog, 2)  # there is only 1 ecog 3
fit1 <- coxph(Surv(time, status) ~ age + factor(ph2), lung)

dummy <- data.frame(age=60, ph2=0:1)
p1 <- survfit(fit1, newdata=dummy)

options(contrasts= c("contr.SAS", "contr.poly"))
fit2 <-  coxph(Surv(time, status) ~ age + factor(ph2), lung)
p2 <- survfit(fit2, newdata=dummy)
p3 <- survfit(fit1, newdata=dummy)

options(contrasts=c("contr.treatment", "contr.poly"))
p4 <- survfit(fit2, newdata=dummy)

#p1, p2, p3 and p4 should all be the same
all.equal(p1$surv, p2$surv)
all.equal(p1$surv, p3$surv)
all.equal(p1$surv, p4$surv)
