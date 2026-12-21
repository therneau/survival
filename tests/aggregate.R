library(survival)
aeq <- function(x, y, ...) all.equal(as.vector(x), as.vector(y))

# Simple aggregate
cfit <- coxph(Surv(futime, death) ~ sex + age*hgb, data=mgus2)
# marginal effect of sex, after adjusting for age and hemoglobin
#  get curves for a population of 1371 males + 1371 females, exactly
#  balanced on age and hgb (don't include missing hgb in our 'population')
temp  <- na.omit(subset(mgus2, select=c(sex, age, hgb))) 
nr <- nrow(temp)
dummy <- rbind(temp, temp)  # two copies
dummy$sex <- rep(c("F", "M"), each=nrow(temp))
csurv <- survfit(cfit, newdata=dummy)
dim(csurv)  # 2 * 1371 survival curves
asurv <- aggregate(csurv, ~sex)

temp1 <- rowMeans(csurv$surv[,1:nr])
temp2 <- rowMeans(csurv$surv[, 1:nr + nr])
aeq(cbind(temp1, temp2), asurv$surv)

# Weighted version, requires fewer rows in newdat, fewer curves
cfit2 <- coxph(Surv(futime, death) ~ sex *age, data= mgus2)

agedist <- table(mgus2$age)
agedat <- expand.grid(sex=c("F", "M"), age=sort(unique(mgus2$age)))
agedat$count <- agedist[as.character(agedat$age)]
# The line below causes agedat to have many rows with an NA count
# agedat$count <- agedist[agedat$age]

csurv2 <- survfit(cfit2, newdata = agedat)
asurv2 <- aggregate(csurv2, ~ sex, weight=count)
wt <- agedist/sum(agedist)
temp1 <- csurv2$surv[,agedat$sex=="F"] %*% wt
temp2 <- csurv2$surv[,agedat$sex=="M"] %*% wt
aeq(cbind(temp1, temp2), asurv2$surv)


# Example collapsing states
#  Build a timeline version of PBC, with 4 states
dlab <- with(pbcseq, status==2 & day >= (futime-7)) # within 7 days of death
labs <- subset(pbcseq, !dlab, c(id, day, trt, age, ascites, edema,
                                           bili, albumin))
labs$bili3 <- cut(labs$bili, c(0,1,4,100), c("0-1", "1-4", "4+"))
lfu  <- with(subset(pbcseq, !duplicated(id)),
              data.frame(id=id, day=futime, death= 1*(status==2)))
pdata <- merge(labs, lfu, by=c("id", "day"), all=TRUE)
temp <- with(pdata, ifelse(!duplicated(id, fromLast=TRUE), 4*death,
                           as.numeric(bili3)))
pdata$bstate <- factor(temp, 0:4, c("censor", "bili 0-1", "bili 1-4", "bili >4",
                                    "death"))

pfit <- coxph(Surv2(day, bstate) ~ age, pdata, id=id)
dummy <- data.frame(age= c(60, 80))
psurv <- survfit(pfit, newdata=dummy)
dim(psurv$pstate)

b2 <- factor(c(1,1,2,3), 1:3, c("bili <=4", "bili>4", "death"))
asurv3 <- aggregate(psurv, by=b2, margin="states")

aeq(asurv3$pstate[,,1], psurv$pstate[,,1] + psurv$pstate[,,2])
aeq(asurv3$pstate[,,2:3], psurv$pstate[,,3:4])

# Collapse data in a multi-state object (different code path)

asurv4 <- aggregate(psurv, ~1)
aeq(dim(asurv4), c(1,4))
aeq(asurv4$pstate[,1,], (psurv$pstate[,1,] + psurv$pstate[,2,])/2)
