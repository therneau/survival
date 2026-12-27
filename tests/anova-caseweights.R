library(survival)

d <- data.frame(time = rep(1:8, 2),
                status = rep(c(1, 1, 0, 1, 0, 1, 1, 0), 2),
                x = rep(c(0, 1, 0, 1, 1, 0, 1, 0), 2),
                z = c(1, 0, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1),
                group = rep(1:2, each = 8),
                w = rep(c(4, 2, 1, 3, 1, 2, 1, 4), 2))
d$o <- rep(c(0.2, -0.1, 0, 0.5), 4)
expanded <- d[rep(seq_len(nrow(d)), d$w), ]

for (weighted in c(FALSE, TRUE)) {
    d$case_weight <- if (weighted) d$w else 1
    reference <- if (weighted) expanded else d
    for (use.strata in c(FALSE, TRUE)) for (use.offset in c(FALSE, TRUE)) {
        terms <- c("x", if (use.strata) "strata(group)", if (use.offset) "offset(o)")
        reduced <- reformulate(terms, response = "Surv(time, status)")
        full <- reformulate(c(terms, "z"), response = "Surv(time, status)")
        expected <- coxph(reduced, data = reference, ties = "breslow")
        for (keep.x in c(FALSE, TRUE)) {
            fit <- coxph(full, data = d, weights = case_weight,
                         ties = "breslow", x = keep.x)
            observed <- anova(fit)
            stopifnot(all.equal(observed$loglik[2], expected$loglik[2]))
            stopifnot(all.equal(observed$Chisq[2:3], 2 * diff(observed$loglik)))
            stopifnot(identical(row.names(observed), c("NULL", "x", "z")))
        }
    }
}
