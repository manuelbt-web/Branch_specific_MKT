# Toy software test only (simulated data): does glmer(poisson) accept non-integer y?
suppressPackageStartupMessages(library(lme4))
cat("lme4", as.character(packageVersion("lme4")), "\n")
set.seed(1)
K <- 50
d <- expand.grid(N = 0:1, D = 0:1, gene = factor(1:K))
d$sites <- ifelse(d$N == 1, 1500, 500)
d$y_int  <- rpois(nrow(d), lambda = 3)
d$y_frac <- d$y_int + runif(nrow(d), -0.4, 0.4); d$y_frac[d$y_frac < 0] <- 0
cat("dpois(2.5, 3) =", tryCatch(dpois(2.5, 3), warning = function(w) conditionMessage(w)), "\n")
for (v in c("y_int", "y_frac")) {
  f <- as.formula(paste(v, "~ N * D + (1 | gene) + offset(log(sites))"))
  r <- withCallingHandlers(
    tryCatch({ m <- glmer(f, data = d, family = poisson); sprintf("fit OK, logLik = %.2f", logLik(m)) },
             error = function(e) paste("ERROR:", conditionMessage(e))),
    warning = function(w) { cat("  warning:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
  cat(v, ":", r, "\n")
}
