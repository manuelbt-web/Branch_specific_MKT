# point7_firth.R — Firth penalized logistic regression in base R (extracted from point7_regression.R, 2026-11-15)
# Firth 1993 Biometrika 80:27–38; penalized LR test and profile CI as in Heinze & Schemper 2002 Stat Med 21:2409–2419
# fixed = c(j = value): coefficient j held at value, the others maximise the
# penalized likelihood whose penalty is ALWAYS computed from the FULL design
# (Heinze & Schemper 2002; as in logistf). Convergence on the modified score.
firth_fit <- function(X, y, fixed = NULL, maxit = 200, tol = 1e-9) {
  b <- rep(0, ncol(X)); free <- seq_len(ncol(X))
  if (!is.null(fixed)) { b[fixed[["j"]]] <- fixed[["value"]]; free <- free[-fixed[["j"]]] }
  pll <- function(b) { eta <- drop(X %*% b); p <- plogis(eta); XW <- X * sqrt(p * (1 - p))
    sum(y * plogis(eta, log.p = TRUE) + (1 - y) * plogis(-eta, log.p = TRUE)) + 0.5 * determinant(crossprod(XW))$modulus[1] }
  cur <- pll(b)
  for (i in seq_len(maxit)) {
    p <- plogis(drop(X %*% b)); XW <- X * sqrt(p * (1 - p)); I <- crossprod(XW)
    h <- rowSums((XW %*% solve(I)) * XW)
    U <- drop(crossprod(X, y - p + h * (0.5 - p)))[free]
    if (max(abs(U)) < tol) break
    step <- rep(0, ncol(X)); step[free] <- drop(solve(I[free, free, drop = FALSE], U))
    k <- 0; repeat { nb <- b + step; new <- pll(nb); if (new >= cur - 1e-12 || k > 30) break; step <- step / 2; k <- k + 1 }
    b <- nb; cur <- new
  }
  list(coef = setNames(b, colnames(X)), pll = cur, iter = i, max_score = max(abs(U)))
}
# penalized LR test and profile penalized likelihood CI for column j
firth_test <- function(X, y, j) {
  full <- firth_fit(X, y); bj <- full$coef[[j]]
  prof <- function(v) full$pll - firth_fit(X, y, fixed = c(j = j, value = v))$pll
  p <- pchisq(2 * prof(0), 1, lower.tail = FALSE)
  crit <- qchisq(0.95, 1) / 2; f <- function(v) prof(v) - crit
  # bracket by doubling the distance from bj (0.25, 0.5, ..., 16) — a far fixed
  # bracket makes the constrained fit diverge numerically; no crossing = open bound
  bound <- function(dir) {
    prev <- bj
    for (s in 0.25 * 2^(0:6)) { v <- bj + dir * s; fv <- tryCatch(f(v), error = function(e) NA)
      if (is.finite(fv) && fv > 0) return(uniroot(f, sort(c(prev, v)), tol = 1e-7)$root)
      prev <- v }
    dir * Inf
  }
  lo <- bound(-1); hi <- bound(1)
  c(beta = bj, ci_low = lo, ci_high = hi, p = p)
}
