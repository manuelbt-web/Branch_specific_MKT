#!/usr/bin/env Rscript
# =============================================================================
# point7_regression.R — reviewer point 7, covariate-adjusted regression (2026-11-15)
# =============================================================================
# Complement to point7_stratified_v2.R (user request 2026-11-15): P, D, t as
# continuous covariates instead of strata.
# Gene sets (same loader and definitions as point7_stratified_v2.R):
#   common5  (MAIN) genes with t in the strata with both groups of the PDt
#            5 x 5 x 5 grid = the genes of Table 1 (regression after matching,
#            Ho et al. 2007, Political Analysis 15:199–236)
#   all_t    all genes with t (no common-support restriction; the high-P region
#            has outcrossers only, so the selfer effect there is extrapolated —
#            King & Zeng 2006, Political Analysis 14:131–159)
#   all_2sp  all analysable 2sp genes, covariates P and D only (t not controlled)
# Covariates: natural cubic splines, 3 df each, of log(P), log(D), log(t)
#   (P = P_N + P_S, D = D_N + D_S, t = focal branch (BS), focal + outgroup (2sp)).
# Models (group: outcrossing vs selfing; selfing = reference):
#   candidate ~ group + splines : Firth penalized logistic regression
#     (Firth 1993, Biometrika 80:27–38), OR = exp(beta_group); p = penalized
#     likelihood ratio test; 95 % CI = profile penalized likelihood
#     (Heinze & Schemper 2002, Stat Med 21:2409–2419). Implemented below in base
#     R because logistf could not be installed in this session; check 1 verifies
#     the implementation on the closed form of the 2 x 2 case (Firth = +1/2 per
#     cell); if logistf is installed later, check 2 compares the two.
#   DoS ~ group + splines (median): quantile regression tau = 0.5
#     (quantreg::rq, Koenker & Bassett 1978), xy-pair bootstrap SE (R = 1000,
#     seed 20261108); beta = difference in conditional median DoS.
#   DoS ~ group + splines (mean, secondary): OLS with HC3 SE (sandwich).
# Holm: family = the methods of one gene set × one model (4 or 2 methods).
# USAGE (from revision_G3/): Rscript scripts/analysis/point7_regression.R
# OUTPUTS outputs/reviewer_response/point7_mating_system_matched/regression/
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(purrr); library(splines); library(quantreg); library(sandwich) })
source("scripts/analysis/matching_helpers.R")   # SUPP, LEVEL, MATING, load_t
SEED <- 20261108L; R_BOOT <- 1000L
OUT <- "outputs/reviewer_response/point7_mating_system_matched/regression"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, n) write_tsv(x, file.path(OUT, paste0(n, ".tsv")), na = "NA")
TESTS_ALL <- c("2sp MKT", "2sp impMKT", "BS old MKT", "BS old impMKT")
LABEL <- c("2sp MKT" = "2sp MKT", "2sp impMKT" = "2sp impMKT", "BS old MKT" = "BS MKT", "BS old impMKT" = "BS impMKT")

# --- data: identical to point7_stratified_v2.R::load_sp ----------------------
supp_file <- function(dir, sp, ext) {
  f <- list.files(file.path(SUPP, dir), paste0("_", sp, "[.]", ext, "$"), full.names = TRUE)
  stopifnot(length(f) == 1); f
}
load_sp <- function(sp) {
  tt  <- load_t(sp)
  two <- read_tsv(supp_file("05_two_species_MKT_stats", sp, "tsv"), show_col_types = FALSE, guess_max = 1e5) %>% left_join(tt, by = "gene_id")
  old <- read_csv(supp_file("04_branch_specific_MKT_stats", sp, "csv"), show_col_types = FALSE, guess_max = 1e5) %>% left_join(tt, by = "gene_id")
  bind_rows(
    two %>% filter(Standard_MKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "2sp MKT", Pn = num_pol_NS, Ps = num_pol_S, Dn = Dn_counts, Ds = Ds_counts,
                DoS = DoS_MKT_standard, pval = standard_MKT_pvalue, t = t_path),
    two %>% filter(standard_impMKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "2sp impMKT", Pn = PnNeutral, Ps = num_pol_S, Dn = Dn_counts, Ds = Ds_counts,
                DoS = DoS_impMKT_standard, pval = standard_impMKT_pvalue, t = t_path),
    old %>% filter(branch_specific_MKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "BS old MKT", Pn = num_pol_NS, Ps = num_pol_S, Dn = Dn_branch_specific, Ds = Ds_branch_specific,
                DoS = DoS_branch_specific_MKT, pval = branch_specific_MKT_pvalue, t = t_focal),
    old %>% filter(branch_specific_impMKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "BS old impMKT", Pn = PnNeutral, Ps = num_pol_S, Dn = Dn_branch_specific, Ds = Ds_branch_specific,
                DoS = DoS_branch_specific_impMKT, pval = branch_specific_impMKT_pvalue, t = t_focal)) %>%
    mutate(species = sp, group = MATING[sp], candidate = DoS > 0 & pval < LEVEL,
           info_P = Pn + Ps, info_D = Dn + Ds, info_T = t)
}
dat <- map_dfr(names(MATING), load_sp)
stopifnot(!anyNA(dat$candidate), !anyNA(dat$DoS))
# same strata as point7_stratified_v2.R::stratify (quantiles of the pooled genes)
common_support <- function(d, q, vars) {
  brk <- lapply(setNames(vars, vars), function(v) unique(quantile(d[[v]], seq(0, 1, length.out = q + 1))))
  d$stratum <- do.call(paste, c(lapply(vars, function(v) cut(d[[v]], brk[[v]], include.lowest = TRUE, labels = FALSE)), sep = "_"))
  both <- d %>% group_by(stratum) %>% summarise(ok = any(group == "selfing") & any(group == "outcrossing"), .groups = "drop")
  d %>% filter(stratum %in% both$stratum[both$ok])
}

# --- Firth penalized logistic regression: scripts/analysis/point7_firth.R ---
source("scripts/analysis/point7_firth.R")   # firth_fit, firth_test
design <- function(d, vars) {
  f <- as.formula(paste("~ g +", paste(sprintf("ns(log(%s), df = 3)", vars), collapse = " + ")))
  model.matrix(f, d %>% mutate(g = factor(group, levels = c("selfing", "outcrossing"))))
}

# --- run --------------------------------------------------------------------
SETS <- list(common5 = list(label = "genes of the non-empty PDt 5x5x5 strata (main)", vars = c("info_P", "info_D", "info_T"), tests = TESTS_ALL),
             all_t   = list(label = "all genes with t (no common-support restriction)", vars = c("info_P", "info_D", "info_T"), tests = TESTS_ALL),
             all_2sp = list(label = "all analysable 2sp genes, P and D only (t not controlled)", vars = c("info_P", "info_D"), tests = TESTS_ALL[1:2]))
res <- list()
for (sn in names(SETS)) { S <- SETS[[sn]]
  for (tn in S$tests) {
    d <- dat %>% filter(test == tn)
    if ("info_T" %in% S$vars) d <- d %>% filter(!is.na(info_T))
    if (sn == "common5") d <- common_support(d, 5, S$vars)
    X <- design(d, S$vars); y <- as.numeric(d$candidate); j <- which(colnames(X) == "goutcrossing")
    ft <- firth_test(X, y, j)
    dd <- d %>% mutate(g = factor(group, levels = c("selfing", "outcrossing")))
    fq <- as.formula(paste("DoS ~ g +", paste(sprintf("ns(log(%s), df = 3)", S$vars), collapse = " + ")))
    set.seed(SEED)
    qr <- summary(rq(fq, tau = 0.5, data = dd, method = "fn"), se = "boot", bsmethod = "xy", R = R_BOOT)$coefficients["goutcrossing", ]
    ol <- lm(fq, data = dd); vc <- vcovHC(ol, type = "HC3")
    ob <- coef(ol)[["goutcrossing"]]; os <- sqrt(vc["goutcrossing", "goutcrossing"])
    res[[length(res) + 1]] <- tibble(set = sn, set_label = S$label, test = tn, method = LABEL[[tn]],
      n_selfer = sum(d$group == "selfing"), n_outcrosser = sum(d$group == "outcrossing"),
      cand_selfer = sum(d$candidate & d$group == "selfing"), cand_outcrosser = sum(d$candidate & d$group == "outcrossing"),
      firth_OR = exp(ft[["beta"]]), firth_OR_ci_low = exp(ft[["ci_low"]]), firth_OR_ci_high = exp(ft[["ci_high"]]), firth_p = ft[["p"]],
      qr_beta = qr[[1]], qr_se = qr[[2]], qr_ci_low = qr[[1]] - qnorm(0.975) * qr[[2]], qr_ci_high = qr[[1]] + qnorm(0.975) * qr[[2]], qr_p = qr[[4]],
      ols_beta = ob, ols_ci_low = ob - qnorm(0.975) * os, ols_ci_high = ob + qnorm(0.975) * os, ols_p = 2 * pnorm(-abs(ob / os)))
    cat(sn, tn, "done\n")
  }
}
res <- bind_rows(res) %>% group_by(set) %>%
  mutate(holm_family = sprintf("%s | %d methods (one family per model)", set[1], n()),
         firth_p_holm = p.adjust(firth_p, "holm"), qr_p_holm = p.adjust(qr_p, "holm"), ols_p_holm = p.adjust(ols_p, "holm")) %>% ungroup()
wt(res, "01_regression_results")

# --- checks ------------------------------------------------------------------
chk <- list(); add <- function(check, ok, detail) chk[[length(chk) + 1]] <<- tibble(check = check, pass = ok, detail = detail)
# 1. Firth closed form for a single binary covariate: log OR with +1/2 in every cell
d <- dat %>% filter(test == "2sp MKT", !is.na(info_T))
X <- model.matrix(~ g, d %>% mutate(g = factor(group, levels = c("selfing", "outcrossing")))); y <- as.numeric(d$candidate)
tb <- table(d$group, d$candidate)
cf <- log(((tb["outcrossing", "TRUE"] + .5) * (tb["selfing", "FALSE"] + .5)) / ((tb["outcrossing", "FALSE"] + .5) * (tb["selfing", "TRUE"] + .5)))
fb <- firth_fit(X, y)$coef[["goutcrossing"]]
add("Firth implementation = closed form of the 2x2 case (+1/2 per cell), 2sp MKT", abs(fb - cf) < 1e-6, sprintf("%.8f vs %.8f", fb, cf))
d0 <- dat %>% filter(test == "BS old MKT", !is.na(info_T))
X0 <- model.matrix(~ g, d0 %>% mutate(g = factor(group, levels = c("selfing", "outcrossing")))); tb0 <- table(d0$group, d0$candidate)
cf0 <- log(((tb0["outcrossing", "TRUE"] + .5) * (tb0["selfing", "FALSE"] + .5)) / ((tb0["outcrossing", "FALSE"] + .5) * (0 + .5)))
fb0 <- firth_fit(X0, as.numeric(d0$candidate))$coef[["goutcrossing"]]
add("Firth closed form with 0 selfer candidate (separation), BS MKT", abs(fb0 - cf0) < 1e-6, sprintf("%.8f vs %.8f", fb0, cf0))
# 1b. large-sample agreement: with 35 selfer candidates, the Firth profile CI must be
#     close to the ML Wald CI of glm (all_2sp, 2sp MKT); log-scale bounds within 0.15
d2 <- dat %>% filter(test == "2sp MKT"); X2 <- design(d2, c("info_P", "info_D")); j2 <- which(colnames(X2) == "goutcrossing")
gs <- summary(glm(as.numeric(d2$candidate) ~ X2 - 1, family = binomial))$coefficients[j2, ]
wl <- gs[1] + c(-1, 1) * qnorm(0.975) * gs[2]; r2 <- res %>% filter(set == "all_2sp", test == "2sp MKT")
add("Firth profile CI close to glm Wald CI when events are not rare (all_2sp, 2sp MKT; |log diff| < 0.15)",
    all(abs(log(c(r2$firth_OR_ci_low, r2$firth_OR_ci_high)) - wl) < 0.15),
    sprintf("Firth [%.3f; %.3f] vs glm Wald [%.3f; %.3f]", r2$firth_OR_ci_low, r2$firth_OR_ci_high, exp(wl[1]), exp(wl[2])))
# 2. optional cross-check against logistf
if (requireNamespace("logistf", quietly = TRUE)) {
  r1 <- res %>% filter(set == "common5", test == "2sp MKT")
  dl <- common_support(dat %>% filter(test == "2sp MKT", !is.na(info_T)), 5, c("info_P", "info_D", "info_T")) %>%
    mutate(g = factor(group, levels = c("selfing", "outcrossing")), y = as.numeric(candidate))
  lf <- logistf::logistf(y ~ g + ns(log(info_P), df = 3) + ns(log(info_D), df = 3) + ns(log(info_T), df = 3), data = dl)
  add("logistf cross-check (OR, p), common5 2sp MKT", abs(exp(coef(lf)[["goutcrossing"]]) - r1$firth_OR) < 1e-4 * r1$firth_OR,
      sprintf("OR %.5f vs %.5f; p %.4g vs %.4g", exp(coef(lf)[["goutcrossing"]]), r1$firth_OR, lf$prob[["goutcrossing"]], r1$firth_p))
} else add("logistf cross-check", NA, "logistf not installed: skipped")
# 3. the main gene set equals Table 1 of the stratified analysis
t1 <- read_tsv("outputs/reviewer_response/point7_mating_system_matched/stratified_v2/tables/04_stratified_tests.tsv", show_col_types = FALSE) %>%
  filter(variant == "PDt", grid == "5x5x5")
m <- res %>% filter(set == "common5") %>% inner_join(t1, by = "test", suffix = c("", "_t1"))
add("common5 gene counts = stratified Table 1 (PDt 5x5x5)", nrow(m) == 4 && all(m$n_selfer == m$n_selfer_t1, m$n_outcrosser == m$n_outcrosser_t1),
    paste(sprintf("%s %d/%d", m$method, m$n_selfer, m$n_outcrosser), collapse = "; "))
wt(bind_rows(chk), "09_checks")
writeLines(c(sprintf("SEED=%d R_BOOT=%d", SEED, R_BOOT), capture.output(sessionInfo())), file.path(OUT, "sessionInfo.txt"))
cat("done\n")
