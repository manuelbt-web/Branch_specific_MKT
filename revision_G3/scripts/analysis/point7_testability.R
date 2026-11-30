#!/usr/bin/env Rscript
# =============================================================================
# point7_testability.R — reviewer point 7 × point 1: gene testability (2026-11-15)
# =============================================================================
# Question (user, 2026-11-15): point 1 shows that selfers have far fewer genes
# whose margins permit significance; the point 7 v2 analyses did not consider it.
# Testable (point 1 definition, revision_analyses.R::fisher_margin_one): the
#   smallest two-sided Fisher p reachable with DoS > 0 given the margins is
#   < 0.05. Exact size = P(p < 0.05 and DoS > 0 | margins, H0) (one direction:
#   its nominal reference is ~0.025, not 0.05).
# A. Verification of point 1 (text and table): per species × test, tested,
#    testable, mean size, p < 0.05, p < 0.05 & DoS > 0, BH < 0.05, BH & DoS > 0
#    (BH within species × test, all tested genes).
# B. Is testability balanced by the PDt 5x5x5 stratification? (non-empty strata)
#    fraction testable and mean size: selfers vs outcrossers reweighted to the
#    selfer stratum composition; exact CMH on testable status; Holm over 4 methods.
# C. Testable genes only:
#    C1 stratified tests: strata recomputed on testable genes (as the
#       2026-11-08 "testable genes only" mode), CMH exact (candidates), van Elteren (DoS)
#    C2 regression on the testable genes of the non-empty strata: Firth
#       (splines of log P, log D, log t), Firth + ns(log size) (detectability
#       covariate), median regression of DoS (bootstrap R = 1000)
# Holm: family = the 4 methods of one analysis × one test/model.
# USAGE (from revision_G3/): Rscript scripts/analysis/point7_testability.R
# OUTPUTS outputs/reviewer_response/point7_mating_system_matched/testability/
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(purrr); library(splines); library(quantreg); library(coin) })
source("scripts/analysis/matching_helpers.R")   # SUPP, LEVEL, MATING, testable, load_t
source("scripts/analysis/point7_data.R")        # load_sp, add_strata
source("scripts/analysis/point7_firth.R")       # firth_fit, firth_test
SEED <- 20261108L; R_BOOT <- 1000L
OUT <- "outputs/reviewer_response/point7_mating_system_matched/testability"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, n) write_tsv(x, file.path(OUT, paste0(n, ".tsv")), na = "NA")
TESTS <- c("2sp MKT", "2sp impMKT", "BS old MKT", "BS old impMKT")
LABEL <- c("2sp MKT" = "2sp MKT", "2sp impMKT" = "2sp impMKT", "BS old MKT" = "BS MKT", "BS old impMKT" = "BS impMKT")
VARS <- c("info_P", "info_D", "info_T")

# exact size, identical to revision_analyses.R::fisher_margin_one
size_one <- function(Pn, Ps, Dn, Ds) {
  m <- Pn + Ps; n <- Dn + Ds; k <- Pn + Dn
  if (m == 0 || n == 0) return(c(min_p = 1, size = 0))
  x <- max(0, k - n):min(k, m); d <- dhyper(x, m, n, k)
  p <- vapply(d, function(di) sum(d[d <= di * (1 + 1e-7)]), numeric(1)); pos <- (k - x) / n > x / m
  c(min_p = if (any(pos)) min(p[pos]) else 1, size = sum(d[pos & p < LEVEL]))
}
margins <- function(Pn, Ps, Dn, Ds) {
  key <- paste(Pn + Ps, Dn + Ds, Pn + Dn); u <- which(!duplicated(key))
  r <- t(mapply(size_one, Pn[u], Ps[u], Dn[u], Ds[u])); r[match(key, key[u]), , drop = FALSE]
}
dat <- map_dfr(names(MATING), load_sp)
mg <- margins(dat$Pn, dat$Ps, dat$Dn, dat$Ds)
dat <- dat %>% mutate(min_p = mg[, "min_p"], size = mg[, "size"], testable = min_p < LEVEL)
chk <- list(); add <- function(check, ok, detail) chk[[length(chk) + 1]] <<- tibble(check = check, pass = ok, detail = detail)
add("testable (point 1 size function) = matching_helpers::testable (used in point 7)",
    all(dat$testable == testable(dat$Pn, dat$Ps, dat$Dn, dat$Ds)), sprintf("%d genes", nrow(dat)))
add("no candidate among non-testable genes", !any(dat$candidate & !dat$testable), sprintf("%d candidates", sum(dat$candidate)))

# -----------------------------------------------------------------------------
# A. Point 1 verification
# -----------------------------------------------------------------------------
p1 <- dat %>% group_by(species, test) %>%
  mutate(bh = p.adjust(pval, "BH") < LEVEL) %>%
  summarise(tested = n(), testable_n = sum(testable), frac_testable = mean(testable), mean_size = mean(size),
            p05 = sum(pval < LEVEL), p05_DoSpos = sum(candidate), BH = sum(bh), BH_DoSpos = sum(bh & DoS > 0), .groups = "drop")
txt <- tribble(~species, ~test, ~tested_txt, ~p05_txt, ~p05pos_txt, ~BH_txt, ~BHpos_txt,
  "speltoides", "BS old MKT", 2315, 94, 73, 1, 1, "speltoides", "BS old impMKT", 1864, 144, 105, 8, 5,
  "speltoides", "2sp MKT", 5340, 486, 406, 23, 22, "speltoides", "2sp impMKT", 4510, 633, 522, 78, 68,
  "mutica", "BS old MKT", 1907, 57, 36, 0, 0, "mutica", "BS old impMKT", 1651, 83, 52, 3, 1,
  "mutica", "2sp MKT", 4486, 368, 273, 18, 18, "mutica", "2sp impMKT", 3935, 419, 319, 47, 36,
  "tauschii", "BS old MKT", 691, 40, 0, 0, 0, "tauschii", "BS old impMKT", 530, 40, 0, 4, 0,
  "tauschii", "2sp MKT", 2628, 244, 26, 2, 0, "tauschii", "2sp impMKT", 1955, 226, 26, 27, 0,
  "urartu", "BS old MKT", 309, 9, 0, 0, 0, "urartu", "BS old impMKT", 204, 10, 2, 0, 0,
  "urartu", "2sp MKT", 975, 72, 9, 0, 0, "urartu", "2sp impMKT", 599, 55, 6, 8, 2)
p1 <- p1 %>% left_join(txt, by = c("species", "test")) %>%
  mutate(match_text = tested == tested_txt & p05 == p05_txt & p05_DoSpos == p05pos_txt & BH == BH_txt & BH_DoSpos == BHpos_txt)
old1 <- read_tsv("outputs/summary/tables/all_point1_attainable_significance.tsv", show_col_types = FALSE) %>%
  mutate(test = recode(test, "Two-species MKT" = "2sp MKT", "Two-species impMKT" = "2sp impMKT",
                       "Branch-specific MKT" = "BS old MKT", "Branch-specific impMKT" = "BS old impMKT"))
p1 <- p1 %>% left_join(old1 %>% select(species, test, n_attainable, mean_test_size), by = c("species", "test")) %>%
  mutate(match_point1_table = testable_n == n_attainable & abs(mean_size - mean_test_size) < 1e-12)
wt(p1, "01_point1_verification")
add("point 1 table (tested, p<0.05, p<0.05 & DoS>0, BH, BH & DoS>0) reproduced", all(p1$match_text), sprintf("%d / 16 rows", sum(p1$match_text)))
add("point 1 testable counts and mean size = all_point1_attainable_significance.tsv", all(p1$match_point1_table), sprintf("%d / 16 rows", sum(p1$match_point1_table)))

# -----------------------------------------------------------------------------
# B. testability balance in the PDt 5x5x5 non-empty strata
# -----------------------------------------------------------------------------
cmh <- function(x, v) {
  tb <- table(factor(x$group, levels = c("outcrossing", "selfing")), factor(x[[v]], levels = c(TRUE, FALSE)), x$stratum)
  inf <- apply(tb, 3, function(m) all(rowSums(m) > 0) && sum(m[, 1]) > 0 && sum(m[, 1]) < sum(m))
  r <- mantelhaen.test(tb[, , inf, drop = FALSE], exact = TRUE)
  tibble(OR = unname(r$estimate), OR_ci_low = r$conf.int[1], OR_ci_high = r$conf.int[2], p = r$p.value, n_strata_informative = sum(inf))
}
bal <- map_dfr(TESTS, function(tn) {
  d <- dat %>% filter(test == tn, !is.na(info_T)) %>% add_strata(5, VARS) %>% filter(common)
  s <- d %>% filter(group == "selfing"); o <- d %>% filter(group == "outcrossing")
  w <- o %>% left_join(count(s, stratum, name = "ns") %>% left_join(count(o, stratum, name = "no"), by = "stratum") %>% mutate(w = ns / no) %>% select(stratum, w), by = "stratum")
  bind_cols(tibble(test = tn, method = LABEL[[tn]], n_selfer = nrow(s), n_outcrosser = nrow(o),
    frac_testable_selfer = mean(s$testable), frac_testable_outc_raw = mean(o$testable), frac_testable_outc_matched = weighted.mean(o$testable, w$w),
    mean_size_selfer = mean(s$size), mean_size_outc_raw = mean(o$size), mean_size_outc_matched = weighted.mean(o$size, w$w)),
    cmh(d, "testable") %>% rename_with(~ paste0("cmh_testable_", .x)))
}) %>% mutate(cmh_testable_p_holm = p.adjust(cmh_testable_p, "holm"))
wt(bal, "02_testability_balance_5x5x5")
old_t <- read_tsv("outputs/point7_pooled/tables/05_stratified_tests.tsv", show_col_types = FALSE)
ot <- old_t %>% filter(mode == "all genes", statistic == "frac_testable", method == "CMH exact") %>% select(test, effect, p)
j <- inner_join(bal, ot, by = "test")
add("B: CMH on testable status = 2026-11-08 (frac_testable, all genes)", nrow(j) == 4 && all(abs(j$cmh_testable_OR - j$effect) < 1e-9, abs(j$cmh_testable_p - j$p) < 1e-12),
    paste(sprintf("%s OR %.3f/%.3f", j$method, j$cmh_testable_OR, j$effect), collapse = "; "))

# -----------------------------------------------------------------------------
# C1. testable genes only — stratified tests (strata recomputed on testable genes)
# -----------------------------------------------------------------------------
c1 <- map_dfr(TESTS, function(tn) {
  d <- dat %>% filter(test == tn, !is.na(info_T), testable) %>% add_strata(5, VARS)
  x <- d %>% filter(common)
  ve <- wilcox_test(DoS ~ g | stratum, data = x %>% mutate(g = factor(group, levels = c("outcrossing", "selfing")), stratum = factor(stratum)),
                    distribution = "asymptotic")
  bind_cols(tibble(test = tn, method = LABEL[[tn]], n_selfer = sum(x$group == "selfing"), n_outcrosser = sum(x$group == "outcrossing"),
                   n_selfer_excluded = sum(d$group == "selfing" & !d$common), n_strata_nonempty = n_distinct(x$stratum),
                   cand_selfer = sum(x$candidate & x$group == "selfing"), cand_outcrosser = sum(x$candidate & x$group == "outcrossing"),
                   median_DoS_selfer = median(x$DoS[x$group == "selfing"]), median_DoS_outcrosser = median(x$DoS[x$group == "outcrossing"])),
            cmh(x, "candidate") %>% rename_with(~ paste0("cmh_", .x)), tibble(ve_Z = unname(statistic(ve)), ve_p = pvalue(ve)[1]))
}) %>% mutate(cmh_p_holm = p.adjust(cmh_p, "holm"), ve_p_holm = p.adjust(ve_p, "holm"))
wt(c1, "03_testable_only_stratified_5x5x5")
oc <- old_t %>% filter(mode == "testable genes only", method %in% c("CMH exact", "van Elteren")) %>%
  select(test, statistic, effect, p, p_holm) %>% pivot_wider(names_from = statistic, values_from = c(effect, p, p_holm))
j <- inner_join(c1, oc, by = "test")
add("C1: CMH and van Elteren on testable genes = 2026-11-08 'testable genes only'",
    nrow(j) == 4 && all((is.infinite(j$cmh_OR) & is.infinite(j$effect_frac_positive)) | abs(j$cmh_OR - j$effect_frac_positive) < 1e-9,
                        abs(j$cmh_p_holm - j$p_holm_frac_positive) < 1e-12, abs(j$ve_Z - j$effect_DoS) < 1e-9),
    paste(sprintf("%s OR %.2f/%.2f Holm %.3f/%.3f", j$method, j$cmh_OR, j$effect_frac_positive, j$cmh_p_holm, j$p_holm_frac_positive), collapse = "; "))

# -----------------------------------------------------------------------------
# C2. testable genes of the non-empty strata — regression
# -----------------------------------------------------------------------------
c2 <- map_dfr(TESTS, function(tn) {
  d <- dat %>% filter(test == tn, !is.na(info_T), testable) %>% add_strata(5, VARS) %>% filter(common) %>%
    mutate(g = factor(group, levels = c("selfing", "outcrossing")))
  sp <- "ns(log(info_P), df = 3) + ns(log(info_D), df = 3) + ns(log(info_T), df = 3)"
  X1 <- model.matrix(as.formula(paste("~ g +", sp)), d); X2 <- model.matrix(as.formula(paste("~ g +", sp, "+ ns(log(size), df = 3)")), d)
  y <- as.numeric(d$candidate)
  f1 <- firth_test(X1, y, which(colnames(X1) == "goutcrossing")); f2 <- firth_test(X2, y, which(colnames(X2) == "goutcrossing"))
  set.seed(SEED)
  q <- summary(rq(as.formula(paste("DoS ~ g +", sp)), tau = 0.5, data = d, method = "fn"), se = "boot", bsmethod = "xy", R = R_BOOT)$coefficients["goutcrossing", ]
  cat(tn, "C2 done\n")
  tibble(test = tn, method = LABEL[[tn]], n_selfer = sum(d$group == "selfing"), n_outcrosser = sum(d$group == "outcrossing"),
         cand_selfer = sum(d$candidate & d$group == "selfing"), cand_outcrosser = sum(d$candidate & d$group == "outcrossing"),
         firth_OR = exp(f1[["beta"]]), firth_ci_low = exp(f1[["ci_low"]]), firth_ci_high = exp(f1[["ci_high"]]), firth_p = f1[["p"]],
         firth_size_OR = exp(f2[["beta"]]), firth_size_ci_low = exp(f2[["ci_low"]]), firth_size_ci_high = exp(f2[["ci_high"]]), firth_size_p = f2[["p"]],
         qr_beta = q[[1]], qr_ci_low = q[[1]] - qnorm(0.975) * q[[2]], qr_ci_high = q[[1]] + qnorm(0.975) * q[[2]], qr_p = q[[4]])
}) %>% mutate(firth_p_holm = p.adjust(firth_p, "holm"), firth_size_p_holm = p.adjust(firth_size_p, "holm"), qr_p_holm = p.adjust(qr_p, "holm"))
wt(c2, "04_testable_only_regression")
wt(bind_rows(chk), "09_checks")
writeLines(c(sprintf("SEED=%d R_BOOT=%d", SEED, R_BOOT), capture.output(sessionInfo())), file.path(OUT, "sessionInfo.txt"))
cat("done\n")
