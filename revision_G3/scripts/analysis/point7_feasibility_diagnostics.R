#!/usr/bin/env Rscript
# =============================================================================
# point7_feasibility_diagnostics.R — reviewer point 7, step 1 (feasibility only)
# =============================================================================
# Spec: outputs/reviewer_response/point7_mating_system_matched/prompt_obtain_tables.md §4
# Purpose: before any statistical test, check the common support of selfers
#   (Ae. tauschii + T. urartu) and outcrossers (Ae. speltoides + Ae. mutica)
#   in a P × D × t stratification, for q = 5, 4, 3 classes per variable.
# Read-only: same inputs and same gene definitions as point7_pooled_555.R
#   (Files S7–S14, ANALYZABLE genes; t from the CODEML branch model,
#   shortlist_S_per_gene_branch_lengths.tsv, usable_branch_model == TRUE).
#   P = P_N + P_S, D = D_N + D_S; t = focal branch (BS), focal + outgroup (2sp).
#   Candidate = DoS > 0 and submitted Fisher p < 0.05.
# Class thresholds: quantiles of each variable on the POOLED genes (both
#   groups), as in matching_helpers.R::classify(). Integer variables have ties,
#   so the effective number of classes and their sizes are reported.
# No resampling, no test, no random numbers.
# Extra variant (for the user's decision, not in the spec): 2sp with P × D
#   only, on ALL analysable 2sp genes (t is missing for 61–74 % of them).
# USAGE (from revision_G3/): Rscript scripts/analysis/point7_feasibility_diagnostics.R
# OUTPUTS outputs/reviewer_response/point7_mating_system_matched/feasibility/tables/
#   01_feasibility_summary.tsv   one row per test × variant × grid
#   02_per_stratum_counts.tsv    genes per group and per stratum
#   03_class_sizes.tsv           pooled breaks and genes per class, per variable
#   04_residual_balance.tsv      P, D, t: selfers vs reweighted outcrossers (SMD)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(purrr) })
source("scripts/analysis/matching_helpers.R")   # SUPP, LEVEL, MATING, testable, load_t
OUT <- "outputs/reviewer_response/point7_mating_system_matched/feasibility/tables"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, n) write_tsv(x, file.path(OUT, paste0(n, ".tsv")), na = "NA")
TESTS <- c("2sp MKT", "2sp impMKT", "BS old MKT", "BS old impMKT")
GRIDS <- c(5L, 4L, 3L)

# --- data: identical to point7_pooled_555.R::load_sp ------------------------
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
stopifnot(!anyNA(dat$candidate), !anyDuplicated(dat[c("test", "species", "gene_id")]))

# --- one diagnostic --------------------------------------------------------
diagnose <- function(d, q, vars) {
  brk <- lapply(setNames(vars, vars), function(v) unique(quantile(d[[v]], seq(0, 1, length.out = q + 1))))
  for (v in vars) d[[paste0("c_", v)]] <- cut(d[[v]], brk[[v]], include.lowest = TRUE, labels = FALSE)
  d$stratum <- do.call(paste, c(d[paste0("c_", vars)], sep = "_"))
  n_cls <- vapply(brk, function(b) length(b) - 1L, integer(1))
  ps <- d %>% count(stratum, group) %>% pivot_wider(names_from = group, values_from = n, values_fill = 0) %>%
    rename(n_selfer = selfing, n_outcrosser = outcrossing) %>%
    left_join(d %>% filter(candidate) %>% count(stratum, group) %>%
                pivot_wider(names_from = group, values_from = n, values_fill = 0, names_prefix = "cand_"), by = "stratum") %>%
    mutate(across(starts_with("cand_"), ~ replace_na(.x, 0L)))
  for (cc in c("cand_selfing", "cand_outcrossing")) if (!cc %in% names(ps)) ps[[cc]] <- 0L
  both <- ps %>% filter(n_selfer > 0, n_outcrosser > 0)
  # CMH: a stratum contributes only if both groups are present and the candidate
  # margin is neither 0 nor the stratum total
  cmh_inf <- both %>% filter(cand_selfing + cand_outcrossing > 0, cand_selfing + cand_outcrossing < n_selfer + n_outcrosser)
  summ <- tibble(
    n_classes = paste(n_cls, collapse = " x "),
    n_strata_grid = prod(n_cls), n_strata_occupied = nrow(ps),
    n_strata_empty = prod(n_cls) - nrow(ps),
    n_strata_both = nrow(both),
    n_strata_selfer_only = sum(ps$n_selfer > 0 & ps$n_outcrosser == 0),
    n_strata_outcrosser_only = sum(ps$n_selfer == 0 & ps$n_outcrosser > 0),
    n_selfer_total = sum(ps$n_selfer), n_outcrosser_total = sum(ps$n_outcrosser),
    n_selfer_kept = sum(both$n_selfer), n_outcrosser_kept = sum(both$n_outcrosser),
    n_selfer_excluded = sum(ps$n_selfer) - sum(both$n_selfer),
    n_outcrosser_excluded = sum(ps$n_outcrosser) - sum(both$n_outcrosser),
    frac_selfer_kept = n_selfer_kept / n_selfer_total,
    n_cand_selfer_kept = sum(both$cand_selfing), n_cand_outcrosser_kept = sum(both$cand_outcrossing),
    # sparsity of the common strata
    n_strata_both_selfer_lt3 = sum(both$n_selfer < 3), n_strata_both_outcrosser_lt3 = sum(both$n_outcrosser < 3),
    median_selfer_per_common_stratum = median(both$n_selfer), median_outcrosser_per_common_stratum = median(both$n_outcrosser),
    # matched sampling (k outcrossers per k selfers): strata where it needs replacement
    n_strata_outc_lt_self = sum(both$n_outcrosser < both$n_selfer),
    n_selfer_in_those = sum(both$n_selfer[both$n_outcrosser < both$n_selfer]),
    n_strata_cmh_informative = nrow(cmh_inf),
    n_strata_vanelteren_informative = nrow(both))   # both groups present => contributes to the stratified rank sum
  cls_sizes <- map_dfr(vars, function(v) d %>% count(class = d[[paste0("c_", v)]], group) %>%
                         pivot_wider(names_from = group, values_from = n, values_fill = 0) %>%
                         mutate(variable = v, lower = brk[[v]][class], upper = brk[[v]][class + 1L], .before = 1))
  # residual balance: outcrossers of the common strata reweighted to the selfer
  # stratum composition (= expectation of the k-for-k matched draw), vs selfers.
  # SMD = (mean_outc_w - mean_self) / sqrt((var_self + var_outc) / 2), raw variances
  # of the analysed genes; |SMD| < 0.1 is a common balance threshold
  # (Austin 2009, Stat Med 28:3083, doi:10.1002/sim.3697).
  ds <- d %>% filter(group == "selfing", stratum %in% both$stratum)
  do <- d %>% filter(group == "outcrossing", stratum %in% both$stratum) %>%
    left_join(both %>% transmute(stratum, w = n_selfer / n_outcrosser), by = "stratum")
  bal <- map_dfr(c("info_P", "info_D", "info_T"), function(v) {
    s_all <- d[[v]][d$group == "selfing"]; o_all <- d[[v]][d$group == "outcrossing"]
    sdp <- sqrt((var(s_all, na.rm = TRUE) + var(o_all, na.rm = TRUE)) / 2)
    tibble(variable = v, selfer_mean = mean(ds[[v]], na.rm = TRUE),
           outcrosser_mean_raw = mean(o_all, na.rm = TRUE),
           outcrosser_mean_matched = weighted.mean(do[[v]], do$w, na.rm = TRUE),
           SMD_raw = (mean(o_all, na.rm = TRUE) - mean(s_all, na.rm = TRUE)) / sdp,
           SMD_matched = (outcrosser_mean_matched - selfer_mean) / sdp)
  }) %>% filter(!is.na(selfer_mean))
  list(summ = summ, ps = ps %>% arrange(stratum), cls = cls_sizes, bal = bal)
}

VARIANTS <- list(
  "P x D x t (genes with t)" = list(vars = c("info_P", "info_D", "info_T"), need_t = TRUE, tests = TESTS),
  "P x D (all 2sp genes, no t)" = list(vars = c("info_P", "info_D"), need_t = FALSE, tests = c("2sp MKT", "2sp impMKT")))
res <- list(); per <- list(); cls <- list(); bal <- list()
for (vn in names(VARIANTS)) { V <- VARIANTS[[vn]]
  for (tn in V$tests) for (q in GRIDS) {
    d <- dat %>% filter(test == tn)
    if (V$need_t) d <- d %>% filter(!is.na(info_T))
    x <- diagnose(d, q, V$vars)
    key <- tibble(test = tn, variant = vn, q = q)
    res[[length(res) + 1]] <- bind_cols(key, x$summ)
    per[[length(per) + 1]] <- bind_cols(key, x$ps)
    cls[[length(cls) + 1]] <- bind_cols(key, x$cls)
    bal[[length(bal) + 1]] <- bind_cols(key, x$bal)
  }
}
wt(bind_rows(bal), "04_residual_balance")
wt(bind_rows(res), "01_feasibility_summary")
wt(bind_rows(per), "02_per_stratum_counts")
wt(bind_rows(cls), "03_class_sizes")
writeLines(capture.output(sessionInfo()), file.path(dirname(OUT), "sessionInfo.txt"))
cat("done\n")
