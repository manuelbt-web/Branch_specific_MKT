#!/usr/bin/env Rscript
# =============================================================================
# point7_stratified_v2.R — reviewer point 7, stratified comparison (v2)
# =============================================================================
# Spec: outputs/reviewer_response/point7_mating_system_matched/prompt_obtain_tables.md
# Feasibility: outputs/reviewer_response/point7_mating_system_matched/feasibility/report_feasibility.md
# User decisions (2026-11-15):
#   - stratification: 5 x 5 x 5 main, 4 x 4 x 4 sensitivity (quantiles of the
#     pooled genes of both groups)
#   - variant "PDt": P x D x t on genes with a CODEML branch length (4 methods);
#     variant "PD": P x D on ALL analysable 2sp genes (2sp MKT, 2sp impMKT),
#     complementary, does NOT control t
#   - matched sampling WITH replacement, R = 1000 draws
#   - no extra permutation test
#   - new outputs only, in outputs/reviewer_response/point7_mating_system_matched/stratified_v2/ (the 2026-11-08
#     results in outputs/point7_pooled/ are read, never written)
#   - raw p-values kept; Holm across methods, family defined explicitly
#     (column holm_family)
# Groups: selfers = Ae. tauschii + T. urartu; outcrossers = Ae. speltoides + Ae. mutica.
# Genes: ANALYZABLE in Files S7–S14 (same loader as point7_pooled_555.R).
# Candidate: DoS > 0 and submitted Fisher p < 0.05 (nominal).
# P = P_N + P_S; D = D_N + D_S; t = focal branch (BS), focal + outgroup (2sp).
#
# Analysis 1 (matched sampling): in every stratum with both groups, draw as
#   many outcrosser genes as selfer genes, with replacement; selfer genes in
#   strata without outcrossers are excluded. Per draw: number and proportion
#   of candidates, median and mean DoS. Reported: selfer observed value,
#   median and 2.5–97.5 % of the draws, difference (draw − selfer) with the
#   same quantiles, fraction of draws with outcrosser >, =, < selfer.
#   The empirical intervals describe the variability of the matched draws;
#   they are NOT confidence intervals and carry no p-value.
# Analysis 2 (stratified tests, no resampling), genes of the strata with both groups:
#   - candidates: exact conditional CMH test (stats::mantelhaen.test,
#     exact = TRUE): conditional MLE of the common OR, exact 95 % CI,
#     two-sided p. OR > 1 = higher odds of being a candidate in outcrossers.
#     OR = Inf when no selfer candidate in the informative strata (flagged);
#     "not estimable" when no stratum is informative.
#   - DoS: van Elteren test = Wilcoxon rank-sum stratified by stratum
#     (coin::wilcox_test(DoS ~ group | stratum), asymptotic), two-sided.
#     Z > 0 = outcrossers rank higher (sign checked against the medians).
# Unstratified reference (same gene sets, no strata): Fisher exact test on
#   candidates (2 x 2), Wilcoxon rank-sum test on DoS.
# Holm family = the methods of one variant × one stratification × one test
#   (4 methods for PDt, 2 for PD); the unstratified tests have their own
#   families, defined the same way per variant.
# Seed: SEED = 20261108 (same value as point7_pooled_555.R, read from
#   outputs/point7_pooled/sessionInfo.txt); set.seed(SEED) is called before
#   the draws of EACH analysis cell, so every cell is reproducible on its own.
#   The random stream is not the one of 2026-11-08 (which also drew selfer
#   bootstraps and raw analyses in between), so the outcrosser draws are
#   comparable, not identical; the deterministic quantities (selfer values,
#   strata, CMH, van Elteren) must be identical (checked in 09_consistency_checks).
# USAGE (from revision_G3/): Rscript scripts/analysis/point7_stratified_v2.R [R] [seed]
# OUTPUTS outputs/reviewer_response/point7_mating_system_matched/stratified_v2/{tables,figures}/, sessionInfo.txt
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr); library(ggplot2); library(coin)
})
source("scripts/analysis/matching_helpers.R")   # SUPP, LEVEL, MATING, load_t
args <- commandArgs(trailingOnly = TRUE)
R_DRAWS <- if (length(args) >= 1) as.integer(args[1]) else 1000L
SEED    <- if (length(args) >= 2) as.integer(args[2]) else 20261108L
OUT <- "outputs/reviewer_response/point7_mating_system_matched/stratified_v2"; TABLES <- file.path(OUT, "tables"); FIGS <- file.path(OUT, "figures")
OLD <- "outputs/point7_pooled/tables"   # 2026-11-08, read only
stopifnot(normalizePath(OUT, mustWork = FALSE) != normalizePath("outputs/point7_pooled", mustWork = FALSE))
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE); dir.create(FIGS, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, n) write_tsv(x, file.path(TABLES, paste0(n, ".tsv")), na = "NA")
TESTS_ALL <- c("2sp MKT", "2sp impMKT", "BS old MKT", "BS old impMKT")
LABEL <- c("2sp MKT" = "2sp MKT", "2sp impMKT" = "2sp impMKT", "BS old MKT" = "BS MKT", "BS old impMKT" = "BS impMKT")
VARIANTS <- list(
  PDt = list(label = "P x D x t (genes with t)", vars = c("info_P", "info_D", "info_T"), need_t = TRUE,  tests = TESTS_ALL),
  PD  = list(label = "P x D (all 2sp genes, t not controlled)", vars = c("info_P", "info_D"), need_t = FALSE, tests = TESTS_ALL[1:2]))
# tertiles (3) added 2026-11-15 as a second sensitivity (user question); 5 and 4 unchanged
# (set.seed per cell, so adding a grid does not change the draws of the other cells)
GRIDS <- c(main = 5L, sensitivity = 4L, sensitivity_tertiles = 3L)

# -----------------------------------------------------------------------------
# Data — identical to point7_pooled_555.R::load_sp
# -----------------------------------------------------------------------------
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
stopifnot(!anyNA(dat$candidate), !anyNA(dat$DoS), !anyDuplicated(dat[c("test", "species", "gene_id")]))

# -----------------------------------------------------------------------------
# Strata (quantiles of the pooled genes; same cut() call as classify())
# -----------------------------------------------------------------------------
stratify <- function(d, q, vars) {
  brk <- lapply(setNames(vars, vars), function(v) unique(quantile(d[[v]], seq(0, 1, length.out = q + 1))))
  d$stratum <- do.call(paste, c(lapply(vars, function(v) cut(d[[v]], brk[[v]], include.lowest = TRUE, labels = FALSE)), sep = "_"))
  k <- d %>% count(stratum, group) %>% pivot_wider(names_from = group, values_from = n, values_fill = 0) %>%
    rename(n_selfer = selfing, n_outcrosser = outcrossing)
  common <- k$stratum[k$n_selfer > 0 & k$n_outcrosser > 0]
  n_cls <- vapply(brk, function(b) length(b) - 1L, integer(1))
  list(d = d, common = common, counts = k, n_classes = paste(n_cls, collapse = " x "), n_grid = prod(n_cls))
}

# -----------------------------------------------------------------------------
# Analysis 1 — matched sampling
# -----------------------------------------------------------------------------
# n_unique_genes (added 2026-11-15, no random call): distinct genes in a draw; selfers are
# not resampled, so their value is the number of selfer genes kept
IND <- c("n_candidates", "prop_candidates", "median_DoS", "mean_DoS", "n_unique_genes")
ind_fun <- function(cand, dos, ids) c(n_candidates = sum(cand), prop_candidates = mean(cand), median_DoS = median(dos),
                                      mean_DoS = mean(dos), n_unique_genes = length(unique(ids)))
matched <- function(s, o) {
  set.seed(SEED)
  op <- split(seq_len(nrow(o)), o$stratum); need <- table(s$stratum)
  draws <- matrix(NA_real_, R_DRAWS, length(IND), dimnames = list(NULL, IND)); dos_pool <- vector("list", R_DRAWS)
  for (r in seq_len(R_DRAWS)) {
    io <- unlist(lapply(names(need), function(c) { p <- op[[c]]; p[sample.int(length(p), need[[c]], replace = TRUE)] }), use.names = FALSE)
    draws[r, ] <- ind_fun(o$candidate[io], o$DoS[io], io); dos_pool[[r]] <- o$DoS[io]
  }
  sv <- ind_fun(s$candidate, s$DoS, seq_len(nrow(s)))
  res <- map_dfr(IND, function(i) { x <- draws[, i]; dx <- x - sv[[i]]
    tibble(indicator = i, selfer_observed = sv[[i]], outcrosser_matched_median = median(x),
           outcrosser_matched_q025 = unname(quantile(x, 0.025)), outcrosser_matched_q975 = unname(quantile(x, 0.975)),
           diff_median = median(dx), diff_q025 = unname(quantile(dx, 0.025)), diff_q975 = unname(quantile(dx, 0.975)),
           frac_draws_outc_gt_self = mean(x > sv[[i]]), frac_draws_outc_eq_self = mean(x == sv[[i]]),
           frac_draws_outc_lt_self = mean(x < sv[[i]])) })
  list(res = res, dos_matched = unlist(dos_pool, use.names = FALSE))
}

# -----------------------------------------------------------------------------
# Analysis 2 — stratified tests
# -----------------------------------------------------------------------------
cmh_exact <- function(x) {
  tb <- table(factor(x$group, levels = c("outcrossing", "selfing")), factor(x$candidate, levels = c(TRUE, FALSE)), x$stratum)
  inf <- apply(tb, 3, function(m) { cm <- sum(m[, 1]); all(rowSums(m) > 0) && cm > 0 && cm < sum(m) })
  base <- tibble(n_strata_informative = sum(inf),
                 n_cand_outc_informative = sum(tb[1, 1, inf]), n_cand_self_informative = sum(tb[2, 1, inf]))
  r <- tryCatch(mantelhaen.test(tb[, , inf, drop = FALSE], exact = TRUE), error = function(e) NULL)
  if (is.null(r) || sum(inf) == 0)
    return(bind_cols(base, tibble(OR = NA_real_, OR_ci_low = NA_real_, OR_ci_high = NA_real_, p = NA_real_,
                                  OR_flag = "not estimable (no informative stratum)")))
  # uninformative strata have no effect on the conditional exact test (degenerate hypergeometric)
  flag <- if (is.infinite(r$estimate)) "infinite: no selfer candidate in the informative strata"
          else if (r$estimate == 0) "zero: no outcrosser candidate in the informative strata" else "finite"
  bind_cols(base, tibble(OR = unname(r$estimate), OR_ci_low = r$conf.int[1], OR_ci_high = r$conf.int[2], p = r$p.value, OR_flag = flag))
}
van_elteren <- function(x) {
  xd <- x %>% mutate(g = factor(group, levels = c("outcrossing", "selfing")), stratum = factor(stratum))
  ve <- wilcox_test(DoS ~ g | stratum, data = xd, distribution = "asymptotic")
  tibble(n_strata_informative = n_distinct(x$stratum), Z = unname(statistic(ve)), p = pvalue(ve)[1])
}

# -----------------------------------------------------------------------------
# Run
# -----------------------------------------------------------------------------
gene_sets <- list(); diag <- list(); per_stratum <- list(); m1 <- list(); t2 <- list(); unst <- list(); qdos <- list(); ecdf_d <- list()
QP <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
qrow <- function(x, set) tibble(set = set, n = length(x), mean = mean(x), !!!setNames(as.list(quantile(x, QP, names = FALSE)), paste0("q", QP * 100)))
for (vn in names(VARIANTS)) { V <- VARIANTS[[vn]]
  for (tn in V$tests) {
    d0 <- dat %>% filter(test == tn)
    if (V$need_t) d0 <- d0 %>% filter(!is.na(info_T))
    s0 <- d0 %>% filter(group == "selfing"); o0 <- d0 %>% filter(group == "outcrossing")
    gene_sets[[length(gene_sets) + 1]] <- d0 %>% count(group, species, name = "n_genes") %>%
      left_join(d0 %>% group_by(species) %>% summarise(n_candidates = sum(candidate), .groups = "drop"), by = "species") %>%
      mutate(variant = vn, test = tn, .before = 1)
    # unstratified reference on the same gene set
    ft <- fisher.test(matrix(c(sum(o0$candidate), sum(!o0$candidate), sum(s0$candidate), sum(!s0$candidate)), 2, byrow = TRUE))
    wx <- wilcox.test(o0$DoS, s0$DoS)
    unst[[length(unst) + 1]] <- tibble(variant = vn, test = tn, n_selfer = nrow(s0), n_outcrosser = nrow(o0),
      n_cand_selfer = sum(s0$candidate), n_cand_outcrosser = sum(o0$candidate),
      prop_cand_selfer = mean(s0$candidate), prop_cand_outcrosser = mean(o0$candidate),
      fisher_OR = unname(ft$estimate), fisher_OR_ci_low = ft$conf.int[1], fisher_OR_ci_high = ft$conf.int[2], fisher_p = ft$p.value,
      median_DoS_selfer = median(s0$DoS), median_DoS_outcrosser = median(o0$DoS),
      diff_median_DoS = median(o0$DoS) - median(s0$DoS), wilcoxon_W = unname(wx$statistic), wilcoxon_p = wx$p.value)
    for (gn in names(GRIDS)) { q <- GRIDS[[gn]]
      key <- tibble(variant = vn, test = tn, grid = paste(rep(q, length(V$vars)), collapse = "x"), role = gn)
      st <- stratify(d0, q, V$vars)
      s <- st$d %>% filter(group == "selfing", stratum %in% st$common)
      o <- st$d %>% filter(group == "outcrossing", stratum %in% st$common)
      k <- st$counts %>% filter(stratum %in% st$common)
      # "non-empty" = both groups present (= common); "empty" = the rest of the grid, split by cause
      diag[[length(diag) + 1]] <- bind_cols(key, tibble(n_classes = st$n_classes, n_strata_occupied = nrow(st$counts),
        n_strata_common = length(st$common), n_strata_grid = st$n_grid, n_strata_empty = st$n_grid - length(st$common),
        n_empty_no_selfer_only = sum(st$counts$n_selfer == 0 & st$counts$n_outcrosser > 0),
        n_empty_no_outcrosser_only = sum(st$counts$n_selfer > 0 & st$counts$n_outcrosser == 0),
        n_empty_no_gene = st$n_grid - nrow(st$counts),
        n_selfer_total = nrow(s0), n_outcrosser_total = nrow(o0),
        n_selfer_kept = nrow(s), n_outcrosser_kept = nrow(o),
        n_selfer_excluded = nrow(s0) - nrow(s), n_outcrosser_excluded = nrow(o0) - nrow(o),
        n_cand_selfer_kept = sum(s$candidate), n_cand_outcrosser_kept = sum(o$candidate),
        n_strata_outc_lt_self = sum(k$n_outcrosser < k$n_selfer),
        n_selfer_in_strata_outc_lt_self = sum(k$n_selfer[k$n_outcrosser < k$n_selfer])))
      per_stratum[[length(per_stratum) + 1]] <- bind_cols(key, st$d %>% group_by(stratum) %>%
        summarise(n_selfer = sum(group == "selfing"), n_outcrosser = sum(group == "outcrossing"),
                  cand_selfer = sum(candidate & group == "selfing"), cand_outcrosser = sum(candidate & group == "outcrossing"),
                  .groups = "drop") %>% mutate(common = stratum %in% st$common))
      mm <- matched(s, o)
      m1[[length(m1) + 1]] <- bind_cols(key, n_selfer = nrow(s), n_outcrosser_pool = nrow(o), mm$res)
      x <- bind_rows(s, o)
      t2[[length(t2) + 1]] <- bind_cols(key, n_selfer = nrow(s), n_outcrosser = nrow(o),
        n_cand_selfer = sum(s$candidate), n_cand_outcrosser = sum(o$candidate),
        prop_cand_selfer = mean(s$candidate), prop_cand_outcrosser = mean(o$candidate),
        cmh_exact(x) %>% rename_with(~ paste0("cmh_", .x)),
        median_DoS_selfer = median(s$DoS), median_DoS_outcrosser = median(o$DoS),
        median_DoS_outcrosser_matched = median(mm$dos_matched),
        van_elteren(x) %>% rename_with(~ paste0("ve_", .x)))
      qdos[[length(qdos) + 1]] <- bind_cols(key, bind_rows(
        qrow(s$DoS, "selfers (common strata)"), qrow(o$DoS, "outcrossers (common strata, unweighted)"),
        qrow(mm$dos_matched, sprintf("outcrossers matched (pooled %d draws)", R_DRAWS)),
        qrow(o0$DoS, "outcrossers (all genes of the set, unstratified)")))
      pr <- seq(0, 1, 0.005)
      ecdf_d[[length(ecdf_d) + 1]] <- bind_cols(key, bind_rows(
        tibble(set = "Selfers", p = pr, DoS = quantile(s$DoS, pr, names = FALSE)),
        tibble(set = "Outcrossers, matched", p = pr, DoS = quantile(mm$dos_matched, pr, names = FALSE)),
        tibble(set = "Outcrossers, unstratified", p = pr, DoS = quantile(o0$DoS, pr, names = FALSE))))
      cat(vn, tn, key$grid, "done\n")
    }
  }
}
gene_sets <- bind_rows(gene_sets); diag <- bind_rows(diag); per_stratum <- bind_rows(per_stratum)
m1 <- bind_rows(m1); qdos <- bind_rows(qdos); ecdf_d <- bind_rows(ecdf_d)

# Holm: family = methods of one variant × stratification × test
fam <- function(vn, grid, what) sprintf("%s | %s | %s | %d methods: %s", vn, grid, what,
                                       length(VARIANTS[[vn]]$tests), paste(LABEL[VARIANTS[[vn]]$tests], collapse = ", "))
t2 <- bind_rows(t2) %>% group_by(variant, grid) %>%
  mutate(cmh_holm_family = fam(variant[1], grid[1], "CMH exact, candidates"), cmh_p_holm = p.adjust(cmh_p, "holm"),
         ve_holm_family = fam(variant[1], grid[1], "van Elteren, DoS"), ve_p_holm = p.adjust(ve_p, "holm")) %>% ungroup() %>%
  mutate(ve_direction = if_else(ve_Z > 0, "outcrossers higher", "selfers higher"),
         ve_sign_consistent_with_medians = sign(ve_Z) == sign(median_DoS_outcrosser - median_DoS_selfer))
unst <- bind_rows(unst) %>% group_by(variant) %>%
  mutate(holm_family = fam(variant[1], "unstratified", "Fisher / Wilcoxon, separately"),
         fisher_p_holm = p.adjust(fisher_p, "holm"), wilcoxon_p_holm = p.adjust(wilcoxon_p, "holm")) %>% ungroup()

wt(gene_sets, "00_gene_sets"); wt(diag, "01_strata_diagnostics"); wt(per_stratum, "02_per_stratum_counts")
wt(m1, "03_matched_sampling"); wt(t2, "04_stratified_tests"); wt(unst, "05_unstratified_tests"); wt(qdos, "06_DoS_quantiles")

# -----------------------------------------------------------------------------
# Formatted summary tables (spec § 8)
# -----------------------------------------------------------------------------
f3 <- function(x) formatC(x, format = "f", digits = 3); f1 <- function(x) formatC(100 * x, format = "f", digits = 1)
# p < 1e-15: coin's asymptotic p (1 - pnorm) underflows to 0 for |Z| > ~8.1; shown as "< 1e-15", raw value kept in 04_*.tsv
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-15, "< 1e-15", ifelse(p < 1e-4, formatC(p, format = "e", digits = 1), formatC(p, format = "g", digits = 2))))
fOR <- function(or, lo, hi) ifelse(is.na(or), "not estimable", sprintf("%s [%s; %s]",
  ifelse(is.infinite(or), "Inf", formatC(or, format = "f", digits = 2)), formatC(lo, format = "f", digits = 2),
  ifelse(is.infinite(hi), "Inf", formatC(hi, format = "f", digits = 2))))
lab <- function(x) x %>% mutate(stratification = paste(VARIANTS_LABEL[variant], grid), method = LABEL[test])
VARIANTS_LABEL <- vapply(VARIANTS, `[[`, "", "label")
# --- Table 1: stratified tests, one row per method (layout requested 2026-11-15) ---
# "non-empty stratum" = both groups present; "empty" = 0 selfer and/or 0 outcrosser, split by cause
table1 <- t2 %>% lab() %>%
  left_join(diag %>% select(variant, test, grid, n_strata_grid, n_strata_common, n_strata_empty,
                            n_empty_no_selfer_only, n_empty_no_outcrosser_only, n_empty_no_gene), by = c("variant", "test", "grid")) %>%
  transmute(stratification, role, method,
            N_selfers_nonempty_strata = n_selfer, N_outcrossers_nonempty_strata = n_outcrosser,
            strata_nonempty = sprintf("%d / %d", n_strata_common, n_strata_grid),
            strata_empty = sprintf("%d (0 selfer: %d; 0 outcrosser: %d; no gene: %d)", n_strata_empty,
                                   n_empty_no_selfer_only, n_empty_no_outcrosser_only, n_empty_no_gene),
            candidates_selfers_outcrossers = sprintf("%d / %d", n_cand_selfer, n_cand_outcrosser),
            CMH_OR_95CI = paste0(fOR(cmh_OR, cmh_OR_ci_low, cmh_OR_ci_high), if_else(cmh_OR_flag == "finite", "", " (a)")),
            CMH_p = fp(cmh_p), CMH_p_holm = fp(cmh_p_holm), CMH_informative_strata = cmh_n_strata_informative,
            vanElteren_Z = formatC(ve_Z, format = "f", digits = 2), vanElteren_p = fp(ve_p), vanElteren_p_holm = fp(ve_p_holm),
            holm_families = paste(cmh_holm_family, ve_holm_family, sep = " || "))
# --- Table 2: matched bootstrap, symmetric selfers / outcrossers ---
# selfers are NOT resampled: their interval is written [=, =] on purpose
iv <- function(m, lo, hi, f) sprintf("%s [%s, %s]", f(m), f(lo), f(hi))
fi <- function(x) formatC(x, format = "f", digits = 0); fpc <- function(x) paste0(formatC(100 * x, format = "f", digits = 2), " %")
mw <- m1 %>% select(variant, test, grid, role, n_selfer, n_outcrosser_pool, indicator, selfer_observed,
                    outcrosser_matched_median, outcrosser_matched_q025, outcrosser_matched_q975, frac_draws_outc_gt_self) %>%
  pivot_wider(names_from = indicator, values_from = c(selfer_observed, outcrosser_matched_median, outcrosser_matched_q025,
                                                      outcrosser_matched_q975, frac_draws_outc_gt_self))
table2 <- mw %>% lab() %>%
  transmute(stratification, role, method,
            N_available_selfers = n_selfer, N_available_outcrossers = n_outcrosser_pool,
            N_unique_used_selfers = sprintf("%d [=, =]", n_selfer),
            N_unique_used_outcrossers = iv(outcrosser_matched_median_n_unique_genes, outcrosser_matched_q025_n_unique_genes, outcrosser_matched_q975_n_unique_genes, fi),
            median_DoS_selfers = sprintf("%s [=, =]", f3(selfer_observed_median_DoS)),
            median_DoS_outcrossers = iv(outcrosser_matched_median_median_DoS, outcrosser_matched_q025_median_DoS, outcrosser_matched_q975_median_DoS, f3),
            N_candidates_selfers = sprintf("%s [=, =]", fi(selfer_observed_n_candidates)),
            N_candidates_outcrossers = iv(outcrosser_matched_median_n_candidates, outcrosser_matched_q025_n_candidates, outcrosser_matched_q975_n_candidates, fi),
            pct_candidates_selfers = sprintf("%s [=, =]", fpc(selfer_observed_prop_candidates)),
            pct_candidates_outcrossers = iv(outcrosser_matched_median_prop_candidates, outcrosser_matched_q025_prop_candidates, outcrosser_matched_q975_prop_candidates, fpc),
            pct_draws_medianDoS_outc_gt_self = paste0(formatC(100 * frac_draws_outc_gt_self_median_DoS, format = "f", digits = 1), " %"),
            pct_draws_Ncand_outc_gt_self = paste0(formatC(100 * frac_draws_outc_gt_self_n_candidates, format = "f", digits = 1), " %"))
table_unst <- unst %>% mutate(stratification = paste(VARIANTS_LABEL[variant], "unstratified"), method = LABEL[test]) %>%
  transmute(stratification, method, n_selfer, n_outcrosser,
            candidates_selfer = sprintf("%d (%s %%)", n_cand_selfer, f1(prop_cand_selfer)),
            candidates_outcrosser = sprintf("%d (%s %%)", n_cand_outcrosser, f1(prop_cand_outcrosser)),
            Fisher_OR_95CI = fOR(fisher_OR, fisher_OR_ci_low, fisher_OR_ci_high), Fisher_p = fp(fisher_p), Fisher_p_holm = fp(fisher_p_holm),
            median_DoS_selfer = f3(median_DoS_selfer), median_DoS_outcrosser = f3(median_DoS_outcrosser), diff_median_DoS = f3(diff_median_DoS),
            Wilcoxon_p = fp(wilcoxon_p), Wilcoxon_p_holm = fp(wilcoxon_p_holm), holm_family)
wt(table1, "table1_stratified_tests"); wt(table2, "table2_matched_bootstrap"); wt(table_unst, "table3_unstratified_reference")

# -----------------------------------------------------------------------------
# Consistency checks against the 2026-11-08 results (read only)
# -----------------------------------------------------------------------------
chk <- list(); add <- function(check, ok, detail) chk[[length(chk) + 1]] <<- tibble(check = check, pass = ok, detail = detail)
old_sets <- read_tsv(file.path(OLD, "00_gene_sets.tsv"), show_col_types = FALSE)
new_sets <- dat %>% group_by(test, species) %>% summarise(n_analysable = n(), n_with_t = sum(!is.na(info_T)),
                                                         n_positive_with_t = sum(candidate & !is.na(info_T)), .groups = "drop")
cmp <- inner_join(old_sets, new_sets, by = c("test", "species"), suffix = c("_old", "_new"))
add("gene counts per test x species (analysable, with t, candidates with t) = 2026-11-08", nrow(cmp) == 16 &&
      all(cmp$n_analysable_old == cmp$n_analysable_new, cmp$n_with_t_old == cmp$n_with_t_new, cmp$n_positive_with_t_old == cmp$n_positive_with_t_new),
    sprintf("%d / 16 rows identical", sum(cmp$n_analysable_old == cmp$n_analysable_new & cmp$n_with_t_old == cmp$n_with_t_new & cmp$n_positive_with_t_old == cmp$n_positive_with_t_new)))
old_str <- read_tsv(file.path(OLD, "01_strata.tsv"), show_col_types = FALSE) %>% filter(mode == "all genes")
d5 <- diag %>% filter(variant == "PDt", grid == "5x5x5") %>% inner_join(old_str, by = "test")
add("PDt 5x5x5: selfer genes kept = 2026-11-08 (before - dropped)", all(d5$n_selfer_kept == d5$n_selfer_genes_before - d5$n_selfer_genes_dropped_no_outcrosser),
    paste(sprintf("%s %d/%d", LABEL[d5$test], d5$n_selfer_kept, d5$n_selfer_genes_before - d5$n_selfer_genes_dropped_no_outcrosser), collapse = "; "))
add("PDt 5x5x5: strata with outcrossers < selfers = 2026-11-08", all(d5$n_strata_outc_lt_self == d5$n_strata_outcrossers_lt_selfers),
    paste(sprintf("%s %d/%d", LABEL[d5$test], d5$n_strata_outc_lt_self, d5$n_strata_outcrossers_lt_selfers), collapse = "; "))
old_sum <- read_tsv(file.path(OLD, "02_summary_selfers_vs_outcrossers.tsv"), show_col_types = FALSE) %>%
  filter(analysis == "matched_555", mode == "all genes", statistic %in% c("frac_positive", "mean_DoS", "median_DoS")) %>%
  mutate(indicator = recode(statistic, frac_positive = "prop_candidates"))
mc <- m1 %>% filter(variant == "PDt", grid == "5x5x5") %>% inner_join(old_sum, by = c("test", "indicator"))
add("PDt 5x5x5: selfer observed values (prop. candidates, mean & median DoS) identical to 2026-11-08",
    nrow(mc) == 12 && all(abs(mc$selfer_observed - mc$selfer_value) < 1e-12), sprintf("max |diff| = %.2g", max(abs(mc$selfer_observed - mc$selfer_value))))
add("PDt 5x5x5: outcrosser matched median within the 2026-11-08 2.5-97.5 % interval (different random stream, same seed value)",
    all(mc$outcrosser_matched_median >= mc$outcrosser_q025 & mc$outcrosser_matched_median <= mc$outcrosser_q975),
    paste(sprintf("%s %s %.4f vs %.4f", LABEL[mc$test], mc$indicator, mc$outcrosser_matched_median, mc$outcrosser_median), collapse = "; "))
old_t <- read_tsv(file.path(OLD, "05_stratified_tests.tsv"), show_col_types = FALSE) %>% filter(mode == "all genes")
o_cmh <- old_t %>% filter(statistic == "frac_positive", method == "CMH exact") %>% select(test, OR_old = effect, p_old = p, ph_old = p_holm)
o_ve  <- old_t %>% filter(statistic == "DoS", method == "van Elteren") %>% select(test, Z_old = effect, pv_old = p, pvh_old = p_holm)
tc <- t2 %>% filter(variant == "PDt", grid == "5x5x5") %>% inner_join(o_cmh, by = "test") %>% inner_join(o_ve, by = "test")
same <- function(a, b) (is.infinite(a) & is.infinite(b)) | abs(a - b) <= 1e-9 * pmax(1, abs(b))
add("PDt 5x5x5: CMH exact OR, raw p and Holm p identical to 2026-11-08",
    nrow(tc) == 4 && all(same(tc$cmh_OR, tc$OR_old), same(tc$cmh_p, tc$p_old), same(tc$cmh_p_holm, tc$ph_old)),
    paste(sprintf("%s OR %.3f/%.3f p %.4g/%.4g", LABEL[tc$test], tc$cmh_OR, tc$OR_old, tc$cmh_p, tc$p_old), collapse = "; "))
add("PDt 5x5x5: van Elteren Z, raw p and Holm p identical to 2026-11-08",
    nrow(tc) == 4 && all(same(tc$ve_Z, tc$Z_old), same(tc$ve_p, tc$pv_old), same(tc$ve_p_holm, tc$pvh_old)),
    paste(sprintf("%s Z %.3f/%.3f", LABEL[tc$test], tc$ve_Z, tc$Z_old), collapse = "; "))
add("van Elteren sign agrees with the sign of the median DoS difference (all cells)", all(t2$ve_sign_consistent_with_medians),
    sprintf("%d / %d cells", sum(t2$ve_sign_consistent_with_medians), nrow(t2)))
add("Holm p >= raw p (all cells)", all(t2$cmh_p_holm >= t2$cmh_p - 1e-15 | is.na(t2$cmh_p), t2$ve_p_holm >= t2$ve_p - 1e-15), "")
add("matched draws: n_candidates / n_selfer = prop_candidates", all(abs(m1$outcrosser_matched_median[m1$indicator == "n_candidates"] /
      m1$n_selfer[m1$indicator == "n_candidates"] - m1$outcrosser_matched_median[m1$indicator == "prop_candidates"]) < 1e-12), "")
add("feasibility table (2026-11-15) reproduced: selfer and outcrosser genes kept",
    { fz <- read_tsv("outputs/reviewer_response/point7_mating_system_matched/feasibility/tables/01_feasibility_summary.tsv", show_col_types = FALSE) %>%
        mutate(variant = if_else(grepl("with t", variant), "PDt", "PD")) %>% filter(q %in% c(3, 4, 5))
      j <- diag %>% mutate(q = as.integer(substr(grid, 1, 1))) %>% inner_join(fz, by = c("variant", "test", "q"), suffix = c("", "_f"))
      nrow(j) == nrow(diag) && all(j$n_selfer_kept == j$n_selfer_kept_f, j$n_outcrosser_kept == j$n_outcrosser_kept_f) },
    sprintf("%d cells", nrow(diag)))
chk <- bind_rows(chk); wt(chk, "09_consistency_checks")

# -----------------------------------------------------------------------------
# Figures
# -----------------------------------------------------------------------------
PAL <- c("Selfers" = "#eb6834", "Outcrossers, matched" = "#2a78d6", "Outcrossers, unstratified" = "#898781")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = INK), axis.text = element_text(colour = INK2),
        legend.position = "top", plot.title = element_text(face = "bold", colour = INK),
        plot.subtitle = element_text(colour = INK2, size = 7), plot.background = element_rect(fill = "white", colour = NA))
save2 <- function(p, n, w, h) { ggsave(file.path(FIGS, paste0(n, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIGS, paste0(n, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
strat_lab <- function(v, g) paste0(v, " ", g)
# DoS distributions (quantile functions drawn as ECDF), one figure per variant
for (vn in names(VARIANTS)) {
  e <- ecdf_d %>% filter(variant == vn) %>% mutate(method = factor(LABEL[test], levels = LABEL), grid = factor(grid, levels = unique(grid)),
                                                    set = factor(set, levels = names(PAL)))
  p <- ggplot(e, aes(DoS, p, colour = set, linetype = set)) +
    geom_vline(xintercept = 0, colour = GRID, linewidth = 0.4) + geom_step(linewidth = 0.6, direction = "vh") +
    facet_grid(grid ~ method) + coord_cartesian(xlim = c(-0.6, 0.6)) +
    scale_colour_manual(values = PAL) + scale_linetype_manual(values = c("solid", "solid", "22")) +
    labs(title = paste("Point 7 - DoS distribution:", VARIANTS[[vn]]$label),
         subtitle = sprintf("Cumulative distribution. Matched outcrossers = %d draws pooled (k outcrossers per k selfers, per stratum, with replacement). Unstratified = all outcrosser genes of the set.", R_DRAWS),
         x = "DoS", y = "cumulative proportion of genes", colour = NULL, linetype = NULL) + th
  save2(p, paste0("fig_point7v2_DoS_distribution_", vn), if (vn == "PDt") 10 else 6, 5)
}
# dot + interval: selfer observed, matched outcrossers, unstratified outcrossers
ref <- unst %>% transmute(variant, test, prop_candidates = prop_cand_outcrosser, median_DoS = median_DoS_outcrosser) %>%
  pivot_longer(c(prop_candidates, median_DoS), names_to = "indicator", values_to = "unstrat")
fd <- m1 %>% filter(indicator %in% c("prop_candidates", "median_DoS")) %>% left_join(ref, by = c("variant", "test", "indicator")) %>%
  mutate(strat = factor(strat_lab(variant, grid), levels = c("PDt 5x5x5", "PDt 4x4x4", "PDt 3x3x3", "PD 5x5", "PD 4x4", "PD 3x3")),
         y = as.numeric(factor(LABEL[test], levels = rev(LABEL))),
         ind = factor(recode(indicator, prop_candidates = "Proportion of candidate genes (DoS > 0, Fisher p < 0.05)", median_DoS = "Median DoS"),
                      levels = c("Proportion of candidate genes (DoS > 0, Fisher p < 0.05)", "Median DoS")))
p <- ggplot(fd) +
  geom_segment(aes(x = outcrosser_matched_q025, xend = outcrosser_matched_q975, y = y + 0.18, yend = y + 0.18, colour = "Outcrossers, matched"), linewidth = 0.6) +
  geom_point(aes(outcrosser_matched_median, y + 0.18, colour = "Outcrossers, matched"), size = 2.2) +
  geom_point(aes(unstrat, y, colour = "Outcrossers, unstratified"), size = 2.2, shape = 1) +
  geom_point(aes(selfer_observed, y - 0.18, colour = "Selfers"), size = 2.6, shape = 18) +
  facet_grid(strat ~ ind, scales = "free", space = "free_y") +
  scale_y_continuous(breaks = seq_along(LABEL), labels = rev(LABEL)) + scale_colour_manual(values = PAL, breaks = names(PAL)) +
  labs(title = "Point 7 - selfers vs stratum-matched outcrossers",
       subtitle = sprintf("Selfers: observed. Matched outcrossers: median and 2.5-97.5 %% of %d draws (empirical, not a CI). Open circle: unstratified outcrossers, same gene set.", R_DRAWS),
       x = NULL, y = NULL, colour = NULL) + th + theme(panel.grid.major.y = element_blank())
save2(p, "fig_point7v2_matched_summary", 10, 9.5)

writeLines(c(sprintf("R_DRAWS=%d SEED=%d (set before each analysis cell)", R_DRAWS, SEED), capture.output(sessionInfo())),
           file.path(OUT, "sessionInfo.txt"))
cat("checks passed:", sum(chk$pass), "/", nrow(chk), "\n")
