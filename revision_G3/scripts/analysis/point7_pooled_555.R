#!/usr/bin/env Rscript
# =============================================================================
# point7_pooled_555.R — pooled selfers vs pooled outcrossers, 5 × 5 × 5 strata
# (reviewer point 7, V22; replaces point7_matching.R and point7_merged.R)
# =============================================================================
# Spec: outputs/reviewer_response/point7_mating_system_matched/prompt_point7.md
# User decisions (2026-11-08):
#   - groups: selfers = all genes of Ae. tauschii + T. urartu (one pool);
#     outcrossers = all genes of Ae. speltoides + Ae. mutica (one pool)
#   - tests: 2sp MKT, 2sp impMKT (Files S11–S14), BS old MKT, BS old impMKT
#     (Files S7–S10, submitted integer counts, submitted Fisher p-values)
#   - matching variables: info_P = P_N + P_S; info_D = D_N + D_S (integers as
#     in the submitted tables); info_T = branch length t, focal + outgroup for
#     2sp (two-species divergence is counted focal vs outgroup), focal branch
#     for BS (CODEML branch model, shortlist_S_per_gene_branch_lengths.tsv)
#   - only genes with a CODEML t enter the 5 × 5 × 5 analyses
#   - modes: all genes; testable genes only (Fisher p < 0.05 attainable with
#     DoS > 0 given the margins, point 1 definition)
# Analyses (each test × mode):
#   raw_all     all analysable genes, no matching (as in the manuscript)
#   raw_t       genes with t, no matching (same gene set as matched_555)
#   matched_555 quintiles of info_P, info_D, info_T on the pooled genes
#               (5 × 5 × 5 = 125 strata); in every stratum, draw as many
#               outcrosser genes as there are selfer genes, WITH replacement;
#               R = 1000 draws. Selfer genes in strata without any outcrosser
#               are dropped from both sides (counted in 01_strata.tsv).
#   For every analysis: selfer value = observed; outcrosser = median and 95 %
#   interval of the R draws (raw: plain bootstrap of the outcrosser pool);
#   frac_draws_outcrosser_gt/lt_selfer. Selfer 95 % interval = bootstrap of
#   selfer genes (stratified for matched_555), given for information only.
#   power       (option a) R_POWER replicates: N selfer genes drawn without
#               replacement from the matched set, then N matched outcrossers
#               with the same strata composition (without replacement when the
#               stratum is large enough, otherwise with replacement, counted —
#               duplicates would inflate the tests); per replicate: Fisher
#               exact test on positive (and testable) counts, Wilcoxon test on
#               DoS, sign of the α_TG difference. Power = fraction of
#               replicates with p < 0.05 and outcrosser > selfer.
#               N = 100, 200 and the smallest single-species selfer count.
# Statistics: frac_testable (all-genes mode), frac_positive (DoS > 0 and
#   p < 0.05, submitted test), alpha_TG (1 − NI_TG, Stoletzki & Eyre-Walker
#   2011), mean_DoS, median_DoS.
# Stratified tests on the matched genes (user, 2026-11-08), selfers vs
#   outcrossers within the 5 × 5 × 5 strata (strata with selfers, >= 2 genes):
#   - frac_positive, frac_testable: exact Cochran–Mantel–Haenszel test
#     (mantelhaen.test, exact = TRUE); OR > 1 = outcrossers higher
#   - DoS: van Elteren test = Wilcoxon stratified by stratum
#     (coin::wilcox_test(DoS ~ group | stratum), asymptotic); Z > 0 =
#     outcrossers higher
#   - alpha_TG, mean_DoS, median_DoS: bootstrap p = (number of draws with
#     outcrosser <= selfer + 1) / (R + 1) (selfer value treated as fixed)
#   - Holm correction across the 4 tests, separately for each mode,
#     statistic and method
#   Two-sided p for CMH and van Elteren.
# USAGE (from revision_G3/): Rscript scripts/analysis/point7_pooled_555.R [R] [seed] [R_power]
# OUTPUTS outputs/point7_pooled/{tables,figures}/
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr); library(ggplot2); library(coin)
})
source("scripts/analysis/matching_helpers.R")   # SUPP, LEVEL, MATING, testable, alpha_tg, classify, load_t
args <- commandArgs(trailingOnly = TRUE)
R_DRAWS <- if (length(args) >= 1) as.integer(args[1]) else 1000L
SEED    <- if (length(args) >= 2) as.integer(args[2]) else 20261108L
R_POWER <- if (length(args) >= 3) as.integer(args[3]) else 1000L
set.seed(SEED)
OUT <- "outputs/point7_pooled"; TABLES <- file.path(OUT, "tables"); FIGS <- file.path(OUT, "figures")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE); dir.create(FIGS, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, n) write_tsv(x, file.path(TABLES, paste0(n, ".tsv")), na = "NA")
TESTS <- c("2sp MKT", "2sp impMKT", "BS old MKT", "BS old impMKT")
MODES <- c("all genes", "testable genes only")
VARS  <- c("info_P", "info_D", "info_T")

# -----------------------------------------------------------------------------
# Data: submitted per-gene tables + CODEML branch lengths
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
    mutate(species = sp, group = MATING[sp], positive = DoS > 0 & pval < LEVEL,
           info_P = Pn + Ps, info_D = Dn + Ds, info_T = t)
}
dat <- map_dfr(names(MATING), load_sp)
# the Fisher test and the testability check need integer counts (user: BS old = submitted integers)
stopifnot(with(dat, all(c(Pn, Ps, Dn, Ds) == round(c(Pn, Ps, Dn, Ds)))))
dat <- dat %>% mutate(testable = testable(Pn, Ps, Dn, Ds))

gene_sets <- dat %>% group_by(test, group, species) %>%
  summarise(n_analysable = n(), n_with_t = sum(!is.na(info_T)), frac_with_t = n_with_t / n_analysable,
            n_positive = sum(positive, na.rm = TRUE), n_positive_with_t = sum(positive & !is.na(info_T), na.rm = TRUE),
            n_testable = sum(testable), n_testable_with_t = sum(testable & !is.na(info_T)),
            n_NA_pvalue = sum(is.na(pval)), n_NA_DoS = sum(is.na(DoS)), .groups = "drop")
wt(gene_sets, "00_gene_sets")

# -----------------------------------------------------------------------------
# Statistics and resampling
# -----------------------------------------------------------------------------
STATS <- c("frac_testable", "frac_positive", "alpha_TG", "mean_DoS", "median_DoS")
stats_fun <- function(x) c(frac_testable = mean(x$testable), frac_positive = mean(x$positive, na.rm = TRUE),
                           alpha_TG = alpha_tg(x$Pn, x$Ps, x$Dn, x$Ds), mean_DoS = mean(x$DoS, na.rm = TRUE),
                           median_DoS = median(x$DoS, na.rm = TRUE))
bal_fun <- function(x) c(median_info_P = median(x$info_P), median_info_D = median(x$info_D), median_info_T = median(x$info_T),
                         mean_info_P = mean(x$info_P), mean_info_D = mean(x$info_D), mean_info_T = mean(x$info_T))
# sample k indices from pool with replacement (safe when length(pool) == 1)
draw <- function(pool, k, replace = TRUE) pool[sample.int(length(pool), k, replace = replace)]

summarise_draws <- function(sv, OD, SD, keep) {
  map_dfr(keep, function(st) {
    od <- OD[, st]; sd <- SD[, st]
    tibble(statistic = st, selfer_value = unname(sv[st]),
           selfer_boot_q025 = unname(quantile(sd, 0.025, na.rm = TRUE)), selfer_boot_q975 = unname(quantile(sd, 0.975, na.rm = TRUE)),
           outcrosser_median = median(od, na.rm = TRUE),
           outcrosser_q025 = unname(quantile(od, 0.025, na.rm = TRUE)), outcrosser_q975 = unname(quantile(od, 0.975, na.rm = TRUE)),
           frac_draws_outcrosser_gt_selfer = mean(od > sv[st], na.rm = TRUE),
           frac_draws_outcrosser_lt_selfer = mean(od < sv[st], na.rm = TRUE))
  })
}

# raw comparison: no matching, plain bootstrap of each pool
run_raw <- function(s, o, keep) {
  sv <- stats_fun(s)
  OD <- t(vapply(seq_len(R_DRAWS), function(r) stats_fun(o[draw(seq_len(nrow(o)), nrow(o)), ]), numeric(length(STATS))))
  SD <- t(vapply(seq_len(R_DRAWS), function(r) stats_fun(s[draw(seq_len(nrow(s)), nrow(s)), ]), numeric(length(STATS))))
  summarise_draws(sv, OD, SD, keep) %>% mutate(n_selfer_genes = nrow(s), n_outcrosser_pool = nrow(o), .before = 1)
}

# 5 × 5 × 5 strata on the pooled genes
make_strata <- function(s, o) {
  cls <- classify(s, o, 5, VARS)
  s <- cls$self; o <- cls$outc
  brk_n <- vapply(VARS, function(v) length(unique(quantile(bind_rows(s, o)[[v]], seq(0, 1, 0.2)))) - 1L, integer(1))
  ks <- count(s, cls, name = "n_selfer"); ko <- count(o, cls, name = "n_outcrosser")
  m <- full_join(ks, ko, by = "cls") %>% replace_na(list(n_selfer = 0L, n_outcrosser = 0L))
  diag <- tibble(n_classes_info_P = brk_n[["info_P"]], n_classes_info_D = brk_n[["info_D"]], n_classes_info_T = brk_n[["info_T"]],
                 n_strata_grid = prod(brk_n), n_strata_with_selfers = sum(m$n_selfer > 0), n_strata_with_outcrossers = sum(m$n_outcrosser > 0),
                 n_selfer_genes_before = nrow(s), n_selfer_genes_dropped_no_outcrosser = sum(m$n_selfer[m$n_outcrosser == 0]),
                 n_strata_outcrossers_lt_selfers = sum(m$n_selfer > m$n_outcrosser & m$n_outcrosser > 0),
                 n_selfer_genes_in_those_strata = sum(m$n_selfer[m$n_selfer > m$n_outcrosser & m$n_outcrosser > 0]))
  s <- s %>% filter(cls %in% m$cls[m$n_outcrosser > 0])
  list(s = s, o = o, diag = diag)
}

run_matched <- function(st, keep) {
  s <- st$s; o <- st$o
  opools <- split(seq_len(nrow(o)), o$cls); spools <- split(seq_len(nrow(s)), s$cls)
  need <- lengths(spools)
  sv <- stats_fun(s); bv <- bal_fun(s)
  OD <- matrix(NA_real_, R_DRAWS, length(STATS), dimnames = list(NULL, STATS)); SD <- OD
  BD <- matrix(NA_real_, R_DRAWS, length(bv), dimnames = list(NULL, names(bv)))
  for (r in seq_len(R_DRAWS)) {
    io <- unlist(lapply(names(need), function(c) draw(opools[[c]], need[[c]])), use.names = FALSE)
    is <- unlist(lapply(names(need), function(c) draw(spools[[c]], need[[c]])), use.names = FALSE)
    OD[r, ] <- stats_fun(o[io, ]); SD[r, ] <- stats_fun(s[is, ]); BD[r, ] <- bal_fun(o[io, ])
  }
  res <- summarise_draws(sv, OD, SD, keep) %>% mutate(n_selfer_genes = nrow(s), n_outcrosser_pool = nrow(o), .before = 1)
  bal <- tibble(variable = names(bv), selfer_value = unname(bv), outcrosser_median = apply(BD, 2, median),
                outcrosser_q025 = apply(BD, 2, quantile, 0.025), outcrosser_q975 = apply(BD, 2, quantile, 0.975))
  list(res = res, bal = bal)
}

# option (a): power at equal size N
run_power <- function(st, N, with_testable) {
  s <- st$s; o <- st$o
  opools <- split(seq_len(nrow(o)), o$cls)
  rows <- map(seq_len(R_POWER), function(r) {
    ss <- s[sample.int(nrow(s), N), ]
    need <- table(ss$cls)
    rep_used <- 0L
    io <- unlist(lapply(names(need), function(c) {
      p <- opools[[c]]; k <- need[[c]]
      if (length(p) >= k) draw(p, k, replace = FALSE) else { rep_used <<- rep_used + k; draw(p, k) }
    }), use.names = FALSE)
    oo <- o[io, ]
    sv <- stats_fun(ss); ov <- stats_fun(oo)
    fp <- fisher.test(matrix(c(sum(oo$positive, na.rm = TRUE), sum(!oo$positive, na.rm = TRUE),
                               sum(ss$positive, na.rm = TRUE), sum(!ss$positive, na.rm = TRUE)), 2))$p.value
    ft <- if (with_testable) fisher.test(matrix(c(sum(oo$testable), sum(!oo$testable), sum(ss$testable), sum(!ss$testable)), 2))$p.value else NA_real_
    w  <- suppressWarnings(wilcox.test(oo$DoS, ss$DoS))
    w_up <- unname(w$statistic) > sum(!is.na(oo$DoS)) * sum(!is.na(ss$DoS)) / 2
    c(det_frac_positive = fp < LEVEL & ov[["frac_positive"]] > sv[["frac_positive"]],
      det_frac_testable = if (with_testable) ft < LEVEL & ov[["frac_testable"]] > sv[["frac_testable"]] else NA,
      det_DoS_wilcoxon  = w$p.value < LEVEL & w_up,
      gt_frac_positive = ov[["frac_positive"]] > sv[["frac_positive"]],
      gt_frac_testable = if (with_testable) ov[["frac_testable"]] > sv[["frac_testable"]] else NA,
      gt_alpha_TG = ov[["alpha_TG"]] > sv[["alpha_TG"]], gt_mean_DoS = ov[["mean_DoS"]] > sv[["mean_DoS"]],
      gt_median_DoS = ov[["median_DoS"]] > sv[["median_DoS"]], genes_with_replacement = rep_used)
  })
  M <- do.call(rbind, rows)
  tibble(N = N,
         power_frac_positive_fisher = mean(M[, "det_frac_positive"]), power_frac_testable_fisher = mean(M[, "det_frac_testable"]),
         power_DoS_wilcoxon = mean(M[, "det_DoS_wilcoxon"]),
         frac_reps_outcrosser_gt_frac_positive = mean(M[, "gt_frac_positive"]), frac_reps_outcrosser_gt_frac_testable = mean(M[, "gt_frac_testable"]),
         frac_reps_outcrosser_gt_alpha_TG = mean(M[, "gt_alpha_TG"], na.rm = TRUE), frac_reps_outcrosser_gt_mean_DoS = mean(M[, "gt_mean_DoS"]),
         frac_reps_outcrosser_gt_median_DoS = mean(M[, "gt_median_DoS"]), mean_genes_with_replacement = mean(M[, "genes_with_replacement"]))
}

# -----------------------------------------------------------------------------
# Run
# -----------------------------------------------------------------------------
summ <- list(); strata <- list(); balance <- list(); power <- list(); strata_sets <- list()
for (tn in TESTS) for (md in MODES) {
  d <- dat %>% filter(test == tn)
  if (md == "testable genes only") d <- d %>% filter(testable)
  keep <- if (md == "all genes") STATS else setdiff(STATS, "frac_testable")
  key <- tibble(test = tn, mode = md)
  s_all <- d %>% filter(group == "selfing"); o_all <- d %>% filter(group == "outcrossing")
  s_t <- s_all %>% filter(!is.na(info_T)); o_t <- o_all %>% filter(!is.na(info_T))
  summ[[length(summ) + 1]] <- bind_cols(key, analysis = "raw_all", run_raw(s_all, o_all, keep))
  summ[[length(summ) + 1]] <- bind_cols(key, analysis = "raw_t", run_raw(s_t, o_t, keep))
  st <- make_strata(s_t, o_t)
  strata_sets[[paste(tn, md, sep = "|")]] <- st
  strata[[length(strata) + 1]] <- bind_cols(key, st$diag)
  m <- run_matched(st, keep)
  summ[[length(summ) + 1]] <- bind_cols(key, analysis = "matched_555", m$res)
  balance[[length(balance) + 1]] <- bind_cols(key, m$bal)
  n_min <- min(table(st$s$species))
  for (N in sort(unique(c(100L, 200L, as.integer(n_min))))) if (N <= nrow(st$s))
    power[[length(power) + 1]] <- bind_cols(key, N_label = if (N == n_min) "smallest selfer species" else "fixed",
                                            run_power(st, N, md == "all genes"))
  cat(tn, "|", md, "done\n")
}
summ <- bind_rows(summ); strata <- bind_rows(strata); balance <- bind_rows(balance); power <- bind_rows(power)
wt(strata, "01_strata")
wt(summ, "02_summary_selfers_vs_outcrossers")
wt(balance, "03_matching_balance")
wt(power, "04_power_equal_size")

# -----------------------------------------------------------------------------
# Stratified tests on the matched genes (no resampling; uses no random numbers)
# -----------------------------------------------------------------------------
cmh <- function(x, v) {
  tb <- table(factor(x$group, levels = c("outcrossing", "selfing")), factor(x[[v]], levels = c(TRUE, FALSE)), x$cls)
  r <- mantelhaen.test(tb, exact = TRUE)
  c(effect = unname(r$estimate), p = r$p.value)
}
tests <- map_dfr(names(strata_sets), function(k) {
  st <- strata_sets[[k]]; tn <- sub("[|].*", "", k); md <- sub(".*[|]", "", k)
  x <- bind_rows(st$s, st$o %>% filter(cls %in% st$s$cls))
  x <- x %>% filter(cls %in% (count(x, cls) %>% filter(n >= 2) %>% pull(cls)))
  xd <- x %>% filter(!is.na(DoS)) %>% mutate(g = factor(group, levels = c("outcrossing", "selfing")), cls = factor(cls))
  ve <- wilcox_test(DoS ~ g | cls, data = xd, distribution = "asymptotic")
  cp <- cmh(x, "positive")
  out <- tibble(statistic = c("frac_positive", "DoS"), method = c("CMH exact", "van Elteren"),
                effect_name = c("odds ratio", "Z"), effect = c(cp[["effect"]], unname(statistic(ve))),
                p = c(cp[["p"]], pvalue(ve)))
  if (md == "all genes") { ct <- cmh(x, "testable")
    out <- bind_rows(out, tibble(statistic = "frac_testable", method = "CMH exact", effect_name = "odds ratio",
                                 effect = ct[["effect"]], p = ct[["p"]])) }
  boot <- summ %>% filter(analysis == "matched_555", test == tn, mode == md) %>%
    transmute(statistic, method = "bootstrap", effect_name = "fraction of draws outcrosser > selfer",
              effect = frac_draws_outcrosser_gt_selfer,
              p = (round(R_DRAWS * (1 - frac_draws_outcrosser_gt_selfer)) + 1) / (R_DRAWS + 1))
  bind_rows(out, boot) %>% mutate(test = tn, mode = md, n_selfer_genes = sum(x$group == "selfing"),
                                  n_outcrosser_genes_in_strata = sum(x$group == "outcrossing"), .before = 1)
}) %>% group_by(mode, statistic, method) %>% mutate(p_holm = p.adjust(p, "holm")) %>% ungroup()
wt(tests, "05_stratified_tests")

# -----------------------------------------------------------------------------
# Figures: one per statistic, rows = analysis, columns = mode, y = test
# -----------------------------------------------------------------------------
PAL <- c(outc = "#2a78d6", self = "#eb6834"); INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
AN_LAB <- c(raw_all = "raw, all analysable genes", raw_t = "raw, genes with t", matched_555 = "matched 5 x 5 x 5 (P, D, t)")
ST_LAB <- c(frac_testable = "Fraction of testable genes", frac_positive = "Fraction of positive genes (DoS > 0, Fisher p < 0.05)",
            alpha_TG = "Pooled alpha (alpha_TG)", mean_DoS = "Mean DoS", median_DoS = "Median DoS")
L_O <- "Ae. speltoides + Ae. mutica (outcrossers): median and 95% of draws"
L_S <- "Ae. tauschii + T. urartu (selfers): observed, bootstrap 95%"
for (st in STATS) {
  fd <- summ %>% filter(statistic == st) %>%
    mutate(analysis = factor(AN_LAB[analysis], levels = AN_LAB), mode = factor(mode, levels = MODES),
           y = as.numeric(factor(test, levels = rev(TESTS))))
  f <- ggplot(fd) +
    { if (st %in% c("alpha_TG", "mean_DoS", "median_DoS")) geom_vline(xintercept = 0, colour = GRID, linewidth = 0.4) } +
    geom_segment(aes(x = selfer_boot_q025, xend = selfer_boot_q975, y = y - 0.15, yend = y - 0.15, colour = L_S), linewidth = 0.6) +
    geom_point(aes(x = selfer_value, y = y - 0.15, colour = L_S, shape = L_S), size = 2.6) +
    geom_segment(aes(x = outcrosser_q025, xend = outcrosser_q975, y = y + 0.15, yend = y + 0.15, colour = L_O), linewidth = 0.6) +
    geom_point(aes(x = outcrosser_median, y = y + 0.15, colour = L_O, shape = L_O), size = 2.2) +
    facet_grid(analysis ~ mode, scales = "free_x") +
    scale_y_continuous(breaks = seq_along(TESTS), labels = rev(TESTS)) +
    scale_colour_manual(values = setNames(PAL[c("outc", "self")], c(L_O, L_S))) +
    scale_shape_manual(values = setNames(c(16, 18), c(L_O, L_S))) +
    labs(title = paste0("Point 7 — ", ST_LAB[[st]], ": pooled selfers vs pooled outcrossers"),
         subtitle = sprintf("Matched: quintiles of P_N + P_S, D_N + D_S and t on the pooled genes (125 strata), %d draws with replacement; t = focal + outgroup (2sp), focal branch (BS)", R_DRAWS),
         x = NULL, y = NULL, colour = NULL, shape = NULL) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
          strip.text = element_text(face = "bold", colour = INK), axis.text = element_text(colour = INK2),
          legend.position = "top", legend.direction = "vertical", plot.title = element_text(face = "bold", colour = INK),
          plot.subtitle = element_text(colour = INK2, size = 7), plot.background = element_rect(fill = "white", colour = NA))
  w <- if (st == "frac_testable") 6 else 10
  ggsave(file.path(FIGS, paste0("fig_point7_", st, ".png")), f, width = w, height = 6, dpi = 300)
  ggsave(file.path(FIGS, paste0("fig_point7_", st, ".pdf")), f, width = w, height = 6, device = cairo_pdf)
}

# power curve (option a)
pw <- power %>% select(test, mode, N, power_frac_positive_fisher, power_frac_testable_fisher, power_DoS_wilcoxon) %>%
  pivot_longer(starts_with("power_"), names_to = "test_used", values_to = "power") %>% filter(!is.na(power)) %>%
  mutate(test_used = recode(test_used, power_frac_positive_fisher = "fraction positive (Fisher)",
                            power_frac_testable_fisher = "fraction testable (Fisher)", power_DoS_wilcoxon = "DoS (Wilcoxon)"),
         mode = factor(mode, levels = MODES), test = factor(test, levels = TESTS))
PW_PAL <- c("fraction positive (Fisher)" = "#2a78d6", "DoS (Wilcoxon)" = "#eb6834", "fraction testable (Fisher)" = "#1baf7a")
fp <- ggplot(pw, aes(N, power, colour = test_used, shape = test_used)) +
  geom_hline(yintercept = 0.8, colour = GRID, linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  facet_grid(mode ~ test) + scale_y_continuous(limits = c(0, 1)) +
  scale_colour_manual(values = PW_PAL) +
  labs(title = "Point 7 — power to detect outcrosser > selfer with N matched genes per group",
       subtitle = sprintf("%d replicates per N; p < 0.05 and outcrossers higher; matched 5 x 5 x 5 strata", R_POWER),
       x = "N genes per group", y = "power", colour = NULL, shape = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = INK), axis.text = element_text(colour = INK2),
        legend.position = "top", plot.title = element_text(face = "bold", colour = INK),
        plot.subtitle = element_text(colour = INK2, size = 7), plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(FIGS, "fig_point7_power.png"), fp, width = 10, height = 5, dpi = 300)
ggsave(file.path(FIGS, "fig_point7_power.pdf"), fp, width = 10, height = 5, device = cairo_pdf)

writeLines(c(sprintf("R_DRAWS=%d SEED=%d R_POWER=%d", R_DRAWS, SEED, R_POWER), capture.output(sessionInfo())),
           file.path(OUT, "sessionInfo.txt"))
cat("done:", nrow(summ), "summary rows,", nrow(power), "power rows\n")
