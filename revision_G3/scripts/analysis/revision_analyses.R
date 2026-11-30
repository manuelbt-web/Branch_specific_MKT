#!/usr/bin/env Rscript
# =============================================================================
# revision_analyses.R — G3 revision analyses for one focal species
# =============================================================================
# Implements README.md (V9) points 1, 2–3, 4 (+ 4.1), 5, 6 (§6.6) and the
# M0 vs branch-model check. Point 7 needs the four species and is not run
# here.
#
# USAGE (from revision_G3/)
#   Rscript scripts/analysis/revision_analyses.R <species> [n_boot] [seed] [parsed_dir] [out_dir]
#
# INPUTS
#   inputs/species_config.tsv                       focal / outgroup names
#   outputs/codeml/<species>/03_parsed/branch_branches_results.tsv
#   outputs/codeml/<species>/03_parsed/m0_branches_results.tsv
#   <supplemental>/04_branch_specific_MKT_stats/File_S*_branch_specific_MKT_stats_<species>.csv
#   <supplemental>/05_two_species_MKT_stats/File_S*_2species_MKT_stats_<species>.tsv
#     (submitted tables: polymorphism, historical rounded branch-specific
#      counts, two-species dNdSpNpS counts)
#
# OUTPUTS  outputs/analyses/<species>/tables/*.tsv, figures/*.{png,pdf},
#          sessionInfo.txt
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr)
  library(ggplot2); library(patchwork); library(coin)
})

args    <- commandArgs(trailingOnly = TRUE)
SPECIES <- args[1]
N_BOOT  <- if (length(args) >= 2) as.integer(args[2]) else 10000L
SEED    <- if (length(args) >= 3) as.integer(args[3]) else 20261103L
LEVEL   <- 0.05
set.seed(SEED)

SUPP   <- "../../supplemental_pdf/supplemental_files"
PARSED <- if (length(args) >= 4) args[4] else file.path("outputs/codeml", SPECIES, "03_parsed")
OUTDIR <- if (length(args) >= 5) args[5] else file.path("outputs/analyses", SPECIES)
TABLES <- file.path(OUTDIR, "tables"); FIGS <- file.path(OUTDIR, "figures")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGS,   recursive = TRUE, showWarnings = FALSE)

cfg <- read_tsv("inputs/species_config.tsv", show_col_types = FALSE) %>%
  filter(species == SPECIES)
stopifnot(nrow(cfg) == 1)
FOCAL <- cfg$focal_clean; OUTG <- cfg$outgroup_clean

wt <- function(x, name) write_tsv(x, file.path(TABLES, paste0(name, ".tsv")), na = "NA")
note <- function(...) cat(sprintf(...), "\n")

# -----------------------------------------------------------------------------
# Helpers (same definitions as branch_specific_MKT_analysis.Rmd)
# -----------------------------------------------------------------------------
compute_dos <- function(Pn, Ps, Dn, Ds) {
  ifelse(!is.na(Dn) & !is.na(Ds) & (Dn + Ds) > 0, Dn / (Dn + Ds), NA_real_) -
  ifelse(!is.na(Pn) & !is.na(Ps) & (Pn + Ps) > 0, Pn / (Pn + Ps), NA_real_)
}
poly_filter <- function(Pn, Ps) {
  !is.na(Pn) & !is.na(Ps) & (Pn + Ps) >= 5 & Pn >= 1 & Ps >= 1
}
mk_filter <- function(Pn, Ps, Dn, Ds) {
  poly_filter(Pn, Ps) & !is.na(Dn) & Dn >= 1 & !is.na(Ds) & Ds >= 1
}
pn_neutral_safe <- function(est, pn) pmax(0, pmin(est, pn))

fisher_p <- function(Pn, Ps, Dn, Ds) {
  key <- paste(Pn, Ps, Dn, Ds); u <- which(!duplicated(key))
  pu <- mapply(function(a, b, c, d)
    tryCatch(fisher.test(matrix(c(a, b, c, d), nrow = 2))$p.value, error = function(e) NA_real_),
    Pn[u], Ps[u], Dn[u], Ds[u])
  pu[match(key, key[u])]
}

# Point 1: smallest two-sided Fisher p reachable with DoS > 0 given the margins,
# and exact conditional size P(p < LEVEL and DoS > 0 | margins, H0).
fisher_margin_one <- function(Pn, Ps, Dn, Ds) {
  m <- Pn + Ps; n <- Dn + Ds; k <- Pn + Dn
  if (m == 0 || n == 0) return(c(min_p = 1, size = 0))
  x <- max(0, k - n):min(k, m)
  d <- dhyper(x, m, n, k)
  p <- vapply(d, function(di) sum(d[d <= di * (1 + 1e-7)]), numeric(1))
  pos <- (k - x) / n > x / m
  c(min_p = if (any(pos)) min(p[pos]) else 1, size = sum(d[pos & p < LEVEL]))
}
fisher_margins <- function(Pn, Ps, Dn, Ds) {
  key <- paste(Pn + Ps, Dn + Ds, Pn + Dn); u <- which(!duplicated(key))
  res <- t(mapply(fisher_margin_one, Pn[u], Ps[u], Dn[u], Ds[u]))
  res[match(key, key[u]), , drop = FALSE]
}

# Points 2–3: alpha = 1 − NI_TG (Stoletzki & Eyre-Walker 2011), gene bootstrap.
pooled_alpha <- function(Pn, Ps, Dn, Ds) {
  w <- Ps + Ds
  ok <- !is.na(Pn) & !is.na(Ps) & !is.na(Dn) & !is.na(Ds) & w > 0
  num <- (Ds * Pn / w)[ok]; den <- (Ps * Dn / w)[ok]; G <- length(num)
  boot <- vapply(seq_len(N_BOOT), function(b) {
    i <- sample.int(G, G, replace = TRUE); 1 - sum(num[i]) / sum(den[i]) }, numeric(1))
  tibble(n_genes = G, sum_Pn = sum(Pn[ok]), sum_Ps = sum(Ps[ok]),
         sum_Dn = sum(Dn[ok]), sum_Ds = sum(Ds[ok]),
         alpha_TG = 1 - sum(num) / sum(den),
         ci_low = unname(quantile(boot, 0.025)), ci_high = unname(quantile(boot, 0.975)),
         boot_se = sd(boot),
         alpha_FWW = 1 - (sum(Ds[ok]) * sum(Pn[ok])) / (sum(Dn[ok]) * sum(Ps[ok])))
}

boot_ci <- function(x, stat = median, w = NULL) {
  n <- length(x)
  b <- vapply(seq_len(N_BOOT), function(r) {
    i <- sample.int(n, n, replace = TRUE)
    if (is.null(w)) stat(x[i]) else sum(w[i] * x[i]) / sum(w[i]) }, numeric(1))
  unname(quantile(b, c(0.025, 0.975)))
}

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
s_bs <- list.files(file.path(SUPP, "04_branch_specific_MKT_stats"),
                   pattern = paste0("branch_specific_MKT_stats_", SPECIES, "\\.csv$"), full.names = TRUE)
s_2s <- list.files(file.path(SUPP, "05_two_species_MKT_stats"),
                   pattern = paste0("2species_MKT_stats_", SPECIES, "\\.tsv$"), full.names = TRUE)
stopifnot(length(s_bs) == 1, length(s_2s) == 1)

bs_hist <- read_csv(s_bs, show_col_types = FALSE, guess_max = 1e5) %>%
  transmute(gene_id_S = gene_id, ortholog = HOG,
            Pn = num_pol_NS, Ps = num_pol_S,
            PnN = PnNeutral, PnN_hist = PnNeutral,  # integer P_N (user rule, V11)
            Dn_hist = Dn_branch_specific, Ds_hist = Ds_branch_specific)
two <- read_tsv(s_2s, show_col_types = FALSE, guess_max = 1e5) %>%
  transmute(gene_id, Pn = num_pol_NS, Ps = num_pol_S,
            PnN = PnNeutral, PnN_hist = PnNeutral,  # integer P_N (user rule, V11)
            Dn = Dn_counts, Ds = Ds_counts)

dup_hog <- sum(duplicated(bs_hist$ortholog[!is.na(bs_hist$ortholog)]))
note("%s: %s (%d rows, %d duplicated HOG), %s (%d rows)", SPECIES, basename(s_bs),
     nrow(bs_hist), dup_hog, basename(s_2s), nrow(two))

br <- read_tsv(file.path(PARSED, "branch_branches_results.tsv"), show_col_types = FALSE)
m0 <- read_tsv(file.path(PARSED, "m0_branches_results.tsv"), show_col_types = FALSE)

# One row per gene: focal + outgroup values of each model
wide <- function(d, tag) {
  d %>% filter(species_branch %in% c(FOCAL, OUTG)) %>%
    mutate(role = ifelse(species_branch == FOCAL, "f", "o")) %>%
    select(gene_id, ortholog, role, t, N, S, dNdS, NdN, SdS) %>%
    pivot_wider(names_from = role, values_from = c(t, N, S, dNdS, NdN, SdS),
                names_glue = paste0("{.value}_{role}_", tag))
}
cod <- full_join(wide(br, "br"), wide(m0, "m0"), by = c("gene_id", "ortholog"))

usable <- function(...) {
  v <- list(...); ok <- rep(TRUE, length(v[[1]]))
  for (x in v) ok <- ok & !is.na(x) & is.finite(x) & x >= 0
  ok
}
cod <- cod %>% mutate(
  usable_br = usable(N_f_br, S_f_br, NdN_f_br, SdS_f_br, NdN_o_br, SdS_o_br) &
              !is.na(dNdS_f_br) & dNdS_f_br < 999 & !is.na(dNdS_o_br) & dNdS_o_br < 999,
  usable_m0 = usable(N_f_m0, S_f_m0, NdN_f_m0, SdS_f_m0) &
              !is.na(dNdS_f_m0) & dNdS_f_m0 < 999,
  usable_all = usable_br & usable_m0)
note("codeml genes: %d parsed, usable branch %d, usable M0 %d, usable both %d",
     nrow(cod), sum(cod$usable_br), sum(cod$usable_m0), sum(cod$usable_all))

dat <- bs_hist %>% inner_join(cod, by = "ortholog")
note("joined with submitted branch-specific table (by HOG): %d genes", nrow(dat))
wt(cod %>% filter(!usable_all) %>% select(gene_id, ortholog, usable_br, usable_m0,
                                          dNdS_f_br, dNdS_f_m0), "codeml_not_usable")

# -----------------------------------------------------------------------------
# Point 1 — attainable significance (tests as run in the manuscript)
# -----------------------------------------------------------------------------
# All analyses use integer P_N (user rule, V11): num_pol_NS for MKT and the
# stored PnNeutral column for impMKT (the definition of the submitted tables;
# not bounded by Pn), which reproduces the submitted tests (1,864 genes tested
# for Ae. speltoides). Divergence counts of the new analyses stay unrounded.
# Same logic as branch_specific_MKT_analysis.Rmd: filter and DoS on the values
# as stored, Fisher on rounded values (mk_fisher rounds the four cells).
tests_hist <- list(
  "Two-species MKT"        = with(two,     list(Pn = Pn,  Ps = Ps, Dn = Dn,      Ds = Ds)),
  "Two-species impMKT"     = with(two,     list(Pn = PnN_hist, Ps = Ps, Dn = Dn,      Ds = Ds)),
  "Branch-specific MKT"    = with(bs_hist, list(Pn = Pn,  Ps = Ps, Dn = Dn_hist, Ds = Ds_hist)),
  "Branch-specific impMKT" = with(bs_hist, list(Pn = PnN_hist, Ps = Ps, Dn = Dn_hist, Ds = Ds_hist)))

p1 <- imap_dfr(tests_hist, function(x, test) {
  keep <- mk_filter(x$Pn, x$Ps, x$Dn, x$Ds)
  r <- map(x, ~ round(.x[keep]))
  fm <- fisher_margins(r$Pn, r$Ps, r$Dn, r$Ds)
  p  <- fisher_p(r$Pn, r$Ps, r$Dn, r$Ds)
  pos <- sum(p < LEVEL & compute_dos(x$Pn[keep], x$Ps[keep], x$Dn[keep], x$Ds[keep]) > 0, na.rm = TRUE)
  tibble(species = SPECIES, test = test, n_tested = sum(keep),
         n_attainable = sum(fm[, "min_p"] < LEVEL),
         frac_attainable = mean(fm[, "min_p"] < LEVEL),
         mean_test_size = mean(fm[, "size"]),
         expected_false_pos = sum(fm[, "size"]),
         n_positive = pos,
         frac_positive_of_attainable = pos / sum(fm[, "min_p"] < LEVEL))
})
wt(p1, "point1_attainable_significance")

# -----------------------------------------------------------------------------
# Point 4 — attrition + N_analysable / N_genes_with_data; 4.1 historical filters
# -----------------------------------------------------------------------------
attrition <- function(x, test) {
  has <- !is.na(x$Pn) & !is.na(x$Ps) & !is.na(x$Dn) & !is.na(x$Ds)
  crit <- list("Pn + Ps >= 5" = (x$Pn + x$Ps) >= 5, "Pn >= 1" = x$Pn >= 1,
               "Ps >= 1" = x$Ps >= 1, "Dn >= 1" = x$Dn >= 1, "Ds >= 1" = x$Ds >= 1)
  crit <- map(crit, ~ replace(.x, is.na(.x), FALSE))
  keep <- has; rows <- list()
  for (cname in names(crit)) {
    before <- sum(keep); keep <- keep & crit[[cname]]
    rows[[cname]] <- tibble(species = SPECIES, test = test, criterion = cname,
                            n_before = before, removed_sequential = before - sum(keep),
                            removed_alone = sum(has & !crit[[cname]]), n_after = sum(keep))
  }
  bind_rows(rows)
}
p4 <- imap_dfr(tests_hist, attrition)
wt(p4, "point4_filter_attrition")

ratio <- bind_rows(
  imap_dfr(tests_hist[1:2], function(x, test) {
    has <- !is.na(x$Pn) & !is.na(x$Ps) & !is.na(x$Dn) & !is.na(x$Ds)
    tibble(test = test, N_genes_with_data = sum(has),
           N_analysable = sum(has & mk_filter(x$Pn, x$Ps, x$Dn, x$Ds)))
  }),
  map_dfr(c("Branch-specific MKT" = "Pn", "Branch-specific impMKT" = "PnN"), function(pcol) {
    tibble(N_genes_with_data = sum(!is.na(dat[[pcol]]) & !is.na(dat$Ps) & !is.na(dat$NdN_f_br)),
           N_analysable = sum(dat$usable_br & poly_filter(dat[[pcol]], dat$Ps)))
  }, .id = "test")) %>%
  mutate(species = SPECIES, ratio = N_analysable / N_genes_with_data, .before = 1)
wt(ratio, "point4_analysable_ratio")

poly_ok <- poly_filter(bs_hist$Pn, bs_hist$Ps)
h <- bs_hist[poly_ok, ]
p41 <- tibble(
  species = SPECIES,
  filter = c("excluded by Dn < 1 after rounding", "excluded by Ds < 1 after rounding",
             "excluded by Dn < 1 and/or Ds < 1", "kept after the old filters",
             "usable without these filters (section 2.1 + polymorphism filters)"),
  n_genes = c(sum(h$Dn_hist < 1, na.rm = TRUE), sum(h$Ds_hist < 1, na.rm = TRUE),
              sum(h$Dn_hist < 1 | h$Ds_hist < 1, na.rm = TRUE),
              sum(h$Dn_hist >= 1 & h$Ds_hist >= 1, na.rm = TRUE),
              sum(dat$usable_br & poly_filter(dat$Pn, dat$Ps))),
  denominator = c(rep("genes passing the polymorphism filters, submitted table", 4),
                  "genes with usable new CODEML estimates"))
wt(p41, "point4_1_historical_filters")

# -----------------------------------------------------------------------------
# Points 2–3 — pooled alpha (unrounded counts, no divergence filter)
# -----------------------------------------------------------------------------
u <- dat %>% filter(usable_all)
p23 <- bind_rows(
  pooled_alpha(two$Pn,  two$Ps, two$Dn, two$Ds) %>% mutate(estimate = "Two-species MKT"),
  pooled_alpha(two$PnN, two$Ps, two$Dn, two$Ds) %>% mutate(estimate = "Two-species impMKT"),
  pooled_alpha(u$Pn,  u$Ps, u$NdN_f_br, u$SdS_f_br) %>% mutate(estimate = "Branch-specific MKT (A, focal)"),
  pooled_alpha(u$PnN, u$Ps, u$NdN_f_br, u$SdS_f_br) %>% mutate(estimate = "Branch-specific impMKT (A, focal)"),
  pooled_alpha(u$Pn,  u$Ps, u$NdN_f_br + u$NdN_o_br, u$SdS_f_br + u$SdS_o_br) %>% mutate(estimate = "MKT (B, focal + outgroup)"),
  pooled_alpha(u$PnN, u$Ps, u$NdN_f_br + u$NdN_o_br, u$SdS_f_br + u$SdS_o_br) %>% mutate(estimate = "impMKT (B, focal + outgroup)"),
  pooled_alpha(u$Pn,  u$Ps, u$NdN_f_m0, u$SdS_f_m0) %>% mutate(estimate = "MKT (C, focal M0)"),
  pooled_alpha(u$PnN, u$Ps, u$NdN_f_m0, u$SdS_f_m0) %>% mutate(estimate = "impMKT (C, focal M0)")) %>%
  mutate(species = SPECIES, .before = 1) %>% relocate(estimate, .after = species)
wt(p23, "point2_3_pooled_alpha")

# -----------------------------------------------------------------------------
# Point 5 — branch lengths t (branch model; M0 as sensitivity)
# -----------------------------------------------------------------------------
q <- function(x) quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE)
p5 <- tibble(
  species = SPECIES,
  arm = c("Two-species (t focal + t outgroup)", "Branch-specific (t focal)"),
  model = "branch model",
  t_median = c(q(u$t_f_br + u$t_o_br)[2], q(u$t_f_br)[2]),
  t_q25 = c(q(u$t_f_br + u$t_o_br)[1], q(u$t_f_br)[1]),
  t_q75 = c(q(u$t_f_br + u$t_o_br)[3], q(u$t_f_br)[3]),
  n_genes = nrow(u)) %>%
  bind_rows(tibble(species = SPECIES,
    arm = c("Two-species (t focal + t outgroup)", "Branch-specific (t focal)"), model = "M0",
    t_median = c(q(u$t_f_m0 + u$t_o_m0)[2], q(u$t_f_m0)[2]),
    t_q25 = c(q(u$t_f_m0 + u$t_o_m0)[1], q(u$t_f_m0)[1]),
    t_q75 = c(q(u$t_f_m0 + u$t_o_m0)[3], q(u$t_f_m0)[3]), n_genes = nrow(u)))
wt(p5, "point5_branch_lengths")

# -----------------------------------------------------------------------------
# M0 vs branch model check (action plan step 9)
# -----------------------------------------------------------------------------
chk <- u %>% transmute(gene_id, ortholog,
  NdN_br = NdN_f_br, NdN_m0 = NdN_f_m0, SdS_br = SdS_f_br, SdS_m0 = SdS_f_m0,
  fN_br = NdN_f_br / (NdN_f_br + SdS_f_br), fN_m0 = NdN_f_m0 / (NdN_f_m0 + SdS_f_m0))
wt(chk, "check_m0_vs_branch_per_gene")
wt(tibble(species = SPECIES, n_genes = nrow(chk),
          NdN_identical = sum(chk$NdN_br == chk$NdN_m0), SdS_identical = sum(chk$SdS_br == chk$SdS_m0),
          NdN_spearman = cor(chk$NdN_br, chk$NdN_m0, method = "spearman"),
          SdS_spearman = cor(chk$SdS_br, chk$SdS_m0, method = "spearman"),
          NdN_median_diff = median(chk$NdN_br - chk$NdN_m0),
          SdS_median_diff = median(chk$SdS_br - chk$SdS_m0),
          fN_median_diff = median(chk$fN_br - chk$fN_m0, na.rm = TRUE)),
   "check_m0_vs_branch_summary")

# -----------------------------------------------------------------------------
# Point 6 — DoS versions A, B, C and paired comparisons
# -----------------------------------------------------------------------------
d6 <- u %>% mutate(
  Dn_A = NdN_f_br, Ds_A = SdS_f_br,
  Dn_B = NdN_f_br + NdN_o_br, Ds_B = SdS_f_br + SdS_o_br,
  Dn_C = NdN_f_m0, Ds_C = SdS_f_m0,
  info_A = Dn_A + Ds_A,
  DoS_A = compute_dos(Pn, Ps, Dn_A, Ds_A), DoS_B = compute_dos(Pn, Ps, Dn_B, Ds_B),
  DoS_C = compute_dos(Pn, Ps, Dn_C, Ds_C),
  DoSimp_A = compute_dos(PnN, Ps, Dn_A, Ds_A), DoSimp_B = compute_dos(PnN, Ps, Dn_B, Ds_B),
  DoSimp_C = compute_dos(PnN, Ps, Dn_C, Ds_C))
wt(d6 %>% select(gene_id, ortholog, Pn, Ps, PnN, Dn_A, Ds_A, Dn_B, Ds_B, Dn_C, Ds_C,
                 DoS_A, DoS_B, DoS_C, DoSimp_A, DoSimp_B, DoSimp_C),
   "point6_dos_versions")

info_class <- cut(d6$info_A, unique(quantile(d6$info_A, seq(0, 1, 0.2), na.rm = TRUE)),
                  include.lowest = TRUE)

compare <- function(a, b, label) {
  x <- d6[[paste0("DoS_", a)]]; y <- d6[[paste0("DoS_", b)]]
  ok <- !is.na(x) & !is.na(y)
  dd <- x[ok] - y[ok]; w <- d6$info_A[ok]
  wx <- suppressWarnings(wilcox.test(x[ok], y[ok], paired = TRUE, exact = FALSE))
  pratt <- pvalue(wilcoxsign_test(x[ok] ~ y[ok], zero.method = "Pratt"))
  ci <- boot_ci(dd); wci <- boot_ci(dd, w = w)
  strat <- tibble(dd = dd, cls = info_class[ok]) %>% group_by(cls) %>%
    summarise(n = n(), median_dDoS = median(dd),
              p = if (sum(dd != 0) > 0) suppressWarnings(wilcox.test(dd, exact = FALSE))$p.value else NA_real_,
              .groups = "drop") %>% mutate(comparison = label)
  list(summary = tibble(species = SPECIES, comparison = label, n_genes = sum(ok),
         median_DoS_first = median(x[ok]), median_DoS_second = median(y[ok]),
         median_dDoS = median(dd), dDoS_ci_low = ci[1], dDoS_ci_high = ci[2],
         weighted_mean_dDoS = sum(w * dd) / sum(w), weighted_ci_low = wci[1], weighted_ci_high = wci[2],
         wilcoxon_V = unname(wx$statistic), wilcoxon_p = wx$p.value, wilcoxon_pratt_p = as.numeric(pratt),
         n_positive = sum(dd > 0), n_negative = sum(dd < 0), n_zero = sum(dd == 0)),
       strata = strat)
}
cmp <- list(compare("A", "B", "A - B"), compare("A", "C", "A - C"), compare("B", "C", "B - C"))
p6 <- map_dfr(cmp, "summary"); wt(p6, "point6_dos_comparisons")
wt(map_dfr(cmp, "strata") %>% mutate(species = SPECIES, .before = 1), "point6_dos_comparisons_by_information_class")
wt(tibble(species = SPECIES, version = c("A", "B", "C"),
          median_DoS_MKT = c(median(d6$DoS_A, na.rm = TRUE), median(d6$DoS_B, na.rm = TRUE), median(d6$DoS_C, na.rm = TRUE)),
          median_DoS_impMKT = c(median(d6$DoSimp_A, na.rm = TRUE), median(d6$DoSimp_B, na.rm = TRUE), median(d6$DoSimp_C, na.rm = TRUE)),
          n_genes = c(sum(!is.na(d6$DoS_A)), sum(!is.na(d6$DoS_B)), sum(!is.na(d6$DoS_C)))),
   "point6_dos_medians")

# -----------------------------------------------------------------------------
# Figures — default categorical palette in fixed order (dataviz skill)
# -----------------------------------------------------------------------------
PAL <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", yellow = "#eda100")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
theme_rev <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
        plot.title = element_text(colour = INK, face = "bold", size = 11),
        plot.subtitle = element_text(colour = INK2, size = 9),
        legend.position = "top", legend.title = element_blank(),
        plot.background = element_rect(fill = "white", colour = NA))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGS, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIGS, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
}
sp_lab <- paste0(if (SPECIES %in% c("urartu")) "T. " else "Ae. ", SPECIES)

f1 <- p1 %>% mutate(test = factor(test, levels = names(tests_hist))) %>%
  ggplot(aes(test, frac_attainable)) +
  geom_col(fill = PAL[["blue"]], width = 0.6) +
  geom_text(aes(label = sprintf("%d / %d\nsize %.3f", n_attainable, n_tested, mean_test_size)),
            vjust = -0.3, size = 2.8, colour = INK2, lineheight = 0.9) +
  scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25), labels = scales::percent) +
  labs(title = paste0(sp_lab, " — genes whose margins permit p < 0.05 (Fisher, DoS > 0)"),
       subtitle = "Label: attainable / tested genes; mean exact test size (nominal 0.05)",
       x = NULL, y = "Genes with attainable significance") + theme_rev
save_fig(f1, "fig_point1_attainable_significance", 7, 4)

f23 <- p23 %>% mutate(estimate = factor(estimate, levels = rev(estimate))) %>%
  ggplot(aes(alpha_TG, estimate)) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, colour = PAL[["blue"]], linewidth = 0.6) +
  geom_point(colour = PAL[["blue"]], size = 2.5) +
  geom_text(aes(x = ci_high, label = sprintf("  %.2f [%.2f, %.2f]  n = %d", alpha_TG, ci_low, ci_high, n_genes)),
            hjust = 0, size = 2.6, colour = INK2) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(title = paste0(sp_lab, " — pooled α = 1 − NI_TG with 95% bootstrap CI"),
       subtitle = sprintf("Unrounded counts, no divergence filter; %d bootstrap replicates over genes", N_BOOT),
       x = expression(alpha), y = NULL) +
  theme_rev + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3))
save_fig(f23, "fig_points2_3_pooled_alpha", 7, 4.5)

f41 <- p41 %>% mutate(filter = factor(filter, levels = rev(filter))) %>%
  ggplot(aes(n_genes, filter)) + geom_col(fill = PAL[["blue"]], width = 0.6) +
  geom_text(aes(label = n_genes), hjust = -0.15, size = 3, colour = INK2) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = paste0(sp_lab, " — historical divergence filters"),
       subtitle = "First four rows: genes passing the polymorphism filters (submitted table)",
       x = "Genes", y = NULL) +
  theme_rev + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3))
save_fig(f41, "fig_point4_1_historical_filters", 7, 3)

f5 <- bind_rows(tibble(arm = "Two-species\n(t focal + t outgroup)", t = u$t_f_br + u$t_o_br),
                tibble(arm = "Branch-specific\n(t focal)", t = u$t_f_br)) %>%
  filter(t > 0) %>%
  mutate(arm = factor(arm, levels = c("Two-species\n(t focal + t outgroup)", "Branch-specific\n(t focal)"))) %>%
  ggplot(aes(arm, t, fill = arm)) +
  geom_violin(colour = NA, alpha = 0.85, scale = "width") +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", colour = INK2, linewidth = 0.3) +
  scale_fill_manual(values = unname(PAL[c("blue", "orange")])) +
  scale_y_log10() +
  labs(title = paste0(sp_lab, " — branch length t (branch model)"),
       subtitle = "Substitutions per codon; genes with t = 0 not shown on the log scale",
       x = NULL, y = "t (log scale)") + theme_rev + theme(legend.position = "none")
save_fig(f5, "fig_point5_branch_lengths", 5, 4)

ver_col <- c("A — focal (branch model)" = PAL[["blue"]],
             "B — focal + outgroup (branch model)" = PAL[["orange"]],
             "C — focal (M0)" = PAL[["aqua"]])
dl <- d6 %>% select(DoS_A, DoS_B, DoS_C) %>%
  pivot_longer(everything(), names_to = "v", values_to = "DoS") %>% filter(!is.na(DoS)) %>%
  mutate(v = factor(recode(v, DoS_A = names(ver_col)[1], DoS_B = names(ver_col)[2], DoS_C = names(ver_col)[3]),
                    levels = names(ver_col)))
f6a <- ggplot(dl, aes(DoS, colour = v)) + geom_density(linewidth = 0.7, adjust = 1.2) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  scale_colour_manual(values = ver_col) +
  labs(title = "DoS per divergence version", x = "DoS (Pn, unrounded divergence)", y = "Density") +
  theme_rev + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
                    legend.text = element_text(size = 7, colour = INK2),
                    legend.key.size = unit(0.35, "cm")) +
  guides(colour = guide_legend(ncol = 1))
dd_long <- bind_rows(
  tibble(comparison = "A − B", dd = d6$DoS_A - d6$DoS_B),
  tibble(comparison = "A − C", dd = d6$DoS_A - d6$DoS_C),
  tibble(comparison = "B − C", dd = d6$DoS_B - d6$DoS_C)) %>% filter(!is.na(dd))
med <- p6 %>% mutate(comparison = sub("-", "−", comparison))
f6b <- ggplot(dd_long, aes(dd)) +
  geom_histogram(bins = 60, fill = PAL[["blue"]], colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_vline(data = med, aes(xintercept = median_dDoS), colour = PAL[["orange"]], linewidth = 0.6) +
  geom_text(data = med, aes(x = Inf, y = Inf,
            label = sprintf("median %.4f\n95%% CI [%.4f, %.4f]\nWilcoxon p = %.2g\n+%d / −%d / 0: %d",
                            median_dDoS, dDoS_ci_low, dDoS_ci_high, wilcoxon_p, n_positive, n_negative, n_zero)),
            hjust = 1.05, vjust = 1.1, size = 2.5, colour = INK2, lineheight = 0.9) +
  facet_wrap(~ comparison, ncol = 3) +
  coord_cartesian(xlim = quantile(dd_long$dd, c(0.005, 0.995))) +
  labs(title = "Paired differences ΔDoS",
       subtitle = "Orange line: median ΔDoS; x axis limited to the central 99% of genes",
       x = "ΔDoS", y = "Genes") + theme_rev
f6 <- (f6a | f6b) + plot_layout(widths = c(1, 2)) +
  plot_annotation(title = paste0(sp_lab, " — point 6: DoS with divergence A, B, C"),
                  theme = theme(plot.title = element_text(face = "bold", size = 12, colour = INK)))
save_fig(f6, "fig_point6_dos_versions", 12, 4.5)

fchk <- bind_rows(tibble(q = "N·dN (focal branch)", br = chk$NdN_br, m0 = chk$NdN_m0),
                  tibble(q = "S·dS (focal branch)", br = chk$SdS_br, m0 = chk$SdS_m0)) %>%
  ggplot(aes(m0, br)) +
  geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.3, linetype = "dashed") +
  geom_point(colour = PAL[["blue"]], alpha = 0.35, size = 1) +
  facet_wrap(~ q, scales = "free") +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 2, 5, 10, 20, 50)) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 1, 2, 5, 10, 20, 50)) +
  labs(title = paste0(sp_lab, " — focal-branch counts: branch model vs M0"),
       subtitle = "Dashed: 1:1; axes log(1 + x)", x = "M0", y = "Branch model") + theme_rev
save_fig(fchk, "fig_check_m0_vs_branch", 8, 4)

writeLines(capture.output(sessionInfo()), file.path(OUTDIR, "sessionInfo.txt"))
note("seed = %d, n_boot = %d; outputs in %s", SEED, N_BOOT, OUTDIR)
