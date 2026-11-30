#!/usr/bin/env Rscript
# =============================================================================
# reevaluation_A_vs_B.R — two-species vs branch-specific MKT / impMKT, with
# divergence harmonised on the same CODEML branch-model run
# =============================================================================
# Version A: D_N, D_S of the focal branch (branch model, focal = foreground).
# Version B: focal + two-species outgroup branch, same branch-model run.
#
# Rules (user request, 2026-11-03):
#   - P_N used as an integer: num_pol_NS (MKT) or the stored PnNeutral column
#     (impMKT; the definition that reproduces the submitted manuscript);
#     P_S = num_pol_S. All integers in the submitted tables.
#   - D_N, D_S never rounded.
#   - Polymorphism filters: P_N + P_S >= 5, P_N >= 1, P_S >= 1 (P_N =
#     num_pol_NS for MKT, PnNeutral for impMKT). No D_N >= 1 / D_S >= 1 filter.
#   - Usable CODEML estimates (README section 2.1).
#   - No Fisher test on N·dN / S·dS (expected values, not observed counts):
#     historical significance lists are used only as reference.
#
# USAGE (from revision_G3/)
#   Rscript scripts/analysis/reevaluation_A_vs_B.R <species> [n_boot] [seed]
#
# OUTPUTS  outputs/reevaluation_A_vs_B/<species>/{tables,figures}/
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr)
  library(ggplot2); library(patchwork); library(ggrepel); library(ComplexUpset)
})

args    <- commandArgs(trailingOnly = TRUE)
SPECIES <- args[1]
N_BOOT  <- if (length(args) >= 2) as.integer(args[2]) else 10000L
SEED    <- if (length(args) >= 3) as.integer(args[3]) else 20261103L
set.seed(SEED)

SUPP   <- "../../supplemental_pdf/supplemental_files"
CAND   <- file.path("../..", paste0(SPECIES, "_all_candidates.tsv"))  # used by uspet_plot.Rmd
PARSED <- file.path("outputs/codeml", SPECIES, "03_parsed")
OUTDIR <- file.path("outputs/reevaluation_A_vs_B", SPECIES)
TABLES <- file.path(OUTDIR, "tables"); FIGS <- file.path(OUTDIR, "figures")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGS,   recursive = TRUE, showWarnings = FALSE)

cfg <- read_tsv("inputs/species_config.tsv", show_col_types = FALSE) %>% filter(species == SPECIES)
FOCAL <- cfg$focal_clean; OUTG <- cfg$outgroup_clean
wt <- function(x, name) write_tsv(x, file.path(TABLES, paste0(name, ".tsv")), na = "NA")
note <- function(...) cat(sprintf(...), "\n")

compute_dos <- function(Pn, Ps, Dn, Ds) {
  ifelse(!is.na(Dn) & !is.na(Ds) & (Dn + Ds) > 0, Dn / (Dn + Ds), NA_real_) -
  ifelse(!is.na(Pn) & !is.na(Ps) & (Pn + Ps) > 0, Pn / (Pn + Ps), NA_real_)
}
poly_filter <- function(Pn, Ps) !is.na(Pn) & !is.na(Ps) & (Pn + Ps) >= 5 & Pn >= 1 & Ps >= 1
mk_filter <- function(Pn, Ps, Dn, Ds) poly_filter(Pn, Ps) & !is.na(Dn) & Dn >= 1 & !is.na(Ds) & Ds >= 1

# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
s_bs <- list.files(file.path(SUPP, "04_branch_specific_MKT_stats"),
                   pattern = paste0("_", SPECIES, "\\.csv$"), full.names = TRUE)
s_2s <- list.files(file.path(SUPP, "05_two_species_MKT_stats"),
                   pattern = paste0("_", SPECIES, "\\.tsv$"), full.names = TRUE)
stopifnot(length(s_bs) == 1, length(s_2s) == 1, file.exists(CAND))

bs <- read_csv(s_bs, show_col_types = FALSE, guess_max = 1e5)
two <- read_tsv(s_2s, show_col_types = FALSE, guess_max = 1e5)
cand <- read_tsv(CAND, show_col_types = FALSE)

stopifnot(all(bs$num_pol_NS == round(bs$num_pol_NS), na.rm = TRUE),
          all(bs$PnNeutral == round(bs$PnNeutral), na.rm = TRUE),
          all(bs$num_pol_S == round(bs$num_pol_S), na.rm = TRUE))

# Historical significance (candidates file, methods separated by " + ")
sig <- cand %>% select(gene_id, method) %>%
  separate_rows(method, sep = " \\+ ") %>% mutate(method = trimws(method)) %>% distinct()
sig_of <- function(m) unique(sig$gene_id[sig$method == m])

# Historical analysable sets (as tested in the manuscript; checked against Table 4)
an_2sp_mkt <- two$gene_id[mk_filter(two$num_pol_NS, two$num_pol_S, two$Dn_counts, two$Ds_counts)]
an_2sp_imp <- two$gene_id[mk_filter(two$PnNeutral,  two$num_pol_S, two$Dn_counts, two$Ds_counts)]
an_bs_mkt  <- bs$gene_id[mk_filter(bs$num_pol_NS, bs$num_pol_S, bs$Dn_branch_specific, bs$Ds_branch_specific)]
an_bs_imp  <- bs$gene_id[mk_filter(bs$PnNeutral,  bs$num_pol_S, bs$Dn_branch_specific, bs$Ds_branch_specific)]

hist_check <- tibble(
  species = SPECIES,
  set = c("MKT 2sp", "impMKT 2sp", "BS MKT", "BS impMKT"),
  n_analysable = c(length(an_2sp_mkt), length(an_2sp_imp), length(an_bs_mkt), length(an_bs_imp)),
  n_significant_candidates_file = c(length(sig_of("MKT 2sp")), length(sig_of("impMKT 2sp")),
                                    length(sig_of("BS MKT")), length(sig_of("BS impMKT"))),
  n_significant_within_analysable = c(sum(sig_of("MKT 2sp") %in% an_2sp_mkt), sum(sig_of("impMKT 2sp") %in% an_2sp_imp),
                                      sum(sig_of("BS MKT") %in% an_bs_mkt), sum(sig_of("BS impMKT") %in% an_bs_imp)))
wt(hist_check, "00_historical_sets_check")

# Polymorphism of the two frameworks (different alignments)
poly_cmp <- inner_join(bs %>% select(gene_id, Pn_bs = num_pol_NS, Ps_bs = num_pol_S, PnN_bs = PnNeutral),
                       two %>% select(gene_id, Pn_2s = num_pol_NS, Ps_2s = num_pol_S, PnN_2s = PnNeutral),
                       by = "gene_id")
wt(tibble(species = SPECIES, genes_in_both_tables = nrow(poly_cmp),
          Pn_identical = sum(poly_cmp$Pn_bs == poly_cmp$Pn_2s, na.rm = TRUE),
          Ps_identical = sum(poly_cmp$Ps_bs == poly_cmp$Ps_2s, na.rm = TRUE),
          PnNeutral_identical = sum(poly_cmp$PnN_bs == poly_cmp$PnN_2s, na.rm = TRUE),
          PnNeutral_above_Pn_bs_table = sum(bs$PnNeutral > bs$num_pol_NS, na.rm = TRUE),
          PnNeutral_non_NA_bs_table = sum(!is.na(bs$PnNeutral))),
   "00_polymorphism_two_tables")

# CODEML branch model: focal + outgroup per gene
br <- read_tsv(file.path(PARSED, "branch_branches_results.tsv"), show_col_types = FALSE)
cod <- br %>% filter(species_branch %in% c(FOCAL, OUTG)) %>%
  mutate(role = ifelse(species_branch == FOCAL, "f", "o")) %>%
  select(gene_id_codeml = gene_id, ortholog, role, N, S, dNdS, NdN, SdS) %>%
  pivot_wider(names_from = role, values_from = c(N, S, dNdS, NdN, SdS))
ok_num <- function(...) Reduce(`&`, lapply(list(...), function(x) !is.na(x) & is.finite(x) & x >= 0))
cod <- cod %>% mutate(usable = ok_num(N_f, S_f, NdN_f, SdS_f, NdN_o, SdS_o) &
                        !is.na(dNdS_f) & dNdS_f < 999 & !is.na(dNdS_o) & dNdS_o < 999)
stopifnot(!any(duplicated(cod$ortholog)), !any(duplicated(bs$HOG[!is.na(bs$HOG)])))

d <- bs %>% select(gene_id, ortholog = HOG, Pn = num_pol_NS, Ps = num_pol_S, PnNeutral,
                   Dn_hist = Dn_branch_specific, Ds_hist = Ds_branch_specific,
                   DoS_hist_BS_MKT = DoS_branch_specific_MKT, p_hist_BS_MKT = branch_specific_MKT_pvalue,
                   DoS_hist_BS_imp = DoS_branch_specific_impMKT, p_hist_BS_imp = branch_specific_impMKT_pvalue) %>%
  inner_join(cod, by = "ortholog") %>%
  left_join(two %>% select(gene_id, DoS_hist_2sp_MKT = DoS_MKT_standard, p_hist_2sp_MKT = standard_MKT_pvalue,
                           DoS_hist_2sp_imp = DoS_impMKT_standard, p_hist_2sp_imp = standard_impMKT_pvalue),
            by = "gene_id") %>%
  mutate(Dn_A = NdN_f, Ds_A = SdS_f, Dn_B = NdN_f + NdN_o, Ds_B = SdS_f + SdS_o)
note("%s: %d genes in branch-specific table, %d with CODEML output, %d usable", SPECIES,
     nrow(bs), nrow(d), sum(d$usable))

# Branch check: focal branch of the branch-model run is the foreground species
wt(br %>% count(species_focal, species_branch), "00_branches_present")

# -----------------------------------------------------------------------------
# Per-test analysis
# -----------------------------------------------------------------------------
TESTS <- list(
  MKT    = list(pn = "Pn",        two = "MKT 2sp",    bsm = "BS MKT",    an2 = an_2sp_mkt, anb = an_bs_mkt),
  impMKT = list(pn = "PnNeutral", two = "impMKT 2sp", bsm = "BS impMKT", an2 = an_2sp_imp, anb = an_bs_imp))

boot_median <- function(x) {
  n <- length(x)
  b <- vapply(seq_len(N_BOOT), function(r) median(x[sample.int(n, n, TRUE)]), numeric(1))
  unname(quantile(b, c(0.025, 0.975)))
}

per_gene <- list(); summ <- list(); cats <- list()
for (tn in names(TESTS)) {
  tt <- TESTS[[tn]]
  g <- d %>% mutate(
    test = tn,
    Pn_used = .data[[tt$pn]],
    poly_ok = poly_filter(Pn_used, Ps),
    DoS_A = compute_dos(Pn_used, Ps, Dn_A, Ds_A),
    DoS_B = compute_dos(Pn_used, Ps, Dn_B, Ds_B),
    analysable_AB = usable & poly_ok & !is.na(DoS_A) & !is.na(DoS_B),
    dDoS = DoS_A - DoS_B,
    sign_A = sign(DoS_A), sign_B = sign(DoS_B),
    sign_change = analysable_AB & sign_A != sign_B,
    hist_sig_2sp = gene_id %in% sig_of(tt$two),
    hist_sig_BS  = gene_id %in% sig_of(tt$bsm),
    hist_analysable_both = gene_id %in% intersect(tt$an2, tt$anb),
    hist_category = case_when(
      !hist_analysable_both ~ "not analysable by both (historical)",
      hist_sig_2sp & hist_sig_BS ~ "both significant",
      hist_sig_2sp ~ "two-species only",
      hist_sig_BS ~ "branch-specific only",
      TRUE ~ "neither significant"))
  per_gene[[tn]] <- g

  x <- g %>% filter(analysable_AB)
  wx <- suppressWarnings(wilcox.test(x$DoS_A, x$DoS_B, paired = TRUE, exact = FALSE, conf.int = TRUE))
  ci <- boot_median(x$dDoS)
  summ[[tn]] <- tibble(
    species = SPECIES, test = tn, P_N_column = tt$pn,
    n_genes_A_and_B = nrow(x),
    median_DoS_A = median(x$DoS_A), median_DoS_B = median(x$DoS_B),
    median_dDoS = median(x$dDoS), boot_ci_median_low = ci[1], boot_ci_median_high = ci[2],
    hodges_lehmann = unname(wx$estimate), hl_ci_low = wx$conf.int[1], hl_ci_high = wx$conf.int[2],
    wilcoxon_V = unname(wx$statistic), wilcoxon_p = wx$p.value,
    n_positive = sum(x$dDoS > 0), n_negative = sum(x$dDoS < 0), n_zero = sum(x$dDoS == 0),
    n_DoS_A_pos = sum(x$DoS_A > 0), n_DoS_B_pos = sum(x$DoS_B > 0),
    n_sign_change = sum(x$sign_change), n_sign_pos_to_neg = sum(x$sign_A > 0 & x$sign_B < 0),
    n_sign_neg_to_pos = sum(x$sign_A < 0 & x$sign_B > 0))

  cats[[tn]] <- g %>% filter(hist_analysable_both) %>% group_by(test, hist_category) %>%
    summarise(n_genes = n(), n_with_new_AB = sum(analysable_AB),
              median_DoS_A = median(DoS_A[analysable_AB]), median_DoS_B = median(DoS_B[analysable_AB]),
              median_dDoS = median(dDoS[analysable_AB]),
              n_DoS_A_pos = sum(DoS_A[analysable_AB] > 0), n_DoS_B_pos = sum(DoS_B[analysable_AB] > 0),
              n_A_pos_B_nonpos = sum(DoS_A[analysable_AB] > 0 & DoS_B[analysable_AB] <= 0),
              n_A_nonpos_B_pos = sum(DoS_A[analysable_AB] <= 0 & DoS_B[analysable_AB] > 0),
              .groups = "drop") %>% mutate(species = SPECIES, .before = 1)
}
pg <- bind_rows(per_gene); sm <- bind_rows(summ); ct <- bind_rows(cats)

cols_out <- c("species", "test", "gene_id", "ortholog", "gene_id_codeml", "Pn_used", "Ps",
              "Dn_A", "Ds_A", "Dn_B", "Ds_B", "DoS_A", "DoS_B", "dDoS", "sign_change",
              "usable", "poly_ok", "analysable_AB",
              "hist_analysable_both", "hist_sig_2sp", "hist_sig_BS", "hist_category",
              "Dn_hist", "Ds_hist", "DoS_hist_BS_MKT", "p_hist_BS_MKT", "DoS_hist_BS_imp", "p_hist_BS_imp",
              "DoS_hist_2sp_MKT", "p_hist_2sp_MKT", "DoS_hist_2sp_imp", "p_hist_2sp_imp")
pg <- pg %>% mutate(species = SPECIES)
wt(pg %>% filter(test == "MKT") %>% select(all_of(cols_out)), "01_per_gene_MKT")
wt(pg %>% filter(test == "impMKT") %>% select(all_of(cols_out)), "01_per_gene_impMKT")
wt(sm, "02_summary_A_vs_B")
wt(ct, "03_historical_categories_vs_A_B")

top <- pg %>% filter(analysable_AB) %>% group_by(test) %>%
  slice_max(abs(dDoS), n = 25, with_ties = FALSE) %>% ungroup() %>%
  select(test, gene_id, ortholog, hist_category, Dn_A, Ds_A, Dn_B, Ds_B, DoS_A, DoS_B, dDoS, sign_change)
wt(top, "04_top25_largest_dDoS")
wt(pg %>% filter(sign_change) %>% select(test, gene_id, ortholog, hist_category, DoS_A, DoS_B, dDoS) %>%
     arrange(test, desc(abs(dDoS))), "05_sign_changes")

# Historical branch-specific positives: does the unrounded DoS keep the sign?
keep_sig <- pg %>% filter(hist_sig_BS) %>% group_by(test) %>%
  summarise(n_hist_BS_significant = n(), n_with_new_AB = sum(analysable_AB),
            n_DoS_A_pos = sum(analysable_AB & DoS_A > 0), n_DoS_B_pos = sum(analysable_AB & DoS_B > 0),
            n_DoS_A_and_B_pos = sum(analysable_AB & DoS_A > 0 & DoS_B > 0),
            median_DoS_hist = median(ifelse(test == "MKT", DoS_hist_BS_MKT, DoS_hist_BS_imp), na.rm = TRUE),
            median_DoS_A = median(DoS_A[analysable_AB]), median_DoS_B = median(DoS_B[analysable_AB]),
            spearman_hist_vs_A = cor(ifelse(test == "MKT", DoS_hist_BS_MKT, DoS_hist_BS_imp)[analysable_AB],
                                     DoS_A[analysable_AB], method = "spearman"),
            .groups = "drop") %>% mutate(species = SPECIES, .before = 1)
wt(keep_sig, "06_historical_BS_positives_unrounded_DoS")

# -----------------------------------------------------------------------------
# Figures
# -----------------------------------------------------------------------------
PAL <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", yellow = "#eda100")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"; MUTED <- "#b5b4ae"
CAT_COL <- c("both significant" = PAL[["blue"]], "two-species only" = PAL[["orange"]],
             "branch-specific only" = PAL[["aqua"]], "neither significant" = MUTED)
theme_rev <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
        plot.title = element_text(colour = INK, face = "bold", size = 11),
        plot.subtitle = element_text(colour = INK2, size = 8.5),
        strip.text = element_text(colour = INK, face = "bold"),
        legend.title = element_blank(), legend.text = element_text(colour = INK2),
        plot.background = element_rect(fill = "white", colour = NA))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGS, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIGS, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
}
sp_lab <- paste0(if (SPECIES == "urartu") "T. " else "Ae. ", SPECIES)
ab <- pg %>% filter(analysable_AB)

# F1 — historical UpSet (reference only)
for (tn in names(TESTS)) {
  tt <- TESTS[[tn]]
  u <- tibble(gene_id = intersect(tt$an2, tt$anb)) %>%
    mutate(!!tt$two := gene_id %in% sig_of(tt$two), !!tt$bsm := gene_id %in% sig_of(tt$bsm)) %>%
    filter(.data[[tt$two]] | .data[[tt$bsm]])
  if (sum(u[[tt$two]]) == 0 || sum(u[[tt$bsm]]) == 0) {   # UpSet needs two non-empty sets
    note("%s: historical UpSet skipped (%s: %d, %s: %d significant genes analysable by both)",
         tn, tt$two, sum(u[[tt$two]]), tt$bsm, sum(u[[tt$bsm]]))
    next
  }
  p <- upset(as.data.frame(u), c(tt$two, tt$bsm), min_size = 1, width_ratio = 0.25,
             base_annotations = list("Genes" = intersection_size(fill = PAL[["blue"]])),
             set_sizes = upset_set_size(geom = geom_bar(fill = PAL[["blue"]]))) +
    plot_annotation(
      title = paste0(sp_lab, " — HISTORICAL ", tn, " candidates (reference only)"),
      subtitle = paste0("Fisher p < 0.05 and DoS > 0 on rounded counts, as in the submitted manuscript; ",
                        length(intersect(tt$an2, tt$anb)), " genes analysable by both methods.\n",
                        "Not recomputed: Fisher is not valid on CODEML expected counts."),
      theme = theme(plot.title = element_text(face = "bold", size = 11, colour = INK),
                    plot.subtitle = element_text(size = 8.5, colour = INK2)))
  save_fig(p, paste0("fig1_historical_upset_", tn), 8, 5)
}

# F2 — DoS A vs B distributions
f2 <- ab %>% select(test, DoS_A, DoS_B) %>% pivot_longer(c(DoS_A, DoS_B), names_to = "v", values_to = "DoS") %>%
  mutate(v = recode(v, DoS_A = "A — focal branch", DoS_B = "B — focal + outgroup"),
         test = factor(test, levels = names(TESTS))) %>%
  ggplot(aes(DoS, colour = v)) + geom_density(linewidth = 0.7, adjust = 1.2) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  facet_wrap(~ test) + scale_colour_manual(values = unname(PAL[c("blue", "orange")])) +
  labs(title = paste0(sp_lab, " — DoS with divergence A and B (same branch-model run)"),
       subtitle = "P_N integer (num_pol_NS for MKT, PnNeutral for impMKT); D_N, D_S unrounded; no D_N/D_S >= 1 filter",
       x = "DoS", y = "Density") + theme_rev + theme(legend.position = "top")
save_fig(f2, "fig2_DoS_A_vs_B_distributions", 9, 4)

# F3 — distribution of ΔDoS
lab3 <- sm %>% mutate(test = factor(test, levels = names(TESTS)),
  label = sprintf("n = %d\nmedian %.4f [%.4f, %.4f]\nHodges-Lehmann %.4f [%.4f, %.4f]\nWilcoxon p = %.2g\n+%d / −%d / 0: %d",
                  n_genes_A_and_B, median_dDoS, boot_ci_median_low, boot_ci_median_high,
                  hodges_lehmann, hl_ci_low, hl_ci_high, wilcoxon_p, n_positive, n_negative, n_zero))
f3 <- ab %>% mutate(test = factor(test, levels = names(TESTS))) %>%
  ggplot(aes(dDoS)) +
  geom_histogram(bins = 70, fill = PAL[["blue"]], colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_vline(data = sm %>% mutate(test = factor(test, levels = names(TESTS))),
             aes(xintercept = median_dDoS), colour = PAL[["orange"]], linewidth = 0.6) +
  geom_text(data = lab3, aes(x = Inf, y = Inf, label = label), hjust = 1.03, vjust = 1.1,
            size = 2.4, colour = INK2, lineheight = 0.9) +
  facet_wrap(~ test) +
  coord_cartesian(xlim = quantile(ab$dDoS, c(0.005, 0.995))) +
  labs(title = paste0(sp_lab, " — ΔDoS = DoS_A − DoS_B per gene"),
       subtitle = "Orange: median ΔDoS; x axis limited to the central 99% of genes. Comparison of estimated DoS, not a test of selection.",
       x = "ΔDoS", y = "Genes") + theme_rev
save_fig(f3, "fig3_dDoS_distribution", 9, 4)

# F4 — genes whose DoS changes most
lab_genes <- ab %>% group_by(test) %>% slice_max(abs(dDoS), n = 8, with_ties = FALSE) %>% ungroup()
CAT_COL4 <- c(CAT_COL, "not analysable by both (historical)" = "#dcdbd5")
f4 <- ab %>% mutate(hist_category = factor(hist_category, levels = names(CAT_COL4)),
                    test = factor(test, levels = names(TESTS))) %>%
  arrange(desc(as.integer(hist_category))) %>%   # grey first, coloured categories on top
  ggplot(aes(DoS_B, DoS_A, colour = hist_category)) +
  geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.3, linetype = "dashed") +
  geom_hline(yintercept = 0, colour = GRID) + geom_vline(xintercept = 0, colour = GRID) +
  geom_point(size = 0.9, alpha = 0.6) +
  geom_text_repel(data = lab_genes %>% mutate(test = factor(test, levels = names(TESTS))),
                  aes(label = gene_id), colour = INK, size = 2.2, min.segment.length = 0, max.overlaps = 20) +
  scale_colour_manual(values = CAT_COL4, drop = FALSE) +
  facet_wrap(~ test) +
  labs(title = paste0(sp_lab, " — per-gene DoS, A (focal) vs B (focal + outgroup)"),
       subtitle = "Colour: historical category (submitted analysis). Labelled: 8 largest |ΔDoS| per test. Dashed: DoS_A = DoS_B.",
       x = "DoS_B (focal + outgroup)", y = "DoS_A (focal branch)") +
  theme_rev + theme(legend.position = "top") + guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
save_fig(f4, "fig4_DoS_A_vs_B_per_gene", 10, 5.5)

# F5 — historical categories: DoS A and B
f5 <- pg %>% filter(analysable_AB, hist_category %in% names(CAT_COL)) %>%
  select(test, hist_category, DoS_A, DoS_B) %>%
  pivot_longer(c(DoS_A, DoS_B), names_to = "v", values_to = "DoS") %>%
  mutate(v = recode(v, DoS_A = "A — focal", DoS_B = "B — focal + outgroup"),
         hist_category = factor(hist_category, levels = names(CAT_COL)),
         test = factor(test, levels = names(TESTS))) %>%
  ggplot(aes(hist_category, DoS, fill = v)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.4, width = 0.6, colour = INK2, linewidth = 0.3,
               position = position_dodge(width = 0.7)) +
  scale_fill_manual(values = unname(PAL[c("blue", "orange")])) +
  facet_wrap(~ test) +
  labs(title = paste0(sp_lab, " — unrounded DoS A and B by historical category"),
       subtitle = "Categories from the submitted analysis (rounded counts, Fisher); DoS recomputed without rounding D_N, D_S",
       x = NULL, y = "DoS") +
  theme_rev + theme(legend.position = "top", axis.text.x = element_text(angle = 20, hjust = 1))
save_fig(f5, "fig5_DoS_by_historical_category", 10, 5)

writeLines(capture.output(sessionInfo()), file.path(OUTDIR, "sessionInfo.txt"))
note("seed = %d, n_boot = %d; outputs in %s", SEED, N_BOOT, OUTDIR)
