#!/usr/bin/env Rscript
# =============================================================================
# point2_stratified_alpha.R — pooled α at equal information per gene (V20)
# =============================================================================
# User request (V20): pooled α for every estimate, including B (focal +
# outgroup), on all genes, then on matched draws of genes stratified as in
# point 7.a, reporting branch lengths.
#   - estimates and gene sets: as in points 2–3 (revision_analyses.R): no
#     divergence filter, all genes with P_S + D_S > 0
#       2sp MKT / 2sp impMKT : Files S11–S14, counted divergence
#       BS MKT / impMKT A    : focal branch, branch model, unrounded
#       BS MKT / impMKT B    : focal + outgroup, branch model, unrounded
#   - matching (7.a): 5 × 5 quintile classes of P_N + P_S and D_N + D_S of
#     the same estimate (10 × 10 sensitivity); 1000 draws of outcrosser
#     genes with the selfer class composition
#   - comparisons: each selfer × outcrosser pair, and the two selfers merged
#     vs the two outcrossers merged
#   - statistics: α_TG; median t of the genes (A: t focal; B and 2sp: t
#     focal + outgroup, CODEML branch model; for 2sp only genes present in
#     the CODEML run, coverage reported)
# USAGE (from revision_G3/): Rscript scripts/analysis/point2_stratified_alpha.R [R] [seed]
# OUTPUTS outputs/point2_stratified/{tables,figures}/
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr); library(ggplot2)
})
source("scripts/analysis/matching_helpers.R")
args <- commandArgs(trailingOnly = TRUE)
R_DRAWS <- if (length(args) >= 1) as.integer(args[1]) else 1000L
SEED    <- if (length(args) >= 2) as.integer(args[2]) else 20261103L
set.seed(SEED)
OUT <- "outputs/point2_stratified"; TABLES <- file.path(OUT, "tables"); FIGS <- file.path(OUT, "figures")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE); dir.create(FIGS, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, n) write_tsv(x, file.path(TABLES, paste0(n, ".tsv")), na = "NA")

EST <- c("Two-species MKT", "Two-species impMKT", "BS MKT A (focal)", "BS impMKT A (focal)",
         "BS MKT B (focal + outgroup)", "BS impMKT B (focal + outgroup)")
load_sp <- function(sp) {
  tt <- load_t(sp)
  two <- read_tsv(list.files(file.path(SUPP, "05_two_species_MKT_stats"), paste0("_", sp, "\\.tsv$"), full.names = TRUE),
                  show_col_types = FALSE, guess_max = 1e5) %>% left_join(tt, by = "gene_id")
  g <- read_tsv(file.path("outputs/reevaluation_A_vs_B", sp, "tables", "shortlist_01_per_gene_all_tests.tsv"),
                show_col_types = FALSE) %>% filter(usable_br, !is.na(Pn_used)) %>% left_join(tt, by = "gene_id")
  bs <- function(tn, v, lab) g %>% filter(test == tn) %>%
    transmute(Pn = Pn_used, Ps, Dn = .data[[paste0("Dn_", v)]], Ds = .data[[paste0("Ds_", v)]],
              t = if (v == "A") t_focal else t_path, estimate = lab)
  bind_rows(
    two %>% transmute(Pn = num_pol_NS, Ps = num_pol_S, Dn = Dn_counts, Ds = Ds_counts, t = t_path, estimate = EST[1]),
    two %>% transmute(Pn = PnNeutral, Ps = num_pol_S, Dn = Dn_counts, Ds = Ds_counts, t = t_path, estimate = EST[2]),
    bs("MKT", "A", EST[3]), bs("impMKT", "A", EST[4]), bs("MKT", "B", EST[5]), bs("impMKT", "B", EST[6])) %>%
    filter(!is.na(Pn), !is.na(Ps), !is.na(Dn), !is.na(Ds), Ps + Ds > 0) %>%
    mutate(species = sp, info_P = Pn + Ps, info_D = Dn + Ds, info_T = t)
}
dat <- map_dfr(names(MATING), load_sp)

stats_fun <- function(x) c(alpha_TG = alpha_tg(x$Pn, x$Ps, x$Dn, x$Ds),
                           median_t = median(x$t, na.rm = TRUE), frac_with_t = mean(!is.na(x$t)))

# All genes, unmatched (check: n_genes and α equal the points 2–3 table)
all_genes <- dat %>% group_by(species, mating = MATING[species], estimate) %>%
  summarise(n_genes = n(), alpha_TG = alpha_tg(Pn, Ps, Dn, Ds), median_t = median(t, na.rm = TRUE),
            n_with_t = sum(!is.na(t)), .groups = "drop")
wt(all_genes, "00_all_genes_alpha_and_t")

cmp <- bind_rows(
  expand_grid(selfer = names(MATING)[MATING == "selfing"], outcrosser = names(MATING)[MATING == "outcrossing"]),
  tibble(selfer = "tauschii + urartu", outcrosser = "speltoides + mutica"))
split_sp <- function(x) strsplit(x, " + ", fixed = TRUE)[[1]]
res <- pmap_dfr(cmp, function(selfer, outcrosser) map_dfr(EST, function(e) map_dfr(c(5, 10), function(q) {
  s <- dat %>% filter(species %in% split_sp(selfer), estimate == e)
  o <- dat %>% filter(species %in% split_sp(outcrosser), estimate == e)
  run_matched(s, o, q, stats_fun, R_DRAWS) %>% mutate(selfer = selfer, outcrosser = outcrosser, estimate = e, .before = 1)
}) %>% bind_rows(
  # V21 sensitivity: t as third matching variable (5 × 5 × 5), genes with t only
  run_matched(dat %>% filter(species %in% split_sp(selfer), estimate == e),
              dat %>% filter(species %in% split_sp(outcrosser), estimate == e),
              5, stats_fun, R_DRAWS, vars = c("info_P", "info_D", "info_T")) %>%
    mutate(selfer = selfer, outcrosser = outcrosser, estimate = e, .before = 1))))
wt(res, "01_matched_alpha_and_t")

# Figures: α_TG and median t, selfer vs matched outcrosser draws
plot_cls <- function(cl, fname, ttl, sub) {
PAL <- c(blue = "#2a78d6", orange = "#eb6834"); INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
fd <- res %>% filter(classes == cl, statistic %in% c("alpha_TG", "median_t")) %>%
  mutate(pair = factor(paste(selfer, "vs", outcrosser), levels = rev(unique(paste(cmp$selfer, "vs", cmp$outcrosser)))),
         estimate = factor(estimate, levels = EST),
         statistic = recode(statistic, alpha_TG = "alpha_TG (1 - NI_TG)", median_t = "median branch length t of the genes"))
f <- ggplot(fd, aes(y = pair)) +
  geom_errorbarh(aes(xmin = outcrosser_q025, xmax = outcrosser_q975, colour = "outcrosser, matched draws (95%)"), height = 0, linewidth = 0.8) +
  geom_point(aes(x = outcrosser_median, colour = "outcrosser, matched draws (95%)"), size = 1.8) +
  geom_point(aes(x = selfer_value, colour = "selfer"), size = 2.3, shape = 18) +
  facet_grid(estimate ~ statistic, scales = "free_x", labeller = labeller(estimate = label_wrap_gen(16))) +
  scale_colour_manual(values = c("outcrosser, matched draws (95%)" = PAL[["blue"]], "selfer" = PAL[["orange"]])) +
  labs(title = ttl, subtitle = sub,
       x = NULL, y = NULL, colour = NULL) +
  theme_minimal(base_size = 8.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = INK), axis.text = element_text(colour = INK2),
        legend.position = "top", plot.title = element_text(face = "bold", colour = INK),
        plot.subtitle = element_text(colour = INK2, size = 7), plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(FIGS, paste0(fname, ".png")), f, width = 11, height = 10, dpi = 300)
ggsave(file.path(FIGS, paste0(fname, ".pdf")), f, width = 11, height = 10, device = cairo_pdf)
}
plot_cls("5x5", "fig_point2_stratified_alpha", "Point 2 — pooled alpha at equal information per gene",
         sprintf("All genes of points 2-3 (no divergence filter); 5 x 5 quintile classes of P_N + P_S and D_N + D_S of each estimate; %d draws. t: A = focal; B and 2sp = focal + outgroup (2sp: genes with CODEML t only)", R_DRAWS))
plot_cls("5x5x5", "fig_point2_stratified_alpha_sensitivity_t", "Point 2 (sensitivity) — matching also on branch length t",
         sprintf("5 x 5 x 5 quintile classes of P_N + P_S, D_N + D_S and t; genes with CODEML t only (2sp: 28-41%% of genes); %d draws", R_DRAWS))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("done:", nrow(res), "rows\n")
