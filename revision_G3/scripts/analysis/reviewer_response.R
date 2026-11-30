#!/usr/bin/env Rscript
# =============================================================================
# reviewer_response.R — one figure and one table per reviewer point (V18)
# =============================================================================
# Builds outputs/reviewer_response/point<N>_*/ from the verified outputs of
# revision_analyses.R, shortlist_and_concordance.R, figure3_cross_species.R,
# point7_pooled_555.R and combine_species.R. New calculations here:
#   - point 3: α_TG of the submitted gene sets (rounded divergence, submitted
#     filters) next to the revised α (unrounded, no divergence filter), with
#     the same estimator and bootstrap as points 2–3;
#   - point 6: Figure 3 pairs with divergence C (focal branch, M0) next to
#     A and B (branch model).
# Point 8 has no data figure: the expression-enrichment results exist only as
# images (article/expression_figures/); the table lists the manuscript
# statements to soften, with their source lines.
# USAGE (from revision_G3/): Rscript scripts/analysis/reviewer_response.R [n_boot] [seed]
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr); library(ggplot2); library(stringr)
})
args <- commandArgs(trailingOnly = TRUE)
N_BOOT <- if (length(args) >= 1) as.integer(args[1]) else 1000L
SEED   <- if (length(args) >= 2) as.integer(args[2]) else 20261103L
set.seed(SEED)
SUPP <- "../../supplemental_pdf/supplemental_files"
SUM  <- "outputs/summary/tables"
OUT  <- "outputs/reviewer_response"
SPECIES <- c("speltoides", "mutica", "tauschii", "urartu")
MATING  <- c(speltoides = "outcrossing", mutica = "outcrossing", tauschii = "selfing", urartu = "selfing")
LAB     <- c(speltoides = "Ae. speltoides", mutica = "Ae. mutica", tauschii = "Ae. tauschii", urartu = "T. urartu")
PAL <- c(speltoides = "#2a78d6", mutica = "#eb6834", tauschii = "#1baf7a", urartu = "#eda100")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        axis.text = element_text(colour = INK2), strip.text = element_text(face = "bold", colour = INK),
        plot.title = element_text(face = "bold", colour = INK), plot.subtitle = element_text(colour = INK2, size = 8),
        legend.position = "top", legend.title = element_blank(), plot.background = element_rect(fill = "white", colour = NA))
spf <- function(x) factor(LAB[x], levels = LAB)
save_point <- function(dir, tab, p, w, h) {
  d <- file.path(OUT, dir); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  write_tsv(tab, file.path(d, paste0("table_", dir, ".tsv")), na = "NA")
  if (!is.null(p)) {
    ggsave(file.path(d, paste0("figure_", dir, ".png")), p, width = w, height = h, dpi = 300)
    ggsave(file.path(d, paste0("figure_", dir, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  }
}
rd <- function(f) read_tsv(f, show_col_types = FALSE, guess_max = 1e5)

# -----------------------------------------------------------------------------
# Point 1 — fraction of genes whose margins permit significance
# -----------------------------------------------------------------------------
p1 <- rd(file.path(SUM, "all_point1_attainable_significance.tsv")) %>%
  select(species, mating_system, test, n_tested, n_attainable, frac_attainable, mean_test_size,
         expected_false_pos, n_positive)
f1 <- p1 %>% mutate(species = spf(species)) %>%
  select(species, test, `Fraction of tested genes with attainable p < 0.05` = frac_attainable,
         `Mean exact test size (nominal 0.05)` = mean_test_size) %>%
  pivot_longer(-c(species, test)) %>%
  ggplot(aes(test, value, fill = species)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  facet_wrap(~ name, scales = "free_y") + scale_fill_manual(values = setNames(PAL, LAB)) +
  labs(title = "Point 1 — genes whose MK table margins permit significance",
       subtitle = "Exact conditional enumeration of the Fisher test on the margins of each gene, tests as run in the manuscript",
       x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_point("point1_attainable_significance", p1, f1, 10, 4.5)

# -----------------------------------------------------------------------------
# Point 2 — pooled genome-wide α with CI
# -----------------------------------------------------------------------------
p2 <- rd(file.path(SUM, "all_point2_3_pooled_alpha.tsv")) %>%
  select(species, mating_system, estimate, n_genes, alpha_TG, ci_low, ci_high, alpha_FWW)
EST_MAP <- c("Two-species MKT" = "Two-species MKT", "Two-species impMKT" = "Two-species impMKT",
             "BS MKT A (focal)" = "Branch-specific MKT (A, focal)", "BS impMKT A (focal)" = "Branch-specific impMKT (A, focal)",
             "BS MKT B (focal + outgroup)" = "MKT (B, focal + outgroup)", "BS impMKT B (focal + outgroup)" = "impMKT (B, focal + outgroup)")
t2 <- rd("outputs/point2_stratified/tables/00_all_genes_alpha_and_t.tsv") %>%
  transmute(species, estimate = unname(EST_MAP[estimate]), median_t, n_with_t)
p2 <- p2 %>% left_join(t2, by = c("species", "estimate"))
f2 <- p2 %>% filter(!grepl("\\(C,", estimate)) %>%
  mutate(species = spf(species), estimate = factor(estimate, levels = rev(unique(estimate[!grepl("\\(C,", estimate)]))),
         tlab = sprintf("t = %.3f", median_t)) %>%
  ggplot(aes(alpha_TG, estimate, colour = species)) +
  geom_text(aes(x = 0.55, label = tlab), position = position_dodge(width = 0.7), size = 2.3, hjust = 0, show.legend = FALSE) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, position = position_dodge(width = 0.7)) +
  geom_point(position = position_dodge(width = 0.7), size = 1.8) +
  scale_colour_manual(values = setNames(PAL, LAB)) +
  labs(title = "Point 2 — pooled genome-wide α = 1 − NI_TG with 95% gene-bootstrap CI",
       subtitle = "All genes, no divergence filter; A = focal branch, B = focal + outgroup (same CODEML run, unrounded).\nRight: median t of the genes (A: focal; B and two-species: focal + outgroup; two-species: genes with CODEML t only)",
       x = expression(alpha[TG]), y = NULL) + th + scale_x_continuous(expand = expansion(mult = c(0.02, 0.2)))
save_point("point2_pooled_alpha", p2, f2, 9, 6)
# stratified draws (point2_stratified_alpha.R): α and branch length at equal information
d2 <- file.path(OUT, "point2_pooled_alpha")
file.copy(c("outputs/point2_stratified/tables/00_all_genes_alpha_and_t.tsv", "outputs/point2_stratified/tables/01_matched_alpha_and_t.tsv",
            "outputs/point2_stratified/figures/fig_point2_stratified_alpha.png", "outputs/point2_stratified/figures/fig_point2_stratified_alpha.pdf"),
          file.path(d2, c("table_point2_all_genes_alpha_and_t.tsv", "table_point2_stratified_alpha_and_t.tsv",
                          "figure_point2_stratified_alpha.png", "figure_point2_stratified_alpha.pdf")), overwrite = TRUE)
file.copy(paste0("outputs/point2_stratified/figures/fig_point2_stratified_alpha_sensitivity_t", c(".png", ".pdf")),
          file.path(d2, paste0("figure_point2_stratified_alpha_sensitivity_t", c(".png", ".pdf"))), overwrite = TRUE)

# -----------------------------------------------------------------------------
# Point 3 — submitted (rounded, filtered) vs revised (unrounded, all genes)
# -----------------------------------------------------------------------------
pooled_alpha <- function(Pn, Ps, Dn, Ds) {
  w <- Ps + Ds
  ok <- !is.na(Pn) & !is.na(Ps) & !is.na(Dn) & !is.na(Ds) & w > 0
  num <- (Ds * Pn / w)[ok]; den <- (Ps * Dn / w)[ok]; G <- length(num)
  boot <- vapply(seq_len(N_BOOT), function(b) { i <- sample.int(G, G, replace = TRUE); 1 - sum(num[i]) / sum(den[i]) }, numeric(1))
  tibble(n_genes = G, alpha_TG = 1 - sum(num) / sum(den),
         ci_low = unname(quantile(boot, 0.025)), ci_high = unname(quantile(boot, 0.975)))
}
sub_alpha <- map_dfr(SPECIES, function(sp) {
  bs <- read_csv(list.files(file.path(SUPP, "04_branch_specific_MKT_stats"), paste0("_", sp, "\\.csv$"), full.names = TRUE),
                 show_col_types = FALSE, guess_max = 1e5)
  two <- rd(list.files(file.path(SUPP, "05_two_species_MKT_stats"), paste0("_", sp, "\\.tsv$"), full.names = TRUE))
  m  <- bs %>% filter(branch_specific_MKT == "ANALYZABLE")
  im <- bs %>% filter(branch_specific_impMKT == "ANALYZABLE")
  t2 <- two %>% filter(Standard_MKT == "ANALYZABLE"); i2 <- two %>% filter(standard_impMKT == "ANALYZABLE")
  bind_rows(
    pooled_alpha(t2$num_pol_NS, t2$num_pol_S, t2$Dn_counts, t2$Ds_counts) %>% mutate(estimate = "Two-species MKT"),
    pooled_alpha(i2$PnNeutral, i2$num_pol_S, i2$Dn_counts, i2$Ds_counts) %>% mutate(estimate = "Two-species impMKT"),
    pooled_alpha(m$num_pol_NS, m$num_pol_S, m$Dn_branch_specific, m$Ds_branch_specific) %>% mutate(estimate = "Branch-specific MKT (A, focal)"),
    pooled_alpha(im$PnNeutral, im$num_pol_S, im$Dn_branch_specific, im$Ds_branch_specific) %>% mutate(estimate = "Branch-specific impMKT (A, focal)")) %>%
    mutate(species = sp, version = "submitted: analysable genes, rounded divergence, D_N >= 1 and D_S >= 1")
})
rev_alpha <- p2 %>% filter(!grepl("\\((B|C),", estimate)) %>%
  transmute(n_genes, alpha_TG, ci_low, ci_high, estimate, species,
            version = "revised: all genes, unrounded divergence, no divergence filter")
p3 <- bind_rows(sub_alpha, rev_alpha) %>% mutate(mating_system = MATING[species], .after = species) %>%
  select(species, mating_system, estimate, version, n_genes, alpha_TG, ci_low, ci_high) %>% arrange(species, estimate, version)
VCOL <- c("submitted: analysable genes, rounded divergence, D_N >= 1 and D_S >= 1" = "#b9b8b2",
          "revised: all genes, unrounded divergence, no divergence filter" = "#2a78d6")
f3 <- p3 %>% mutate(species = spf(species), estimate = factor(estimate, levels = rev(unique(p2$estimate)))) %>%
  ggplot(aes(alpha_TG, estimate, colour = version)) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, position = position_dodge(width = 0.6)) +
  geom_point(position = position_dodge(width = 0.6), size = 1.8) +
  facet_wrap(~ species, nrow = 1) + scale_colour_manual(values = VCOL) +
  labs(title = "Point 3 — pooled α from unrounded divergence summed over all genes, vs the submitted gene sets",
       subtitle = "Same estimator (1 − NI_TG) and gene bootstrap; two-species divergence is counted (integer) in both versions, only the gene set changes",
       x = expression(alpha[TG]), y = NULL) + th + guides(colour = guide_legend(nrow = 2))
save_point("point3_unrounded_all_genes", p3, f3, 12, 4.5)

# -----------------------------------------------------------------------------
# Point 4 — genes removed at D_N >= 1 and D_S >= 1 (submitted) vs revised (no filter)
# -----------------------------------------------------------------------------
# Submitted pipeline (Files S7–S10): polymorphism filters, then D_N >= 1 and
# D_S >= 1 on the stored divergence (the filters the reviewer asks about).
# Revised pipeline (V21, user): no divergence filter; A and B unrounded; the
# candidates are defined by DoS_A > 0, ω_F > ω_B and LRT p < 0.05. The
# revised genes are not filtered on divergence; they are only labelled by
# their status in the submitted table (kept / excluded by D_N < 1 / by D_S < 1
# / not in the submitted polymorphism set), with t of A and B.
poly_filter <- function(Pn, Ps) !is.na(Pn) & !is.na(Ps) & (Pn + Ps) >= 5 & Pn >= 1 & Ps >= 1
cat_sub <- function(Dn, Ds) case_when(Dn >= 1 & Ds >= 1 ~ "kept in the submitted analysis",
                                      Ds < 1 ~ "excluded in the submitted analysis by D_S < 1",
                                      TRUE ~ "excluded in the submitted analysis by D_N < 1 only")
p4g <- map_dfr(SPECIES, function(sp) {
  tt <- rd(file.path("outputs/reevaluation_A_vs_B", sp, "tables", "shortlist_S_per_gene_branch_lengths.tsv")) %>%
    filter(usable_branch_model) %>% transmute(gene_id, t_focal = t_focal_branch_model, t_path = t_focal_plus_outgroup_branch_model)
  bs <- read_csv(list.files(file.path(SUPP, "04_branch_specific_MKT_stats"), paste0("_", sp, "\\.csv$"), full.names = TRUE),
                 show_col_types = FALSE, guess_max = 1e5)
  sub_cat <- function(pcol) bs %>% filter(poly_filter(.data[[pcol]], num_pol_S), !is.na(Dn_branch_specific), !is.na(Ds_branch_specific)) %>%
    transmute(gene_id, category = cat_sub(Dn_branch_specific, Ds_branch_specific))
  subm <- bind_rows(sub_cat("num_pol_NS") %>% mutate(test = "MKT"), sub_cat("PnNeutral") %>% mutate(test = "impMKT"))
  new <- rd(file.path("outputs/reevaluation_A_vs_B", sp, "tables", "shortlist_01_per_gene_all_tests.tsv")) %>%
    filter(analysable_A) %>% select(test, gene_id, shortlist)
  bind_rows(
    subm %>% left_join(tt, by = "gene_id") %>%
      mutate(version = "submitted: A rounded, D_N >= 1 and D_S >= 1", shortlist = NA),
    new %>% left_join(subm, by = c("test", "gene_id")) %>% left_join(tt, by = "gene_id") %>%
      mutate(version = "revised: A and B unrounded, no divergence filter",
             category = coalesce(category, "not in the submitted polymorphism set"))) %>%
    mutate(species = sp)
})
p4 <- p4g %>% group_by(species, mating_system = MATING[species], test, version, category) %>%
  summarise(n_genes = n(), median_t_focal_A = median(t_focal, na.rm = TRUE), median_t_focal_plus_outgroup_B = median(t_path, na.rm = TRUE),
            n_with_t = sum(!is.na(t_focal)), n_in_new_shortlist = if (all(is.na(shortlist))) NA_integer_ else sum(shortlist),
            .groups = "drop") %>%
  arrange(species, test, version, category)
VERS <- c("submitted: A rounded, D_N >= 1 and D_S >= 1", "revised: A and B unrounded, no divergence filter")
CATS <- c("not in the submitted polymorphism set", "excluded in the submitted analysis by D_S < 1",
          "excluded in the submitted analysis by D_N < 1 only", "kept in the submitted analysis")
f4d <- p4 %>% mutate(species = spf(species), version = factor(version, levels = rev(VERS)), category = factor(category, levels = CATS),
                     test = factor(test, levels = c("MKT", "impMKT")))
f4lab <- p4g %>% mutate(species = spf(species), version = factor(version, levels = rev(VERS)),
                        test = factor(test, levels = c("MKT", "impMKT"))) %>%
  group_by(species, test, version) %>%
  summarise(total = n(),
            lab = if (first(as.character(version)) == VERS[1])
              sprintf("removed %d; t_A %.3f vs kept %.3f", sum(category != CATS[4]),
                      median(t_focal[category != CATS[4]], na.rm = TRUE), median(t_focal[category == CATS[4]], na.rm = TRUE))
            else sprintf("analysed %d; recovered %d (shortlist %d)", n(),
                         sum(category %in% CATS[2:3]), sum(shortlist[category %in% CATS[2:3]], na.rm = TRUE)),
            .groups = "drop")
f4 <- ggplot(f4d, aes(n_genes, version, fill = category)) + geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(n_genes >= 300, n_genes, "")), position = position_stack(vjust = 0.5), size = 2.4, colour = "white") +
  geom_text(data = f4lab, aes(x = total, y = version, label = lab), inherit.aes = FALSE, hjust = -0.03, size = 2.3, colour = INK2) +
  facet_grid(species ~ test) + scale_x_continuous(expand = expansion(mult = c(0, 0.9))) +
  scale_fill_manual(values = setNames(c("#b9b8b2", "#eda100", "#eb6834", "#2a78d6"), CATS)) +
  labs(title = "Point 4 — genes removed by D_N >= 1 and D_S >= 1 (submitted) and genes recovered without the filter (revised)",
       subtitle = "Genes passing the polymorphism filters. Revised: no divergence filter; candidates = DoS_A > 0, omega_F > omega_B, LRT p < 0.05. Colours = status in the submitted table.\nt (CODEML branch model): t_A = focal; table also gives t focal + outgroup (B) per category",
       x = "Genes", y = NULL, fill = NULL) + th + guides(fill = guide_legend(nrow = 2))
save_point("point4_divergence_filters", p4, f4, 12, 8)
d4 <- file.path(OUT, "point4_divergence_filters")
file.rename(file.path(d4, paste0("figure_point4_divergence_filters", c(".png", ".pdf"))),
            file.path(d4, paste0("figure_point4_BS_recovered_genes", c(".png", ".pdf"))))
file.rename(file.path(d4, "table_point4_divergence_filters.tsv"), file.path(d4, "table_point4_BS_recovered_genes.tsv"))

# V22: every filter of the submitted pipeline, for the four tests (2sp MKT,
# 2sp impMKT, BS MKT, BS impMKT), from revision_analyses.R (point 4):
# removed_sequential = removed at this step given the previous steps;
# removed_alone = genes failing this criterion among all genes with data.
TESTS4 <- c("Two-species MKT", "Two-species impMKT", "Branch-specific MKT", "Branch-specific impMKT")
CRIT <- c("Pn + Ps >= 5", "Pn >= 1", "Ps >= 1", "Dn >= 1", "Ds >= 1")
attr4 <- rd(file.path(SUM, "all_point4_filter_attrition.tsv")) %>%
  mutate(filter_type = ifelse(criterion %in% CRIT[1:3], "polymorphism", "divergence"), .after = criterion)
# Genes gained for the pooled α: the revised α (points 2–3) uses all genes
# with P_S + D_S > 0 (no polymorphism or divergence filter)
alpha_n <- rd(file.path(SUM, "all_point2_3_pooled_alpha.tsv")) %>%
  filter(estimate %in% c("Two-species MKT", "Two-species impMKT", "Branch-specific MKT (A, focal)", "Branch-specific impMKT (A, focal)",
                         "MKT (B, focal + outgroup)", "impMKT (B, focal + outgroup)")) %>%
  transmute(species, test = case_when(grepl("^Two-species", estimate) ~ estimate,
                                      grepl("impMKT", estimate) ~ "Branch-specific impMKT", TRUE ~ "Branch-specific MKT"),
            version = case_when(grepl("\\(B,", estimate) ~ "n_alpha_revised_B", grepl("\\(A,", estimate) ~ "n_alpha_revised_A",
                                TRUE ~ "n_alpha_revised_A"), n_genes) %>%
  pivot_wider(names_from = version, values_from = n_genes)
gain4 <- attr4 %>% group_by(species, mating_system, test) %>%
  summarise(n_with_data = first(n_before),
            removed_polymorphism_filters = sum(removed_sequential[filter_type == "polymorphism"]),
            n_after_polymorphism_filters = n_after[criterion == "Ps >= 1"],
            removed_divergence_filters = sum(removed_sequential[filter_type == "divergence"]),
            n_analysable_submitted = last(n_after), .groups = "drop") %>%
  left_join(alpha_n, by = c("species", "test")) %>%
  mutate(gain_alpha_A_vs_submitted = n_alpha_revised_A - n_analysable_submitted,
         gain_alpha_B_vs_submitted = n_alpha_revised_B - n_analysable_submitted,
         note = ifelse(grepl("^Two", test), "two-species divergence is counted (integers); revised α uses all genes",
                       "revised α uses all genes with usable CODEML estimates (A, B unrounded)"))
write_tsv(attr4, file.path(d4, "table_point4_filter_attrition.tsv"), na = "NA")
write_tsv(gain4, file.path(d4, "table_point4_genes_gained_for_alpha.tsv"), na = "NA")
FCOL <- setNames(c("#b9b8b2", "#8a5cd6", "#1baf7a", "#eb6834", "#eda100", "#2a78d6"),
                 c(paste("removed by", CRIT), "analysable (submitted)"))
fa <- bind_rows(attr4 %>% transmute(species, test, segment = paste("removed by", criterion), n = removed_sequential),
                gain4 %>% transmute(species, test, segment = "analysable (submitted)", n = n_analysable_submitted)) %>%
  mutate(species = spf(species), test = factor(test, levels = rev(TESTS4)), segment = factor(segment, levels = rev(names(FCOL))))
falab <- gain4 %>% mutate(species = spf(species), test = factor(test, levels = rev(TESTS4)),
                          lab = sprintf("analysable %d / %d; alpha uses %d (+%d)", n_analysable_submitted, n_with_data,
                                        n_alpha_revised_A, gain_alpha_A_vs_submitted))
f4a <- ggplot(fa, aes(n, test, fill = segment)) + geom_col(width = 0.7) +
  geom_text(data = falab, aes(x = n_with_data, y = test, label = lab), inherit.aes = FALSE, hjust = -0.03, size = 2.4, colour = INK2) +
  facet_wrap(~ species, ncol = 1) + scale_x_continuous(expand = expansion(mult = c(0, 0.55))) +
  scale_fill_manual(values = FCOL, breaks = names(FCOL)) +
  labs(title = "Point 4 — genes removed at each filter of the submitted pipeline, and genes gained for the pooled alpha",
       subtitle = "Filters applied in this order (removed = sequential). Revised alpha (points 2-3) uses all genes with P_S + D_S > 0, no filter; branch-specific: A, CODEML rerun",
       x = "Genes", y = NULL, fill = NULL) + th + guides(fill = guide_legend(nrow = 1))
ggsave(file.path(d4, "figure_point4_filter_attrition.png"), f4a, width = 12, height = 8, dpi = 300)
ggsave(file.path(d4, "figure_point4_filter_attrition.pdf"), f4a, width = 12, height = 8, device = cairo_pdf)

# -----------------------------------------------------------------------------
# Point 5 — focal-branch lengths next to analysable counts (Table 3)
# -----------------------------------------------------------------------------
p5 <- rd(file.path(SUM, "table3_revised_point5.tsv")) %>% filter(grepl("Branch-specific", test)) %>%
  select(species, mating_system, test, N_genes_with_data, N_analysable, t_focal, t_focal_plus_outgroup)
bl <- map_dfr(SPECIES, ~ rd(file.path("outputs/reevaluation_A_vs_B", .x, "tables", "shortlist_S_per_gene_branch_lengths.tsv"))) %>%
  filter(usable_branch_model)
an <- map_dfr(SPECIES, ~ rd(file.path("outputs/reevaluation_A_vs_B", .x, "tables", "shortlist_01_per_gene_all_tests.tsv")) %>%
                filter(test == "MKT", analysable_A) %>% select(species, gene_id))
nlab <- p5 %>% filter(test == "Branch-specific MKT") %>% transmute(species, lab = sprintf("%s (n = %d)", LAB[species], N_analysable))
f5d <- bl %>% semi_join(an, by = c("species", "gene_id")) %>% left_join(nlab, by = "species") %>%
  mutate(lab = factor(lab, levels = rev(nlab$lab[match(SPECIES, nlab$species)])), species = spf(species)) %>%
  select(species, lab, `A: focal branch` = t_focal_branch_model, `B: focal + outgroup` = t_focal_plus_outgroup_branch_model) %>%
  pivot_longer(c(`A: focal branch`, `B: focal + outgroup`), names_to = "version", values_to = "t")
f5med <- f5d %>% group_by(lab, version) %>% summarise(med = median(t), q25 = quantile(t, 0.25), q75 = quantile(t, 0.75), .groups = "drop") %>%
  mutate(txt = sprintf("%.3f [%.3f-%.3f]", med, q25, q75))
f5 <- ggplot(f5d, aes(t, lab, fill = version)) +
  geom_boxplot(outlier.size = 0.3, width = 0.7, colour = INK2, position = position_dodge(width = 0.8)) +
  geom_text(data = f5med, aes(x = 1.2, y = lab, label = txt, group = version), position = position_dodge(width = 0.8),
            hjust = 0, size = 2.5, colour = INK2, inherit.aes = FALSE) +
  scale_x_log10(expand = expansion(mult = c(0.02, 0.45))) +
  scale_fill_manual(values = c(`A: focal branch` = "#2a78d6", `B: focal + outgroup` = "#eb6834")) +
  labs(title = "Point 5 — branch length t of analysable genes (branch-specific MKT), A focal and B focal + outgroup",
       subtitle = "t = expected substitutions per codon (CODEML branch model); labels: median [IQR]; n = analysable genes (Table 3)",
       x = "t (log scale)", y = NULL) + th
save_point("point5_branch_lengths", p5, f5, 9, 4.5)

# -----------------------------------------------------------------------------
# Point 6 — overlap comparison with M0 divergence (Figure 3 pairs)
# -----------------------------------------------------------------------------
F3 <- "outputs/reevaluation_A_vs_B/figure3_cross_species"
mem <- rd(file.path(F3, "00_gene_sets/00_figure3_75_pairs_membership.tsv"))
side <- function(sp, id) rd(file.path("outputs/reevaluation_A_vs_B", sp, "tables", "shortlist_01_per_gene_all_tests.tsv")) %>%
  select(test, gene_id, Pn_used, Ps, Dn_A, Ds_A, Dn_B, Ds_B, Dn_C, Ds_C) %>% rename(!!id := gene_id)
p6_pairs <- map_dfr(c("impMKT", "MKT"), function(tn) {
  grp <- if (tn == "impMKT") mem$group_imp else mem$group_mkt
  mem %>% transmute(mutica_gene, speltoides_gene, group = grp) %>%
    left_join(side("speltoides", "speltoides_gene") %>% filter(test == tn) %>% select(-test) %>% rename_with(~ paste0("sp_", .x), -speltoides_gene), by = "speltoides_gene") %>%
    left_join(side("mutica", "mutica_gene") %>% filter(test == tn) %>% select(-test) %>% rename_with(~ paste0("mu_", .x), -mutica_gene), by = "mutica_gene") %>%
    mutate(test = tn)
}) %>% pivot_longer(matches("^(sp|mu)_D[ns]_[ABC]$"), names_to = c("sp", ".value", "version"), names_pattern = "(sp|mu)_(D[ns])_([ABC])") %>%
  mutate(Pn = ifelse(sp == "sp", sp_Pn_used, mu_Pn_used), Ps = ifelse(sp == "sp", sp_Ps, mu_Ps),
         fN = Dn / (Dn + Ds), DoS = fN - Pn / (Pn + Ps)) %>%
  select(test, mutica_gene, speltoides_gene, group, version, sp, fN, DoS) %>%
  pivot_wider(names_from = sp, values_from = c(fN, DoS))
VLAB <- c(A = "A: focal branch, branch model", B = "B: focal + outgroup, branch model", C = "C: focal branch, M0")
# V22: one row = one explicit comparison (column `comparison`):
#  (1) between species, same divergence version: Ae. speltoides vs its Ae.
#      mutica ortholog, for A, B and C separately (75 Figure 3 pairs);
#  (2) within species, between versions, 75 Figure 3 pairs: A vs B, A vs C,
#      B vs C (paired per gene);
#  (3) within species, between versions, genome-wide (genes analysable with
#      A, B and C): A vs B, A vs C, B vs C (paired per gene).
VS <- list(c("A", "B"), c("A", "C"), c("B", "C"))
pc <- p6_pairs %>% filter(!is.na(DoS_sp), !is.na(DoS_mu))
between <- pc %>% group_by(test, version) %>%
  summarise(n = n(),
            rho_divergence_term = cor(fN_sp, fN_mu, method = "spearman"),
            median_abs_diff_divergence_term = median(abs(fN_sp - fN_mu)),
            rho_DoS = cor(DoS_sp, DoS_mu, method = "spearman"),
            median_abs_diff_DoS = median(abs(DoS_sp - DoS_mu)),
            n_BS_one_species = sum(group %in% c("BS significant in speltoides only", "BS significant in mutica only")),
            n_DoS_higher_in_BS_species = sum((group == "BS significant in speltoides only" & DoS_sp > DoS_mu) |
                                             (group == "BS significant in mutica only" & DoS_mu > DoS_sp)),
            .groups = "drop") %>%
  transmute(test, comparison_type = "between species, same version (75 Figure 3 pairs)",
            comparison = paste0("Ae. speltoides vs Ae. mutica ortholog, version ", VLAB[version]), species = "speltoides vs mutica",
            n, rho_divergence_term, median_abs_diff_divergence_term, rho_DoS, median_abs_diff_DoS,
            n_BS_one_species, n_DoS_higher_in_BS_species)
paired_versions <- function(d, label) map_dfr(VS, function(v) {
  x <- d[[paste0("DoS_", v[1])]]; y <- d[[paste0("DoS_", v[2])]]; fx <- d[[paste0("fN_", v[1])]]; fy <- d[[paste0("fN_", v[2])]]
  ok <- !is.na(x) & !is.na(y); dd <- x[ok] - y[ok]
  tibble(comparison = paste0(v[1], " vs ", v[2], " (", VLAB[v[1]], " vs ", VLAB[v[2]], ")"), n = sum(ok),
         rho_divergence_term = cor(fx[ok], fy[ok], method = "spearman"),
         median_abs_diff_divergence_term = median(abs(fx[ok] - fy[ok])),
         rho_DoS = cor(x[ok], y[ok], method = "spearman"), median_abs_diff_DoS = median(abs(dd)),
         median_diff_DoS_first_minus_second = median(dd), n_first_gt_second = sum(dd > 0), n_first_lt_second = sum(dd < 0),
         wilcoxon_p = if (sum(dd != 0) >= 5) suppressWarnings(wilcox.test(dd))$p.value else NA_real_)
}) %>% mutate(comparison_type = label, .before = 1)
within75 <- pc %>% pivot_longer(c(fN_sp, fN_mu, DoS_sp, DoS_mu), names_to = c(".value", "sp"), names_pattern = "(fN|DoS)_(sp|mu)") %>%
  pivot_wider(id_cols = c(test, speltoides_gene, sp), names_from = version, values_from = c(fN, DoS)) %>%
  group_by(test, species = recode(sp, sp = "speltoides", mu = "mutica")) %>%
  group_modify(~ paired_versions(.x, "within species, between versions (75 Figure 3 pairs)")) %>% ungroup()
within_genome <- map_dfr(c("speltoides", "mutica"), function(sp) {
  rd(file.path("outputs/reevaluation_A_vs_B", sp, "tables", "shortlist_01_per_gene_all_tests.tsv")) %>%
    filter(analysable_A) %>%
    mutate(fN_A = Dn_A / (Dn_A + Ds_A), fN_B = Dn_B / (Dn_B + Ds_B), fN_C = Dn_C / (Dn_C + Ds_C)) %>%
    group_by(test) %>% group_modify(~ paired_versions(.x, "within species, between versions (genome-wide, analysable genes)")) %>%
    ungroup() %>% mutate(species = sp)
})
p6 <- bind_rows(between, within75, within_genome) %>% select(test, comparison_type, comparison, species, everything()) %>%
  arrange(test, comparison_type, species, comparison)
f6 <- p6_pairs %>% filter(test == "impMKT") %>%
  mutate(version = factor(VLAB[version], levels = VLAB),
         group = factor(group, levels = c("BS significant in speltoides only", "BS significant in mutica only",
                                          "BS significant in both species", "BS significant in neither species"))) %>%
  ggplot(aes(fN_sp, fN_mu, colour = group)) +
  geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.3, linetype = "dashed") +
  geom_point(size = 1.5, alpha = 0.85) + facet_wrap(~ version) + coord_equal() +
  scale_colour_manual(values = c("#2a78d6", "#eb6834", "#1baf7a", "#b9b8b2")) +
  labs(title = "Point 6 — Figure 3 ortholog pairs: divergence term D_N / (D_N + D_S) in the two species",
       subtitle = "75 pairs of manuscript Figure 3; colours = published branch-specific impMKT membership; same CODEML runs for A, B (branch model) and C (M0)",
       x = "Ae. speltoides", y = "Ae. mutica ortholog") + th + guides(colour = guide_legend(nrow = 2))
save_point("point6_overlap_M0", p6, f6, 11, 4.8)

# -----------------------------------------------------------------------------
# Point 7 — mating system vs polymorphism and divergence (matched)
# -----------------------------------------------------------------------------
# V22 (user, 2026-11-08): pair-by-pair matching (point7_matching.R) and the
# V20 merged analysis (point7_merged.R) removed; replaced by
# point7_pooled_555.R (pooled selfers vs pooled outcrossers, 5 × 5 × 5 strata
# on P_N + P_S, D_N + D_S and t, bootstrap with replacement, power at equal N).
P7 <- file.path(OUT, "point7_mating_system_matched")
dir.create(P7, recursive = TRUE, showWarnings = FALSE)
p7_tab <- c("00_gene_sets", "01_strata", "02_summary_selfers_vs_outcrossers", "03_matching_balance", "04_power_equal_size", "05_stratified_tests")
p7_fig <- paste0("fig_point7_", c("frac_testable", "frac_positive", "alpha_TG", "mean_DoS", "median_DoS", "power"))
file.copy(c(file.path("outputs/point7_pooled/tables", paste0(p7_tab, ".tsv")),
            file.path("outputs/point7_pooled/figures", paste0(rep(p7_fig, each = 2), c(".png", ".pdf")))),
          file.path(P7, c(paste0("table_point7_", sub("^[0-9]+_", "", p7_tab), ".tsv"),
                          paste0(sub("^fig_", "figure_", rep(p7_fig, each = 2)), c(".png", ".pdf")))),
          overwrite = TRUE)

# -----------------------------------------------------------------------------
# Point 8 — stress-response wording (text; no data figure)
# -----------------------------------------------------------------------------
p8 <- tribble(
  ~manuscript_location, ~statement, ~supporting_result_in_manuscript, ~proposed_wording,
  "Title (p. 1)", "\"Lineage-specific positive selection signatures identify stress-response genes in wild wheat relatives\"",
  "see GO and expression rows below", "e.g. \"... identify candidate genes, some with stress-related annotations, in wild wheat relatives\"",
  "Abstract (p. 1)", "\"several candidate genes containing domains associated with abiotic and biotic stress responses\"",
  "domain annotations only (no enrichment)", "keep as annotation, without implying enrichment",
  "Discussion (lines 1085–1088)", "\"whether the selection signals ... converge on known stress-response functions\"",
  "GO: no significant term; expression: condition-specific", "state that they do not converge in enrichment tests",
  "Discussion (lines 1110–1115)", "\"network and pathway analyzes revealed enrichment of immune- and stress-response functions ... broader stress-response networks\"",
  "to check against Files S3–S4 (STRING enrichment) and the GO result (lines 711–716)", "soften to \"some candidates belong to ...\"",
  "Results, Functional Annotation (lines 711–716)", "GO enrichment of candidates",
  "\"no Gene Ontology (GO) term reached statistical significance (adjusted p-value < 0.05)\"; lowest adjusted p = 0.068 (Ae. speltoides)",
  "state the absence of GO enrichment explicitly",
  "Results, Expression Analysis (lines 692–709)", "up-regulation under stress",
  "enrichment in one condition for Ae. mutica (Zymoseptoria 9 dpi) and some time points for Ae. speltoides; \"no consistent or significant differences\" in the other conditions",
  "report as condition-specific, not as a general stress response",
  "Results, Functional characterization (lines 716–760)", "annotations of the 21 + 15 candidates",
  "kinase / LRR / ADH / GH1 / SEC14 / P450 domains, interpreted from the literature",
  "\"candidate genes, some with stress-related annotations\" (reviewer wording)")
save_point("point8_stress_wording", p8, NULL, 0, 0)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
file.copy("scripts/analysis/reviewer_response.R", file.path(OUT, "reviewer_response.R"), overwrite = TRUE)
cat("done\n")
