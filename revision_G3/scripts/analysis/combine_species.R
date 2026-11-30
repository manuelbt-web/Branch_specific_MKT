#!/usr/bin/env Rscript
# =============================================================================
# combine_species.R — cross-species tables and figures for the response
# =============================================================================
# Binds the per-species outputs of revision_analyses.R, reevaluation_A_vs_B.R
# and shortlist_and_concordance.R, builds the revised Table 3 (point 5) and
# cross-species figures for points 1 and 2–3 and the shortlist.
# USAGE (from revision_G3/): Rscript scripts/analysis/combine_species.R
# OUTPUTS outputs/summary/{tables,figures}/
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(purrr); library(tidyr); library(ggplot2) })

SPECIES <- c("speltoides", "mutica", "tauschii", "urartu")
MATING  <- c(speltoides = "outcrossing", mutica = "outcrossing", tauschii = "selfing", urartu = "selfing")
OUT <- "outputs/summary"; TABLES <- file.path(OUT, "tables"); FIGS <- file.path(OUT, "figures")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE); dir.create(FIGS, recursive = TRUE, showWarnings = FALSE)

grab <- function(dir, name) {
  map_dfr(SPECIES, function(sp) {
    f <- file.path("outputs", dir, sp, "tables", paste0(name, ".tsv"))
    if (!file.exists(f)) { message("missing: ", f); return(NULL) }
    read_tsv(f, show_col_types = FALSE) %>% mutate(species = sp, .before = 1) %>%
      mutate(mating_system = MATING[species], .after = species)
  })
}
tabs <- list(
  point1_attainable_significance = grab("analyses", "point1_attainable_significance"),
  point2_3_pooled_alpha          = grab("analyses", "point2_3_pooled_alpha"),
  point4_analysable_ratio        = grab("analyses", "point4_analysable_ratio"),
  point4_filter_attrition        = grab("analyses", "point4_filter_attrition"),
  point4_1_historical_filters    = grab("analyses", "point4_1_historical_filters"),
  point5_branch_lengths          = grab("analyses", "point5_branch_lengths"),
  A_vs_B_summary                 = grab("reevaluation_A_vs_B", "02_summary_A_vs_B"),
  B_vs_C_check                   = grab("reevaluation_A_vs_B", "00_check_B_vs_C"),
  shortlist_LRT_summary          = grab("reevaluation_A_vs_B", "shortlist_00_LRT_summary"),
  shortlist_categories           = grab("reevaluation_A_vs_B", "shortlist_03_historical_categories_criteria"),
  shortlist_concordance          = grab("reevaluation_A_vs_B", "shortlist_04_concordance_historical_lists"),
  paired_A_B_A_C                 = grab("reevaluation_A_vs_B", "shortlist_06_paired_comparisons_A_B_A_C"),
  table3_branch_lengths          = grab("reevaluation_A_vs_B", "shortlist_07_table3_branch_lengths_summary"))
iwalk(tabs, function(x, nm) if (!is.null(x) && nrow(x)) write_tsv(x, file.path(TABLES, paste0("all_", nm, ".tsv")), na = "NA"))

# Revised Table 3 (point 5): analysable genes + branch lengths
t3 <- tabs$point4_analysable_ratio %>%
  select(species, mating_system, test, N_genes_with_data, N_analysable) %>%
  left_join(tabs$table3_branch_lengths %>%
              mutate(test = recode(test, MKT = "Branch-specific MKT", impMKT = "Branch-specific impMKT")) %>%
              select(species, test, t_focal_median, t_focal_q25, t_focal_q75, t_path_median, t_path_q25, t_path_q75),
            by = c("species", "test")) %>%
  mutate(t_focal = ifelse(is.na(t_focal_median), NA, sprintf("%.3f [%.3f-%.3f]", t_focal_median, t_focal_q25, t_focal_q75)),
         t_focal_plus_outgroup = ifelse(is.na(t_path_median), NA, sprintf("%.3f [%.3f-%.3f]", t_path_median, t_path_q25, t_path_q75)))
write_tsv(t3, file.path(TABLES, "table3_revised_point5.tsv"), na = "NA")

# Figures ---------------------------------------------------------------------
PAL <- c(speltoides = "#2a78d6", mutica = "#eb6834", tauschii = "#1baf7a", urartu = "#eda100")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
th <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        axis.text = element_text(colour = INK2), strip.text = element_text(face = "bold", colour = INK),
        plot.title = element_text(face = "bold", colour = INK), plot.subtitle = element_text(colour = INK2, size = 8.5),
        legend.position = "top", legend.title = element_blank(), plot.background = element_rect(fill = "white", colour = NA))
sv <- function(p, n, w, h) { ggsave(file.path(FIGS, paste0(n, ".png")), p, width = w, height = h, dpi = 300)
                             ggsave(file.path(FIGS, paste0(n, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
spf <- function(x) factor(x, levels = SPECIES)

p1 <- tabs$point1_attainable_significance %>% mutate(species = spf(species)) %>%
  select(species, test, frac_attainable, mean_test_size) %>%
  pivot_longer(c(frac_attainable, mean_test_size)) %>%
  mutate(name = recode(name, frac_attainable = "Fraction of tested genes with attainable p < 0.05",
                       mean_test_size = "Mean exact test size (nominal 0.05)")) %>%
  ggplot(aes(test, value, fill = species)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  facet_wrap(~ name, scales = "free_y") + scale_fill_manual(values = PAL) +
  labs(title = "Point 1 — attainable significance by species and test (tests as in the manuscript)", x = NULL, y = NULL) +
  th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
sv(p1, "fig_point1_all_species", 11, 4.5)

p2 <- tabs$point2_3_pooled_alpha %>% mutate(species = spf(species), estimate = factor(estimate, levels = rev(unique(estimate)))) %>%
  ggplot(aes(alpha_TG, estimate, colour = species)) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, position = position_dodge(width = 0.7)) +
  geom_point(position = position_dodge(width = 0.7), size = 1.8) +
  scale_colour_manual(values = PAL) +
  labs(title = "Points 2–3 — pooled α = 1 − NI_TG with 95% bootstrap CI",
       subtitle = "Unrounded divergence, no divergence filter, integer P_N", x = expression(alpha), y = NULL) + th
sv(p2, "fig_points2_3_all_species", 9, 6)

p3 <- tabs$shortlist_categories %>% filter(hist_category %in% c("branch-specific only", "two-species only", "both significant", "neither significant")) %>%
  mutate(species = spf(species), hist_category = factor(hist_category, levels = c("branch-specific only", "both significant", "two-species only", "neither significant"))) %>%
  ggplot(aes(hist_category, pct_DoS_A_gt_DoS_B, fill = species)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 50, colour = INK2, linewidth = 0.3, linetype = "dashed") +
  facet_wrap(~ test) + scale_fill_manual(values = PAL) +
  labs(title = "Historical categories — % of genes with DoS_A > DoS_B (signal focused on the focal branch)",
       subtitle = "Categories: submitted analysis (reference only); DoS with unrounded divergence of the same branch-model run",
       x = NULL, y = "% genes with DoS_A > DoS_B") + th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
sv(p3, "fig_categories_A_gt_B_all_species", 11, 4.5)
cat("done\n")
