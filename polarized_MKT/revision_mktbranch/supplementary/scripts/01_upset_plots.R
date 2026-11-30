#!/usr/bin/env Rscript
# Supplementary Figures 1-2: UpSet plots of the positively selected genes (DoS > 0 and raw p < 0.05) found by each MKT
# method in Ae. speltoides and Ae. mutica, redone with the mktbranch results; layout of article/uspet_plot.Rmd (ComplexUpset).
#   2sp = two-species tests on all genes (results/all_genes_2sp: two-species alignments, outgroup 1 only)
#   3sp = two-species tests on the three-species alignments (results/four_species, *_2sp columns)
#   BS  = branch-specific tests (results/four_species, *_BS columns)
# Figure 1: four methods (MKT 2sp, impMKT 2sp, BS MKT, BS impMKT), genes tested by the four methods.
# Figure 2: six methods, all candidates of each method.
# Usage (from revision_mktbranch/supplementary): Rscript scripts/01_upset_plots.R
suppressPackageStartupMessages({ library(ComplexUpset); library(ggplot2); library(dplyr); library(readr); library(patchwork) })
R <- "../../results"
dir.create("figures", showWarnings = FALSE)
tf <- function(x) x %in% c(TRUE, "True")
load_sp <- function(sp) {
  a <- read_tsv(file.path(R, "all_genes_2sp", paste0("genes_", sp, ".tsv")), show_col_types = FALSE) %>% filter(status == "OK")
  b <- read_tsv(file.path(R, "four_species", paste0("genes_", sp, ".tsv")), show_col_types = FALSE) %>% filter(status == "OK")
  t <- list(`MKT 2sp` = a$gene_id[tf(a$tested_MKT_2sp)], `impMKT 2sp` = a$gene_id[tf(a$tested_impMKT_2sp)],
            `MKT 3sp` = b$gene_id[tf(b$tested_MKT_2sp)], `impMKT 3sp` = b$gene_id[tf(b$tested_impMKT_2sp)],
            `BS MKT` = b$gene_id[tf(b$tested_MKT_BS)], `BS impMKT` = b$gene_id[tf(b$tested_impMKT_BS)])
  c <- list(`MKT 2sp` = a$gene_id[tf(a$tested_MKT_2sp) & tf(a$candidate_raw_MKT_2sp)],
            `impMKT 2sp` = a$gene_id[tf(a$tested_impMKT_2sp) & tf(a$candidate_raw_impMKT_2sp)],
            `MKT 3sp` = b$gene_id[tf(b$tested_MKT_2sp) & tf(b$candidate_raw_MKT_2sp)],
            `impMKT 3sp` = b$gene_id[tf(b$tested_impMKT_2sp) & tf(b$candidate_raw_impMKT_2sp)],
            `BS MKT` = b$gene_id[tf(b$tested_MKT_BS) & tf(b$candidate_raw_MKT_BS)],
            `BS impMKT` = b$gene_id[tf(b$tested_impMKT_BS) & tf(b$candidate_raw_impMKT_BS)])
  list(tested = t, cand = c)
}
make_plot <- function(cand, methods, universe, title) {
  genes <- unique(unlist(cand[methods]))
  if (!is.null(universe)) genes <- intersect(genes, universe)
  df <- as.data.frame(sapply(methods, function(m) genes %in% cand[[m]]), check.names = FALSE)
  df <- df[rowSums(df) > 0, , drop = FALSE]
  methods <- methods[colSums(df[, methods, drop = FALSE]) > 0]   # methods without candidate are not drawn (as in uspet_plot.Rmd)
  if (length(methods) < 2) {
    return(ggplot(data.frame(m = methods, n = colSums(df[, methods, drop = FALSE])), aes(m, n)) + geom_col(width = 0.4) +
             geom_text(aes(label = n), vjust = -0.3) + labs(title = title, x = NULL, y = "Number of genes") + theme_minimal(base_size = 13) +
             theme(plot.title = element_text(size = 14, face = "italic", hjust = 0.5)))
  }
  upset(df, intersect = rev(methods), sort_sets = FALSE, min_size = 1, n_intersections = 20,
        sort_intersections_by = "cardinality", width_ratio = 0.2, height_ratio = 0.7, name = "",
        base_annotations = list(" " = intersection_size(bar_number_threshold = 1, text = list(size = 4)) +
                                    scale_y_continuous(expand = expansion(mult = c(0, 0.12)))),
        set_sizes = upset_set_size(),
        matrix = intersection_matrix(geom = geom_point(size = 3), segment = geom_segment(linewidth = 1)),
        themes = upset_modify_themes(list(
          intersections_matrix = theme(axis.text.x = element_blank(), axis.title = element_blank(),
                                       axis.text.y = element_text(size = 12)),
          overall_sizes = theme(axis.text.x = element_text(size = 9))))) +
    labs(title = title) +
    theme(plot.title = element_text(size = 14, face = "italic", hjust = 0.5))
}
m4 <- c("impMKT 2sp", "MKT 2sp", "BS impMKT", "BS MKT")
m6 <- c("impMKT 2sp", "MKT 2sp", "impMKT 3sp", "MKT 3sp", "BS impMKT", "BS MKT")
sink("figures/upset_counts.txt")
p4 <- list(); p6 <- list()
for (sp in c("speltoides", "mutica", "tauschii", "urartu")) {
  d <- load_sp(sp); lab <- if (sp == "urartu") "T. urartu" else paste("Ae.", sp)
  common <- Reduce(intersect, d$tested[m4])
  cat(sp, ": genes tested by the four methods =", length(common), "\n")
  for (m in m4) cat("  fig1", m, sum(d$cand[[m]] %in% common), "\n")
  for (m in m6) cat("  fig2", m, length(d$cand[[m]]), "\n")
  p4[[sp]] <- make_plot(d$cand, m4, common, lab)
  p6[[sp]] <- make_plot(d$cand, m6, NULL, lab)
}
sink()
f1 <- wrap_elements(p4$speltoides) / wrap_elements(p4$mutica)
f2 <- wrap_elements(p6$speltoides) / wrap_elements(p6$mutica)
f1s <- wrap_elements(p4$tauschii) / wrap_elements(p4$urartu)
f2s <- wrap_elements(p6$tauschii) / wrap_elements(p6$urartu)
ggsave("figures/supp_fig1_upset4.png", f1, width = 8.5, height = 10, dpi = 300, bg = "white")
ggsave("figures/supp_fig2_upset6.png", f2, width = 9.5, height = 11.5, dpi = 300, bg = "white")
ggsave("figures/supp_fig_upset4_selfers.png", f1s, width = 8.5, height = 10, dpi = 300, bg = "white")
ggsave("figures/supp_fig_upset6_selfers.png", f2s, width = 9.5, height = 11.5, dpi = 300, bg = "white")
cat(readLines("figures/upset_counts.txt"), sep = "\n")
