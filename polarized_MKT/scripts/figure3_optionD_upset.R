#!/usr/bin/env Rscript
# Figure 3 redone with option D branch-specific divergence, and branch decomposition figure.
#
# Inputs (written by the python scripts of this folder, in test_results/):
#   figure3_D_vs_2sp_impMKT_pairs.tsv, figure3_D_vs_2sp_MKT_pairs.tsv   (figure3_optionD_vs_2sp.py)
#   divergence_branch_decomposition.tsv                                (divergence_branch_decomposition.py)
# Universe of the UpSet plots: union of the candidates (DoS > 0 and Fisher p < 0.05) of the
# compared methods in both species, among ortholog pairs testable with both methods in both
# species. Same ComplexUpset call as article/uspet_plot.Rmd (PLOT 1).
# Usage: Rscript figure3_optionD_upset.R <test_results_dir>

suppressPackageStartupMessages({
  library(ComplexUpset); library(ggplot2); library(dplyr); library(tidyr); library(readr)
})
args <- commandArgs(trailingOnly = TRUE)
res <- if (length(args)) args[1] else "test_results"
figdir <- file.path(res, "figures"); dir.create(figdir, showWarnings = FALSE)

for (test in c("impMKT", "MKT")) {
  d <- read_tsv(file.path(res, sprintf("figure3_D_vs_2sp_%s_pairs.tsv", test)), show_col_types = FALSE) %>%
    mutate(across(c(sp_optionD, mu_optionD, sp_2species, mu_2species), ~ .x %in% c(TRUE, "True")))
  u <- d %>% filter(sp_optionD | mu_optionD | sp_2species | mu_2species)
  lab <- c(sp_2species = sprintf("Ae. speltoides %s 2sp", test),
           mu_2species = sprintf("Ae. mutica %s 2sp", test),
           sp_optionD  = sprintf("Ae. speltoides BS %s (option D)", test),
           mu_optionD  = sprintf("Ae. mutica BS %s (option D)", test))
  u_named <- u %>% select(speltoides_gene, mutica_gene, all_of(names(lab))) %>% rename(!!!setNames(names(lab), lab))
  p <- upset(u_named, intersect = unname(lab), name = "Methods", width_ratio = 0.2, min_size = 1) +
    ggtitle(sprintf("%s: 2sp vs BS option D", test), subtitle = sprintf("%d ortholog pairs (union of candidates)", nrow(u)))
  ggsave(file.path(figdir, sprintf("upset_optionD_vs_2sp_%s.png", test)), p, width = 9, height = 5.5, dpi = 300)
  ggsave(file.path(figdir, sprintf("upset_optionD_vs_2sp_%s.pdf", test)), p, width = 9, height = 5.5)
  write_tsv(u, file.path(res, sprintf("upset_optionD_vs_2sp_%s_union_pairs.tsv", test)))
  cat(test, ": ", nrow(u), " pairs in the union of candidates\n", sep = "")
}

# Branch decomposition of the fixed differences counted by the two-species test
abbr <- function(x) sub("^Aegilops_", "Ae. ", sub("^Triticum_", "T. ", x))
dec <- read_tsv(file.path(res, "divergence_branch_decomposition.tsv"), show_col_types = FALSE) %>%
  mutate(test = sprintf("2sp test of %s\n(outgroup %s; 3rd species %s)",
                        abbr(focal), abbr(outgroup_2sp), abbr(third_species)),
         test = factor(test, levels = rev(unique(test)))) %>%
  select(test, focal_N, focal_S, outgroup_N, outgroup_S, unpolarized, n_differences) %>%
  pivot_longer(c(focal_N, focal_S, outgroup_N, outgroup_S, unpolarized), names_to = "part", values_to = "n") %>%
  mutate(branch = recode(part, focal_N = "Focal branch", focal_S = "Focal branch",
                         outgroup_N = "Outgroup branch", outgroup_S = "Outgroup branch",
                         unpolarized = "Unpolarizable"),
         class = recode(part, focal_N = "non-synonymous", focal_S = "synonymous",
                        outgroup_N = "non-synonymous", outgroup_S = "synonymous",
                        unpolarized = "unpolarizable"),
         fill = factor(paste(branch, class, sep = " - "),
                       levels = c("Focal branch - non-synonymous", "Focal branch - synonymous",
                                  "Outgroup branch - non-synonymous", "Outgroup branch - synonymous",
                                  "Unpolarizable - unpolarizable")))
dec <- dec %>% group_by(test) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
p2 <- ggplot(dec, aes(x = test, y = pct, fill = fill)) +
  geom_col(width = 0.6, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(pct >= 4, sprintf("%.0f %%
(%s)", pct, format(n, big.mark = " ")), "")),
            position = position_stack(vjust = 0.5, reverse = TRUE), size = 3.2, colour = "white") +
  scale_fill_manual(values = c("#1b6ca8", "#7fb3d5", "#c0392b", "#f1948a", "grey60"), name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "% of the fixed differences counted by the two-species test",
       title = "Branch of origin of the two-species divergence",
       subtitle = "Assigned with a third species (majority rule, option D); unpolarizable = 3 different bases") +
  theme_bw() + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))
ggsave(file.path(figdir, "divergence_branch_decomposition.png"), p2, width = 11, height = 6.5, dpi = 300)
ggsave(file.path(figdir, "divergence_branch_decomposition.pdf"), p2, width = 11, height = 6.5)
cat("figures written to", figdir, "\n")
