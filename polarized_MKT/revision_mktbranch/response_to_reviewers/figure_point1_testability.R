#!/usr/bin/env Rscript
# Response to reviewers, point 1: fraction of tested genes whose table margins permit p < 0.05 with DoS > 0 (testable genes).
# Same data and colours as figure_point1_attainable_significance (R/points_1_to_5_mktbranch.R), testability panel only.
# Usage (from revision_mktbranch/response_to_reviewers): Rscript figure_point1_testability.R
suppressPackageStartupMessages({ library(dplyr); library(readr); library(ggplot2) })
p1 <- read_tsv("../outputs/points_1_to_5/point1_attainable_significance_and_BH.tsv", show_col_types = FALSE)
LAB <- c("Ae. speltoides", "Ae. mutica", "Ae. tauschii", "T. urartu")
TLAB <- c("Two-species MKT", "Two-species impMKT", "Branch-specific MKT", "Branch-specific impMKT")
PAL <- c("Ae. speltoides" = "#2a78d6", "Ae. mutica" = "#eb6834", "Ae. tauschii" = "#1baf7a", "T. urartu" = "#eda100")
p <- p1 %>% mutate(species_lab = factor(species_lab, LAB), test = factor(test, TLAB)) %>%
  ggplot(aes(test, frac_attainable, fill = species_lab)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = PAL) + scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = NULL, y = "Tested genes with attainable p < 0.05") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "top", legend.title = element_blank(),
        legend.text = element_text(face = "italic"), axis.text.x = element_text(angle = 20, hjust = 1),
        plot.background = element_rect(fill = "white", colour = NA))
ggsave("figure_point1_testability.pdf", p, width = 7, height = 4.2)
ggsave("figure_point1_testability.png", p, width = 7, height = 4.2, dpi = 300)
print(as.data.frame(p1 %>% select(species, test, frac_attainable)))
