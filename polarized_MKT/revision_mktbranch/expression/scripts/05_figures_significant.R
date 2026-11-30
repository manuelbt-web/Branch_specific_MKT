# Supplementary figures restricted to the stresses with a significant difference (two-sided Fisher p < 0.05):
# for each species, one panel per experiment x direction with at least one p < 0.05, all time points of that experiment shown.
# Writes results/fig_expression_significant_<species>.png/.pdf. Run from revision_mktbranch/expression.
suppressPackageStartupMessages(library(tidyverse))
d <- read_tsv("results/all_fisher_tests.tsv", show_col_types = FALSE)
lab <- c(cold_stress="Cold", heat_stress="Heat / drought", phosphorus="Phosphate starvation", powdery_mildew="Powdery mildew / stripe rust",
         septoria="Zymoseptoria tritici", PAMP="PAMP", fusarium="Fusarium graminearum")
cl <- function(x) x %>% str_replace_all(c("tissue culture following 10 days cold treatment"="10 d cold + tissue culture","10 days cold treatment"="10 d cold","phosphorus_starvation_10d"="10 d -P","Powdery_mildew_E09_"="Mildew ","Stripe_rust_CYR31_"="Rust ","Zymoseptoria_"="","Fusarium_"="","chitin_1g_per_L"="chitin","flg22_500nM"="flg22"," hours"=" h"," days?"=" d","_hour_"=" h ","drought_heat"="drought+heat"))
num <- function(x) suppressWarnings(as.numeric(str_extract(x, "[0-9]+")))
for (s in c("speltoides", "mutica")) {
  x <- d %>% filter(set == s) %>% mutate(co = cl(condition), dir = recode(direction, upregulated = "Up-regulated", downregulated = "Down-regulated"))
  keep <- x %>% filter(p_value < 0.05) %>% distinct(experiment, dir)
  x <- x %>% semi_join(keep, by = c("experiment", "dir")) %>%
    mutate(panel = factor(paste0(lab[experiment], "\n", dir)), panel = factor(panel, unique(panel[order(match(experiment, names(lab)), dir != "Up-regulated")])))
  x$co <- factor(x$co, unique(x$co[order(str_remove(x$co, "[0-9]+"), num(x$co))]))
  l <- x %>% pivot_longer(c(prop_pos, prop_neu), names_to = "g", values_to = "pr") %>%
    mutate(g = factor(g, c("prop_pos", "prop_neu"), c("Candidate genes", "Other tested genes")))
  a <- x %>% mutate(y = pmax(prop_pos, prop_neu)) %>% filter(p_value < .05)
  p <- ggplot(l, aes(co, pr, fill = g)) + geom_col(position = position_dodge(.8), width = .75) +
    geom_text(data = a, aes(co, y, label = stars), inherit.aes = FALSE, vjust = 0, size = 5) +
    facet_wrap(~ panel, scales = "free_x", nrow = 1) + scale_fill_manual(values = c("firebrick3", "steelblue3"), name = NULL) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, .15))) +
    labs(x = NULL, y = "Proportion of genes") + theme_bw(11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom", panel.grid.major.x = element_blank())
  w <- 2.2 + 2.3 * nlevels(x$panel)
  ggsave(sprintf("results/fig_expression_significant_%s.pdf", s), p, width = w, height = 5)
  ggsave(sprintf("results/fig_expression_significant_%s.png", s), p, width = w, height = 5, dpi = 200)
  print(keep)
}
