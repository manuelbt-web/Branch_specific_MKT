# Supplementary figures: proportion of up-/down-regulated genes, all conditions, mktbranch candidates vs other tested genes
suppressPackageStartupMessages(library(tidyverse))
d <- read_tsv("results/all_fisher_tests.tsv", show_col_types = FALSE)
lab <- c(cold_stress="Cold", heat_stress="Heat / drought", phosphorus="-P", powdery_mildew="Powdery mildew / stripe rust", septoria="Septoria", PAMP="PAMP", fusarium="Fusarium")
cl <- function(x) x %>% str_replace_all(c("tissue culture following 10 days cold treatment"="10 d cold + tissue culture","10 days cold treatment"="10 d cold","phosphorus_starvation_10d"="10 d -P","Powdery_mildew_E09_"="Mildew ","Stripe_rust_CYR31_"="Rust ","Zymoseptoria_"="","Fusarium_"="","chitin_1g_per_L"="chitin","flg22_500nM"="flg22"," hours"=" h"," days?"=" d","_hour_"=" h ","drought_heat"="drought+heat"))
num <- function(x) suppressWarnings(as.numeric(str_extract(x, "[0-9]+")))
for (s in c("speltoides", "mutica")) {
  x <- d %>% filter(set == s) %>% mutate(co = cl(condition), dir = recode(direction, upregulated = "Up-regulated", downregulated = "Down-regulated") %>% factor(c("Up-regulated","Down-regulated")), ex = factor(lab[experiment], lab))
  x$co <- factor(x$co, unique(x$co[order(str_remove(x$co, "[0-9]+"), num(x$co))]))
  l <- x %>% pivot_longer(c(prop_pos, prop_neu), names_to = "g", values_to = "pr") %>% mutate(g = factor(g, c("prop_pos","prop_neu"), c("Candidate genes","Other tested genes")))
  a <- x %>% mutate(y = pmax(prop_pos, prop_neu)) %>% filter(p_value < .05)
  p <- ggplot(l, aes(co, pr, fill = g)) + geom_col(position = position_dodge(.8), width = .75) + geom_text(data = a, aes(co, y, label = stars), inherit.aes = FALSE, vjust = 0, size = 5) +
    facet_grid(dir ~ ex, scales = "free_x", space = "free_x", labeller = label_wrap_gen(14)) + scale_fill_manual(values = c("firebrick3","steelblue3"), name = NULL) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, .12))) + labs(x = NULL, y = "Proportion of genes") + theme_bw(10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom", panel.grid.major.x = element_blank())
  ggsave(sprintf("results/fig_expression_%s.pdf", s), p, width = 13, height = 6.5); ggsave(sprintf("results/fig_expression_%s.png", s), p, width = 13, height = 6.5, dpi = 130) }
print(as.data.frame(d %>% filter(p_value < .06, set %in% c("speltoides","mutica")) %>% select(set, condition, direction, p_value, p_BH)))
