# All Fisher tests (mktbranch and published sets), BH over the whole family of one gene set; LFC/one-vs-all sensitivity.
suppressPackageStartupMessages(library(tidyverse))
d <- list.files("results", "_fisher_tests.tsv$", recursive = TRUE, full.names = TRUE) %>%
  map_dfr(function(f) read_tsv(f, show_col_types = FALSE) %>% mutate(experiment = basename(dirname(f)),
    set = str_remove(str_remove(basename(f), paste0("^", basename(dirname(f)), "_")), "_fisher_tests.tsv"))) %>%
  group_by(set) %>% mutate(p_BH = p.adjust(p_value, "BH"), n_tests = n()) %>% ungroup()
write_tsv(d, "results/all_fisher_tests.tsv")
d %>% count(set, n_tests) %>% print()
d %>% group_by(set) %>% summarise(n05 = sum(p_value < .05), minBH = min(p_BH), npos = max(n_pos), nneu = max(n_neu)) %>% print()
d %>% filter(p_value < 0.1) %>% arrange(set, p_value) %>%
  transmute(set, experiment, condition, direction = substr(direction, 1, 4), n_dir_pos, n_pos, n_dir_neu, n_neu, prop_pos = round(100*prop_pos,1), prop_neu = round(100*prop_neu,1), OR = round(odds_ratio,2), p = signif(p_value,2), BH = signif(p_BH,2)) %>% as.data.frame() %>% print()
