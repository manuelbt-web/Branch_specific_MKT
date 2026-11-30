#!/usr/bin/env Rscript
# =============================================================================
# figure3_cross_species.R — manuscript Figure 3 rebuilt, divergence A vs B
# =============================================================================
# Reference: Manuscrit.pdf p. 10, Figure 3, produced by article/uspet_plot.Rmd,
# block "PLOT 1 : impMKT 3sp + BS impMKT":
#   - universe: Ae. mutica candidates (article/mutica_all_candidates.tsv) whose
#     gene and speltoides_ortholog are both "ANALYZABLE" for standard_impMKT
#     and branch_specific_impMKT (MKT_branch_specific/Tables/<Sp>/<sp>_stats.csv)
#     → 75 ortholog pairs;
#   - 4 sets, from the "method" column of the candidates files (DoS > 0 and
#     Fisher p < 0.05 in the submitted analysis): Ae. speltoides BS impMKT,
#     Ae. mutica BS impMKT, Ae. speltoides impMKT 3sp, Ae. mutica impMKT 3sp.
# The reconstructed sets are checked against the 13 columns of the published
# figure (transcribed below) before any calculation; the script stops if they
# differ.
#
# A vs B: for the same pairs, DoS with unrounded branch-model divergence
# (A = focal branch, B = focal + outgroup branch) and the species' own
# polymorphism (impMKT: P_N = PnNeutral; MKT: P_N = num_pol_NS), from
# outputs/reevaluation_A_vs_B/<sp>/tables/shortlist_01_per_gene_all_tests.tsv.
# Set membership is the published one; nothing is selected on DoS.
# The MKT analysis uses the same 75 pairs with the "MKT 3sp" / "BS MKT" flags.
#
# USAGE (from revision_G3/): Rscript scripts/analysis/figure3_cross_species.R
# OUTPUTS outputs/reevaluation_A_vs_B/figure3_cross_species/{00_gene_sets,impMKT,MKT}/
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr); library(stringr)
  library(ggplot2); library(patchwork); library(ComplexUpset)
})
STATS <- "../../../MKT_branch_specific/Tables"          # as in uspet_plot.Rmd
CAND  <- "../.."                                         # article/
OUT   <- "outputs/reevaluation_A_vs_B/figure3_cross_species"
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"
PAL <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", yellow = "#eda100")
SP_COL <- c("Ae. speltoides" = PAL[["blue"]], "Ae. mutica" = PAL[["orange"]])
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        axis.text = element_text(colour = INK2), strip.text = element_text(face = "bold", colour = INK),
        plot.title = element_text(face = "bold", colour = INK), plot.subtitle = element_text(colour = INK2, size = 8),
        legend.position = "top", plot.background = element_rect(fill = "white", colour = NA))
wt <- function(x, dir, n) { dir.create(dir, recursive = TRUE, showWarnings = FALSE)
                            write_tsv(x, file.path(dir, paste0(n, ".tsv")), na = "NA") }
sv <- function(p, dir, n, w, h) { dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(dir, paste0(n, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(dir, paste0(n, ".pdf")), p, width = w, height = h, device = cairo_pdf) }

# -----------------------------------------------------------------------------
# 1. Gene sets, exactly as uspet_plot.Rmd PLOT 1
# -----------------------------------------------------------------------------
sp_stats <- read_csv(file.path(STATS, "Speltoides/speltoides_stats.csv"), show_col_types = FALSE)
mu_stats <- read_csv(file.path(STATS, "Mutica/mutica_stats.csv"), show_col_types = FALSE)
sp_cand  <- read_tsv(file.path(CAND, "speltoides_all_candidates.tsv"), show_col_types = FALSE)
mu_cand  <- read_tsv(file.path(CAND, "mutica_all_candidates.tsv"), show_col_types = FALSE)
analysable_imp <- function(d) d$gene_id[d$standard_impMKT == "ANALYZABLE" & d$branch_specific_impMKT == "ANALYZABLE"]
analysable_mkt <- function(d) d$gene_id[d$standard_MKT == "ANALYZABLE" & d$branch_specific_MKT == "ANALYZABLE"]
has_method <- function(m, lab) map_lgl(strsplit(m, " + ", fixed = TRUE), ~ lab %in% trimws(.x))

pairs <- mu_cand %>% select(mutica_gene = gene_id, speltoides_gene = speltoides_ortholog) %>%
  filter(mutica_gene %in% analysable_imp(mu_stats), speltoides_gene %in% analysable_imp(sp_stats))
mu_side <- mu_cand %>% filter(gene_id %in% pairs$mutica_gene) %>%
  transmute(mutica_gene = gene_id, speltoides_gene = speltoides_ortholog, mu_method = method)
sp_side <- sp_cand %>% filter(gene_id %in% pairs$speltoides_gene) %>%
  transmute(speltoides_gene = gene_id, mutica_gene = mutica_ortholog, sp_method = method)
genes <- full_join(mu_side, sp_side, by = c("mutica_gene", "speltoides_gene")) %>%
  mutate(across(c(mu_method, sp_method), ~ replace_na(.x, "")),
         sp_BS_imp  = has_method(sp_method, "BS impMKT"),  mu_BS_imp  = has_method(mu_method, "BS impMKT"),
         sp_3sp_imp = has_method(sp_method, "impMKT 3sp"), mu_3sp_imp = has_method(mu_method, "impMKT 3sp"),
         sp_BS_mkt  = has_method(sp_method, "BS MKT"),     mu_BS_mkt  = has_method(mu_method, "BS MKT"),
         sp_3sp_mkt = has_method(sp_method, "MKT 3sp"),    mu_3sp_mkt = has_method(mu_method, "MKT 3sp"),
         hist_MKT_analysable_sp = speltoides_gene %in% analysable_mkt(sp_stats),
         hist_MKT_analysable_mu = mutica_gene %in% analysable_mkt(mu_stats))
stopifnot(nrow(genes) == 75, !anyNA(genes$mutica_gene), !anyNA(genes$speltoides_gene),
          !anyDuplicated(genes$mutica_gene), !anyDuplicated(genes$speltoides_gene))

# Published Figure 3 (Manuscrit.pdf p. 10), read column by column from left to
# right; membership order: mutica 3sp, speltoides 3sp, mutica BS, speltoides BS
published <- tribble(
  ~column, ~mu_3sp, ~sp_3sp, ~mu_BS, ~sp_BS, ~n_published,
   1, TRUE,  FALSE, FALSE, FALSE, 26,
   2, TRUE,  TRUE,  FALSE, TRUE,   8,
   3, FALSE, TRUE,  TRUE,  FALSE,  7,
   4, TRUE,  TRUE,  FALSE, FALSE,  7,
   5, TRUE,  FALSE, FALSE, TRUE,   5,
   6, TRUE,  FALSE, TRUE,  FALSE,  5,
   7, TRUE,  TRUE,  TRUE,  FALSE,  3,
   8, FALSE, FALSE, FALSE, TRUE,   2,
   9, FALSE, FALSE, TRUE,  FALSE,  1,
  10, FALSE, FALSE, TRUE,  TRUE,   1,
  11, FALSE, TRUE,  FALSE, FALSE,  1,
  12, TRUE,  TRUE,  TRUE,  TRUE,   1,
  13, FALSE, FALSE, FALSE, FALSE,  8)
col_label <- function(mu3, sp3, muB, spB) {
  lab <- c("mutica 3sp", "speltoides 3sp", "mutica BS", "speltoides BS")[c(mu3, sp3, muB, spB)]
  if (length(lab) == 0) "none" else paste(lab, collapse = " & ")
}
published <- published %>% mutate(intersection = pmap_chr(list(mu_3sp, sp_3sp, mu_BS, sp_BS), col_label))
genes <- genes %>%
  mutate(intersection_imp = pmap_chr(list(mu_3sp_imp, sp_3sp_imp, mu_BS_imp, sp_BS_imp), col_label),
         intersection_mkt = pmap_chr(list(mu_3sp_mkt, sp_3sp_mkt, mu_BS_mkt, sp_BS_mkt), col_label))
check <- published %>% select(column, intersection, n_published) %>%
  left_join(count(genes, intersection = intersection_imp, name = "n_reconstructed"), by = "intersection") %>%
  mutate(n_reconstructed = replace_na(n_reconstructed, 0L), match = n_published == n_reconstructed)
extra <- setdiff(unique(genes$intersection_imp), published$intersection)
stopifnot(all(check$match), length(extra) == 0)

# Grouping of the published columns used to read the A vs B results
bs_group <- function(spB, muB) case_when(spB & !muB ~ "BS significant in speltoides only",
                                         muB & !spB ~ "BS significant in mutica only",
                                         spB & muB  ~ "BS significant in both species",
                                         TRUE       ~ "BS significant in neither species")
genes <- genes %>% mutate(group_imp = bs_group(sp_BS_imp, mu_BS_imp), group_mkt = bs_group(sp_BS_mkt, mu_BS_mkt))
GROUPS <- c("BS significant in speltoides only", "BS significant in mutica only",
            "BS significant in both species", "BS significant in neither species")

GS <- file.path(OUT, "00_gene_sets")
wt(genes %>% select(mutica_gene, speltoides_gene, sp_BS_imp, mu_BS_imp, sp_3sp_imp, mu_3sp_imp, intersection_imp, group_imp,
                    sp_BS_mkt, mu_BS_mkt, sp_3sp_mkt, mu_3sp_mkt, intersection_mkt, group_mkt,
                    hist_MKT_analysable_sp, hist_MKT_analysable_mu, sp_method, mu_method),
   GS, "00_figure3_75_pairs_membership")
wt(check, GS, "01_check_vs_published_figure3")
set_sizes <- tibble(set = c("Ae. speltoides BS impMKT", "Ae. mutica BS impMKT", "Ae. speltoides impMKT 3sp", "Ae. mutica impMKT 3sp",
                            "Ae. speltoides BS MKT", "Ae. mutica BS MKT", "Ae. speltoides MKT 3sp", "Ae. mutica MKT 3sp"),
                    n_genes = c(sum(genes$sp_BS_imp), sum(genes$mu_BS_imp), sum(genes$sp_3sp_imp), sum(genes$mu_3sp_imp),
                                sum(genes$sp_BS_mkt), sum(genes$mu_BS_mkt), sum(genes$sp_3sp_mkt), sum(genes$mu_3sp_mkt)),
                    manuscript_text = c(18, 18, 28, 53, NA, NA, NA, NA))   # lines 631–637
wt(set_sizes, GS, "02_set_sizes")
cat("Figure 3 gene sets verified: 75 pairs, 13 / 13 published intersections matched\n")

# -----------------------------------------------------------------------------
# 2. Divergence A and B per species (unrounded), species-specific polymorphism
# -----------------------------------------------------------------------------
load_sp <- function(sp) read_tsv(file.path("outputs/reevaluation_A_vs_B", sp, "tables",
                                           "shortlist_01_per_gene_all_tests.tsv"), show_col_types = FALSE) %>%
  select(test, gene_id, Pn_used, Ps, Dn_A, Ds_A, Dn_B, Ds_B, DoS_A, DoS_B, analysable_A, LRT_p, shortlist)
per_sp <- list(speltoides = load_sp("speltoides"), mutica = load_sp("mutica"))

UPSET_LABELS <- list(
  impMKT = c(sp_BS = "Ae. speltoides BS impMKT", mu_BS = "Ae. mutica BS impMKT",
             sp_3sp = "Ae. speltoides impMKT 3sp", mu_3sp = "Ae. mutica impMKT 3sp"),
  MKT    = c(sp_BS = "Ae. speltoides BS MKT", mu_BS = "Ae. mutica BS MKT",
             sp_3sp = "Ae. speltoides MKT 3sp", mu_3sp = "Ae. mutica MKT 3sp"))

run_test <- function(tn) {
  dir_t <- file.path(OUT, tn); TT <- file.path(dir_t, "tables"); FF <- file.path(dir_t, "figures")
  suf <- if (tn == "impMKT") "imp" else "mkt"
  g <- genes %>% transmute(mutica_gene, speltoides_gene,
                           sp_BS = .data[[paste0("sp_BS_", suf)]], mu_BS = .data[[paste0("mu_BS_", suf)]],
                           sp_3sp = .data[[paste0("sp_3sp_", suf)]], mu_3sp = .data[[paste0("mu_3sp_", suf)]],
                           intersection = .data[[paste0("intersection_", suf)]],
                           group = factor(.data[[paste0("group_", suf)]], levels = GROUPS))
  side <- function(sp, id_col, pre) per_sp[[sp]] %>% filter(test == tn) %>% select(-test) %>%
    rename_with(~ paste0(pre, .x), -gene_id) %>% rename(!!id_col := gene_id)
  d <- g %>% left_join(side("speltoides", "speltoides_gene", "sp_"), by = "speltoides_gene") %>%
    left_join(side("mutica", "mutica_gene", "mu_"), by = "mutica_gene") %>%
    mutate(sp_fN_A = sp_Dn_A / (sp_Dn_A + sp_Ds_A), sp_fN_B = sp_Dn_B / (sp_Dn_B + sp_Ds_B),
           mu_fN_A = mu_Dn_A / (mu_Dn_A + mu_Ds_A), mu_fN_B = mu_Dn_B / (mu_Dn_B + mu_Ds_B),
           sp_dDoS = sp_DoS_A - sp_DoS_B, mu_dDoS = mu_DoS_A - mu_DoS_B,
           between_DoS_A = sp_DoS_A - mu_DoS_A, between_DoS_B = sp_DoS_B - mu_DoS_B,
           between_fN_A = sp_fN_A - mu_fN_A, between_fN_B = sp_fN_B - mu_fN_B,
           complete = !is.na(sp_DoS_A) & !is.na(sp_DoS_B) & !is.na(mu_DoS_A) & !is.na(mu_DoS_B))
  wt(d, TT, "01_per_gene_A_B")

  # 2.a Figure 3 reproduced (published membership for impMKT; same 75 pairs, MKT flags for MKT)
  L <- UPSET_LABELS[[tn]]
  ud <- as.data.frame(g %>% select(names(L)) %>% setNames(unname(L)))
  # same call as uspet_plot.Rmd PLOT 1; column order fixed to the published one
  # (impMKT) or by size with the empty column last (MKT), as in the manuscript
  cols <- if (tn == "impMKT") published %>% select(mu_3sp, sp_3sp, mu_BS, sp_BS) else
    g %>% count(mu_3sp, sp_3sp, mu_BS, sp_BS) %>% mutate(empty = !(mu_3sp | sp_3sp | mu_BS | sp_BS)) %>%
      arrange(empty, desc(n)) %>% select(mu_3sp, sp_3sp, mu_BS, sp_BS)
  inter <- pmap(cols, function(mu_3sp, sp_3sp, mu_BS, sp_BS) {
    s <- unname(L[c("mu_3sp", "sp_3sp", "mu_BS", "sp_BS")][c(mu_3sp, sp_3sp, mu_BS, sp_BS)])
    if (length(s) == 0) "Outside of known sets" else s })
  p_up <- upset(ud, unname(L[c("mu_3sp", "sp_3sp", "mu_BS", "sp_BS")]), name = "Methods",
                width_ratio = 0.2, intersections = inter, sort_intersections = FALSE) +
    plot_annotation(title = if (tn == "impMKT") "Figure 3 reproduced (75 ortholog pairs; sets as published)"
                            else "Figure 3 structure with standard MKT flags (same 75 ortholog pairs)",
                    subtitle = sprintf("Submitted analysis: DoS > 0 and Fisher p < 0.05 (rounded divergence). Empty column: genes in none of the four sets (n = %d).",
                                       sum(g$intersection == "none")),
                    theme = theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8, colour = INK2)))
  sv(p_up, FF, paste0("fig1_figure3_reproduced_", tn), 10, 5.5)

  # 2.b Summary statistics
  dc <- d %>% filter(complete)
  wil <- function(x) if (sum(x != 0) >= 5) suppressWarnings(wilcox.test(x, conf.int = TRUE)) else NULL
  paired <- function(x, what, sub) { w <- wil(x)
    tibble(comparison = what, subset = sub, n = length(x), n_positive = sum(x > 0), n_negative = sum(x < 0),
           median = median(x), HL_estimate = if (is.null(w)) NA else unname(w$estimate),
           HL_ci_low = if (is.null(w)) NA else w$conf.int[1], HL_ci_high = if (is.null(w)) NA else w$conf.int[2],
           wilcoxon_p = if (is.null(w)) NA else w$p.value) }
  sub_sets <- c(list(`all pairs` = dc), split(dc, dc$group, drop = TRUE))
  s_paired <- imap_dfr(sub_sets, function(x, nm) bind_rows(
    paired(x$sp_dDoS, "DoS_A - DoS_B, Ae. speltoides", nm),
    paired(x$mu_dDoS, "DoS_A - DoS_B, Ae. mutica", nm),
    paired(x$between_DoS_A, "DoS_A speltoides - DoS_A mutica", nm),
    paired(x$between_DoS_B, "DoS_B speltoides - DoS_B mutica", nm),
    paired(x$between_fN_A, "divergence term A: speltoides - mutica", nm),
    paired(x$between_fN_B, "divergence term B: speltoides - mutica", nm),
    paired(abs(x$between_fN_A) - abs(x$between_fN_B), "|between-species difference| A - B, divergence term", nm),
    paired(abs(x$between_DoS_A) - abs(x$between_DoS_B), "|between-species difference| A - B, DoS", nm)))
  wt(s_paired, TT, "02_paired_comparisons")
  cor_tab <- map_dfr(c("DoS_A", "DoS_B", "fN_A", "fN_B"), function(v) {
    ct <- suppressWarnings(cor.test(dc[[paste0("sp_", v)]], dc[[paste0("mu_", v)]], method = "spearman"))
    tibble(variable = v, n = nrow(dc), spearman_rho = unname(ct$estimate), p = ct$p.value,
           median_abs_diff_between_species = median(abs(dc[[paste0("sp_", v)]] - dc[[paste0("mu_", v)]]))) })
  wt(cor_tab, TT, "03_between_species_agreement")
  by_group <- d %>% group_by(group) %>%
    summarise(n_pairs = n(), n_complete = sum(complete),
              speltoides_DoS_A_gt_B = sum(sp_dDoS > 0, na.rm = TRUE), mutica_DoS_A_gt_B = sum(mu_dDoS > 0, na.rm = TRUE),
              DoS_A_higher_in_speltoides = sum(between_DoS_A > 0, na.rm = TRUE), DoS_A_higher_in_mutica = sum(between_DoS_A < 0, na.rm = TRUE),
              DoS_B_higher_in_speltoides = sum(between_DoS_B > 0, na.rm = TRUE), DoS_B_higher_in_mutica = sum(between_DoS_B < 0, na.rm = TRUE),
              median_abs_between_DoS_A = median(abs(between_DoS_A), na.rm = TRUE), median_abs_between_DoS_B = median(abs(between_DoS_B), na.rm = TRUE),
              median_abs_between_fN_A = median(abs(between_fN_A), na.rm = TRUE), median_abs_between_fN_B = median(abs(between_fN_B), na.rm = TRUE),
              .groups = "drop")
  wt(by_group, TT, "04_summary_by_published_group")
  by_col <- d %>% group_by(intersection) %>%
    summarise(n_pairs = n(), speltoides_DoS_A_gt_B = sum(sp_dDoS > 0, na.rm = TRUE), mutica_DoS_A_gt_B = sum(mu_dDoS > 0, na.rm = TRUE),
              DoS_A_higher_in_speltoides = sum(between_DoS_A > 0, na.rm = TRUE), DoS_B_higher_in_speltoides = sum(between_DoS_B > 0, na.rm = TRUE),
              median_between_DoS_A = median(between_DoS_A, na.rm = TRUE), median_between_DoS_B = median(between_DoS_B, na.rm = TRUE),
              .groups = "drop") %>% arrange(desc(n_pairs))
  wt(by_col, TT, "05_summary_by_published_intersection")

  # 2.c Figures: A vs B
  long <- dc %>% select(speltoides_gene, group, sp_DoS_A, sp_DoS_B, mu_DoS_A, mu_DoS_B) %>%
    pivot_longer(-c(speltoides_gene, group), names_to = c("species", "version"), names_pattern = "(sp|mu)_DoS_(A|B)", values_to = "DoS") %>%
    mutate(species = factor(recode(species, sp = "Ae. speltoides", mu = "Ae. mutica"), levels = names(SP_COL)))
  p_pair <- ggplot(long, aes(version, DoS, group = speltoides_gene, colour = species)) +
    geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3) +
    geom_line(alpha = 0.45, linewidth = 0.4) + geom_point(size = 1.2) +
    facet_grid(species ~ group, labeller = labeller(group = label_wrap_gen(20))) +
    scale_colour_manual(values = SP_COL, guide = "none") +
    labs(title = sprintf("%s — DoS with divergence A (focal branch) and B (focal + outgroup), paired per gene", tn),
         subtitle = "Same 75 ortholog pairs; groups = published BS membership; unrounded branch-model divergence; species' own polymorphism",
         x = "Divergence version", y = "DoS") + th
  sv(p_pair, FF, paste0("fig2_DoS_A_vs_B_paired_", tn), 11, 5.5)

  sc <- dc %>% select(group, sp_DoS_A, mu_DoS_A, sp_DoS_B, mu_DoS_B, sp_fN_A, mu_fN_A, sp_fN_B, mu_fN_B) %>%
    pivot_longer(-group, names_to = c("species", "quantity", "version"), names_pattern = "(sp|mu)_(DoS|fN)_(A|B)") %>%
    pivot_wider(names_from = species, values_from = value, values_fn = list) %>% unnest(c(sp, mu)) %>%
    mutate(quantity = recode(quantity, DoS = "DoS", fN = "Divergence term D_N / (D_N + D_S)"),
           version = recode(version, A = "A: focal branch", B = "B: focal + outgroup"))
  rho <- cor_tab %>% mutate(quantity = ifelse(grepl("^DoS", variable), "DoS", "Divergence term D_N / (D_N + D_S)"),
                            version = ifelse(grepl("A$", variable), "A: focal branch", "B: focal + outgroup"),
                            lab = sprintf("rho = %.2f\nmedian |diff| = %.3f", spearman_rho, median_abs_diff_between_species))
  GCOL <- setNames(c(PAL[["blue"]], PAL[["orange"]], PAL[["aqua"]], "#b9b8b2"), GROUPS)
  p_sc <- ggplot(sc, aes(sp, mu)) +
    geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.3, linetype = "dashed") +
    geom_point(aes(colour = group), size = 1.6, alpha = 0.85) +
    geom_text(data = rho, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.2, size = 2.6, colour = INK2, inherit.aes = FALSE) +
    facet_grid(quantity ~ version, scales = "free") +
    scale_colour_manual(values = GCOL, name = NULL) +
    labs(title = sprintf("%s — between-species agreement for the same ortholog pairs", tn),
         subtitle = "Expectation: B (same two branches in both species) close to the diagonal; A separates the species carrying the signal",
         x = "Ae. speltoides", y = "Ae. mutica ortholog") + th + guides(colour = guide_legend(nrow = 2))
  sv(p_sc, FF, paste0("fig3_between_species_A_vs_B_", tn), 9, 8)

  ord <- by_col$intersection
  bc <- dc %>% select(intersection, between_DoS_A, between_DoS_B) %>%
    pivot_longer(-intersection, names_to = "version", values_to = "diff") %>%
    mutate(version = recode(version, between_DoS_A = "A: focal branch", between_DoS_B = "B: focal + outgroup"),
           intersection = factor(intersection, levels = rev(ord)))
  p_col <- ggplot(bc, aes(diff, intersection, colour = version)) +
    geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
    geom_point(position = position_dodge(width = 0.6), size = 1.4, alpha = 0.8) +
    scale_colour_manual(values = c("A: focal branch" = PAL[["blue"]], "B: focal + outgroup" = PAL[["orange"]]), name = NULL) +
    labs(title = sprintf("%s — DoS(speltoides) - DoS(mutica) per published Figure 3 intersection", tn),
         subtitle = "> 0: higher in Ae. speltoides; < 0: higher in Ae. mutica. Intersections ordered as in the UpSet plot (largest first, top)",
         x = "DoS speltoides - DoS mutica", y = NULL) + th
  sv(p_col, FF, paste0("fig4_between_species_by_intersection_", tn), 10, 6)

  writeLines(sprintf("%s: %d pairs, %d with A and B in both species", tn, nrow(d), nrow(dc)))
}
walk(c("impMKT", "MKT"), run_test)
file.copy("scripts/analysis/figure3_cross_species.R", file.path(OUT, "figure3_cross_species.R"), overwrite = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("done\n")
