#!/usr/bin/env Rscript
# =============================================================================
# points_1_to_5_mktbranch.R — reviewer points 1, 2-3, 4 and 5 redone with mktbranch counts
# =============================================================================
# Same definitions as revision_G3/scripts/analysis/revision_analyses.R:
#   point 1   : smallest two-sided Fisher p reachable with DoS > 0 given the margins, and exact
#               conditional size P(p < 0.05 and DoS > 0 | margins, H0), on the TESTED genes;
#               BH (per species and test) table
#   points 2-3: alpha_TG = 1 - NI_TG (Stoletzki & Eyre-Walker 2011) over all genes with Ps + Ds > 0,
#               no divergence filter, 95 % CI from 1000 bootstrap resamples of genes; alpha_FWW
#   point 4   : genes removed by each filter, applied sequentially (Pn + Ps >= 5, Pn >= 1, Ps >= 1,
#               Dn >= 1, Ds >= 1)
#   point 5   : branch lengths of the genes passing the polymorphism filters (no divergence filter):
#               CODEML t (branch model, unchanged) and mktbranch substitutions per codon
# Divergence / polymorphism: mktbranch (see load_mktbranch_common.R).
# USAGE (from revision_G3/): Rscript ../polarized_MKT/revision_mktbranch/R/points_1_to_5_mktbranch.R [n_boot] [seed]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(purrr); library(ggplot2) })
source("scripts/analysis/matching_helpers.R")          # LEVEL, MATING, load_t
source("../polarized_MKT/revision_mktbranch/R/load_mktbranch_common.R")
args <- commandArgs(trailingOnly = TRUE)
N_BOOT <- if (length(args) >= 1) as.integer(args[1]) else 1000L
SEED   <- if (length(args) >= 2) as.integer(args[2]) else 20261103L
OUT <- "../polarized_MKT/revision_mktbranch/outputs/points_1_to_5"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, n) write_tsv(x, file.path(OUT, paste0(n, ".tsv")), na = "NA")
SP  <- c("speltoides", "mutica", "tauschii", "urartu")
LAB <- c(speltoides = "Ae. speltoides", mutica = "Ae. mutica", tauschii = "Ae. tauschii", urartu = "T. urartu")
TLAB <- c(MKT_2sp = "Two-species MKT", impMKT_2sp = "Two-species impMKT", MKT_BS = "Branch-specific MKT",
          impMKT_BS = "Branch-specific impMKT")
PAL <- c("Ae. speltoides" = "#2a78d6", "Ae. mutica" = "#eb6834", "Ae. tauschii" = "#1baf7a", "T. urartu" = "#eda100")
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "top",
  legend.title = element_blank(), strip.text = element_text(face = "bold"), plot.background = element_rect(fill = "white", colour = NA))

# long table: one row per gene x test (all analysed genes)
# 2sp tests from run A (all genes), BS tests from run B (three species); d_focal / d_path: substitutions
# per codon counted by mktbranch (run B: focal branch and focal + outgroup on the same codons)
dat <- map_dfr(SP, function(sp) {
  gl <- list(A = mkb_genes(sp, "A"), B = mkb_genes(sp, "B") %>%
               mutate(d_focal = (Dn_BS + Ds_BS) / n_codons_used, d_path = (Dn_2sp + Ds_2sp) / n_codons_used))
  pmap_dfr(MKB_TESTS, function(key, mk, run, pn, dn, ds, tcol) {
    g <- gl[[run]]
    if (!"d_focal" %in% names(g)) g <- g %>% mutate(d_focal = NA_real_, d_path = (Dn_2sp + Ds_2sp) / n_codons_used)
    g %>% transmute(gene_id, test = TLAB[[mk]], run = run, Pn = .data[[pn]], Ps, Dn = .data[[dn]], Ds = .data[[ds]],
                    DoS = .data[[paste0("DoS_", mk)]], p = .data[[paste0("p_", mk)]], p_BH = .data[[paste0("p_BH_", mk)]],
                    tested = as_flag(.data[[paste0("tested_", mk)]]), t_focal, t_path, n_codons_used, d_focal, d_path)
  }) %>% mutate(species = sp, mating = MATING[[sp]])
}) %>% mutate(test = factor(test, levels = TLAB), species_lab = factor(LAB[species], levels = LAB))

# ---- point 1 -----------------------------------------------------------------
fisher_margin_one <- function(Pn, Ps, Dn, Ds) {
  m <- Pn + Ps; n <- Dn + Ds; k <- Pn + Dn
  if (m == 0 || n == 0) return(c(min_p = 1, size = 0))
  x <- max(0, k - n):min(k, m); d <- dhyper(x, m, n, k)
  p <- vapply(d, function(di) sum(d[d <= di * (1 + 1e-7)]), numeric(1)); pos <- (k - x) / n > x / m
  c(min_p = if (any(pos)) min(p[pos]) else 1, size = sum(d[pos & p < LEVEL]))
}
fisher_margins <- function(Pn, Ps, Dn, Ds) {
  key <- paste(Pn + Ps, Dn + Ds, Pn + Dn); u <- which(!duplicated(key))
  r <- t(mapply(fisher_margin_one, Pn[u], Ps[u], Dn[u], Ds[u])); r[match(key, key[u]), , drop = FALSE]
}
tested <- dat %>% filter(tested)
fm <- fisher_margins(tested$Pn, tested$Ps, tested$Dn, tested$Ds)
tested <- tested %>% mutate(min_p = fm[, "min_p"], size = fm[, "size"])
p1 <- tested %>% group_by(species, species_lab, mating, test) %>%
  summarise(n_tested = n(), n_attainable = sum(min_p < LEVEL), frac_attainable = mean(min_p < LEVEL),
            mean_test_size = mean(size), expected_false_pos = sum(size),
            n_p05 = sum(p < LEVEL), n_p05_DoSpos = sum(p < LEVEL & DoS > 0),
            n_BH = sum(p_BH < LEVEL), n_BH_DoSpos = sum(p_BH < LEVEL & DoS > 0), .groups = "drop")
wt(p1, "point1_attainable_significance_and_BH")
f1 <- p1 %>% select(species_lab, test, `Fraction of tested genes with attainable p < 0.05` = frac_attainable,
                    `Mean exact test size (P(p < 0.05 and DoS > 0 | H0))` = mean_test_size) %>%
  pivot_longer(-c(species_lab, test)) %>%
  ggplot(aes(test, value, fill = species_lab)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~ name, scales = "free_y") + scale_fill_manual(values = PAL) +
  labs(x = NULL, y = NULL, title = "Point 1 (mktbranch): genes whose MK table margins permit significance") +
  th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(OUT, "figure_point1_attainable_significance.pdf"), f1, width = 10, height = 4.5, device = cairo_pdf)
ggsave(file.path(OUT, "figure_point1_attainable_significance.png"), f1, width = 10, height = 4.5, dpi = 300)

# ---- points 2-3 --------------------------------------------------------------
set.seed(SEED)
pooled_alpha <- function(Pn, Ps, Dn, Ds) {
  w <- Ps + Ds; ok <- !is.na(Pn) & !is.na(Ps) & !is.na(Dn) & !is.na(Ds) & w > 0
  num <- (Ds * Pn / w)[ok]; den <- (Ps * Dn / w)[ok]; G <- length(num)
  boot <- vapply(seq_len(N_BOOT), function(b) { i <- sample.int(G, G, replace = TRUE); 1 - sum(num[i]) / sum(den[i]) }, numeric(1))
  tibble(n_genes = G, sum_Pn = sum(Pn[ok]), sum_Ps = sum(Ps[ok]), sum_Dn = sum(Dn[ok]), sum_Ds = sum(Ds[ok]),
         alpha_TG = 1 - sum(num) / sum(den), ci_low = unname(quantile(boot, 0.025)), ci_high = unname(quantile(boot, 0.975)),
         alpha_FWW = 1 - (sum(Ds[ok]) * sum(Pn[ok])) / (sum(Dn[ok]) * sum(Ps[ok])))
}
p2 <- dat %>% group_by(species, species_lab, mating, test) %>%
  group_modify(~ pooled_alpha(.x$Pn, .x$Ps, .x$Dn, .x$Ds)) %>% ungroup()
wt(p2, "point2_3_pooled_alpha")
f2 <- ggplot(p2, aes(alpha_TG, species_lab, colour = species_lab)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2) + geom_point(size = 2.4) +
  facet_wrap(~ test, nrow = 1) + scale_colour_manual(values = PAL, guide = "none") + scale_y_discrete(limits = rev) +
  labs(x = expression(alpha[TG] ~ "= 1 - " * NI[TG] ~ "(95% bootstrap CI)"), y = NULL,
       title = "Points 2-3 (mktbranch): pooled genome-wide alpha_TG over all genes (Ps + Ds > 0, no divergence filter)") + th
ggsave(file.path(OUT, "figure_point2_pooled_alpha.pdf"), f2, width = 11, height = 3.4, device = cairo_pdf)
ggsave(file.path(OUT, "figure_point2_pooled_alpha.png"), f2, width = 11, height = 3.4, dpi = 300)

# ---- point 4 -----------------------------------------------------------------
crit <- list("Pn + Ps >= 5" = function(d) d$Pn + d$Ps >= 5, "Pn >= 1" = function(d) d$Pn >= 1,
             "Ps >= 1" = function(d) d$Ps >= 1, "Dn >= 1" = function(d) d$Dn >= 1, "Ds >= 1" = function(d) d$Ds >= 1)
p4 <- dat %>% group_by(species, species_lab, mating, test) %>% group_modify(function(d, k) {
  has <- !is.na(d$Pn) & !is.na(d$Ps) & !is.na(d$Dn) & !is.na(d$Ds); keep <- has
  rows <- imap_dfr(crit, function(f, cname) {
    before <- sum(keep); ok <- f(d); ok[is.na(ok)] <- FALSE; keep <<- keep & ok
    tibble(criterion = cname, n_before = before, removed_sequential = before - sum(keep), n_after = sum(keep))
  })
  rows %>% mutate(n_genes_with_data = sum(has), n_analysable = sum(keep))
}) %>% ungroup()
wt(p4, "point4_filter_attrition")
f4 <- p4 %>% mutate(criterion = factor(criterion, levels = names(crit))) %>%
  ggplot(aes(criterion, removed_sequential, fill = species_lab)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~ test, nrow = 1) + scale_fill_manual(values = PAL) +
  labs(x = NULL, y = "Genes removed (filters applied sequentially, left to right)",
       title = "Point 4 (mktbranch): genes removed at each filtering step") + th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(OUT, "figure_point4_filter_attrition.pdf"), f4, width = 11, height = 4, device = cairo_pdf)
ggsave(file.path(OUT, "figure_point4_filter_attrition.png"), f4, width = 11, height = 4, dpi = 300)

# ---- point 5 -----------------------------------------------------------------
miqr <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return(NA_character_)
  q <- quantile(x, c(0.25, 0.5, 0.75)); sprintf("%.3f [%.3f-%.3f]", q[2], q[1], q[3]) }
p5 <- dat %>% group_by(species, species_lab, mating, test) %>%
  summarise(n_genes_with_data = sum(!is.na(Pn) & !is.na(Ps)),
            n_analysable_poly = sum(!is.na(Pn) & Pn + Ps >= 5 & Pn >= 1 & Ps >= 1),
            n_with_codeml_t = sum(!is.na(Pn) & Pn + Ps >= 5 & Pn >= 1 & Ps >= 1 & !is.na(t_focal)),
            t_focal_codeml = miqr(t_focal[!is.na(Pn) & Pn + Ps >= 5 & Pn >= 1 & Ps >= 1]),
            t_path_codeml = miqr(t_path[!is.na(Pn) & Pn + Ps >= 5 & Pn >= 1 & Ps >= 1]),
            subs_per_codon_focal = miqr(d_focal[!is.na(Pn) & Pn + Ps >= 5 & Pn >= 1 & Ps >= 1]),
            subs_per_codon_path = miqr(d_path[!is.na(Pn) & Pn + Ps >= 5 & Pn >= 1 & Ps >= 1]), .groups = "drop")
wt(p5, "point5_branch_lengths")
writeLines(c(sprintf("N_BOOT=%d SEED=%d", N_BOOT, SEED), capture.output(sessionInfo())), file.path(OUT, "sessionInfo.txt"))
cat("done\n")
