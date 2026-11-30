#!/usr/bin/env Rscript
# =============================================================================
# point7_latex_tables.R — Overleaf tables for reviewer point 7 (main rows only)
# =============================================================================
# Reads (no computation, formatting only):
#   stratified_v2/tables/04_stratified_tests.tsv, 01_strata_diagnostics.tsv,
#   03_matched_sampling.tsv  (PDt 5 x 5 x 5 = main)
#   regression/01_regression_results.tsv (set common5 = main)
# Writes: latex/point7_tables.tex (requires \usepackage{booktabs})
# USAGE (from revision_G3/): Rscript scripts/analysis/point7_latex_tables.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
B <- "outputs/reviewer_response/point7_mating_system_matched"
OUT <- file.path(B, "latex"); dir.create(OUT, showWarnings = FALSE)
LABEL <- c("2sp MKT" = "Two-species MKT", "2sp impMKT" = "Two-species impMKT", "BS old MKT" = "Branch-specific MKT", "BS old impMKT" = "Branch-specific impMKT")
ORD <- names(LABEL)
rd <- function(f) read_tsv(file.path(B, f), show_col_types = FALSE)
st <- rd("stratified_v2/tables/04_stratified_tests.tsv") %>% filter(variant == "PDt", grid == "5x5x5")
dg <- rd("stratified_v2/tables/01_strata_diagnostics.tsv") %>% filter(variant == "PDt", grid == "5x5x5")
ms <- rd("stratified_v2/tables/03_matched_sampling.tsv") %>% filter(variant == "PDt", grid == "5x5x5")
rg <- rd("regression/01_regression_results.tsv") %>% filter(set == "common5")

big <- function(x) formatC(x, format = "d", big.mark = ",")
f2 <- function(x) ifelse(is.infinite(x), "\\infty", formatC(x, format = "f", digits = 2))
f3 <- function(x) { s <- formatC(x, format = "f", digits = 3); sub("^-", "$-$", s) }
pv <- function(p) vapply(p, function(q) {
  if (q < 1e-15) return("$<10^{-15}$")
  if (q < 1e-3) { e <- floor(log10(q)); m <- q / 10^e; return(sprintf("$%.1f\\times10^{%d}$", m, e)) }
  formatC(q, format = "f", digits = 3) }, "")
ci <- function(o, lo, hi) sprintf("%s [%s, %s]", f2(o), f2(lo), f2(hi))
mathify <- function(s) gsub("\\\\infty", "$\\\\infty$", s)

# ---------------- Table 1: stratified tests ----------------
t1 <- st %>% inner_join(dg, by = c("variant", "test", "grid", "role")) %>% arrange(match(test, ORD))
rows1 <- with(t1, sprintf("%s & %s & %s & %d & %d (%d / %d / %d) & %s%s & %s & %.2f & %s \\\\",
  LABEL[test], big(n_selfer), big(n_outcrosser), n_strata_common, n_strata_empty, n_empty_no_selfer_only, n_empty_no_outcrosser_only,
  n_empty_no_gene, mathify(ci(cmh_OR, cmh_OR_ci_low, cmh_OR_ci_high)), ifelse(is.infinite(cmh_OR), "$^{a}$", ""), pv(cmh_p_holm), ve_Z, pv(ve_p_holm)))
tab1 <- c(
"\\begin{table}[ht]", "\\centering", "\\footnotesize",
"\\caption{\\textbf{Selfing vs.\\ outcrossing species after stratification on polymorphism, divergence and branch length.}",
"Genes of the two selfing species (\\textit{Ae. tauschii}, \\textit{T. urartu}) and of the two outcrossing species (\\textit{Ae. speltoides}, \\textit{Ae. mutica}) were pooled by mating system and assigned to $5\\times5\\times5=125$ strata defined by the quintiles, computed on both groups together, of total polymorphism ($P_N+P_S$), total divergence ($D_N+D_S$) and CODEML branch length $t$ (focal branch for the branch-specific tests; focal plus outgroup branches for the two-species tests). Only genes with an estimate of $t$ were used.",
"Non-empty strata contain at least one selfer and one outcrosser gene; only their genes ($N$) were tested. Empty strata are given with their cause: no selfer gene / no outcrosser gene / no gene.",
"OR: Cochran--Mantel--Haenszel common odds ratio of being a candidate gene (DoS $>0$ and Fisher's exact test $P<0.05$) in outcrossers relative to selfers, exact conditional estimate and 95\\% confidence interval. $Z$: van Elteren test (Wilcoxon rank-sum test stratified by stratum) on DoS; $Z>0$ indicates higher DoS in outcrossers.",
"$P_{\\mathrm{Holm}}$: two-sided $P$-values corrected with the Holm method across the four MKT approaches, separately for each test.",
"$^{a}$No selfer gene is a candidate; the odds ratio is infinite and only the lower confidence limit is informative.}",
"\\label{tab:point7_stratified}",
"\\begin{tabular}{lrrrlllrl}", "\\toprule",
" & \\multicolumn{2}{c}{Genes in non-empty strata} & \\multicolumn{2}{c}{Strata (of 125)} & \\multicolumn{2}{c}{Candidate genes (CMH)} & \\multicolumn{2}{c}{DoS (van Elteren)} \\\\",
"\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
"MKT approach & Selfers & Outcrossers & Non-empty & Empty (0 S / 0 O / none) & OR [95\\% CI] & $P_{\\mathrm{Holm}}$ & $Z$ & $P_{\\mathrm{Holm}}$ \\\\",
"\\midrule", rows1, "\\bottomrule", "\\end{tabular}", "\\end{table}")

# ---------------- Table 2: matched bootstrap, symmetric ----------------
w <- ms %>% select(test, n_selfer, n_outcrosser_pool, indicator, selfer_observed, outcrosser_matched_median,
                   outcrosser_matched_q025, outcrosser_matched_q975, frac_draws_outc_gt_self) %>%
  pivot_wider(names_from = indicator, values_from = c(selfer_observed, outcrosser_matched_median, outcrosser_matched_q025,
                                                      outcrosser_matched_q975, frac_draws_outc_gt_self)) %>% arrange(match(test, ORD))
iv <- function(m, lo, hi, f) sprintf("%s [%s, %s]", f(m), f(lo), f(hi))
fi <- function(x) big(as.integer(round(x))); fp <- function(x) formatC(100 * x, format = "f", digits = 2)
pc <- function(x) formatC(100 * x, format = "f", digits = 1)
EQ <- "[$=$, $=$]"
rows2 <- unlist(lapply(seq_len(nrow(w)), function(i) with(w[i, ], c(
  sprintf("%s & Selfers & %s & %s %s & %s %s & %s %s & %s %s & & \\\\", LABEL[test], big(n_selfer), big(n_selfer), EQ,
          f3(selfer_observed_median_DoS), EQ, fi(selfer_observed_n_candidates), EQ, fp(selfer_observed_prop_candidates), EQ),
  sprintf(" & Outcrossers & %s & %s & %s & %s & %s & %s & %s \\\\", big(n_outcrosser_pool),
          iv(outcrosser_matched_median_n_unique_genes, outcrosser_matched_q025_n_unique_genes, outcrosser_matched_q975_n_unique_genes, fi),
          iv(outcrosser_matched_median_median_DoS, outcrosser_matched_q025_median_DoS, outcrosser_matched_q975_median_DoS, f3),
          iv(outcrosser_matched_median_n_candidates, outcrosser_matched_q025_n_candidates, outcrosser_matched_q975_n_candidates, fi),
          iv(outcrosser_matched_median_prop_candidates, outcrosser_matched_q025_prop_candidates, outcrosser_matched_q975_prop_candidates, fp),
          pc(frac_draws_outc_gt_self_median_DoS), pc(frac_draws_outc_gt_self_n_candidates)),
  if (i < nrow(w)) "\\addlinespace" else NULL))))
tab2 <- c(
"\\begin{table}[ht]", "\\centering", "\\footnotesize",
"\\caption{\\textbf{Selfers vs.\\ stratum-matched outcrossers (1,000 matched draws).}",
"Same strata and genes as Table~\\ref{tab:point7_stratified}. In each of 1,000 draws, as many outcrosser genes as selfer genes were drawn with replacement within every non-empty stratum, so that both groups have the same number of genes and the same distribution of $P_N+P_S$, $D_N+D_S$ and $t$. Selfer genes were not resampled: their values are observed, and their interval is written [$=$, $=$].",
"Outcrossers: median [2.5\\%, 97.5\\%] of the 1,000 draws. These empirical intervals describe the variability of the matched draws and are not confidence intervals.",
"$N$ available: genes in the non-empty strata. $N$ unique: number of distinct genes in a draw. Candidate genes: DoS $>0$ and Fisher's exact test $P<0.05$.",
"Last two columns: percentage of draws in which the outcrosser value is strictly higher than the selfer value.}",
"\\label{tab:point7_matched}",
"\\begin{tabular}{llrllllrr}", "\\toprule",
" & & \\multicolumn{2}{c}{Genes} & & \\multicolumn{2}{c}{Candidate genes} & \\multicolumn{2}{c}{Draws with outcrossers $>$ selfers (\\%)} \\\\",
"\\cmidrule(lr){3-4}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
"MKT approach & Group & $N$ available & $N$ unique & Median DoS & $N$ & \\% & Median DoS & $N$ candidates \\\\",
"\\midrule", rows2, "\\bottomrule", "\\end{tabular}", "\\end{table}")

# ---------------- Table 3: regression ----------------
r3 <- rg %>% arrange(match(test, ORD))
rows3 <- with(r3, sprintf("%s & %s & %s & %d / %d & %s & %s & %s [%s, %s] & %s \\\\",
  LABEL[test], big(n_selfer), big(n_outcrosser), cand_selfer, cand_outcrosser,
  paste0(mathify(ci(firth_OR, firth_OR_ci_low, firth_OR_ci_high)), ifelse(cand_selfer == 0, "$^{a}$", "")), pv(firth_p_holm),
  f3(qr_beta), f3(qr_ci_low), f3(qr_ci_high), pv(qr_p_holm)))
tab3 <- c(
"\\begin{table}[ht]", "\\centering", "\\footnotesize",
"\\caption{\\textbf{Mating-system effect adjusted for polymorphism, divergence and branch length as continuous covariates.}",
"Same genes as Table~\\ref{tab:point7_stratified} (non-empty strata). Each model includes the mating system (outcrossing vs.\\ selfing, reference) and natural cubic splines (3 df each) of $\\log(P_N+P_S)$, $\\log(D_N+D_S)$ and $\\log t$.",
"Candidate genes (DoS $>0$ and Fisher's exact test $P<0.05$): Firth's penalized logistic regression; OR, odds ratio of being a candidate in outcrossers relative to selfers, with 95\\% profile penalized-likelihood confidence interval and penalized likelihood-ratio test.",
"DoS: median (quantile, $\\tau=0.5$) regression; $\\beta$, difference in conditional median DoS between outcrossers and selfers, with 95\\% confidence interval from 1,000 bootstrap resamples of genes.",
"$P_{\\mathrm{Holm}}$: two-sided $P$-values corrected with the Holm method across the four MKT approaches, separately for each model.",
"$^{a}$No selfer gene is a candidate; the Firth estimate is finite only because of the penalty, and the upper confidence limit is poorly determined.}",
"\\label{tab:point7_regression}",
"\\begin{tabular}{lrrlllll}", "\\toprule",
" & \\multicolumn{2}{c}{Genes} & \\multicolumn{3}{c}{Candidate genes (Firth logistic regression)} & \\multicolumn{2}{c}{DoS (median regression)} \\\\",
"\\cmidrule(lr){2-3}\\cmidrule(lr){4-6}\\cmidrule(lr){7-8}",
"MKT approach & Selfers & Outcrossers & Candidates (S / O) & OR [95\\% CI] & $P_{\\mathrm{Holm}}$ & $\\beta$ [95\\% CI] & $P_{\\mathrm{Holm}}$ \\\\",
"\\midrule", rows3, "\\bottomrule", "\\end{tabular}", "\\end{table}")

hdr <- c("% Point 7 — generated by scripts/analysis/point7_latex_tables.R; values from stratified_v2/ and regression/ (main rows only)",
         "% Requires \\usepackage{booktabs} and \\usepackage{graphicx} (\\resizebox fits the wide tables to \\textwidth)", "")
# wrap every tabular in \resizebox{\textwidth}{!}{...}
fit <- function(tb) { tb <- sub("^(\\\\begin\\{tabular\\})", "\\\\resizebox{\\\\textwidth}{!}{%\n\\1", tb)
  sub("^\\\\end\\{tabular\\}$", "\\\\end{tabular}}", tb) }
tab1 <- fit(tab1); tab2 <- fit(tab2); tab3 <- fit(tab3)
writeLines(c(hdr, tab1, "", tab2, "", tab3), file.path(OUT, "point7_tables.tex"), useBytes = TRUE)
cat("written", file.path(OUT, "point7_tables.tex"), "\n")
