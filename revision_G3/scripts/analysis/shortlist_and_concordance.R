#!/usr/bin/env Rscript
# =============================================================================
# shortlist_and_concordance.R — new candidate shortlist, concordance with the
# historical branch-specific lists, A vs B and A vs C, per-gene branch lengths
# =============================================================================
# README V12, section "New candidate shortlist and concordance with
# historical lists".
#
# Shortlist (per test; MKT: P_N = num_pol_NS, impMKT: P_N = PnNeutral):
#   1. DoS_A > 0        descriptive MKT signal (unrounded D_N, D_S of the focal
#                       branch, branch model; integer P_N)
#   2. omega_F > omega_B   focal vs background dN/dS (branch model)
#   3. LRT branch model vs M0, chi2 1 df, p < 0.05 (user decision V14: no
#      multiple-testing correction; BH q reported for information only)
# Versions: A focal (branch model), B focal + outgroup (same branch-model
# run), C focal (M0).
#
# USAGE (from revision_G3/)
#   Rscript scripts/analysis/shortlist_and_concordance.R <species> [n_boot] [seed]
# OUTPUTS outputs/reevaluation_A_vs_B/<species>/{tables,figures}/shortlist_*
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr)
  library(ggplot2); library(patchwork); library(ggrepel)
})

args    <- commandArgs(trailingOnly = TRUE)
SPECIES <- args[1]
N_BOOT  <- if (length(args) >= 2) as.integer(args[2]) else 10000L
SEED    <- if (length(args) >= 3) as.integer(args[3]) else 20261103L
P_MAX   <- 0.05   # LRT threshold (uncorrected, user decision V14)
set.seed(SEED)

SUPP   <- "../../supplemental_pdf/supplemental_files"
CAND   <- file.path("../..", paste0(SPECIES, "_all_candidates.tsv"))
PARSED <- file.path("outputs/codeml", SPECIES, "03_parsed")
OUTDIR <- file.path("outputs/reevaluation_A_vs_B", SPECIES)   # user, V14
TABLES <- file.path(OUTDIR, "tables"); FIGS <- file.path(OUTDIR, "figures")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGS,   recursive = TRUE, showWarnings = FALSE)

cfg <- read_tsv("inputs/species_config.tsv", show_col_types = FALSE) %>% filter(species == SPECIES)
FOCAL <- cfg$focal_clean; OUTG <- cfg$outgroup_clean
wt <- function(x, name) write_tsv(x, file.path(TABLES, paste0("shortlist_", name, ".tsv")), na = "NA")
note <- function(...) cat(sprintf(...), "\n")

compute_dos <- function(Pn, Ps, Dn, Ds) {
  ifelse(!is.na(Dn) & !is.na(Ds) & (Dn + Ds) > 0, Dn / (Dn + Ds), NA_real_) -
  ifelse(!is.na(Pn) & !is.na(Ps) & (Pn + Ps) > 0, Pn / (Pn + Ps), NA_real_)
}
poly_filter <- function(Pn, Ps) !is.na(Pn) & !is.na(Ps) & (Pn + Ps) >= 5 & Pn >= 1 & Ps >= 1
mk_filter <- function(Pn, Ps, Dn, Ds) poly_filter(Pn, Ps) & !is.na(Dn) & Dn >= 1 & !is.na(Ds) & Ds >= 1
ok_num <- function(...) Reduce(`&`, lapply(list(...), function(x) !is.na(x) & is.finite(x) & x >= 0))
pct <- function(k, n) ifelse(n > 0, 100 * k / n, NA_real_)

# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
s_bs <- list.files(file.path(SUPP, "04_branch_specific_MKT_stats"), pattern = paste0("_", SPECIES, "\\.csv$"), full.names = TRUE)
s_2s <- list.files(file.path(SUPP, "05_two_species_MKT_stats"),      pattern = paste0("_", SPECIES, "\\.tsv$"), full.names = TRUE)
stopifnot(length(s_bs) == 1, length(s_2s) == 1, file.exists(CAND))
bs   <- read_csv(s_bs, show_col_types = FALSE, guess_max = 1e5)
two  <- read_tsv(s_2s, show_col_types = FALSE, guess_max = 1e5)
cand <- read_tsv(CAND, show_col_types = FALSE)

sig <- cand %>% select(gene_id, method) %>% separate_rows(method, sep = " \\+ ") %>%
  mutate(method = trimws(method)) %>% distinct()
sig_of <- function(m) unique(sig$gene_id[sig$method == m])
an <- list(
  "MKT 2sp"    = two$gene_id[mk_filter(two$num_pol_NS, two$num_pol_S, two$Dn_counts, two$Ds_counts)],
  "impMKT 2sp" = two$gene_id[mk_filter(two$PnNeutral,  two$num_pol_S, two$Dn_counts, two$Ds_counts)],
  "BS MKT"     = bs$gene_id[mk_filter(bs$num_pol_NS, bs$num_pol_S, bs$Dn_branch_specific, bs$Ds_branch_specific)],
  "BS impMKT"  = bs$gene_id[mk_filter(bs$PnNeutral,  bs$num_pol_S, bs$Dn_branch_specific, bs$Ds_branch_specific)])

wide <- function(f, tag) {
  read_tsv(f, show_col_types = FALSE) %>% filter(species_branch %in% c(FOCAL, OUTG)) %>%
    mutate(role = ifelse(species_branch == FOCAL, "f", "o")) %>%
    select(ortholog, gene_id_codeml = gene_id, lnL, role, t, N, S, dNdS, NdN, SdS) %>%
    pivot_wider(names_from = role, values_from = c(t, N, S, dNdS, NdN, SdS),
                names_glue = paste0("{.value}_{role}_", tag)) %>%
    rename(!!paste0("lnL_", tag) := lnL)
}
br <- wide(file.path(PARSED, "branch_branches_results.tsv"), "br")
m0 <- wide(file.path(PARSED, "m0_branches_results.tsv"), "m0") %>% select(-gene_id_codeml)
cod <- full_join(br, m0, by = "ortholog")
stopifnot(!any(duplicated(cod$ortholog)), !any(duplicated(bs$HOG[!is.na(bs$HOG)])))

cod <- cod %>% mutate(
  usable_br = ok_num(N_f_br, S_f_br, NdN_f_br, SdS_f_br, NdN_o_br, SdS_o_br) &
              !is.na(dNdS_f_br) & dNdS_f_br < 999 & !is.na(dNdS_o_br) & dNdS_o_br < 999,
  usable_m0 = ok_num(N_f_m0, S_f_m0, NdN_f_m0, SdS_f_m0) & !is.na(dNdS_f_m0) & dNdS_f_m0 < 999,
  omega_F = dNdS_f_br, omega_B = dNdS_o_br,
  LRT_raw = 2 * (lnL_br - lnL_m0),
  LRT_negative = !is.na(LRT_raw) & LRT_raw < 0,      # optimisation problem: nested model fits worse
  LRT = pmax(0, LRT_raw),
  LRT_p = pchisq(LRT, df = 1, lower.tail = FALSE))
cod$LRT_q <- NA_real_
cod$LRT_q[cod$usable_br] <- p.adjust(cod$LRT_p[cod$usable_br], method = "BH")
note("%s: %d genes with CODEML output; usable branch %d; LRT < 0 in %d genes (set to 0, p = 1); BH over %d genes",
     SPECIES, nrow(cod), sum(cod$usable_br), sum(cod$LRT_negative), sum(cod$usable_br))
wt(cod %>% filter(LRT_negative) %>% select(ortholog, gene_id_codeml, lnL_br, lnL_m0, LRT_raw), "00_LRT_negative_genes")

d <- bs %>% select(gene_id, ortholog = HOG, Pn = num_pol_NS, Ps = num_pol_S, PnNeutral) %>%
  inner_join(cod, by = "ortholog") %>%
  mutate(Dn_A = NdN_f_br, Ds_A = SdS_f_br,
         Dn_B = NdN_f_br + NdN_o_br, Ds_B = SdS_f_br + SdS_o_br,
         Dn_C = NdN_f_m0, Ds_C = SdS_f_m0)

# -----------------------------------------------------------------------------
# Point 5 — branch length for every analysed gene + Table 3 summary
# -----------------------------------------------------------------------------
bl <- d %>% transmute(species = SPECIES, gene_id, ortholog, gene_id_codeml,
                      t_focal_branch_model = t_f_br, t_outgroup_branch_model = t_o_br,
                      t_focal_plus_outgroup_branch_model = t_f_br + t_o_br,
                      t_focal_M0 = t_f_m0, t_focal_plus_outgroup_M0 = t_f_m0 + t_o_m0,
                      usable_branch_model = usable_br, usable_M0 = usable_m0)
wt(bl, "S_per_gene_branch_lengths")

# -----------------------------------------------------------------------------
# Per test: DoS A, B, C, criteria, historical categories
# -----------------------------------------------------------------------------
TESTS <- list(MKT    = list(pn = "Pn",        two = "MKT 2sp",    bsm = "BS MKT"),
              impMKT = list(pn = "PnNeutral", two = "impMKT 2sp", bsm = "BS impMKT"))
cat_levels <- c("branch-specific only", "two-species only", "both significant", "neither significant")

pg <- imap_dfr(TESTS, function(tt, tn) {
  d %>% mutate(
    test = tn, Pn_used = .data[[tt$pn]],
    poly_ok = poly_filter(Pn_used, Ps),
    DoS_A = compute_dos(Pn_used, Ps, Dn_A, Ds_A),
    DoS_B = compute_dos(Pn_used, Ps, Dn_B, Ds_B),
    DoS_C = compute_dos(Pn_used, Ps, Dn_C, Ds_C),
    analysable_A = usable_br & poly_ok & !is.na(DoS_A),
    analysable_AB = analysable_A & !is.na(DoS_B),
    analysable_AC = analysable_A & usable_m0 & !is.na(DoS_C),
    crit_DoS_A_pos = analysable_A & DoS_A > 0,
    crit_omega = analysable_A & omega_F > omega_B,
    crit_LRT = analysable_A & !is.na(LRT_p) & LRT_p < P_MAX,
    shortlist = crit_DoS_A_pos & crit_omega & crit_LRT,
    # Information only (not the decided criterion): BH q < 0.05
    crit_LRT_BH = analysable_A & !is.na(LRT_q) & LRT_q < 0.05,
    shortlist_BH = crit_DoS_A_pos & crit_omega & crit_LRT_BH,
    A_gt_B = analysable_AB & DoS_A > DoS_B,
    A_gt_C = analysable_AC & DoS_A > DoS_C,
    hist_sig_2sp = gene_id %in% sig_of(tt$two), hist_sig_BS = gene_id %in% sig_of(tt$bsm),
    hist_both_analysable = gene_id %in% intersect(an[[tt$two]], an[[tt$bsm]]),
    hist_category = case_when(
      !hist_both_analysable ~ "not analysable by both (historical)",
      hist_sig_2sp & hist_sig_BS ~ "both significant",
      hist_sig_2sp ~ "two-species only",
      hist_sig_BS ~ "branch-specific only",
      TRUE ~ "neither significant"))
})

# Check: DoS_A > DoS_B versus omega_F > omega_B
eqv <- pg %>% filter(analysable_AB) %>% count(test, A_gt_B, omega_F_gt_omega_B = omega_F > omega_B) %>%
  mutate(species = SPECIES, .before = 1)
wt(eqv, "00_check_DoSA_gt_DoSB_vs_omegaF_gt_omegaB")

keep_cols <- c("species", "test", "gene_id", "ortholog", "gene_id_codeml", "Pn_used", "Ps",
               "Dn_A", "Ds_A", "Dn_B", "Ds_B", "Dn_C", "Ds_C", "DoS_A", "DoS_B", "DoS_C",
               "omega_F", "omega_B", "lnL_br", "lnL_m0", "LRT", "LRT_p", "LRT_q", "LRT_negative",
               "t_f_br", "t_o_br", "usable_br", "usable_m0", "poly_ok", "analysable_A",
               "crit_DoS_A_pos", "crit_omega", "crit_LRT", "shortlist", "crit_LRT_BH", "shortlist_BH", "A_gt_B", "A_gt_C",
               "hist_sig_2sp", "hist_sig_BS", "hist_category")
pg <- pg %>% mutate(species = SPECIES)
wt(pg %>% select(all_of(keep_cols)), "01_per_gene_all_tests")
wt(pg %>% filter(shortlist) %>% select(all_of(keep_cols)) %>% arrange(test, LRT_p), "02_new_shortlist")

# -----------------------------------------------------------------------------
# Table: historical category x criteria (format requested by the user)
# -----------------------------------------------------------------------------
cat_tab <- pg %>% filter(hist_category %in% cat_levels) %>%
  mutate(hist_category = factor(hist_category, levels = cat_levels)) %>%
  group_by(species, test, hist_category) %>%
  summarise(N_historical = n(), N_with_A_B = sum(analysable_AB),
            DoS_A_pos = sum(crit_DoS_A_pos & analysable_AB),
            DoS_A_gt_DoS_B = sum(A_gt_B),
            omega_F_gt_omega_B = sum(crit_omega & analysable_AB),
            LRT_significant = sum(crit_LRT & analysable_AB),
            shortlist = sum(shortlist & analysable_AB),
            info_LRT_BH_q05 = sum(crit_LRT_BH & analysable_AB),
            info_shortlist_BH_q05 = sum(shortlist_BH & analysable_AB),
            pct_DoS_A_pos = pct(DoS_A_pos, N_with_A_B), pct_DoS_A_gt_DoS_B = pct(DoS_A_gt_DoS_B, N_with_A_B),
            pct_omega = pct(omega_F_gt_omega_B, N_with_A_B), pct_LRT = pct(LRT_significant, N_with_A_B),
            pct_shortlist = pct(shortlist, N_with_A_B),
            median_DoS_A = median(DoS_A[analysable_AB]), median_DoS_B = median(DoS_B[analysable_AB]),
            median_dDoS_AB = median((DoS_A - DoS_B)[analysable_AB]),
            N_with_A_C = sum(analysable_AC), DoS_A_gt_DoS_C = sum(A_gt_C),
            median_DoS_C = median(DoS_C[analysable_AC]),
            median_dDoS_AC = median((DoS_A - DoS_C)[analysable_AC]),
            .groups = "drop")
wt(cat_tab, "03_historical_categories_criteria")

# -----------------------------------------------------------------------------
# Concordance with the historical branch-specific lists
# -----------------------------------------------------------------------------
h_mkt <- sig_of("BS MKT"); h_imp <- sig_of("BS impMKT")
sl_mkt <- pg$gene_id[pg$test == "MKT" & pg$shortlist]
sl_imp <- pg$gene_id[pg$test == "impMKT" & pg$shortlist]
sr_mkt <- pg$gene_id[pg$test == "MKT" & pg$shortlist_BH]
sr_imp <- pg$gene_id[pg$test == "impMKT" & pg$shortlist_BH]
mk_lists <- function(a, b) list(
  "MKT branch-specific"         = list(h = h_mkt, rec = function(g) g %in% a),
  "impMKT branch-specific"      = list(h = h_imp, rec = function(g) g %in% b),
  "Union MKT / impMKT"          = list(h = union(h_mkt, h_imp), rec = function(g) g %in% union(a, b)),
  "Intersection MKT / impMKT"   = list(h = intersect(h_mkt, h_imp), rec = function(g) g %in% a & g %in% b),
  "MKT only (not impMKT)"       = list(h = setdiff(h_mkt, h_imp), rec = function(g) g %in% a),
  "impMKT only (not MKT)"       = list(h = setdiff(h_imp, h_mkt), rec = function(g) g %in% b))
lists <- mk_lists(sl_mkt, sl_imp); lists_raw <- mk_lists(sr_mkt, sr_imp)
conc <- imap_dfr(lists, function(l, nm) {
  tibble(species = SPECIES, historical_list = nm, N_historical = length(l$h),
         N_shortlist = sum(l$rec(l$h)), pct_recovered = pct(N_shortlist, N_historical),
         info_N_shortlist_BH_q05 = sum(lists_raw[[nm]]$rec(l$h)),
         info_pct_recovered_BH_q05 = pct(info_N_shortlist_BH_q05, N_historical))
})
conc <- bind_rows(conc, tibble(species = SPECIES,
  historical_list = c("New shortlist MKT (all genes)", "New shortlist impMKT (all genes)",
                      "New shortlist union", "New shortlist intersection"),
  N_historical = NA_integer_,
  N_shortlist = c(length(sl_mkt), length(sl_imp), length(union(sl_mkt, sl_imp)), length(intersect(sl_mkt, sl_imp))),
  pct_recovered = NA_real_,
  info_N_shortlist_BH_q05 = c(length(sr_mkt), length(sr_imp), length(union(sr_mkt, sr_imp)), length(intersect(sr_mkt, sr_imp))),
  info_pct_recovered_BH_q05 = NA_real_))
wt(tibble(species = SPECIES, n_usable = sum(cod$usable_br), min_LRT_p = min(cod$LRT_p[cod$usable_br]),
          min_LRT_q = min(cod$LRT_q, na.rm = TRUE), n_q_lt_0.05 = sum(cod$LRT_q < 0.05, na.rm = TRUE),
          n_q_lt_0.10 = sum(cod$LRT_q < 0.10, na.rm = TRUE), n_q_lt_0.20 = sum(cod$LRT_q < 0.20, na.rm = TRUE),
          n_raw_p_lt_0.05 = sum(cod$LRT_p[cod$usable_br] < 0.05),
          n_raw_p_lt_0.05_accelerated = sum(cod$LRT_p[cod$usable_br] < 0.05 & cod$omega_F[cod$usable_br] > cod$omega_B[cod$usable_br]),
          expected_raw_p_lt_0.05_under_H0 = 0.05 * sum(cod$usable_br)),
   "00_LRT_summary")
wt(conc, "04_concordance_historical_lists")

# Manuscript Table 6 shortlist vs new shortlist (user, V14)
strip_id <- function(x) sub("^transcript:", "", x)
t6 <- read_tsv("inputs/manuscript_table6_shortlist.tsv", show_col_types = FALSE) %>% filter(species == SPECIES)
t6_gene <- pg %>% mutate(id = strip_id(gene_id)) %>% filter(id %in% t6$gene_id) %>%
  select(species, test, gene_id, ortholog, analysable_A, DoS_A, DoS_B, omega_F, omega_B, LRT_p, LRT_q,
         crit_DoS_A_pos, crit_omega, crit_LRT, shortlist, A_gt_B, hist_category)
wt(t6_gene, "08_table6_genes_new_criteria")
t6_sum <- map_dfr(c("MKT", "impMKT", "union"), function(tn) {
  g <- if (tn == "union") t6_gene else t6_gene %>% filter(test == tn)
  by_gene <- g %>% group_by(gene_id) %>%
    summarise(analysable = any(analysable_A), dos = any(crit_DoS_A_pos), om = any(crit_omega),
              lrt = any(crit_LRT), sl = any(shortlist), .groups = "drop")
  tibble(species = SPECIES, test = tn, N_table6 = nrow(t6),
         N_found = nrow(by_gene), N_analysable = sum(by_gene$analysable),
         DoS_A_pos = sum(by_gene$dos), omega_F_gt_omega_B = sum(by_gene$om),
         LRT_p_lt_0.05 = sum(by_gene$lrt), new_shortlist = sum(by_gene$sl),
         pct_recovered = pct(sum(by_gene$sl), nrow(t6)))
})
sl_all <- unique(pg$gene_id[pg$shortlist])
t6_sum <- t6_sum %>% mutate(N_new_shortlist_total = c(length(sl_mkt), length(sl_imp), length(sl_all)),
                            N_new_not_in_table6 = c(sum(!strip_id(sl_mkt) %in% t6$gene_id),
                                                    sum(!strip_id(sl_imp) %in% t6$gene_id),
                                                    sum(!strip_id(sl_all) %in% t6$gene_id)))
wt(t6_sum, "08_table6_vs_new_shortlist")

# Individual check of the branch-specific-only genes (user, V12)
ind <- pg %>% filter(hist_category == "branch-specific only") %>%
  select(species, test, gene_id, ortholog, DoS_A, DoS_B, DoS_C, omega_F, omega_B, LRT_p, LRT_q,
         A_gt_B, A_gt_C, crit_DoS_A_pos, crit_omega, crit_LRT, shortlist) %>%
  arrange(test, desc(DoS_A - DoS_B))
wt(ind, "05_individual_branch_specific_only")

# -----------------------------------------------------------------------------
# Paired comparisons A vs B and A vs C (all analysable genes)
# -----------------------------------------------------------------------------
boot_median <- function(x) {
  n <- length(x)
  unname(quantile(vapply(seq_len(N_BOOT), function(r) median(x[sample.int(n, n, TRUE)]), numeric(1)),
                  c(0.025, 0.975)))
}
pair_summary <- function(x, y, test, label) {
  dd <- x - y
  wx <- suppressWarnings(wilcox.test(x, y, paired = TRUE, exact = FALSE, conf.int = TRUE))
  ci <- boot_median(dd)
  tibble(species = SPECIES, test = test, comparison = label, n_genes = length(dd),
         median_first = median(x), median_second = median(y), median_dDoS = median(dd),
         boot_ci_low = ci[1], boot_ci_high = ci[2],
         hodges_lehmann = unname(wx$estimate), hl_ci_low = wx$conf.int[1], hl_ci_high = wx$conf.int[2],
         wilcoxon_V = unname(wx$statistic), wilcoxon_p = wx$p.value,
         n_positive = sum(dd > 0), n_negative = sum(dd < 0), n_zero = sum(dd == 0))
}
pairs <- bind_rows(map(names(TESTS), function(tn) {
  x <- pg %>% filter(test == tn)
  ab <- x %>% filter(analysable_AB); ac <- x %>% filter(analysable_AC)
  bind_rows(pair_summary(ab$DoS_A, ab$DoS_B, tn, "A - B (branch model, focal vs focal + outgroup)"),
            pair_summary(ac$DoS_A, ac$DoS_C, tn, "A - C (focal, branch model vs M0)"))
}))
wt(pairs, "06_paired_comparisons_A_B_A_C")

# Table 3 summary (point 5), per test on analysable genes
t3 <- pg %>% filter(analysable_A) %>% group_by(species, test) %>%
  summarise(n_analysable = n(),
            t_focal_median = median(t_f_br), t_focal_q25 = quantile(t_f_br, 0.25), t_focal_q75 = quantile(t_f_br, 0.75),
            t_path_median = median(t_f_br + t_o_br), t_path_q25 = quantile(t_f_br + t_o_br, 0.25),
            t_path_q75 = quantile(t_f_br + t_o_br, 0.75), .groups = "drop")
wt(t3, "07_table3_branch_lengths_summary")

# -----------------------------------------------------------------------------
# Figures
# -----------------------------------------------------------------------------
PAL <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", yellow = "#eda100")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e0"; MUTED <- "#c9c8c2"
theme_rev <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
        plot.title = element_text(colour = INK, face = "bold", size = 11),
        plot.subtitle = element_text(colour = INK2, size = 8.5),
        strip.text = element_text(colour = INK, face = "bold"),
        legend.title = element_blank(), legend.text = element_text(colour = INK2),
        legend.position = "top", plot.background = element_rect(fill = "white", colour = NA))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGS, paste0("shortlist_", name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIGS, paste0("shortlist_", name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
}
sp_lab <- paste0(if (SPECIES == "urartu") "T. " else "Ae. ", SPECIES)
tests_f <- function(x) factor(x, levels = names(TESTS))

# F1 — shortlist: acceleration vs LRT
f1d <- pg %>% filter(analysable_A, omega_B > 0, omega_F > 0) %>%
  mutate(test = tests_f(test),
         status = case_when(shortlist ~ "shortlist (3 criteria)",
                            crit_omega & crit_LRT ~ "accelerated, LRT p < 0.05, DoS_A <= 0",
                            TRUE ~ "other"),
         status = factor(status, levels = c("other", "accelerated, LRT p < 0.05, DoS_A <= 0",
                                            "shortlist (3 criteria)"))) %>%
  arrange(status)
f1 <- ggplot(f1d, aes(log2(omega_F / omega_B), -log10(LRT_p), colour = status)) +
  geom_hline(yintercept = -log10(P_MAX), colour = INK2, linewidth = 0.3, linetype = "dashed") +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_point(size = 0.9, alpha = 0.7) +
  scale_colour_manual(values = c("other" = MUTED, "accelerated, LRT p < 0.05, DoS_A <= 0" = PAL[["orange"]],
                                 "shortlist (3 criteria)" = PAL[["blue"]]), drop = FALSE) +
  facet_wrap(~ test) +
  labs(title = paste0(sp_lab, " — new shortlist: focal acceleration and branch-model LRT"),
       subtitle = sprintf("Dashed: LRT p = 0.05 (no multiple-testing correction). Shortlist: DoS_A > 0, ω_F > ω_B, p < 0.05 — MKT %d, impMKT %d genes. ω = 0 not shown.",
                          sum(pg$shortlist & pg$test == "MKT"), sum(pg$shortlist & pg$test == "impMKT")),
       x = "log2(ω_F / ω_B)", y = "−log10(LRT p)") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) + theme_rev
save_fig(f1, "fig1_shortlist_acceleration_LRT", 10, 5)

# F2 — concordance with historical lists
f2d <- conc %>% filter(!is.na(N_historical)) %>%
  mutate(historical_list = factor(historical_list, levels = rev(names(lists))))
f2 <- ggplot(f2d, aes(pct_recovered, historical_list)) +
  geom_col(width = 0.6, fill = PAL[["blue"]]) +
  geom_text(aes(label = sprintf("%d / %d (%.0f%%)", N_shortlist, N_historical, pct_recovered)),
            hjust = -0.1, size = 2.8, colour = INK2) +
  scale_x_continuous(limits = c(0, 115), breaks = seq(0, 100, 25)) +
  labs(title = paste0(sp_lab, " — historical branch-specific candidates recovered by the new shortlist"),
       x = "% recovered", y = NULL) +
  theme_rev + theme(panel.grid.major.y = element_blank())
save_fig(f2, "fig2_concordance_historical_lists", 8, 3.5)

# F3 — individual check: branch-specific-only genes, DoS_A vs DoS_B
if (nrow(ind) == 0) {
  note("no historical 'branch-specific only' gene: individual figure skipped")
} else {
f3d <- ind %>% mutate(test = tests_f(test), gene_id = reorder(gene_id, DoS_A - DoS_B))
f3 <- ggplot(f3d) +
  geom_segment(aes(x = DoS_B, xend = DoS_A, y = gene_id, yend = gene_id), colour = MUTED, linewidth = 0.6) +
  geom_point(aes(DoS_B, gene_id, colour = "DoS_B (focal + outgroup)"), size = 1.8) +
  geom_point(aes(DoS_A, gene_id, colour = "DoS_A (focal)"), size = 1.8) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
  scale_colour_manual(values = c("DoS_A (focal)" = PAL[["blue"]], "DoS_B (focal + outgroup)" = PAL[["orange"]])) +
  facet_wrap(~ test, scales = "free_y") +
  labs(title = paste0(sp_lab, " — historical 'branch-specific only' genes: DoS_A vs DoS_B per gene"),
       subtitle = sprintf("DoS_A > DoS_B: MKT %d / %d, impMKT %d / %d genes",
                          sum(ind$A_gt_B[ind$test == "MKT"], na.rm = TRUE), sum(ind$test == "MKT"),
                          sum(ind$A_gt_B[ind$test == "impMKT"], na.rm = TRUE), sum(ind$test == "impMKT")),
       x = "DoS", y = NULL) +
  theme_rev + theme(axis.text.y = element_text(size = 5.5))
save_fig(f3, "fig3_branch_specific_only_individual", 10, 7)
}

# F4 — historical categories: DoS A, B, C
f4d <- pg %>% filter(analysable_AB, analysable_AC, hist_category %in% cat_levels) %>%
  select(test, hist_category, DoS_A, DoS_B, DoS_C) %>%
  pivot_longer(c(DoS_A, DoS_B, DoS_C), names_to = "v", values_to = "DoS") %>%
  mutate(v = recode(v, DoS_A = "A — focal (branch model)", DoS_B = "B — focal + outgroup (branch model)",
                    DoS_C = "C — focal (M0)"),
         hist_category = factor(hist_category, levels = cat_levels), test = tests_f(test))
f4 <- ggplot(f4d, aes(hist_category, DoS, fill = v)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.4, width = 0.7, colour = INK2, linewidth = 0.3,
               position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = unname(PAL[c("blue", "orange", "aqua")])) +
  facet_wrap(~ test) +
  labs(title = paste0(sp_lab, " — DoS A, B, C by historical category"),
       subtitle = "Historical categories: submitted analysis (rounded counts, Fisher), reference only",
       x = NULL, y = "DoS") +
  theme_rev + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_fig(f4, "fig4_DoS_ABC_by_historical_category", 11, 5)

# F5 — per-gene branch lengths
f5d <- bl %>% filter(usable_branch_model) %>%
  select(t_focal_branch_model, t_focal_plus_outgroup_branch_model) %>%
  pivot_longer(everything(), names_to = "arm", values_to = "t") %>%
  mutate(arm = recode(arm, t_focal_branch_model = "focal branch",
                      t_focal_plus_outgroup_branch_model = "focal + outgroup")) %>% filter(t > 0)
f5 <- ggplot(f5d, aes(t, fill = arm)) +
  geom_histogram(bins = 60, colour = "white", linewidth = 0.15, position = "identity", alpha = 0.75) +
  scale_x_log10() + scale_fill_manual(values = unname(PAL[c("blue", "orange")])) +
  labs(title = paste0(sp_lab, " — branch length t per gene (branch model)"),
       subtitle = sprintf("%d genes with usable estimates; substitutions per codon; t = 0 not shown on the log scale",
                          sum(bl$usable_branch_model)),
       x = "t (log scale)", y = "Genes") + theme_rev
save_fig(f5, "fig5_branch_length_per_gene", 8, 4)

writeLines(capture.output(sessionInfo()), file.path(OUTDIR, "sessionInfo.txt"))
note("seed = %d, n_boot = %d; outputs in %s", SEED, N_BOOT, OUTDIR)
