# point7_data.R — per-gene loader shared by the point 7 v2 scripts (2026-11-15)
# Same definitions as point7_pooled_555.R::load_sp (Files S7–S14, ANALYZABLE genes,
# CODEML t from shortlist_S_per_gene_branch_lengths.tsv). Requires matching_helpers.R.
supp_file <- function(dir, sp, ext) {
  f <- list.files(file.path(SUPP, dir), paste0("_", sp, "[.]", ext, "$"), full.names = TRUE)
  stopifnot(length(f) == 1); f
}
load_sp <- function(sp) {
  tt  <- load_t(sp)
  two <- read_tsv(supp_file("05_two_species_MKT_stats", sp, "tsv"), show_col_types = FALSE, guess_max = 1e5) %>% left_join(tt, by = "gene_id")
  old <- read_csv(supp_file("04_branch_specific_MKT_stats", sp, "csv"), show_col_types = FALSE, guess_max = 1e5) %>% left_join(tt, by = "gene_id")
  bind_rows(
    two %>% filter(Standard_MKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "2sp MKT", Pn = num_pol_NS, Ps = num_pol_S, Dn = Dn_counts, Ds = Ds_counts,
                DoS = DoS_MKT_standard, pval = standard_MKT_pvalue, t = t_path),
    two %>% filter(standard_impMKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "2sp impMKT", Pn = PnNeutral, Ps = num_pol_S, Dn = Dn_counts, Ds = Ds_counts,
                DoS = DoS_impMKT_standard, pval = standard_impMKT_pvalue, t = t_path),
    old %>% filter(branch_specific_MKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "BS old MKT", Pn = num_pol_NS, Ps = num_pol_S, Dn = Dn_branch_specific, Ds = Ds_branch_specific,
                DoS = DoS_branch_specific_MKT, pval = branch_specific_MKT_pvalue, t = t_focal),
    old %>% filter(branch_specific_impMKT == "ANALYZABLE") %>%
      transmute(gene_id, test = "BS old impMKT", Pn = PnNeutral, Ps = num_pol_S, Dn = Dn_branch_specific, Ds = Ds_branch_specific,
                DoS = DoS_branch_specific_impMKT, pval = branch_specific_impMKT_pvalue, t = t_focal)) %>%
    mutate(species = sp, group = MATING[sp], candidate = DoS > 0 & pval < LEVEL,
           info_P = Pn + Ps, info_D = Dn + Ds, info_T = t)
}
# strata of the pooled genes (same cut() call as point7_stratified_v2.R::stratify)
add_strata <- function(d, q, vars) {
  brk <- lapply(setNames(vars, vars), function(v) unique(quantile(d[[v]], seq(0, 1, length.out = q + 1))))
  d$stratum <- do.call(paste, c(lapply(vars, function(v) cut(d[[v]], brk[[v]], include.lowest = TRUE, labels = FALSE)), sep = "_"))
  ok <- d %>% group_by(stratum) %>% summarise(ok = any(group == "selfing") & any(group == "outcrossing"), .groups = "drop")
  d %>% mutate(common = stratum %in% ok$stratum[ok$ok])
}
