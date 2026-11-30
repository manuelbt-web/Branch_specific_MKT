# load_mktbranch_point7.R — replaces load_sp() of the point 7 scripts by the mktbranch results.
# Same output columns as revision_G3 point7 load_sp(): genes TESTED by each test (Pn, Ps, Dn, Ds >= 1,
# Pn + Ps >= 5), candidate = DoS > 0 and raw Fisher p < LEVEL. 2sp tests: run A (all genes);
# BS tests: run B (three-species alignments).
source(file.path(Sys.getenv("MKB_R", "../polarized_MKT/revision_mktbranch/R"), "load_mktbranch_common.R"))
load_sp <- function(sp) {
  gl <- list(A = mkb_genes(sp, "A"), B = mkb_genes(sp, "B"))
  purrr::pmap_dfr(MKB_TESTS, function(key, mk, run, pn, dn, ds, tcol) {
    g <- gl[[run]]
    g[as_flag(g[[paste0("tested_", mk)]]), ] %>%
      dplyr::transmute(gene_id, test = key, Pn = .data[[pn]], Ps, Dn = .data[[dn]], Ds = .data[[ds]],
                       DoS = .data[[paste0("DoS_", mk)]], pval = .data[[paste0("p_", mk)]], t = .data[[tcol]])
  }) %>%
    dplyr::mutate(species = sp, group = MATING[sp], candidate = DoS > 0 & pval < LEVEL,
                  info_P = Pn + Ps, info_D = Dn + Ds, info_T = t)
}
