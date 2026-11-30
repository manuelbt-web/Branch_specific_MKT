# load_mktbranch_point2.R — replaces load_sp() and EST of point2_stratified_alpha.R by the mktbranch
# results. As in points 2-3: no divergence filter, all genes with P_S + D_S > 0 (and PnNeutral defined
# for impMKT). Two-species estimates: run A (all genes); branch-specific estimates: run B, integer
# substitution counts on the focal branch (option D). There is no "B" (focal + outgroup) codeml
# estimate: its counterpart is the two-species test.
source(file.path(Sys.getenv("MKB_R", "../polarized_MKT/revision_mktbranch/R"), "load_mktbranch_common.R"))
EST <- c("Two-species MKT", "Two-species impMKT", "BS MKT (focal branch)", "BS impMKT (focal branch)")
load_sp <- function(sp) {
  gl <- list(A = mkb_genes(sp, "A"), B = mkb_genes(sp, "B"))
  purrr::pmap_dfr(dplyr::mutate(MKB_TESTS, estimate = EST), function(key, mk, run, pn, dn, ds, tcol, estimate) {
    gl[[run]] %>% dplyr::transmute(Pn = .data[[pn]], Ps, Dn = .data[[dn]], Ds = .data[[ds]], t = .data[[tcol]],
                                   estimate = estimate)
  }) %>%
    dplyr::filter(!is.na(Pn), !is.na(Ps), !is.na(Dn), !is.na(Ds), Ps + Ds > 0) %>%
    dplyr::mutate(species = sp, info_P = Pn + Ps, info_D = Dn + Ds, info_T = t)
}
