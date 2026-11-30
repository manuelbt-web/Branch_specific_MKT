# load_mktbranch_common.R — per-gene mktbranch results for the reviewer-response analyses
# Sourced AFTER revision_G3/scripts/analysis/matching_helpers.R (needs load_t, MATING, LEVEL).
# Run from revision_G3/ (the original scripts use paths relative to that folder).
#
# Two mktbranch runs:
#   run A (results/all_genes_2sp)  : two-species tests on ALL genes (MACSE Trim_non_homologous
#                                    alignments, outgroup 1 only)          -> 2sp MKT, 2sp impMKT
#   run B (results/four_species)   : three-species alignments (Zenodo)   -> BS MKT, BS impMKT
#   2sp : Dn_2sp / Ds_2sp (focal vs outgroup 1, dNdSpiNpiS rules, corrected)
#   BS  : Dn_BS / Ds_BS (option D, substitutions on the focal branch)
#   Pn  : Pn (MKT) or PnNeutral (impMKT, folded SFS); Ps
# Branch length t (stratification / regression covariate only): CODEML branch model, unchanged
#   (load_t): t_path (focal + outgroup) for 2sp tests, t_focal for BS tests; available only for the
#   genes of the CODEML (three-species) run.
MKB_RESULTS_A <- Sys.getenv("MKB_RESULTS_A", "../polarized_MKT/results/all_genes_2sp")
MKB_RESULTS_B <- Sys.getenv("MKB_RESULTS_B", "../polarized_MKT/results/four_species")
MKB_TESTS <- tibble::tibble(
  key = c("2sp MKT", "2sp impMKT", "BS old MKT", "BS old impMKT"),  # keys used by the original scripts
  mk  = c("MKT_2sp", "impMKT_2sp", "MKT_BS", "impMKT_BS"),           # mktbranch test names
  run = c("A", "A", "B", "B"),
  pn  = c("Pn", "PnNeutral", "Pn", "PnNeutral"),
  dn  = c("Dn_2sp", "Dn_2sp", "Dn_BS", "Dn_BS"),
  ds  = c("Ds_2sp", "Ds_2sp", "Ds_BS", "Ds_BS"),
  tcol = c("t_path", "t_path", "t_focal", "t_focal"))
as_flag <- function(x) as.character(x) %in% c("True", "TRUE", "true")
mkb_genes <- function(sp, run = "B") {
  dir <- if (run == "A") MKB_RESULTS_A else MKB_RESULTS_B
  readr::read_tsv(file.path(dir, paste0("genes_", sp, ".tsv")), show_col_types = FALSE,
                  guess_max = 1e5, col_types = readr::cols(.default = "c")) %>%
    dplyr::filter(status == "OK") %>%
    dplyr::mutate(dplyr::across(-c(gene_id, file, status, dplyr::starts_with("tested_"), dplyr::starts_with("candidate_")),
                                ~ suppressWarnings(as.numeric(.x)))) %>%
    dplyr::left_join(load_t(sp), by = "gene_id")
}
