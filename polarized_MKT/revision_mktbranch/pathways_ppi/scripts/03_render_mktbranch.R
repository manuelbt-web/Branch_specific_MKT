#!/usr/bin/env Rscript
# Re-run the published pathway (2DNS) and PPI analyses on the mktbranch inputs built by
# 01_build_pathway_inputs.py and 02_string_ppi_inputs.py. The original Rmd templates
# (Scripts/2DNS/2dns_analysis.Rmd, Scripts/protein_protein_interactions/protein_protein_interactions.Rmd)
# are used unchanged; only the inputs and the output directory differ. Parameters are those of the
# launchers render_2dns.R and render_ppi.R, except N_PERMUTATIONS = 1000 for the PPI (manuscript value).
# USAGE (from pathways_ppi/): Rscript scripts/03_render_mktbranch.R [2dns|ppi|both]
args <- commandArgs(trailingOnly = TRUE); what <- if (length(args)) args[1] else "both"
ROOT <- normalizePath(".")
SCRIPTS <- normalizePath(file.path(ROOT, "../../.."))           # article/Scripts
SP <- c(speltoides = "Ae. speltoides", mutica = "Ae. mutica", tauschii = "Ae. tauschii", urartu = "T. urartu")

if (what %in% c("2dns", "both")) {
  P <- file.path(ROOT, "pathways")
  cfg <- lapply(names(SP), function(s) list(
    label = SP[[s]], input_file = file.path(P, paste0("input_2DNS_", s, ".csv")),
    output_dir = file.path(P, "mkt", s), gene_level_file = file.path(P, paste0("genes_stats_", s, "_pathways.csv"))))
  names(cfg) <- names(SP)
  out <- file.path(ROOT, "results", "2dns"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  rmarkdown::render(file.path(SCRIPTS, "2DNS", "2dns_analysis.Rmd"), output_file = file.path(out, "2dns_analysis.html"),
    intermediates_dir = tempdir(), knit_root_dir = out,
    params = list(experiment_name = "Gene Set MK Analysis (2DNS) - mktbranch counts", species_configs = cfg,
                  min_genes = 8L, n_permutations = 1000L, length_strata_n = 5L, fisher_p_threshold = 0.05,
                  fdr_q_threshold = 0.05, perm_p_threshold = 0.05, seed = 123L, candidate_type = "bs_any",
                  output_dir = out),
    envir = new.env(parent = globalenv()))
}
if (what %in% c("ppi", "both")) {
  Q <- file.path(ROOT, "ppi")
  cfg <- lapply(c("speltoides", "mutica"), function(s) list(
    label = SP[[s]], output_dir = file.path(ROOT, "pathways", "mkt", s),
    candidate_ids_file = file.path(Q, paste0("string_id_", s, "_bs_candidates.txt")),
    network_edge_file = file.path(Q, paste0("STRING_network_", s, "_edge.csv")),
    network_node_file = file.path(Q, paste0("STRING_network_", s, "_node.csv"))))
  names(cfg) <- c("Aegilopsspeltoides", "Aegilopsmutica")
  out <- file.path(ROOT, "results", "ppi"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  rmarkdown::render(file.path(SCRIPTS, "protein_protein_interactions", "protein_protein_interactions.Rmd"),
    output_file = file.path(out, "ppi_analysis.html"), intermediates_dir = tempdir(), knit_root_dir = out,
    params = list(experiment_name = "Positive Selection Candidates - mktbranch", species_configs = cfg,
                  score_threshold = 0.7, n_permutations = 1000L, rewire_multiplier = 10, seed = 123,
                  output_dir = out),
    envir = new.env(parent = globalenv()))
}
writeLines(capture.output(sessionInfo()), file.path(ROOT, "results", paste0("sessionInfo_", what, ".txt")))
