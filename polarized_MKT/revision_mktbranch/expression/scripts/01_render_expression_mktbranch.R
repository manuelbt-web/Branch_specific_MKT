#!/usr/bin/env Rscript
# Expression analysis redone with the mktbranch candidates. The published template
# (Scripts/Expression_analysis/expression_analysis.Rmd) and the EXPERIMENTS list of render_expression.R are used
# unchanged; only the MKT inputs differ. Sets: mktbranch (speltoides, mutica) + the published File S7/S8 gene
# sets, run on the same DESeq2 fits to check that the pipeline reproduces the published figures.
# USAGE (from revision_mktbranch/expression): Rscript scripts/01_render_expression_mktbranch.R
ROOT <- normalizePath("."); ART <- normalizePath("../../../.."); EXPR <- file.path(ART, "Scripts/Expression_analysis")
suppressPackageStartupMessages(library(tidyverse))
for (s in c("speltoides", "mutica")) {   # published gene sets in the layout read by the Rmd
  f <- list.files(file.path(ART, "supplemental_pdf/supplemental_files/04_branch_specific_MKT_stats"), paste0("_", s, "[.]csv$"), full.names = TRUE)
  f <- f[grepl("File_S[78]_", f)]
  d <- read_csv(f, show_col_types = FALSE, na = c("", "NA"))
  g <- function(p, dos) !is.na(p) & p < 0.05 & dos > 0
  d$pos_branch_specific_MKT <- d$branch_specific_MKT == "ANALYZABLE" & g(d$branch_specific_MKT_pvalue, d$DoS_branch_specific_MKT)
  d$pos_branch_specific_impMKT <- d$branch_specific_impMKT == "ANALYZABLE" & g(d$branch_specific_impMKT_pvalue, d$DoS_branch_specific_impMKT)
  o <- file.path(ROOT, "published_sets", s); dir.create(o, recursive = TRUE, showWarnings = FALSE)
  write_tsv(d, file.path(o, "branch_specific_MKT_results.tsv"))
  cat(s, "published candidates:", sum(d$pos_branch_specific_MKT | d$pos_branch_specific_impMKT), "\n")
}
dirs <- list(speltoides = file.path(ROOT, "../pathways_ppi/pathways/mkt/speltoides"), mutica = file.path(ROOT, "../pathways_ppi/pathways/mkt/mutica"),
             published_speltoides = file.path(ROOT, "published_sets/speltoides"), published_mutica = file.path(ROOT, "published_sets/mutica"))
x <- parse(file.path(EXPR, "render_expression.R"))   # only the EXPERIMENTS definition is evaluated
eval(Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("EXPERIMENTS")), as.list(x))[[1]])
dir.create("results/de", recursive = TRUE, showWarnings = FALSE)
for (n in c("cold", "heat", "phosphorus", "powdery", "septoria", "pamp", "fusarium")) {
  e <- EXPERIMENTS[[n]]; env <- new.env(parent = globalenv()); message("== ", e$name, " ", Sys.time())
  if (file.exists(file.path("results/de", paste0(e$name, ".rds")))) next
  rmarkdown::render(file.path(EXPR, "expression_analysis.Rmd"), output_file = file.path(ROOT, "results", paste0(e$name, ".html")),
    intermediates_dir = tempdir(), knit_root_dir = ROOT, quiet = TRUE,
    params = list(experiment_name = e$name, count_file = file.path(EXPR, e$count_file), control_condition = e$control_condition,
      sample_conditions = e$sample_conditions, contrasts = e$contrasts, species_output_dirs = dirs, candidate_type = "bs_any",
      lfc_threshold = 0.5, padj_threshold = 0.05, output_dir = file.path(ROOT, "results", e$name)), envir = env)
  saveRDS(env$all_results, file.path("results/de", paste0(e$name, ".rds"))); rm(env); gc()
}
writeLines(capture.output({library(DESeq2); sessionInfo()}), "results/sessionInfo.txt"); message("DONE ", Sys.time())
