#!/usr/bin/env Rscript
# =============================================================================
# check_B_vs_C.R — is branch-model (focal + outgroup) divergence equal to the
# M0 focal-branch divergence? (user hypothesis, README V11, re-evaluation)
# USAGE (from revision_G3/): Rscript scripts/analysis/check_B_vs_C.R <species>
# OUTPUT outputs/reevaluation_A_vs_B/<species>/tables/00_check_B_vs_C.tsv
# =============================================================================
args <- commandArgs(trailingOnly = TRUE); SPECIES <- args[1]
cfg <- readr::read_tsv("inputs/species_config.tsv", show_col_types = FALSE)
cfg <- cfg[cfg$species == SPECIES, ]
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr)})
br <- read_tsv(paste0("outputs/codeml/", SPECIES, "/03_parsed/branch_branches_results.tsv"), show_col_types = FALSE)
m0 <- read_tsv(paste0("outputs/codeml/", SPECIES, "/03_parsed/m0_branches_results.tsv"), show_col_types = FALSE)
w <- function(d, tag) d %>% select(gene_id, species_branch, t, NdN, SdS, dNdS) %>%
  pivot_wider(names_from = species_branch, values_from = c(t, NdN, SdS, dNdS), names_glue = paste0("{.value}_{species_branch}_", tag))
x <- inner_join(w(br, "br"), w(m0, "m0"), by = "gene_id")
F <- cfg$focal_clean; O <- cfg$outgroup_clean; T3 <- gsub("_", "", cfg$third_header)
g <- function(q, sp, tag) x[[paste0(q, "_", sp, "_", tag)]]
cmp <- function(lab, a, b) {
  ok <- !is.na(a) & !is.na(b)
  tibble(comparison = lab, n = sum(ok), identical = sum(abs(a[ok]-b[ok]) < 1e-9),
         within_0.1 = sum(abs(a[ok]-b[ok]) <= 0.1 + 1e-9),
         median_diff = median(a[ok]-b[ok]), median_abs_diff = median(abs(a[ok]-b[ok])),
         sum_a = sum(a[ok]), sum_b = sum(b[ok]), spearman = cor(a[ok], b[ok], method = "spearman"))
}
res <- bind_rows(
  cmp("NdN: branch(focal+out) vs M0(focal)  [user hypothesis]", g("NdN",F,"br")+g("NdN",O,"br"), g("NdN",F,"m0")),
  cmp("SdS: branch(focal+out) vs M0(focal)  [user hypothesis]", g("SdS",F,"br")+g("SdS",O,"br"), g("SdS",F,"m0")),
  cmp("NdN: branch(focal+out) vs M0(focal+out)", g("NdN",F,"br")+g("NdN",O,"br"), g("NdN",F,"m0")+g("NdN",O,"m0")),
  cmp("SdS: branch(focal+out) vs M0(focal+out)", g("SdS",F,"br")+g("SdS",O,"br"), g("SdS",F,"m0")+g("SdS",O,"m0")),
  cmp("NdN: branch(all 3) vs M0(all 3)", g("NdN",F,"br")+g("NdN",O,"br")+g("NdN",T3,"br"), g("NdN",F,"m0")+g("NdN",O,"m0")+g("NdN",T3,"m0")),
  cmp("SdS: branch(all 3) vs M0(all 3)", g("SdS",F,"br")+g("SdS",O,"br")+g("SdS",T3,"br"), g("SdS",F,"m0")+g("SdS",O,"m0")+g("SdS",T3,"m0")),
  cmp("t: branch(focal) vs M0(focal)", g("t",F,"br"), g("t",F,"m0")),
  cmp("t: branch(focal+out) vs M0(focal)", g("t",F,"br")+g("t",O,"br"), g("t",F,"m0")),
  cmp("fN=NdN/(NdN+SdS): branch(focal+out) [B] vs M0(focal) [C]",
      (g("NdN",F,"br")+g("NdN",O,"br"))/(g("NdN",F,"br")+g("NdN",O,"br")+g("SdS",F,"br")+g("SdS",O,"br")),
      g("NdN",F,"m0")/(g("NdN",F,"m0")+g("SdS",F,"m0"))),
  cmp("fN: M0(focal) vs M0(focal+out)",
      g("NdN",F,"m0")/(g("NdN",F,"m0")+g("SdS",F,"m0")),
      (g("NdN",F,"m0")+g("NdN",O,"m0"))/(g("NdN",F,"m0")+g("NdN",O,"m0")+g("SdS",F,"m0")+g("SdS",O,"m0"))))
options(width = 250); print(as.data.frame(res %>% mutate(across(where(is.numeric), ~ round(.x, 4)))))
out <- file.path("outputs/reevaluation_A_vs_B", SPECIES, "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_tsv(res %>% mutate(species = SPECIES, .before = 1), file.path(out, "00_check_B_vs_C.tsv"))
