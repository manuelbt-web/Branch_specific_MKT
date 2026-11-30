#!/usr/bin/env Rscript
# point4_alpha_n_breakdown.R — why n_alpha_revised_A/B (table_point4_genes_gained_for_alpha.tsv)
# differ from n_with_data (2026-11-15, read only). Re-uses the loading block of
# revision_analyses.R (lines 118-165) unchanged, for the four species.
# Causes decomposed: Ps + Ds = 0 (alpha_TG weight w = Ps + Ds is 0: the gene has no term),
# CODEML branch model not usable, M0 not usable, HOG join, genes with new CODEML
# divergence but no submitted divergence.
# USAGE (from revision_G3/): Rscript scripts/analysis/point4_alpha_n_breakdown.R
# OUTPUT outputs/reviewer_response/point4_divergence_filters/table_point4_alpha_n_breakdown.tsv
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(purrr)})
SUPP <- "../../supplemental_pdf/supplemental_files"
src <- readLines("scripts/analysis/revision_analyses.R")
load_block <- src[118:165]          # identical loading code (bs_hist, two, cod, dat)
note <- function(...) invisible(NULL)
out <- map_dfr(c("speltoides","mutica","tauschii","urartu"), function(SPECIES) {
  cfg <- read_tsv("inputs/species_config.tsv", show_col_types = FALSE) %>% filter(species == SPECIES)
  FOCAL <- cfg$focal_clean; OUTG <- cfg$outgroup_clean
  PARSED <- file.path("outputs/codeml", SPECIES, "03_parsed")
  env <- environment(); eval(parse(text = load_block), envir = env)
  has4 <- function(a,b,c,d) !is.na(a)&!is.na(b)&!is.na(c)&!is.na(d)
  r2 <- function(Pn, lab) { h <- has4(Pn, two$Ps, two$Dn, two$Ds)
    tibble(test = lab, n_with_data = sum(h), dropped_PsDs0 = sum(h & two$Ps + two$Ds == 0),
           n_alpha = sum(h & two$Ps + two$Ds > 0)) }
  rb <- function(pcol, lab) {
    h <- has4(bs_hist[[pcol]], bs_hist$Ps, bs_hist$Dn_hist, bs_hist$Ds_hist)
    hh <- bs_hist[h, ]
    inc <- hh$ortholog %in% cod$ortholog
    d <- dat %>% filter(!is.na(.data[[pcol]]), !is.na(Ps))
    ub <- d %>% filter(usable_br); ua <- d %>% filter(usable_all)
    tibble(test = lab, n_with_data = sum(h),
      hist_with_data_HOG_not_in_new_codeml = sum(!inc),
      joined_rows = nrow(d), dup_rows_from_HOG_join = nrow(d) - n_distinct(d$gene_id_S),
      not_usable_branch = sum(!d$usable_br), usable_branch_but_M0_not_usable = sum(d$usable_br & !d$usable_m0),
      dropped_A_PsSdS0 = sum(ua$Ps + ua$SdS_f_br == 0), dropped_B_PsSdS0 = sum(ua$Ps + ua$SdS_f_br + ua$SdS_o_br == 0),
      n_alpha_A = sum(ua$Ps + ua$SdS_f_br > 0), n_alpha_B = sum(ua$Ps + ua$SdS_f_br + ua$SdS_o_br > 0),
      n_alpha_A_if_branch_only = sum(ub$Ps + ub$SdS_f_br > 0),
      genes_in_new_alpha_not_in_hist_with_data = sum(!(ua$gene_id_S %in% hh$gene_id_S)))
  }
  bind_rows(r2(two$Pn, "2sp MKT"), r2(two$PnN, "2sp impMKT"), rb("Pn", "BS MKT"), rb("PnN", "BS impMKT")) %>% mutate(species = SPECIES, .before = 1)
})
write_tsv(out, "outputs/reviewer_response/point4_divergence_filters/table_point4_alpha_n_breakdown.tsv", na = "")
print(as.data.frame(out), width = 300)
