# Same Fisher tests with a blocking factor in DESeq2: NIL (Fusarium, ~ nil + condition), tissue (phosphate, ~ tissue + condition)
suppressPackageStartupMessages({library(tidyverse); library(DESeq2)})
EXPR <- "../../../Expression_analysis"
x <- parse(file.path(EXPR, "render_expression.R"))
eval(Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("EXPERIMENTS")), as.list(x))[[1]])
sets <- lapply(c(speltoides="speltoides", mutica="mutica"), function(s) {
  m <- read_tsv(file.path("../pathways_ppi/pathways/mkt", s, "branch_specific_MKT_results.tsv"), show_col_types = FALSE) %>%
    filter(num_pol_NS >= 1, num_pol_S >= 1, Dn_branch_specific >= 1, Ds_branch_specific >= 1, num_pol_NS + num_pol_S >= 5)
  pos <- m$pos_branch_specific_MKT | m$pos_branch_specific_impMKT
  f <- function(i) str_remove(na.omit(unique(i)), "[.][0-9]+$"); list(pos = f(m$aestivum_ortholog[pos]), neu = f(m$aestivum_ortholog[!pos])) })
out <- list()
for (n in c("fusarium", "phosphorus")) {
  e <- EXPERIMENTS[[n]]; k <- read_tsv(file.path(EXPR, e$count_file), show_col_types = FALSE)
  m <- round(as.matrix(k[, -1])); rownames(m) <- k[[1]]
  md <- read_tsv(file.path("ena_metadata", sub("_count.tsv", ".tsv", e$count_file)), show_col_types = FALSE)
  b <- if (n == "fusarium") str_extract(md$sample_title, "NIL[0-9]+") else str_extract(md$experiment_title, "root|shoot")
  b <- b[match(colnames(m), md$run_accession)]; stopifnot(!anyNA(b))
  cd <- data.frame(block = factor(b), condition = relevel(factor(e$sample_conditions), ref = e$control_condition), row.names = colnames(m))
  dds <- DESeq(DESeqDataSetFromMatrix(m, cd, ~ block + condition), quiet = TRUE)
  ct <- if (length(e$contrasts)) e$contrasts else list(phosphorus_starvation_10d = "none")
  for (t in names(ct)) { r <- as.data.frame(results(dds, contrast = c("condition", t, ct[[t]])))
    for (s in names(sets)) for (d in c(1, -1)) { de <- rownames(r)[!is.na(r$padj) & r$padj < .05 & d * r$log2FoldChange > .5]
      p <- intersect(sets[[s]]$pos, rownames(r)); q <- intersect(sets[[s]]$neu, rownames(r)); a <- sum(p %in% de); z <- sum(q %in% de)
      f <- fisher.test(matrix(c(a, length(p) - a, z, length(q) - z), 2, byrow = TRUE))
      out[[length(out) + 1]] <- tibble(experiment = n, condition = t, set = s, direction = ifelse(d > 0, "up", "down"), a, n_pos = length(p), z, n_neu = length(q), OR = f$estimate, p = f$p.value) } } }
o <- bind_rows(out); write_tsv(o, "results/sensitivity_blocking.tsv"); print(as.data.frame(filter(o, p < .1 | grepl("36|48|phos", condition))), digits = 3)
