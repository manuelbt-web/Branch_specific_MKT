# Expression analysis redone with the mktbranch candidates
Run from this folder, in order: `scripts/01_render_expression_mktbranch.R` (published Rmd and experiment list, unchanged),
`02_summarise.R`, `03_sensitivity_blocking.R` (line / tissue added to DESeq2), `04_figures.R`.
`scripts/00_check_sample_labels.py <ena_metadata> <Expression_analysis>`: hard-coded labels vs ENA; PAMP = PRJEB23056 (checked by sample alias).
`published_sets/`: File S7/S8 gene sets, used only as a control. `results/de/*.rds`: DESeq2 results.
