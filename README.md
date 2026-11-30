# Branch-Specific McDonald-Kreitman Test Analysis

**Population genomics of positive selection in wild *Aegilops* and *Triticum* species**

---

## Overview

This repository contains all scripts and analysis pipelines for a **branch-specific McDonald-Kreitman test** (MKT) to detect genes under positive selection in four wild  species:
- *Aegilops speltoides*
- *Aegilops mutica*
- *Aegilops tauschii*
- *Triticum urartu*

The analysis identifies genes evolving under positive selection at the branch leading
to each focal species, using a three-species scheme (focal species / outgroup 1 / outgroup 2:
*Ae. speltoides* / *Ae. mutica* / *Ae. tauschii*; *Ae. mutica* / *Ae. speltoides* / *Ae. tauschii*;
*Ae. tauschii* / *Ae. longissima* / *T. urartu*; *T. urartu* / *T. monococcum* / *Ae. tauschii*).

> **Revised version.** All McDonald–Kreitman tests are now computed with **mktbranch** (https://github.com/manuelbt-web/mktbranch, v0.1.0),
> which counts polymorphism and divergence on the same codons. The branch-specific divergence is
> counted on the focal branch by polarizing each fixed difference with outgroup 2, instead of the
> rounded CODEML estimates of the first submission. The scripts of the first submission that are no
> longer used are in [`archive/`](archive/) (tag `v1-submission` for the original layout). The
> analyses of the revision are described in
> [`polarized_MKT/revision_mktbranch/README.md`](polarized_MKT/revision_mktbranch/README.md).

---

## Context

The McDonald-Kreitman test compares rates of non-synonymous (N) and synonymous (S)
substitutions at the divergence (D) and polymorphism (P) levels. Under strict
neutrality, the ratio D_N/D_S = P_N/P_S. An excess of non-synonymous divergence
(D_N/D_S > P_N/P_S) signals positive selection.

The **branch-specific** extension isolates divergence on a specific phylogenetic
branch using a three-taxon scheme (focal species, outgroup 1, outgroup 2), allowing
gene-by-gene inference of positive selection on branches leading to each wild species.

The **imputed MKT** variant (Murga-Moreno *et al.* 2022) corrects for slightly deleterious mutations that inflate P_N, improving sensitivity.

---

## Repository Structure

```
Branch_specific_MKT/
│
├── BAMs/                              # Step 1 — BAM processing
│   ├── coverage/                      # Sequencing depth and coverage filters
│   └── read2snp/                      # Polymorphism calling (read2snp)
│
├── Orthology/                         # Step 2 — Orthology
│   ├── reciprocal_best_hits.py        # BLAST-based pairwise orthologs
│   ├── orthofinder.sbatch             # OrthoFinder (HOG-based orthogroups)
│   └── reciprocal_blast.sbatch
│
├── MKT_2_species/                     # Step 3a — 2-species alignments
│   ├── step1_add_outgroup/
│   ├── step2_MACSE_trim/
│   └── step3_MACSE_align/
│
├── MKT_3_species/                     # Step 3b — 3-species alignments
│   ├── Alignment_divergence/          # MAFFT alignment → HMMcleaner → PAL2NAL
│   ├── Alignment_polymorphism/        # MACSE alignment for focal species
│   └── EnrichAlignment/               # Codon alignment enrichment + PAML setup
│       ├── orthogroup_table.py        # Build HOG → species gene table
│       ├── MACSE_enrichment.py
│       ├── filter_codon_alignment.py
│       └── filter_codon_alignment/
│           └── divergence/            # PAML codeml (accelerated evolution, branch lengths)
│               ├── codeml_inputs/
│               └── run_codeml/
│
├── polarized_MKT/                     # Step 3c — MKT with mktbranch (revision, MAIN)
│   ├── config/                        # mktbranch runs (A: all 2-species alignments; B: 3-species)
│   ├── scripts/                       # validation of the counting rules (CODEML, MKado, dNdSpiNpiS)
│   └── revision_mktbranch/            # analyses of the revised manuscript (see its README)
│
├── revision_G3/scripts/               # reviewer-response helpers, CODEML M0 re-run (branch length t)
│
├── archive/                           # scripts of the first submission no longer used
│
├── Recombinaison_analysis/            # Step 4 — Recombination landscape
│
├── Expression_analysis/               # Step 5 — Differential expression (DESeq2)
│   ├── render_expression.R            # ← RUN THIS per experiment
│   └── expression_analysis.Rmd
│
├── protein_protein_interactions/      # Step 6 — STRING network analysis
│   ├── render_ppi.R                   # ← RUN THIS
│   └── protein_protein_interactions.Rmd
│
├── 2DNS/                              # Step 7 — Gene set MK test (KEGG pathways)
│   ├── render_2dns.R                  # ← RUN THIS
│   └── 2dns_analysis.Rmd
│
└── Accelerated_Protein_Evolution_analysis/
```

---

## Prerequisites

### System requirements

| Tool | Version | Purpose |
|------|---------|---------|
| R | ≥ 4.2 | Statistical analyses |
| Python | ≥ 3.8 | Pre-processing scripts |
| MACSE | 2.x | Codon-aware alignment |
| MAFFT | ≥ 7 | Multiple sequence alignment |
| mktbranch | 0.1.0 | MKT / impMKT, two-species and branch-specific (https://github.com/manuelbt-web/mktbranch) |
| PAML | 4.x | Branch-specific dN/dS (codeml) |
| HMMcleaner | 1.x | Alignment cleaning |
| read2snp | 2.x | Polymorphism calling from BAMs |
| BLAST+ | ≥ 2.12 | Reciprocal best-hit orthologs |
| OrthoFinder | ≥ 2.5 | Hierarchical orthogroup inference |

### R packages

```r
# CRAN
install.packages(c(
  "tidyverse",    # data manipulation and visualization
  "kableExtra",   # HTML table formatting
  "patchwork",    # figure composition
  "rmarkdown",    # report rendering
  "UpSetR",       # UpSet plots (branch_specific_MKT)
  "DT"            # interactive tables (branch_specific_MKT)
))

# Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")   # differential expression (Expression_analysis)
```

### Python packages

```bash
pip install biopython pandas numpy scipy
```

---

## Workflow Overview

The complete analysis proceeds in the following order:

```
Raw BAMs
    │
    ▼
1. BAMs/           — depth/coverage QC, polymorphism calling (read2snp)
    │
    ▼
2. Orthology/      — compute reciprocal best hits OR OrthoFinder HOGs
    │
    ▼
3. MKT_2_species/ (steps 1–3), MKT_3_species/ — codon alignments;
                     codeml (accelerated protein evolution, branch length t)
    │
    ▼
4. polarized_MKT/  — mktbranch: polymorphism, two-species and branch-specific
                     divergence, MKT / impMKT, candidates
    │
    ├──▶ 5. Recombinaison_analysis/
    └──▶ 6. polarized_MKT/revision_mktbranch/ — expression, pathways (2DNS), PPI,
            GO, InterProScan, PRGdb / PlantASRG BLAST, mating-system comparison,
            supplementary material
```

The published Rmd templates of `Expression_analysis/`, `2DNS/` and
`protein_protein_interactions/` are reused unchanged; only their inputs are rebuilt from
the mktbranch results by the scripts of `polarized_MKT/revision_mktbranch/`.

---

## Quick Start

### Step 1 — Run the MKT

```bash
cd polarized_MKT
pixi install                                         # mktbranch v0.1.0 + packages of the analysis scripts
pixi run mktbranch run config/all_genes_2sp.yaml     # run A: two-species tests on all genes
pixi run mktbranch run config/four_species.yaml      # run B: two-species and branch-specific tests
pixi run python -I scripts/combine_runs.py --a results/all_genes_2sp --b results/four_species --out results/combined
pixi run mktbranch figures config/combined.yaml
```

### Step 2 — Run downstream analyses

See [`polarized_MKT/revision_mktbranch/README.md`](polarized_MKT/revision_mktbranch/README.md):
each script states in its header what it does and from which folder it runs.

---

## Input Data

The pre-processed input files required by each analysis are included in this repository:

| Analysis | Input files |
|----------|-------------|
| `Expression_analysis/` | `*_count.tsv` — RNA-seq count matrices per experiment |
| `2DNS/` | `input_2DNS_*.csv` — Pathway-level PN/PS/DN/DS per species |
| `protein_protein_interactions/` | STRING edge/node CSVs, candidate ID lists |

Raw sequencing data (FASTQ/BAM files) are deposited at:
> **[NCBI/ENA accession — to be added upon publication]**

---

## Output Structure

mktbranch writes one table per species with the per-gene counts and tests
(`polarized_MKT/results/<run>/<species>/`); these tables are deposited on Zenodo as
Files S7–S14. Results are not versioned (see `.gitignore`).

---

## Reproducibility

All R analyses set a fixed random seed (`seed = 123` by default) and report the
full session information (`sessionInfo()`) at the end of each HTML report.

The `data/` directory for large raw files is excluded from version control
(see `.gitignore`). Input summary statistics and processed pathway tables
are versioned directly in the repository.

### Built-in data-quality safeguards

The `MKT_3_species/` pipeline includes automated checks so that a single
malformed gene or file cannot silently corrupt the final result table:

- **All-gap codon masking** — `branch_table.sh` automatically replaces any
  codon column that is 100% gaps with `NNN` before handing alignments to
  `codeml_setup` (disable with `--no-mask-allgap-codons` if not needed).
- **Orthogroup table contamination check** — `orthogroup_table.py` drops any
  "species" column derived from a contaminated/mis-split FASTA header (i.e.
  one present in fewer than 1% of input files) and reports what it dropped,
  instead of silently adding a bogus one-off column.

---


## License

This code is released under the **MIT License**. See [LICENSE](LICENSE) for details.

---

## Contact

Manuel Barrientos Tecun
manuel.barrientos@inrae.fr

