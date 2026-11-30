# revision_G3/scripts — reviewer-response analyses and CODEML M0 re-run

| Folder | Content |
|---|---|
| `analysis/` | reviewer-response analyses written on the first-submission results; `matching_helpers.R`, `point7_data.R` and `point7_firth.R` are also sourced by `polarized_MKT/revision_mktbranch/R` (mktbranch versions) |
| `codeml/` | CODEML pipeline (VESPA gene tree → branch table with all-gap codons masked → `codeml_setup` → control files → SLURM array → parsing), used to re-run the one-ratio model M0 and get the focal branch length *t*; `local_run/` holds one-gene wrappers without SLURM |
| `pipeline/` | `run_codeml_species.sh` (CODEML steps for one species, in the container of `../environment/Dockerfile`), `run_analyses_species.sh` |
| `tests/` | unit checks |

Inputs: `../inputs/species_config.tsv` (focal species and outgroups) and `../inputs/species_trees/`; the
alignments are the Zenodo archives `alignments_branch_specific_<species>.tar.gz` (see `../inputs/README.md`).
Scripts run from `revision_G3/`.

M0 control file: `seqtype = 1, cleandata = 1, model = 0, NSsites = 0, CodonFreq = 7, omega = 0.5` (PAML 4.10.7).
