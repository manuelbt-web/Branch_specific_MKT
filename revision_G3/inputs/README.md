# inputs/

| Path | Content | Origin | Versioned |
|---|---|---|---|
| `alignments_branch_specific/<species>/` | enriched codon alignments (`*_NT_filtered.fasta`): focal-species haplotypes + 3 divergence sequences | extracted from `article/supplemental_pdf/supplemental_files/dataset/alignments_branch_specific/alignments_branch_specific_<species>.tar.gz` (archives unchanged) | no (`.gitignore`) |
| `species_trees/<species>.nwk` | 3-taxon species tree, focal species first, names as in the alignment headers | written for the revision (user, V8) | yes |
| `species_config.tsv` | per species: focal / two-species outgroup / third species (header and cleaned names), tree, alignments | written for the revision | yes |

Counts (2026-11-03): speltoides 3,560; mutica 3,418; tauschii 2,150;
urartu 2,492 alignments. The user states that these files are the reference
(manuscript Table 3 numbers differ by mistake). Every speltoides and mutica
alignment has exactly one sequence of each of the 3 species of its triplet
(header count check).

Header names: `Aegilops_speltoides`, `Aegilops_mutica`, `Aegilops_tauschii`,
`Aegilops_longissima`, `Triticum_urartu`, `Triticum_monococcum`.
`branch_table.sh` removes the text after `|` and the underscores, giving the
names used by codeml (`Aegilopsspeltoides`, …).

Re-extract:

    tar --force-local -xzf <archive> -C inputs/alignments_branch_specific/<species>
