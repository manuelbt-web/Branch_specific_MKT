# archive/ — scripts of the first submission no longer used

These scripts produced the McDonald–Kreitman tests of the first submission (tag `v1-submission`).
They are kept for traceability only; the revised analyses do not use them.

| Folder | Former role | Replaced by |
|---|---|---|
| `MKT_2_species/step4_prep_dNdS`, `step5_run_dNdSpNpS` | two-species divergence (Dn, Ds) with dNdSpiNpiS | `mktbranch` (two-species divergence counted on the same codons as polymorphism) |
| `MKT_2_species/step6_polymorphism` | polymorphism (Pn, Ps) and SFS for the impMKT | `mktbranch` |
| `MKT_2_species/step7_MKT` | two-species MKT / impMKT (Rmd) | `mktbranch` (`tested_*`, `p_*`, `candidate_*` columns) |
| `MKT_3_species/divergence_two_species` | dNdSpiNpiS on the three-species alignments | `mktbranch` |
| `MKT_3_species/polymorphism` | polymorphism on the three-species alignments | `mktbranch` |
| `MKT_3_species/branch_specific_MKT` | branch-specific MKT with CODEML divergence rounded to integers (round(dN·N), round(dS·S)) | `mktbranch`: substitutions counted on the focal branch by polarizing each fixed difference with outgroup 2 |
| `test/speltoides` | example run of the former pipeline on *Ae. speltoides* | — |

The alignments (MKT_2_species steps 1–3, `MKT_3_species/Alignment_*`, `EnrichAlignment`) and the CODEML
scripts (`MKT_3_species/EnrichAlignment/filter_codon_alignment/divergence`, still used for accelerated protein
evolution and branch lengths) are unchanged and stay in place.

To get the files at their original location: `git checkout v1-submission`.
