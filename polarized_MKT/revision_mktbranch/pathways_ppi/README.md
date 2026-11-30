# Pathway (2DNS) and PPI analyses redone with mktbranch

The published Rmd templates are used **unchanged**
(`Scripts/2DNS/2dns_analysis.Rmd`, `Scripts/protein_protein_interactions/protein_protein_interactions.Rmd`);
only their inputs are rebuilt from the mktbranch results (`results/four_species`, run B, branch-specific tests).

| Step | Script | Output |
|---|---|---|
| Downloads (2026-11-23) | see below | `downloads/` |
| Pathway inputs | `scripts/01_build_pathway_inputs.py <ARTICLE_DIR> all pathways` | `pathways/` (+ `annotation_report.tsv`) |
| STRING inputs | `scripts/02_string_ppi_inputs.py <ARTICLE_DIR> ppi` | `ppi/` (+ `string_inputs_summary.tsv`, raw API answers in `ppi/string_raw/`) |
| Rmd runs | `Rscript scripts/03_render_mktbranch.R both` (from this folder) | `results/2dns/`, `results/ppi/` |
| Checks | `scripts/04_count_fisher_sig.py`, `scripts/05_summarise.py results` | console |

## Downloads (public bulk files, no identifier sent except STRING)
- KEGG REST: `link/pathway/{taes,tua}`, `list/pathway/{taes,tua}`, `info/{taes,tua}`
- Plant Reactome (current release): `Ensembl2PlantReactome_All_Levels.txt` (and the lowest-level file, for comparison)
- Ensembl Plants BioMart (release jun2026): T. aestivum and T. urartu transcript → NCBI GeneID; T. aestivum transcript → UniProt
- STRING **v12.0** API (`version-12-0.string-db.org`): T. aestivum UniProt accessions → STRING ids, network among
  the gene universe (score ≥ 0.4, the Rmd keeps ≥ 0.7), PPI enrichment and functional enrichment of the candidates.

## Rules
- **Annotation** (reproduces the published one: 98 % of the published gene–pathway memberships recovered with
  Reactome at all levels, 78 % with the lowest level only): KEGG via the T. aestivum ortholog (speltoides, mutica,
  tauschii) or the own gene (urartu); Plant Reactome all levels; pathway = union of KEGG and Reactome genes with
  the same name; pathways with ≥ 8 genes.
- **Counts per gene** (branch-specific impMKT): PN = PnNeutral, PS = Ps, DN = Dn_BS, DS = Ds_BS,
  length = 3 × codons used. Genes with an undefined PnNeutral (no synonymous polymorphism above 15 %) are left out,
  as in the published tables.
- **Candidates**: DoS > 0 and raw Fisher p < 0.05, branch-specific MKT or impMKT (mktbranch).
- **PPI universe**: genes tested by the branch-specific MKT or impMKT with a T. aestivum ortholog in STRING
  (mapping identical to the published one for all 1120 / 733 genes in common). 1000 permutations.
