"""Build article/supplemental_pdf/supplemental_files_reviewed/ (Zenodo deposit, revised version) from the mktbranch results.
Alignments are unchanged and are not copied (see README). Old files are read only (orthologs), never modified.
Run from polarized_MKT:  pixi run python -I revision_mktbranch/supplementary/scripts/03_build_supplemental_files.py"""
import csv, re, collections
from pathlib import Path

PM = Path(".")                                          # polarized_MKT
REV = PM / "revision_mktbranch"
OLD = PM / "../../supplemental_pdf/supplemental_files"
OUT = PM / "../../supplemental_pdf/supplemental_files_reviewed"
SP = ["speltoides", "mutica", "tauschii", "urartu"]
LAB = {"speltoides": "Ae. speltoides", "mutica": "Ae. mutica", "tauschii": "Ae. tauschii", "urartu": "T. urartu"}
OLD7 = {"speltoides": "File_S7_branch_specific_MKT_stats_speltoides.csv", "mutica": "File_S8_branch_specific_MKT_stats_mutica.csv",
        "tauschii": "File_S9_branch_specific_MKT_stats_tauschii.csv", "urartu": "File_S10_branch_specific_MKT_stats_urartu.csv"}
NEW7 = {"speltoides": "File_S7_branch_specific_MKT_stats_speltoides.tsv", "mutica": "File_S8_branch_specific_MKT_stats_mutica.tsv",
        "tauschii": "File_S9_branch_specific_MKT_stats_tauschii.tsv", "urartu": "File_S10_branch_specific_MKT_stats_urartu.tsv"}
NEW11 = {"speltoides": "File_S11_2species_MKT_stats_speltoides.tsv", "mutica": "File_S12_2species_MKT_stats_mutica.tsv",
         "tauschii": "File_S13_2species_MKT_stats_tauschii.tsv", "urartu": "File_S14_2species_MKT_stats_urartu.tsv"}
ORTH_COLS = ["aestivum_ortholog", "speltoides_ortholog", "mutica_ortholog", "tauschii_ortholog", "urartu_ortholog"]
T = lambda v: v == "True"
nover = lambda g: re.sub(r"\.\d+$", "", g)


def rd(path, delim="\t"):
    return list(csv.DictReader(open(path, encoding="utf-8-sig"), delimiter=delim))


def wr(path, rows, cols, delim="\t"):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, cols, delimiter=delim, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    print(f"{path.relative_to(OUT)}: {len(rows)} rows")


# ---- orthologs (from the previous File S7-S10, same gene identifiers) ----
orth = {}
for sp in SP:
    for r in rd(OLD / "04_branch_specific_MKT_stats" / OLD7[sp], ","):
        orth[(sp, r["gene_id"])] = {c: r.get(c, "NA") or "NA" for c in ORTH_COLS}
        orth[(sp, r["gene_id"])][f"{sp}_ortholog"] = "NA"

# ---- Files S7-S10 and S11-S14: mktbranch per-gene tables ----
genes = {}
for sp in SP:
    g = rd(PM / f"results/four_species/genes_{sp}.tsv")
    genes[sp] = g
    for r in g:
        r.update(orth.get((sp, r["gene_id"]), {c: "NA" for c in ORTH_COLS}))
    cols = list(g[0].keys())
    wr(OUT / "04_branch_specific_MKT_stats" / NEW7[sp], g, [c for c in cols if c not in ORTH_COLS] + [c for c in ORTH_COLS if c != f"{sp}_ortholog"])
    a = rd(PM / f"results/all_genes_2sp/genes_{sp}.tsv")
    drop = [c for c in a[0] if c.endswith("_BS") or c.startswith(("decomp_", "Dn_BS", "Ds_BS")) or c in
            ("n_unpolarized_positions", "n_codons_ancestor_stop") or "_BS" in c]
    wr(OUT / "05_two_species_MKT_stats" / NEW11[sp], a, [c for c in a[0] if c not in drop])

# ---- STRING (PPI network, functional enrichment) ----
PPI = REV / "pathways_ppi/ppi"
string_of, cand_string, desc, wheat = {}, {}, {}, {}
for sp in ("speltoides", "mutica"):
    for r in rd(PPI / f"{sp}_bs_tested_string_id.tsv"):
        if r["STRING_ID"] not in ("", "NA"):
            string_of[(sp, r["gene_id"])] = r["STRING_ID"]; cand_string[(sp, r["STRING_ID"])] = T(r["candidate"])
    for r in rd(PPI / f"STRING_network_{sp}_node.csv", ","):
        desc[r["name"]] = r["stringdb::description"]; wheat[r["name"]] = r["display name"]
edges = collections.defaultdict(list)
for i, (sp, fs) in enumerate((("speltoides", "File_S5_PPI_network_speltoides.csv"), ("mutica", "File_S6_PPI_network_mutica.csv"))):
    rows = []
    for r in rd(PPI / f"STRING_network_{sp}_edge.csv", ","):
        c1, c2 = cand_string.get((sp, r["node1"]), False), cand_string.get((sp, r["node2"]), False)
        edges[sp].append((r["node1"], r["node2"], c1, c2))
        if c1 or c2:
            rows.append(dict(node1=r["node1"], node2=r["node2"], wheat_id1=wheat.get(r["node1"], "NA"), wheat_id2=wheat.get(r["node2"], "NA"),
                             description1=desc.get(r["node1"], "NA"), description2=desc.get(r["node2"], "NA"), species=LAB[sp],
                             STRING_score=r["combined_score"], node1_candidate=c1, node2_candidate=c2))
    wr(OUT / "03_protein_protein_interactions" / fs, rows, list(rows[0]), ",")
    enr = rd(PPI / f"string_raw/{sp}_functional_enrichment_genome.tsv")
    rows = [{"category": r["category"], "term_ID": r["term"], "term_description": r["description"], "observed_gene_count": r["number_of_genes"],
             "background_gene_count": r["number_of_genes_in_background"], "p_value": r["p_value"], "false_discovery_rate": r["fdr"],
             "matching_proteins_IDs": r["inputGenes"], "matching_proteins_labels": r["preferredNames"]} for r in enr]
    wr(OUT / "02_GO_enrichment" / f"File_S{3 + i}_GO_enrichment_{sp}.tsv", rows, list(rows[0]))

# ---- File S2: candidate gene summary (branch-specific candidates, DoS > 0 and raw p < 0.05) ----
acc = {(r["species"], r["gene"]) for r in rd(REV / "acceleration/results/accelerated_candidates.tsv") if r["lrt"] == "codeml_rerun"}
prg = {r["gene"]: r for r in rd(REV / "functional/immunity/results/prgdb_final_65_70_v2.tsv")}
asr = {r["gene"]: r for r in rd(REV / "functional/abiotic/results/plantasrg_final_65_70_v2.tsv")}
ASR_NAME = {"XP_044350856.1": "TaMYB3R1"}
rows = []
for sp in SP:
    for r in genes[sp]:
        cm = T(r["tested_MKT_BS"]) and T(r["candidate_raw_MKT_BS"]); ci = T(r["tested_impMKT_BS"]) and T(r["candidate_raw_impMKT_BS"])
        if r["status"] != "OK" or not (cm or ci):
            continue
        sid = string_of.get((sp, nover(r["gene_id"])), "NA")
        ncand = nneu = "NA"
        if sid != "NA":
            nb = [(b if a == sid else a, cb if a == sid else ca) for a, b, ca, cb in edges[sp] if sid in (a, b)]
            ncand = sum(1 for _, c in nb if c); nneu = sum(1 for _, c in nb if not c)
        p, a = prg.get(r["gene_id"]), asr.get(r["gene_id"])
        rows.append(dict(species=LAB[sp], gene_id=r["gene_id"],
                         candidate_branch_specific_MKT=cm, candidate_branch_specific_impMKT=ci,
                         DoS_branch_specific_MKT=r["DoS_MKT_BS"], p_branch_specific_MKT=r["p_MKT_BS"],
                         DoS_branch_specific_impMKT=r["DoS_impMKT_BS"], p_branch_specific_impMKT=r["p_impMKT_BS"],
                         candidate_BH_branch_specific_MKT=T(r["candidate_BH_MKT_BS"]), candidate_BH_branch_specific_impMKT=T(r["candidate_BH_impMKT_BS"]),
                         **{c: r[c] for c in ORTH_COLS},
                         STRING_ID=sid, protein_protein_interaction_with_candidates=ncand, protein_protein_interaction_with_other_tested_genes=nneu,
                         accelerated_protein="YES" if (sp, nover(r["gene_id"])) in acc else "NO",
                         PRGdb_best_hit=re.sub(r"^\d+_", "", p["subject"]) if p else "NA", PRGdb_identity=p["identity"] if p else "NA",
                         PlantASRG_best_hit=(ASR_NAME.get(a["subject"], a["subject"])) if a else "NA",
                         PlantASRG_identity=a["identity"] if a else "NA", PlantASRG_stress_type=(a["stress_type"] or ("drought" if a["subject"] in ASR_NAME else "NA")) if a else "NA"))
wr(OUT / "01_candidate_gene_summary" / "File_S2_candidate_gene_summary.csv", rows, list(rows[0]), ",")
print(collections.Counter(r["species"] for r in rows), "accelerated:", sum(r["accelerated_protein"] == "YES" for r in rows))
