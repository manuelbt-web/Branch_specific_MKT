"""Build the PPI inputs from the mktbranch results with the STRING v12.0 API (archived version, as in the
manuscript). Only public T. aestivum gene identifiers are sent; caller identity is a generic name.

Gene universe (= background of the permutation tests): genes tested by the branch-specific MKT or impMKT
(mktbranch, run B) that have a T. aestivum ortholog with a STRING identifier. Candidates: DoS > 0 and raw
Fisher p < 0.05 for the branch-specific MKT or impMKT (same definition as the manuscript).

Steps per species:
  1. get_string_ids  : T. aestivum ortholog gene id -> STRING id (species 4565, best match)
  2. network         : all STRING edges among the universe (required_score 400 = Cytoscape/STRING default;
                       the Rmd keeps combined score >= 0.7)
  3. ppi_enrichment  : STRING PPI enrichment of the candidates (genome background, web default score 400)
  4. enrichment      : STRING functional enrichment of the candidates (genome background)
Usage: python -I 02_string_ppi_inputs.py <ARTICLE_DIR> <OUT_DIR>
"""
import csv, json, sys, time, urllib.parse, urllib.request
from pathlib import Path

ART, OUT = Path(sys.argv[1]), Path(sys.argv[2])
API = "https://version-12-0.string-db.org/api"
CALLER = "mkt_revision_script"
TAXON = 4565
MKT = OUT.parent / "pathways" / "mkt"          # written by 01_build_pathway_inputs.py
RAW = OUT / "string_raw"
RAW.mkdir(parents=True, exist_ok=True)


def post(method, fmt, params, name):
    params = {**params, "caller_identity": CALLER}
    data = urllib.parse.urlencode(params).encode()
    with urllib.request.urlopen(urllib.request.Request(f"{API}/{fmt}/{method}", data=data), timeout=600) as r:
        txt = r.read().decode("utf-8")
    (RAW / name).write_text(txt, encoding="utf-8")
    time.sleep(1.5)
    return txt


def tsv(txt):
    return list(csv.DictReader(txt.splitlines(), delimiter="\t"))


TX2UNI = {}
with open(OUT.parent / "downloads" / "biomart_taestivum_uniprot.tsv", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        a = r["UniProtKB generic accession number (TrEMBL or SwissProt not differentiated) ID"]
        if a:
            TX2UNI.setdefault(r["Transcript stable ID"], []).append(a)
OLD_MAP = ART / "2DNS/protein_protein_interactions"   # published mapping, used only for validation

summary = []
for sp in ["speltoides", "mutica"]:
    rows = list(csv.DictReader(open(MKT / sp / "branch_specific_MKT_results.tsv", newline=""), delimiter="\t"))
    tested = {r["gene_id"]: r for r in rows}
    genes = list(csv.DictReader(open(ART / f"Scripts/polarized_MKT/results/four_species/genes_{sp}.tsv",
                                     newline=""), delimiter="\t"))
    T = lambda v: v in ("True", "TRUE", "true", "1")
    import re
    norm = lambda g: re.sub(r"\.\d+$", "", g.replace("transcript:", ""))
    tst = {norm(g["gene_id"]) for g in genes if g["status"] == "OK" and (T(g["tested_MKT_BS"]) or T(g["tested_impMKT_BS"]))}
    cand = {norm(g["gene_id"]) for g in genes if g["status"] == "OK" and (T(g["candidate_raw_MKT_BS"]) or T(g["candidate_raw_impMKT_BS"]))}
    # wheat ortholog TRANSCRIPT (as in File S7/S8) -> UniProt accessions (Ensembl Plants BioMart) -> STRING protein
    wheat = {g: tested[g]["aestivum_ortholog"] for g in tst if tested[g]["aestivum_ortholog"] not in ("", "NA")}
    ids = sorted(set(wheat.values()))
    accs = sorted({a for t in ids for a in TX2UNI.get(t, ())})
    m = []
    for i in range(0, len(accs), 2000):
        m += tsv(post("get_string_ids", "tsv", dict(identifiers="\r".join(accs[i:i + 2000]), species=TAXON, limit=1,
                                                       echo_query=1), f"{sp}_get_string_ids_{i // 2000}.tsv"))
    in_string = {r["queryItem"]: r for r in m if r["stringId"] == f"{TAXON}.{r['queryItem']}"}
    w2s = {}
    for t in ids:   # one STRING protein per transcript; IWGSC RefSeq v1 accessions (A0A3B6/A0A1D5/...) first
        hits = sorted((a for a in TX2UNI.get(t, ()) if a in in_string), key=lambda a: (a.startswith("A0A9R1"), a))
        if hits:
            w2s[t] = in_string[hits[0]]
    # node file in the Cytoscape layout read by protein_protein_interactions.Rmd; "display name" = wheat gene id
    # so that the gene-length join of load_gene_lengths() works
    with open(OUT / f"STRING_network_{sp}_node.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["name", "display name", "stringdb::description", "preferred name"])
        for wid in ids:
            if wid in w2s:
                w.writerow([w2s[wid]["stringId"], re.sub(r"\.\d+$", "", wid), w2s[wid].get("annotation", ""),
                            w2s[wid].get("preferredName", "")])
    old = {r["gene_id"].rsplit(".", 1)[0]: r["STRING ID"] for r in
           csv.DictReader(open(OLD_MAP / f"{sp}_bs_analyzable_string_id.txt", newline=""), delimiter="\t")}
    both = [g for g in wheat if g in old and wheat[g] in w2s]
    same_as_old = sum(old[g] == w2s[wheat[g]]["stringId"] for g in both)
    universe = sorted({w2s[wid]["stringId"] for wid in ids if wid in w2s})
    net = tsv(post("network", "tsv", dict(identifiers="\r".join(universe), species=TAXON, required_score=400,
                                           network_type="functional"), f"{sp}_network.tsv"))
    seen, edges = set(), []
    for e in net:
        a, b = sorted((e["stringId_A"], e["stringId_B"]))
        if (a, b) not in seen:
            seen.add((a, b)); edges.append((a, b, e["score"]))
    with open(OUT / f"STRING_network_{sp}_edge.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["node1", "node2", "combined_score"]); w.writerows(edges)
    cand_ids = sorted({w2s[wheat[g]]["stringId"] for g in cand if g in wheat and wheat[g] in w2s})
    (OUT / f"string_id_{sp}_bs_candidates.txt").write_text("\n".join(cand_ids) + "\n")
    # mapping table gene -> wheat ortholog -> STRING id (traceability)
    with open(OUT / f"{sp}_bs_tested_string_id.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(["gene_id", "aestivum_gene", "STRING_ID", "candidate"])
        for g in sorted(tst):
            wid = wheat.get(g, "NA"); w.writerow([g, wid, w2s[wid]["stringId"] if wid in w2s else "NA", g in cand])
    ppi = tsv(post("ppi_enrichment", "tsv", dict(identifiers="\r".join(cand_ids), species=TAXON, required_score=400),
                   f"{sp}_ppi_enrichment_genome.tsv"))
    post("ppi_enrichment", "tsv", dict(identifiers="\r".join(cand_ids), species=TAXON, required_score=700),
         f"{sp}_ppi_enrichment_genome_score700.tsv")
    enr = tsv(post("enrichment", "tsv", dict(identifiers="\r".join(cand_ids), species=TAXON),
                   f"{sp}_functional_enrichment_genome.tsv"))
    n07 = sum(float(s) >= 0.7 for _, _, s in edges)
    summary.append(dict(species=sp, genes_BS_tested=len(tst), with_wheat_ortholog=len(wheat), wheat_ids=len(ids),
                        with_STRING_id=len(universe), genes_also_in_published_map=len(both),
                        same_STRING_id_as_published=same_as_old, edges_score_ge_0_4=len(edges), edges_score_ge_0_7=n07,
                        candidates=len(cand), candidates_with_STRING_id=len(cand_ids),
                        ppi_enrichment_p_score400=ppi[0].get("p_value") if ppi else None,
                        ppi_observed_edges=ppi[0].get("number_of_edges") if ppi else None,
                        ppi_expected_edges=ppi[0].get("expected_number_of_edges") if ppi else None,
                        functional_terms_FDR_lt_0_05=sum(1 for r in enr if r.get("fdr") and float(r["fdr"]) < 0.05)))
with open(OUT / "string_inputs_summary.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(summary[0]), delimiter="\t"); w.writeheader(); w.writerows(summary)
info = dict(api=API, taxon=TAXON, date=time.strftime("%Y-%m-%d"), universe="mktbranch BS-tested genes with a wheat ortholog")
(OUT / "string_query_info.json").write_text(json.dumps(info, indent=2))
for s in summary:
    print(s)
