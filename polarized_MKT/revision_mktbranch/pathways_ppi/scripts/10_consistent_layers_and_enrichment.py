"""Consistent layer definitions (manuscript): L1 = two-sided Fisher p < 0.05 AND DN/DS > PN/PS;
L3 = one-sided permutation p < 0.05; L4 = no leave-one-gene-out loss of two-sided Fisher significance.
(2dns_analysis.Rmd lets a pathway enter L1 with a one-sided p only, and its jackknife then can never 'lose'
significance: such a pathway is flagged robust by default - e.g. Ribosome in Ae. mutica, two-sided p = 0.064.)
Candidate x robust-pathway enrichment recomputed as in the Rmd (universe = genes with a pathway annotation).
Output: results/2dns/robust_pathways_consistent.tsv, results/2dns/candidate_enrichment_consistent.tsv"""
import csv, collections
from scipy.stats import fisher_exact
rows = list(csv.DictReader(open("results/2dns/comprehensive_summary.tsv"), delimiter="\t"))
pos = lambda r: float(r["DN"]) / float(r["DS"]) > float(r["PN"]) / float(r["PS"])
L1 = [r for r in rows if pos(r) and float(r["p_two_sided"]) < 0.05]
L3 = [r for r in L1 if r["perm_p_one_sided"] not in ("", "NA") and float(r["perm_p_one_sided"]) < 0.05]
L4 = [r for r in L3 if r["L4 Robust"] == "TRUE"]   # jackknife valid here: observed two-sided p < 0.05
out, enr = [], []
for sp in ["speltoides", "mutica", "tauschii", "urartu"]:
    n = [sum(r["species"] == sp for r in x) for x in (rows, L1, L3, L4)]
    print(f"{sp}: tested {n[0]}, L1 {n[1]}, L3 {n[2]}, L4 {n[3]}")
    mem = collections.defaultdict(set)
    for r in csv.DictReader(open(f"pathways/genes_stats_{sp}_pathways.csv")):
        mem[r["pathway_name"]].add(r["gene_id"])
    univ = set().union(*mem.values())
    cand = {r["gene_id"] for r in csv.DictReader(open(f"pathways/mkt/{sp}/branch_specific_MKT_results.tsv"), delimiter="\t")
            if r["pos_branch_specific_MKT"] == "TRUE" or r["pos_branch_specific_impMKT"] == "TRUE"} & univ
    for name, layer in (("L1 Fisher", L1), ("L3 Permutation", L3), ("L4 Robust", L4)):
        sig = {r["pathways"] for r in layer if r["species"] == sp}
        ing = set().union(*[mem[p] for p in sig]) if sig else set()
        a = len(cand & ing); b = len(cand - ing); c = len(ing - cand); d = len(univ - cand - ing)
        res = dict(species=sp, layer=name, n_sig_pathways=len(sig), n_universe=len(univ), n_candidates_annotated=len(cand),
                   n_overlap=a, pct_overlap=round(100 * a / len(cand), 1) if cand else None,
                   pct_expected=round(100 * len(ing) / len(univ), 1))
        if cand and sig:
            orr, p2 = fisher_exact([[a, b], [c, d]]); _, p1 = fisher_exact([[a, b], [c, d]], alternative="greater")
            res.update(odds_ratio=round(orr, 2), p_two_sided=round(p2, 3), p_one_sided=round(p1, 3))
        enr.append(res)
    for r in L4:
        if r["species"] == sp:
            out.append(dict(species=sp, pathway=r["pathways"], n_genes=r["n_genes"], n_candidates=len(mem[r["pathways"]] & cand)))
with open("results/2dns/candidate_enrichment_consistent.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, ["species", "layer", "n_sig_pathways", "n_universe", "n_candidates_annotated", "n_overlap",
                        "pct_overlap", "pct_expected", "odds_ratio", "p_two_sided", "p_one_sided"], delimiter="\t", restval="NA")
    w.writeheader(); w.writerows(enr)
with open("results/2dns/robust_pathways_consistent.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
for e in enr: print(e)
for o in out: print(o)
