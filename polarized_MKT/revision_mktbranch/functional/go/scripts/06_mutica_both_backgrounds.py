"""Supplementary Table 9: GO terms most enriched among the Ae. mutica branch-specific candidates (union of BS MKT and impMKT),
with the adjusted p-value against the whole genome (TriticeaeExpDB tool) and against the tested genes (hypergeometric test,
BH over all terms with at least one candidate, no minimum term size; same computation as script 05 with min size 1).
Terms kept: adjusted p < 0.06 against the genome. Run from functional/go. Output: results/table_mutica_go_both_backgrounds.tsv"""
import csv
from scipy.stats import hypergeom, false_discovery_control as bh
csv.field_size_limit(10**9)
rd = lambda f: list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))
t = rd("results/tables_mutica_tested.tsv")
mem = {r["ID"]: set(r["geneID"].split("/")) for r in t}
N = int(t[0]["GeneRatio"].split("/")[1])
g = rd("results/tables_mutica_BS_union.tsv")
n = int(g[0]["GeneRatio"].split("/")[1])
cand = set(open("lists/mutica_BS_union.txt").read().split()[1:])
o = [(k, hypergeom.sf(len(m & cand) - 1, N, len(m), n)) for k, m in mem.items() if m & cand]
q = dict(zip([k for k, _ in o], bh([p for _, p in o])))
rows = []
for r in sorted(g, key=lambda r: float(r["p.adjust"])):
    if float(r["p.adjust"]) >= 0.06:
        break
    k = r["ID"]; m = mem.get(k, set())
    rows.append(dict(ontology=r["ONTOLOGY"].replace("_", " "), GO_ID=k, description=r["Description"], candidates=r["GeneRatio"],
                     genome_background=r["BgRatio"], padj_genome=float(r["p.adjust"]),
                     tested_background=f"{len(m)}/{N}", padj_tested=q.get(k, float("nan")), genes=r["geneID"].replace("/", ", ")))
with open("results/table_mutica_go_both_backgrounds.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
print(len(rows), "terms; candidates annotated", n, "; tested genes annotated", N, "; min padj tested", min(q.values()))
