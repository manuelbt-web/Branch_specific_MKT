"""Summarise the mktbranch 2DNS results per species and layer, and compare with the published counts."""
import csv, collections, sys
R = sys.argv[1]
rows = list(csv.DictReader(open(f"{R}/2dns/comprehensive_summary.tsv"), delimiter="\t"))
cols = [c for c in rows[0] if c.startswith("L")]
print("layer columns:", cols)
c = collections.defaultdict(collections.Counter)
for r in rows:
    c[r["species"]]["pathways"] += 1
    for k in cols:
        if r[k] in ("TRUE", "True"): c[r["species"]][k] += 1
for sp, v in c.items(): print(sp, dict(v))
print("--- L4 robust pathways")
for r in rows:
    if r.get(cols[-1]) in ("TRUE", "True"): print(" ", r["species"], "|", r["pathways"], "|", r.get("direction", ""))
