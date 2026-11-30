#!/usr/bin/env python3
"""Polymorphism counts: mktbranch vs dNdSpiNpiS (polymN0.0 / polymS0.0) vs MKado (mk_test pn / ps),
on the dNdSpiNpiS inputs of the speltoides test (focal alleles + 1 outgroup).
Usage: python compare_polymorphism_methods.py <04_divergence dir> <mkado src>"""
import csv, glob, os, sys
sys.path.insert(0, sys.argv[2])
from mkado.analysis.mk_test import mk_test
from mkado.core.sequences import Sequence, SequenceSet
from mktbranch.codon import BASES, parse_fasta_text
from mktbranch.core import Filters, process_gene

d = sys.argv[1]
V = {  # name: Filters
    "pkg_dnds_sites": Filters(max_missing_site=0.0, min_called_alleles=2, tolerance_zone=0, allow_internal_bc=True),
    "pkg_dnds_sites_codon": Filters(max_missing_site=0.0, min_called_alleles=2, tolerance_zone=0, allow_internal_bc=True, poly_count="codon"),
    "pkg_all_sites": Filters(max_missing_site=1.0, min_called_alleles=2, tolerance_zone=0, allow_internal_bc=True),
}
tot = {k: [0, 0, 0] for k in list(V) + ["dnds", "mkado"]}
agree = {("pkg_dnds_sites", "dnds"): 0, ("pkg_dnds_sites_codon", "dnds"): 0, ("pkg_all_sites", "mkado"): 0}
n = 0
for f in sorted(glob.glob(d + "/dnds_results/*.out")):
    r = list(csv.reader(open(f), delimiter="\t"))
    if len(r) < 2: continue
    row = dict(zip(r[0], r[1]))
    if row.get("Status") != "OK": continue
    rec = parse_fasta_text(open(d + "/dnds_input/" + os.path.basename(f)[:-4] + ".fasta").read())
    al = [(h, s) for h, s in rec if not h.endswith("outgroup")]
    og = [s for h, s in rec if h.endswith("outgroup")][0]
    kept = [(h, s) for h, s in al if sum(c not in BASES for c in s) / len(s) <= 0.5]
    res = {}
    for k, flt in V.items():
        g, _ = process_gene(al, og, None, flt)
        res[k] = (g["Pn"], g["Ps"])
    res["dnds"] = (int(float(row["polymN0.0"])), int(float(row["polymS0.0"])))
    m = mk_test(SequenceSet([Sequence(f"a{i}", s) for i, (_, s) in enumerate(kept)]), SequenceSet([Sequence("o", og)]))
    res["mkado"] = (m.pn, m.ps)
    for k, v in res.items():
        tot[k][0] += v[0]; tot[k][1] += v[1]
    for (a, b) in agree:
        agree[(a, b)] += res[a] == res[b]
    n += 1
print(f"{n} genes (speltoides, 16 alleles + mutica)")
for k, (pn, ps, _) in tot.items():
    print(f"  {k:22s} Pn={pn:6d} Ps={ps:6d} Pn/Ps={pn/ps:.3f}")
for (a, b), v in agree.items():
    print(f"  genes identiques {a} vs {b}: {v}/{n} ({100*v/n:.1f} %)")
