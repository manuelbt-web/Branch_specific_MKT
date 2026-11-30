#!/usr/bin/env python3
"""Figure-3-style comparison: option D (branch-specific counts) vs the standard two-species test,
on Ae. speltoides / Ae. mutica orthologs that carry polymorphism AND divergence in BOTH species.

Pairs: speltoides gene -> its `mutica_ortholog` (File S7), kept if the mutica gene is in File S8
(same pairing rule as the published Figure 3, see revision_G3/outputs/reevaluation_A_vs_B/
figure3_cross_species/README.md).
Comparisons (same gene universe for the two methods of each comparison):
  MKT    : option D (Pn = num_pol_NS)  vs  MKT 2sp    (Dn_counts / Ds_counts = dNdSpiNpiS fixN/fixS)
  impMKT : option D (Pn = PnNeutral)   vs  impMKT 2sp
Universe of a comparison = pairs where, in BOTH species and for BOTH methods, the MKT filter of
branch_specific_MKT_analysis.Rmd passes (Pn>=1, Ps>=1, Dn>=1, Ds>=1, Pn+Ps>=5), i.e. polymorphism
and divergence present on both orthologs. Positive = DoS > 0 and Fisher p < 0.05.

Inputs: compare_genes_<species>.tsv from compare_branch_divergence.py (contain p/DoS per source).
Usage: python figure3_optionD_vs_2sp.py --s7 File_S7...csv --s8 File_S8...csv \
          --sp compare_genes_speltoides.tsv --mu compare_genes_mutica.tsv --outdir test_results
"""
import argparse
import csv
from pathlib import Path


def load(path, delim="\t"):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter=delim))


def call(r, test, src):
    """None if not testable, else True/False (positive)."""
    p, d = r.get(f"p_{test}_{src}"), r.get(f"DoS_{test}_{src}")
    if r is None or p in (None, "NA"):
        return None
    return float(d) > 0 and float(p) < 0.05


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--s7", required=True)
    ap.add_argument("--s8", required=True)
    ap.add_argument("--sp", required=True)
    ap.add_argument("--mu", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    s8_ids = {r["gene_id"] for r in load(a.s8, ",")}
    pairs = [(r["gene_id"], r["mutica_ortholog"]) for r in load(a.s7, ",")
             if r.get("mutica_ortholog") in s8_ids]
    SP = {r["gene_id"]: r for r in load(a.sp)}
    MU = {r["gene_id"]: r for r in load(a.mu)}
    out = Path(a.outdir)
    summary = []
    for test in ("MKT", "impMKT"):
        methods = ("optionD", "2species")
        rows = []
        for gs, gm in pairs:
            rs, rm = SP.get(gs), MU.get(gm)
            if rs is None or rm is None:
                continue
            calls = {(sp, m): call(r, test, m) for sp, r in (("sp", rs), ("mu", rm)) for m in methods}
            if any(v is None for v in calls.values()):
                continue  # not polymorphism + divergence in both species for both methods
            rows.append(dict(speltoides_gene=gs, mutica_gene=gm,
                             **{f"{sp}_{m}": calls[(sp, m)] for sp in ("sp", "mu") for m in methods},
                             **{f"{sp}_DoS_{m}": (rs if sp == "sp" else rm)[f"DoS_{test}_{m}"]
                                for sp in ("sp", "mu") for m in methods}))
        n = len(rows)
        for m in methods:
            ps = sum(r[f"sp_{m}"] for r in rows); pm = sum(r[f"mu_{m}"] for r in rows)
            both = sum(r[f"sp_{m}"] and r[f"mu_{m}"] for r in rows)
            summary.append(dict(test=test, method=m, n_pairs=n, positive_speltoides=ps,
                                positive_mutica=pm, positive_both=both,
                                pct_of_speltoides_shared=round(100 * both / ps, 1) if ps else "",
                                pct_of_mutica_shared=round(100 * both / pm, 1) if pm else ""))
        # UpSet-like intersections of the 4 sets
        combos = {}
        for r in rows:
            key = tuple(k for k in ("sp_optionD", "mu_optionD", "sp_2species", "mu_2species") if r[k])
            combos[key] = combos.get(key, 0) + 1
        with open(out / f"figure3_D_vs_2sp_{test}_intersections.tsv", "w") as f:
            f.write("sets\tn_pairs\n")
            for k, v in sorted(combos.items(), key=lambda kv: -kv[1]):
                f.write(f"{' & '.join(k) if k else 'none'}\t{v}\n")
        with open(out / f"figure3_D_vs_2sp_{test}_pairs.tsv", "w") as f:
            if rows:
                f.write("\t".join(rows[0]) + "\n")
                for r in rows:
                    f.write("\t".join(str(r[k]) for k in rows[0]) + "\n")
        print(f"== {test}: {n} pairs with polymorphism + divergence in both species for both methods")
        for k, v in sorted(combos.items(), key=lambda kv: -kv[1]):
            print(f"   {' & '.join(k) if k else 'none':55s} {v}")
    with open(out / "figure3_D_vs_2sp_summary.tsv", "w") as f:
        f.write("\t".join(summary[0]) + "\n")
        for s in summary:
            f.write("\t".join(str(s[k]) for k in summary[0]) + "\n")
    for s in summary:
        print(" | ".join(f"{k}={v}" for k, v in s.items()))


if __name__ == "__main__":
    main()
