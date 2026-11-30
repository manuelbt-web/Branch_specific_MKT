#!/usr/bin/env python3
"""Compare branch-specific divergence sources and their effect on the MKT.

Sources of (Dn, Ds) on the focal branch:
  codeml   : Dn_branch_specific / Ds_branch_specific of Files S7-S10 (round(dN*N), round(dS*S))
  optionD  : branch_counts_optionD.py output
  mkado    : branch_counts_mkado.py output
  (2species: Dn_counts / Ds_counts of the same table = dNdSpiNpiS fixN/fixS vs one outgroup,
   given for context; this is the whole A-O path, not the focal branch)
Polymorphism is NOT changed: Pn = num_pol_NS (MKT) or PnNeutral (impMKT), Ps = num_pol_S, taken
from the table, so only the divergence source differs.

MKT rules copied from MKT_3_species/branch_specific_MKT/branch_specific_MKT_analysis.Rmd:
  filter  : Pn>=1, Ps>=1, Dn>=1, Ds>=1, Pn+Ps>=5
  test    : Fisher exact two-sided on [[Pn, Dn], [Ps, Ds]] (values rounded)
  DoS     : Dn/(Dn+Ds) - Pn/(Pn+Ps);  positive candidate: DoS>0 and raw p<0.05
  FDR     : Benjamini-Hochberg over the genes passing the filter
Validation step: the codeml p-values recomputed here are compared with the table's own
branch_specific_MKT_pvalue column.

Usage:
  python compare_branch_divergence.py --table File_S7_...csv --optionD D.tsv --mkado mk.tsv \
      --species speltoides --out-genes merged.tsv --out-summary summary.tsv
"""
import argparse
import csv
import math

import numpy as np
from scipy.stats import fisher_exact, spearmanr


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def read_tsv(path):
    with open(path) as f:
        return {r["gene_id"]: r for r in csv.DictReader(f, delimiter="\t")}


def bh(pvals):
    p = np.asarray(pvals, float)
    n = len(p)
    if n == 0:
        return []
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1.0)
    return out.tolist()


def mkt(pn, ps, dn, ds):
    if None in (pn, ps, dn, ds):
        return None
    if not (pn >= 1 and ps >= 1 and dn >= 1 and ds >= 1 and pn + ps >= 5):
        return None
    pn, ps, dn, ds = (int(round(v)) for v in (pn, ps, dn, ds))
    p = fisher_exact([[pn, dn], [ps, ds]])[1]
    dos = dn / (dn + ds) - pn / (pn + ps)
    return p, dos


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--optionD", required=True)
    ap.add_argument("--mkado", required=True)
    ap.add_argument("--species", required=True)
    ap.add_argument("--out-genes", required=True)
    ap.add_argument("--out-summary", required=True)
    a = ap.parse_args()

    with open(a.table) as f:
        table = list(csv.DictReader(f))
    D, M = read_tsv(a.optionD), read_tsv(a.mkado)

    genes = []
    for r in table:
        g = r["gene_id"]
        d, m = D.get(g), M.get(g)
        genes.append(dict(
            gene_id=g, Pn=num(r.get("num_pol_NS")), Ps=num(r.get("num_pol_S")),
            PnNeutral=num(r.get("PnNeutral")),
            Dn_codeml=num(r.get("Dn_branch_specific")), Ds_codeml=num(r.get("Ds_branch_specific")),
            Dn_2species=num(r.get("Dn_counts")), Ds_2species=num(r.get("Ds_counts")),
            Dn_optionD=num(d["Dn_D"]) if d else None, Ds_optionD=num(d["Ds_D"]) if d else None,
            n_unpolarized_positions=num(d["n_unpolarized_positions"]) if d else None,
            Dn_mkado=num(m["Dn_mkado"]) if m else None, Ds_mkado=num(m["Ds_mkado"]) if m else None,
            table_p_codeml=num(r.get("branch_specific_MKT_pvalue")),
        ))
    sources = ["codeml", "optionD", "mkado", "2species"]

    # MKT per source and Pn type
    for src in sources:
        for test, pnkey in (("MKT", "Pn"), ("impMKT", "PnNeutral")):
            idx, ps_ = [], []
            for i, g in enumerate(genes):
                res = mkt(g[pnkey], g["Ps"], g[f"Dn_{src}"], g[f"Ds_{src}"])
                g[f"p_{test}_{src}"], g[f"DoS_{test}_{src}"] = res if res else (None, None)
                if res:
                    idx.append(i); ps_.append(res[0])
            for i, padj in zip(idx, bh(ps_)):
                genes[i][f"padj_{test}_{src}"] = padj

    # validation against the table
    diffs = [abs(g["p_MKT_codeml"] - g["table_p_codeml"]) for g in genes
             if g["p_MKT_codeml"] is not None and g["table_p_codeml"] is not None]
    n_tab = sum(g["table_p_codeml"] is not None for g in genes)
    n_rec = sum(g["p_MKT_codeml"] is not None for g in genes)
    validation = (f"codeml p-values recomputed: {n_rec} tested here vs {n_tab} in table; "
                  f"max |diff| on common genes = {max(diffs) if diffs else float('nan'):.2e}")

    # summary
    rows = []
    for src in sources:
        both = [g for g in genes if g[f"Dn_{src}"] is not None and g["Dn_codeml"] is not None
                and g["Dn_optionD"] is not None and g["Dn_mkado"] is not None]
        tot_n = sum(g[f"Dn_{src}"] for g in both); tot_s = sum(g[f"Ds_{src}"] for g in both)
        row = dict(species=a.species, source=src, n_genes_common=len(both),
                   total_Dn=round(tot_n, 1), total_Ds=round(tot_s, 1),
                   Dn_over_Ds=round(tot_n / tot_s, 4) if tot_s else None)
        for ref in ("codeml", "optionD"):
            if src != ref and both:
                row[f"spearman_Dn_vs_{ref}"] = round(spearmanr([g[f"Dn_{src}"] for g in both], [g[f"Dn_{ref}"] for g in both])[0], 3)
                row[f"spearman_Ds_vs_{ref}"] = round(spearmanr([g[f"Ds_{src}"] for g in both], [g[f"Ds_{ref}"] for g in both])[0], 3)
                row[f"pct_genes_identical_DnDs_vs_{ref}"] = round(100 * sum(
                    g[f"Dn_{src}"] == g[f"Dn_{ref}"] and g[f"Ds_{src}"] == g[f"Ds_{ref}"] for g in both) / len(both), 1)
        for test in ("MKT", "impMKT"):
            tested = [g for g in genes if g.get(f"p_{test}_{src}") is not None]
            pos = {g["gene_id"] for g in tested if g[f"DoS_{test}_{src}"] > 0 and g[f"p_{test}_{src}"] < 0.05}
            neg = {g["gene_id"] for g in tested if g[f"DoS_{test}_{src}"] < 0 and g[f"p_{test}_{src}"] < 0.05}
            sig = {g["gene_id"] for g in tested if g.get(f"padj_{test}_{src}", 1) < 0.05}
            pos_codeml = {g["gene_id"] for g in genes if g.get(f"p_{test}_codeml") is not None
                          and g[f"DoS_{test}_codeml"] > 0 and g[f"p_{test}_codeml"] < 0.05}
            pos_D = {g["gene_id"] for g in genes if g.get(f"p_{test}_optionD") is not None
                     and g[f"DoS_{test}_optionD"] > 0 and g[f"p_{test}_optionD"] < 0.05}
            row[f"{test}_n_tested"] = len(tested)
            row[f"{test}_n_positive"] = len(pos)
            row[f"{test}_n_negative"] = len(neg)
            row[f"{test}_n_BH05"] = len(sig)
            row[f"{test}_median_DoS"] = round(float(np.median([g[f"DoS_{test}_{src}"] for g in tested])), 4) if tested else None
            row[f"{test}_positive_shared_with_codeml"] = len(pos & pos_codeml)
            row[f"{test}_positive_shared_with_optionD"] = len(pos & pos_D)
        rows.append(row)

    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(a.out_summary, "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join("" if r.get(k) is None else str(r.get(k)) for k in keys) + "\n")
    gkeys = list(dict.fromkeys(k for g in genes for k in g))
    with open(a.out_genes, "w") as f:
        f.write("\t".join(gkeys) + "\n")
        for g in genes:
            f.write("\t".join("NA" if g.get(k) is None else str(g.get(k)) for k in gkeys) + "\n")
    print(f"== {a.species}: {len(genes)} genes in table, {sum(g['gene_id'] in D for g in genes)} in optionD, "
          f"{sum(g['gene_id'] in M for g in genes)} in MKado")
    print("   " + validation)
    for r in rows:
        print("   " + " | ".join(f"{k}={v}" for k, v in r.items() if k != "species"))


if __name__ == "__main__":
    main()
