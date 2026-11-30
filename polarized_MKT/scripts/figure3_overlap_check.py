#!/usr/bin/env python3
"""Figure 3 check: overlap of positive genes between Ae. speltoides and Ae. mutica on the same
75 orthologous pairs, for each source of branch-specific divergence (codeml, option D, MKado)
and for the two-species test.

Inputs:
  --pairs   revision_G3/outputs/reevaluation_A_vs_B/figure3_cross_species/impMKT/tables/01_per_gene_A_B.tsv
            (75 pairs: speltoides_gene, mutica_gene, sp_BS, mu_BS, sp_3sp, mu_3sp = published calls)
  --sp / --mu  compare_genes_<species>.tsv written by compare_branch_divergence.py
Positive = DoS > 0 and raw Fisher p < 0.05 (same rule as Figure 3), test = impMKT (PnNeutral)
or MKT (num_pol_NS). Validation: the codeml impMKT positives recomputed here are compared with the
published sp_BS / mu_BS columns, and the 2-species ones with sp_3sp / mu_3sp.

Usage: python figure3_overlap_check.py --pairs ... --sp ... --mu ... --out summary.tsv --out-genes genes.tsv
"""
import argparse
import csv


def load(path):
    with open(path) as f:
        return {r["gene_id"]: r for r in csv.DictReader(f, delimiter="\t")}


def pos(row, test, src):
    if row is None:
        return None
    p, d = row.get(f"p_{test}_{src}"), row.get(f"DoS_{test}_{src}")
    if p in (None, "NA") or d in (None, "NA"):
        return False  # not testable
    return float(d) > 0 and float(p) < 0.05


def tested(row, test, src):
    return row is not None and row.get(f"p_{test}_{src}") not in (None, "NA")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--sp", required=True)
    ap.add_argument("--mu", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-genes", required=True)
    a = ap.parse_args()
    with open(a.pairs) as f:
        pairs = list(csv.DictReader(f, delimiter="\t"))
    SP, MU = load(a.sp), load(a.mu)
    T = lambda x: str(x).upper() == "TRUE"

    # validation vs published calls
    val = []
    for test in ("impMKT",):
        for src, col in (("codeml", "BS"), ("2species", "3sp")):
            for sp, tab, key in (("sp", SP, "speltoides_gene"), ("mu", MU, "mutica_gene")):
                agree = sum(pos(tab.get(p[key]), test, src) == T(p[f"{sp}_{col}"]) for p in pairs)
                val.append(f"{test} {src} {sp}: recomputed positives agree with published {sp}_{col} "
                           f"on {agree}/{len(pairs)} pairs")

    rows, genes = [], []
    for test in ("impMKT", "MKT"):
        for src in ("codeml", "optionD", "mkado", "2species"):
            n_sp = n_mu = both = t_sp = t_mu = t_both = 0
            for p in pairs:
                rs, rm = SP.get(p["speltoides_gene"]), MU.get(p["mutica_gene"])
                ps, pm = bool(pos(rs, test, src)), bool(pos(rm, test, src))
                ts, tm = tested(rs, test, src), tested(rm, test, src)
                n_sp += ps; n_mu += pm; both += ps and pm
                t_sp += ts; t_mu += tm; t_both += ts and tm
            rows.append(dict(test=test, source=src, n_pairs=len(pairs),
                             tested_sp=t_sp, tested_mu=t_mu, tested_both=t_both,
                             positive_sp=n_sp, positive_mu=n_mu, positive_both=both,
                             pct_sp_shared=round(100 * both / n_sp, 1) if n_sp else None,
                             pct_mu_shared=round(100 * both / n_mu, 1) if n_mu else None))
    for p in pairs:
        rs, rm = SP.get(p["speltoides_gene"]), MU.get(p["mutica_gene"])
        g = dict(speltoides_gene=p["speltoides_gene"], mutica_gene=p["mutica_gene"],
                 published_sp_BS=p["sp_BS"], published_mu_BS=p["mu_BS"],
                 published_sp_2sp=p["sp_3sp"], published_mu_2sp=p["mu_3sp"])
        for src in ("codeml", "optionD", "mkado", "2species"):
            for sp, r in (("sp", rs), ("mu", rm)):
                g[f"{sp}_Dn_{src}"] = r.get(f"Dn_{src}") if r else "NA"
                g[f"{sp}_Ds_{src}"] = r.get(f"Ds_{src}") if r else "NA"
                g[f"{sp}_DoS_impMKT_{src}"] = r.get(f"DoS_impMKT_{src}") if r else "NA"
                g[f"{sp}_p_impMKT_{src}"] = r.get(f"p_impMKT_{src}") if r else "NA"
                g[f"{sp}_positive_impMKT_{src}"] = pos(r, "impMKT", src)
        genes.append(g)

    keys = list(rows[0])
    with open(a.out, "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join("" if r[k] is None else str(r[k]) for k in keys) + "\n")
    with open(a.out_genes, "w") as f:
        gk = list(genes[0])
        f.write("\t".join(gk) + "\n")
        for g in genes:
            f.write("\t".join(str(g[k]) for k in gk) + "\n")
    print("\n".join(val))
    for r in rows:
        print(" | ".join(f"{k}={v}" for k, v in r.items()))


if __name__ == "__main__":
    main()
