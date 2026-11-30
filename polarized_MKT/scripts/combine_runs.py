"""Combine two mktbranch runs into one result set for tables and figures.

  run A (all genes, outgroup 1 only)   -> two-species tests  (MKT_2sp, impMKT_2sp)
  run B (three-species alignments)     -> branch-specific tests (MKT_BS, impMKT_BS),
                                          branch decomposition, SFS (used by alpha_by_frequency)

genes_<sp>.tsv : one row per gene (union of both runs); per-test columns (p_, DoS_, NI_, alpha_, tested_,
                 candidate_*_, p_BH_, p_bonferroni_) taken from the run that computed that test, prefixed
                 count columns kept per run (A_Pn, A_Ps, A_Dn_2sp, ... / B_Pn, B_Ps, B_Dn_BS, ...).
summary.tsv    : two-species rows from run A, branch-specific rows from run B.
The UpSet plots stay in run B (both tests on the same genes and codons).

Usage: python scripts/combine_runs.py --a results/all_genes_2sp --b results/four_species --out results/combined
"""
import argparse
import shutil
from pathlib import Path

import pandas as pd

TESTS_A = ["MKT_2sp", "impMKT_2sp"]
TESTS_B = ["MKT_BS", "impMKT_BS"]
COUNTS = ["status", "n_codons_used", "Pn", "Ps", "PnNeutral", "Dn_2sp", "Ds_2sp", "Dn_BS", "Ds_BS"]


def test_cols(df, tests):
    return [c for c in df.columns if any(c.endswith("_" + t) for t in tests)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    A, B, out = Path(a.a), Path(a.b), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    sa, sb = (pd.read_csv(p / "summary.tsv", sep="\t") for p in (A, B))
    pd.concat([sa[sa.test.isin(TESTS_A)], sb[sb.test.isin(TESTS_B)]]).to_csv(out / "summary.tsv", sep="\t", index=False)
    for fa in sorted(A.glob("genes_*.tsv")):
        sp = fa.stem.removeprefix("genes_")
        ga = pd.read_csv(fa, sep="\t", dtype=str)
        gb = pd.read_csv(B / f"genes_{sp}.tsv", sep="\t", dtype=str)
        ga, gb = ga[ga.status == "OK"], gb[gb.status == "OK"]
        ka = ga[["gene_id"] + test_cols(ga, TESTS_A) + [c for c in COUNTS if c in ga]].rename(
            columns={c: "A_" + c for c in COUNTS})
        kb = gb[["gene_id"] + test_cols(gb, TESTS_B) + [c for c in gb.columns if c.startswith("decomp_")]
                + [c for c in COUNTS if c in gb]].rename(columns={c: "B_" + c for c in COUNTS})
        g = ka.merge(kb, on="gene_id", how="outer")
        for t in TESTS_A + TESTS_B:  # genes absent from one run are not tested by its tests
            g[f"tested_{t}"] = g[f"tested_{t}"].fillna("False")
            for c in [c for c in g.columns if c.startswith("candidate_") and c.endswith(t)]:
                g[c] = g[c].fillna("False")
        g["species"] = sp
        g.to_csv(out / f"genes_{sp}.tsv", sep="\t", index=False, na_rep="NA")
        for name in (f"sfs_{sp}.tsv", f"branch_decomposition_{sp}.tsv"):
            if (B / name).exists():
                shutil.copy(B / name, out / name)
        print(f"{sp}: run A {len(ga)} genes, run B {len(gb)} genes, union {len(g)}")


if __name__ == "__main__":
    main()
