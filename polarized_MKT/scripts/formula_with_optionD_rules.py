#!/usr/bin/env python3
"""Colleague's "calcul distance" (3 pairwise fixN/fixS + D_AX = (D_AO + D_AB - D_BO)/2) computed
with ALL the option D rules, to see what still differs from option D.

Same filtering as branch_counts_optionD.py (alleles <=50 % missing, stop rules, joint masking,
focal state = allele consensus, polymorphic positions of the focal population excluded from the
three pairs INCLUDING B-O, focal reference ignored). Pairs are counted with the Bio++ rule of
dNdSpiNpiS (codon_tools.fixed_differences_bpp). Two variants:
  formula_c      : positions with 3 different bases left in (formula gives 0.5)
  formula_c_tri  : those positions also excluded from the three pairs (as option D does)
Remaining difference with option D = N/S classified in each pair instead of on X -> A.
Usage: python formula_with_optionD_rules.py --alignments-dir <dataset dir> --optionD-dir <test_results> --out out.tsv
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from codon_tools import BASES, fixed_differences_bpp, is_clean, read_alignments, split_records  # noqa: E402
from branch_counts_optionD import consensus, mask_stops  # noqa: E402

FOCAL = {"speltoides": "Aegilops_speltoides", "mutica": "Aegilops_mutica",
         "tauschii": "Aegilops_tauschii", "urartu": "Triticum_urartu"}


def pair(c1, c2, excl):
    """single-codon pair with forced non-fixed positions `excl` (emulates polymorphism there)."""
    site_in = [c1] + [c1[:p] + [b for b in "ACGT" if b != c1[p]][0] + c1[p+1:] for p in excl]
    return fixed_differences_bpp(site_in, [c2], c1, c2)


def gene(B, O, alleles, tol=20):
    kept = [mask_stops(s, tol)[0] for s in alleles if sum(ch not in BASES for ch in s) / len(s) <= 0.5]
    B, _, ib = mask_stops(B, tol); O, _, io = mask_stops(O, tol)
    if ib or io:
        return None
    res = {"c": [0.0, 0.0], "c_tri": [0.0, 0.0]}
    for k in range(len(B) // 3):
        b, o = B[3*k:3*k+3], O[3*k:3*k+3]
        called = [s[3*k:3*k+3] for s in kept if is_clean(s[3*k:3*k+3])]
        if not (is_clean(b) and is_clean(o)) or not called:
            continue
        a = consensus(called)
        poly = [p for p in range(3) if len({c[p] for c in called}) > 1]
        tri = [p for p in range(3) if p not in poly and len({a[p], b[p], o[p]}) == 3]
        for key, ex in (("c", poly), ("c_tri", poly + tri)):
            ab, ao, bo = pair(a, b, ex), pair(a, o, ex), pair(b, o, ex)
            res[key][0] += (ao[0] + ab[0] - bo[0]) / 2
            res[key][1] += (ao[1] + ab[1] - bo[1]) / 2
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignments-dir", required=True)
    ap.add_argument("--optionD-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for sp, focal in FOCAL.items():
        with open(Path(a.optionD_dir) / f"optionD_{sp}.tsv") as f:
            D = {r["file"]: r for r in csv.DictReader(f, delimiter="\t")}
        st = {k: dict(N=0.0, S=0.0, ident=0, nonint=0, neg=0) for k in ("c", "c_tri")}
        dN = dS = n = 0
        for fn, rec in read_alignments(Path(a.alignments_dir) / f"alignments_branch_specific_{sp}.tar.gz"):
            d = D.get(fn)
            if d is None or d["status"] != "OK":
                continue
            _g, _ref, others, alleles = split_records(rec, focal)
            (_, B), (_, O) = others
            g = gene(B, O, alleles)
            if g is None:
                continue
            n += 1; dn, ds = int(d["Dn_D"]), int(d["Ds_D"]); dN += dn; dS += ds
            for k, (fn_, fs_) in g.items():
                s = st[k]; s["N"] += fn_; s["S"] += fs_
                s["ident"] += abs(fn_ - dn) < 1e-9 and abs(fs_ - ds) < 1e-9
                s["nonint"] += (fn_ % 1 != 0) or (fs_ % 1 != 0)
                s["neg"] += fn_ < 0 or fs_ < 0
        print(f"== {sp}: {n} genes | option D Dn={dN} Ds={dS}")
        for k, lab in (("c", "formule + regles D (3 bases -> 0,5)"), ("c_tri", "formule + regles D + 3 bases exclues")):
            s = st[k]
            print(f"   {lab:40s} Dn={s['N']:.1f} Ds={s['S']:.1f} | genes identiques a D: {s['ident']}/{n} "
                  f"({100*s['ident']/n:.1f} %) | non entiers: {s['nonint']} | negatifs: {s['neg']}")
            rows.append(dict(species=sp, variant=k, n_genes=n, Dn=round(s["N"], 1), Ds=round(s["S"], 1),
                             optionD_Dn=dN, optionD_Ds=dS, genes_identical_to_D=s["ident"],
                             genes_non_integer=s["nonint"], genes_negative=s["neg"]))
    with open(a.out, "w") as f:
        f.write("\t".join(rows[0]) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in rows[0]) + "\n")


if __name__ == "__main__":
    main()
