#!/usr/bin/env python3
"""Which implementation choices make option D and MKado differ?

Starting from option D, MKado's rules are switched on one at a time; each variant is compared
gene by gene with the real MKado output (branch_counts_mkado.py):
  R1 codon_pol  : polarize by whole-codon membership (MKado polarize_fixed_difference): fixed
                  codon A != B; ingroup lineage only if the O codon == B codon; if O == A it is
                  the B lineage; otherwise the WHOLE codon is unpolarized.
  R2 codon_poly : a codon is used for divergence only if every clean focal allele carries the
                  SAME codon (MKado is_fixed_between); option D only drops the polymorphic position.
  R3 no_ref     : the focal state is the alleles only (MKado ingroup); option D also uses the focal
                  reference sequence (state + polymorphism check).
  R4 min_N path : MKado min-replacement path (stop-passing orders skipped) instead of the Bio++ /
                  dNdSpiNpiS max-synonymous rule.
  (MKado also treats stop codons as missing data: done in all variants with R1.)
Usage: python optionD_vs_mkado_rules.py --alignments-dir <dir with *.tar.gz> --mkado-dir <test_results> --out rules.tsv
"""
import argparse
import csv
import sys
from itertools import permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from codon_tools import BASES, GENETIC_CODE, classify_change, is_clean, read_alignments, split_records  # noqa: E402
from branch_counts_optionD import consensus  # noqa: E402

FOCAL = {"speltoides": "Aegilops_speltoides", "mutica": "Aegilops_mutica",
         "tauschii": "Aegilops_tauschii", "urartu": "Triticum_urartu"}


def min_n(anc, der):
    diffs = [i for i in range(3) if anc[i] != der[i]]
    best = None
    for order in permutations(diffs):
        cur = list(anc); n = 0; ok = True
        for k, pos in enumerate(order):
            old = "".join(cur); cur[pos] = der[pos]; new = "".join(cur)
            if GENETIC_CODE[new] == "*" and k < len(order) - 1:
                ok = False; break
            n += GENETIC_CODE[old] != GENETIC_CODE[new]
        if ok and (best is None or n < best):
            best = n
    return None if best is None else (best, len(diffs) - best)


def clean_nostop(c):
    return is_clean(c) and GENETIC_CODE[c] != "*"


def count(A, B, O, alleles, codon_pol, codon_poly, no_ref, path_minN):
    dn = ds = 0
    for k in range(len(A) // 3):
        a, b, o = A[3*k:3*k+3], B[3*k:3*k+3], O[3*k:3*k+3]
        ok = clean_nostop if codon_pol else is_clean
        called = [s[3*k:3*k+3] for s in alleles if ok(s[3*k:3*k+3])]
        if not (ok(b) and ok(o)) or not called:
            continue
        if no_ref:
            if codon_poly and len(set(called)) > 1:
                continue
            focal = consensus(called)  # same consensus as option D
            pool = called
        else:
            if not ok(a):
                continue
            focal, pool = a, called + [a]
            if codon_poly and len(set(pool)) > 1:
                continue
        poly = [p for p in range(3) if len({c[p] for c in pool}) > 1]
        if codon_pol:
            if len(set(pool)) > 1 or focal == b:
                continue  # MKado: fixed only if ingroup monomorphic at codon level
            if o == b:
                anc = b
            else:
                continue  # O == focal (B lineage) or all differ (unpolarized codon)
        else:
            x = list(focal)
            for p in range(3):
                if p in poly:
                    continue
                bs = (focal[p], b[p], o[p]); sh = [z for z in set(bs) if bs.count(z) >= 2]
                if sh:
                    x[p] = sh[0]
            anc = "".join(x)
            if GENETIC_CODE[anc] == "*" or GENETIC_CODE[focal] == "*":
                continue  # same stop rule as branch_counts_optionD.py
        if anc == focal:
            continue
        r = min_n(anc, focal) if path_minN else classify_change(anc, focal)
        if r is None:
            continue
        dn += r[0]; ds += r[1]
    return dn, ds


VARIANTS = [  # option D no longer uses the focal reference (R3 is now part of option D)
    ("option D", dict(codon_pol=False, codon_poly=False, no_ref=True, path_minN=False)),
    ("+R4 min-N path", dict(codon_pol=False, codon_poly=False, no_ref=True, path_minN=True)),
    ("+R2 whole-codon polymorphism", dict(codon_pol=False, codon_poly=True, no_ref=True, path_minN=True)),
    ("+R1 codon-level polarization (= MKado)", dict(codon_pol=True, codon_poly=True, no_ref=True, path_minN=True)),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignments-dir", required=True)
    ap.add_argument("--mkado-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-missing-seq", type=float, default=0.5)
    a = ap.parse_args()
    out = []
    for sp, focal in FOCAL.items():
        with open(Path(a.mkado_dir) / f"mkado_{sp}.tsv") as f:
            mk = {r["file"]: (int(r["Dn_mkado"]), int(r["Ds_mkado"])) for r in csv.DictReader(f, delimiter="\t")}
        tot = {v: [0, 0, 0, 0] for v, _ in VARIANTS}  # Dn, Ds, genes identical to MKado, n genes
        mk_tot = [0, 0]
        for fn, rec in read_alignments(Path(a.alignments_dir) / f"alignments_branch_specific_{sp}.tar.gz"):
            if fn not in mk:
                continue
            _g, A, others, alleles = split_records(rec, focal)
            (_, B), (_, O) = others
            kept = [s for s in alleles if sum(ch not in BASES for ch in s) / len(s) <= a.max_missing_seq]
            mk_tot[0] += mk[fn][0]; mk_tot[1] += mk[fn][1]
            for name, kw in VARIANTS:
                dn, ds = count(A, B, O, kept, **kw)
                t = tot[name]; t[0] += dn; t[1] += ds; t[2] += (dn, ds) == mk[fn]; t[3] += 1
        print(f"== {sp}: real MKado Dn={mk_tot[0]} Ds={mk_tot[1]}")
        for name, _ in VARIANTS:
            t = tot[name]
            print(f"   {name:42s} Dn={t[0]:6d} Ds={t[1]:6d}  genes identical to MKado: {t[2]}/{t[3]} ({100*t[2]/t[3]:.1f} %)")
            out.append(dict(species=sp, variant=name, Dn=t[0], Ds=t[1], mkado_Dn=mk_tot[0], mkado_Ds=mk_tot[1],
                            genes_identical_to_mkado=t[2], n_genes=t[3]))
    with open(a.out, "w") as f:
        f.write("\t".join(out[0]) + "\n")
        for r in out:
            f.write("\t".join(str(r[k]) for k in out[0]) + "\n")


if __name__ == "__main__":
    main()
