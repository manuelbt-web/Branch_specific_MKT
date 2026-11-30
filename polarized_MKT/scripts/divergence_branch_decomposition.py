#!/usr/bin/env python3
"""Where do the fixed differences counted by the two-species test come from?

For a focal species A and its two-species outgroup B, every position counted as a fixed
difference A != B (same rules as option D: B and the third species O clean at that codon,
>= 1 clean focal allele, position not polymorphic in the focal alleles; focal state A = consensus
of the focal alleles, the focal reference sequence is NOT used) is assigned
with the third species O:
  O == B -> substitution on the focal branch (X -> A)
  O == A -> substitution on the outgroup branch (X -> B)
  otherwise (3 bases) -> unpolarizable
Output TSV: one row per (focal, outgroup) with counts and percentages, + N/S split of the
focal-branch and outgroup-branch parts (codon-level classification is not done here: the N/S
label is that of the single-position change between the two codons differing only at it).

Usage:
  python divergence_branch_decomposition.py --alignments-dir <dataset/alignments_branch_specific> \
      --out decomposition.tsv
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from codon_tools import BASES, GENETIC_CODE, is_clean, read_alignments, split_records  # noqa: E402
from branch_counts_optionD import consensus  # noqa: E402

CASES = [  # (archive species, focal reference, two-species outgroup, third species)
    ("speltoides", "Aegilops_speltoides", "Aegilops_mutica", "Aegilops_tauschii"),
    ("mutica", "Aegilops_mutica", "Aegilops_speltoides", "Aegilops_tauschii"),
    # two-species outgroups of the selfers: revision_G3/README.md lines 59-62
    ("tauschii", "Aegilops_tauschii", "Aegilops_longissima", "Triticum_urartu"),
    ("urartu", "Triticum_urartu", "Triticum_monococcum", "Aegilops_tauschii"),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignments-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-missing-seq", type=float, default=0.5)
    a = ap.parse_args()
    rows = []
    for sp, focal, outg, third in CASES:
        c = {k: 0 for k in ("focal_N", "focal_S", "outgroup_N", "outgroup_S", "unpolarized")}
        arch = Path(a.alignments_dir) / f"alignments_branch_specific_{sp}.tar.gz"
        for _fn, rec in read_alignments(arch):
            _g, _focal_ref_unused, others, alleles = split_records(rec, focal)
            o = dict(others); B, O = o[outg], o[third]
            kept = [s for s in alleles if sum(ch not in BASES for ch in s) / len(s) <= a.max_missing_seq]
            for k in range(len(B) // 3):
                cb, co = B[3*k:3*k+3], O[3*k:3*k+3]
                called = [s[3*k:3*k+3] for s in kept if is_clean(s[3*k:3*k+3])]
                if not (is_clean(cb) and is_clean(co)) or not called:
                    continue
                ca = consensus(called)
                for p in range(3):
                    if len({x[p] for x in called}) > 1 or ca[p] == cb[p]:
                        continue
                    if co[p] not in (ca[p], cb[p]):
                        c["unpolarized"] += 1
                        continue
                    anc, der = (cb, ca) if co[p] == cb[p] else (ca, cb)
                    mut = anc[:p] + der[p] + anc[p+1:]
                    ns = "S" if GENETIC_CODE[anc] == GENETIC_CODE[mut] else "N"
                    c[("focal_" if co[p] == cb[p] else "outgroup_") + ns] += 1
        tot = sum(c.values())
        rows.append(dict(focal=focal, outgroup_2sp=outg, third_species=third, n_differences=tot,
                         focal_branch=c["focal_N"] + c["focal_S"],
                         outgroup_branch=c["outgroup_N"] + c["outgroup_S"], **c,
                         pct_focal=round(100 * (c["focal_N"] + c["focal_S"]) / tot, 1),
                         pct_outgroup=round(100 * (c["outgroup_N"] + c["outgroup_S"]) / tot, 1),
                         pct_unpolarized=round(100 * c["unpolarized"] / tot, 1)))
        print(rows[-1])
    with open(a.out, "w") as f:
        f.write("\t".join(rows[0]) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in rows[0]) + "\n")


if __name__ == "__main__":
    main()
