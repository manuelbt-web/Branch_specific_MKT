#!/usr/bin/env python3
"""Branch-specific divergence counts with MKado's polarized MK test (comparison with option D).

ingroup   = focal alleles with <= --max-missing-seq missing characters (same filter as option D)
outgroup1 = first non-focal reference, outgroup2 = second one. The ingroup-lineage counts
            (dn_ingroup / ds_ingroup) do not depend on which of the two is outgroup1: a fixed
            difference is put on the ingroup lineage only if both outgroups share the same codon.
MKado decides per CODON (see RAPPORT_expertise_comptage_branche.md section 6): a codon is fixed
only if every clean ingroup codon is identical; polarization by codon membership; S/N by the
min-replacement path; any non-ACGT base makes the codon missing for that sequence.

Requires MKado (tested: github.com/kr-colab/mkado commit 07af994, v0.7.0) importable, e.g.
  pip install mkado   or   --mkado-src <clone>/src
Usage:
  python branch_counts_mkado.py --alignments <dir|tar.gz> --focal Aegilops_speltoides --out mk.tsv
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from codon_tools import BASES, read_alignments, split_records  # noqa: E402

COLUMNS = ["file", "gene_id", "focal", "ref_out1", "ref_out2", "n_alleles_kept",
           "Dn_mkado", "Ds_mkado", "Dn_unpol_mkado", "Ds_unpol_mkado",
           "Dn_out1_mkado", "Ds_out1_mkado", "stop_blocked_pairs"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignments", required=True)
    ap.add_argument("--focal", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-missing-seq", type=float, default=0.5)
    ap.add_argument("--mkado-src", default=None, help="path to MKado src/ if not installed")
    a = ap.parse_args()
    if a.mkado_src:
        sys.path.insert(0, a.mkado_src)
    from mkado.analysis.polarized import polarized_mk_test
    from mkado.core.sequences import Sequence, SequenceSet

    def sset(seqs, tag):
        return SequenceSet([Sequence(f"{tag}{i}", s) for i, s in enumerate(seqs)])

    n_ok = n_err = 0
    with open(a.out, "w") as fo:
        fo.write("\t".join(COLUMNS) + "\n")
        for fname, records in read_alignments(a.alignments):
            try:
                gene_id, _A, others, alleles = split_records(records, a.focal)
                kept = [s for s in alleles
                        if sum(ch not in BASES for ch in s) / max(len(s), 1) <= a.max_missing_seq]
                if not kept:
                    raise ValueError("no focal allele left after missing-data filter")
                (n1, o1), (n2, o2) = others
                r = polarized_mk_test(sset(kept, "a"), sset([o1], "b"), sset([o2], "o"))
            except Exception as e:  # noqa: BLE001
                print(f"[SKIP] {fname}: {type(e).__name__}: {e}", file=sys.stderr)
                n_err += 1
                continue
            row = dict(file=fname, gene_id=gene_id, focal=a.focal, ref_out1=n1, ref_out2=n2,
                       n_alleles_kept=len(kept), Dn_mkado=r.dn_ingroup, Ds_mkado=r.ds_ingroup,
                       Dn_unpol_mkado=r.dn_unpolarized, Ds_unpol_mkado=r.ds_unpolarized,
                       Dn_out1_mkado=r.dn_outgroup, Ds_out1_mkado=r.ds_outgroup,
                       stop_blocked_pairs=r.stop_blocked_pairs)
            fo.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
            n_ok += 1
    print(f"{a.focal}: {n_ok} genes written to {a.out} ({n_err} skipped)")


if __name__ == "__main__":
    main()
