#!/usr/bin/env python3
"""
mask_allgap_codons.py
======================
Replace fully-gapped codon columns (every sequence == '---' at that codon)
with 'NNN' in every codeml_input/cleaned.fasta under a VESPA gene-tree root.

WHY THIS IS NEEDED
  VESPA's codeml_setup (GenerateCodemlWorkspace.pl) hard-rejects any alignment
  containing a codon column where ALL sequences are gaps:
      "Alignment::load failed: no sequence in site N ... exiting"
  filter_codon_alignment.py normally prevents this by replacing uninformative
  codons (including all-gap ones) with NNN before the divergence/polymorphism
  split. If that step was skipped, or if raw MACSE output otherwise still
  contains genuine shared-indel columns, codeml_setup fails on essentially
  every gene.

  This script is the minimal, targeted fix: it only touches codons where
  EVERY sequence is a gap. PAML/codeml treats N as missing data (frame
  preserved, column excluded from the likelihood), so this is safe and does
  not discard any real substitution information — it only unblocks VESPA.

  Safe to run unconditionally (idempotent no-op) even when
  filter_codon_alignment.py already ran and no all-gap codons remain.

USAGE
  # Run automatically at the end of branch_table.sh — no manual step needed.
  # To run standalone on an existing codeml_inputs/ root:
  python mask_allgap_codons.py --root-dir codeml_inputs/
"""
import argparse
import glob
import sys


def process(path: str) -> bool:
    """Mask all-gap codons in one FASTA file in place. Returns True if changed."""
    names, seqs = [], []
    with open(path) as fh:
        name = None
        buf: list[str] = []
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs.append("".join(buf))
                names.append(line[1:])
                buf = []
                name = line
            else:
                buf.append(line)
        if name is not None:
            seqs.append("".join(buf))

    if not seqs:
        return False

    length = len(seqs[0])
    if any(len(s) != length for s in seqs):
        return False

    n_codons = length // 3
    changed = 0
    seq_lists = [list(s) for s in seqs]
    for c in range(n_codons):
        i0 = c * 3
        if all(s[i0:i0 + 3] == "---" for s in seqs):
            for sl in seq_lists:
                sl[i0] = sl[i0 + 1] = sl[i0 + 2] = "N"
            changed += 1

    if changed == 0:
        return False

    with open(path, "w") as fh:
        for name, sl in zip(names, seq_lists):
            fh.write(">" + name + "\n")
            s = "".join(sl)
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    return True


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "-r", "--root-dir", required=True, metavar="DIR",
        help="Root directory containing Inferred_Genetree_*/ dirs "
             "(output from gene_tree.sh + branch_table.sh)",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    pattern = args.root_dir.rstrip("/") + "/Inferred_Genetree_*/*/codeml_input/cleaned.fasta"
    files = glob.glob(pattern)
    if not files:
        sys.exit(f"ERROR: No codeml_input/cleaned.fasta files found under {args.root_dir}")

    n_changed = 0
    for f in files:
        try:
            if process(f):
                n_changed += 1
        except Exception as exc:
            print(f"[ERROR] {f}: {exc}", file=sys.stderr)

    print(f"Processed {len(files)} cleaned.fasta file(s), masked all-gap codons in {n_changed}.")


if __name__ == "__main__":
    main()
