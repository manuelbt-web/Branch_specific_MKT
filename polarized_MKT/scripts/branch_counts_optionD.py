#!/usr/bin/env python3
"""Branch-specific divergence counts Dn / Ds on the focal branch X -> A ("option D").

Inputs: branch-specific codon alignments of one focal species (directory of *.fasta or the
dataset archive alignments_branch_specific_<species>.tar.gz). Each file holds the focal
alleles ('<gene>|sp|<ind>|Allele_k|CDS') and three references ('<Species>|<id>'): the focal
reference and two other species B, O.

The focal REFERENCE sequence is NOT used (user decision 2026-11-18): as in the two-species MKT
(dNdSpiNpiS, whose input holds the focal alleles + one outgroup only), the focal state and the
polymorphism come from the focal population alleles only.

Rules (validated with the user, 2026-11-18; see RAPPORT_expertise_comptage_branche.md):
  1. Focal alleles with > --max-missing-seq missing characters are dropped first
     (dNdSpiNpiS -gapN_seq default 0.5).
  2. Codon used only if B and O are clean (A/C/G/T) and at least --min-called-alleles focal
     alleles are clean at that codon (joint masking of the three species).
  3. A codon position is POLYMORPHIC if the clean focal alleles carry >1 base there; polymorphic
     positions are excluded from divergence (as dNdSpiNpiS does); the other positions of the
     codon are still used. Focal state A = consensus codon of the clean alleles (identical to
     every allele at the non-polymorphic positions, which are the only ones used).
  4. Ancestor X at each remaining position = base shared by >=2 of (A, B, O). If A, B, O all
     differ: position UNPOLARIZABLE -> excluded and reported apart. (Rule symmetric in B/O, so
     the order of the two non-focal species does not matter.)
  5. Codon X built (excluded positions take A's base, i.e. no change counted there); the change
     X -> A is classified N/S with the dNdSpiNpiS / Bio++ rule (max synonymous path).
     If X or A is a stop codon the codon is skipped and counted (n_codons_stop).
  6. Stop codons (user decision 2026-11-18, modelled on dNdSpiNpiS -tolerance_zone /
     -allow_internal_bc, Galaxy defaults 20 / 0):
     - a stop within --tolerance-zone codons of the first / last non-gap codon of its own
       sequence is tolerated and read as missing data for that sequence (TOLERANCE ZONE UNIT
       IS AN ASSUMPTION: Galaxy says "positions" without unit; codons are used here);
     - an internal stop in B or O (two-species sequences): with --allow-internal-bc 0 (default)
       the WHOLE GENE is rejected (status REJECTED_INTERNAL_STOP); with 1 the codon becomes NNN;
     - an internal stop in a focal allele (polymorphism sequence): that allele is read as
       missing data at that codon (MKado rule), whatever --allow-internal-bc.

Output: one TSV row per gene.
Usage:
  python branch_counts_optionD.py --alignments <dir|tar.gz> --focal Aegilops_speltoides --out D.tsv
  python branch_counts_optionD.py --self-test
"""
import argparse
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from codon_tools import (BASES, classify_change, is_clean, is_stop,  # noqa: E402
                         read_alignments, split_records)

COLUMNS = ["file", "gene_id", "focal", "ref_B", "ref_O", "status", "n_alleles_kept", "n_codons",
           "n_codons_masked", "n_codons_used", "n_poly_positions", "n_unpolarized_positions",
           "n_codons_changed", "n_codons_multi_change", "n_codons_stop",
           "n_stops_tolerated_zone", "n_stops_internal_alleles_masked", "n_stops_internal_BO",
           "Dn_D", "Ds_D"]


def consensus(codons):
    cnt = Counter(codons)
    return min(cnt, key=lambda c: (-cnt[c], c))  # most frequent, ties broken alphabetically


def mask_stops(seq, tolerance_zone):
    """Return (seq with stop codons -> NNN, n_stops_in_tolerance_zone, n_internal_stops)."""
    codons = [seq[3*k:3*k+3] for k in range(len(seq) // 3)]
    non_gap = [k for k, c in enumerate(codons) if any(ch != "-" for ch in c)]
    if not non_gap:
        return seq, 0, 0
    first, last = non_gap[0], non_gap[-1]
    out, n_tol, n_int = list(codons), 0, 0
    for k, c in enumerate(codons):
        if is_clean(c) and is_stop(c):
            if k - first < tolerance_zone or last - k < tolerance_zone:
                n_tol += 1
            else:
                n_int += 1
            out[k] = "NNN"
    return "".join(out) + seq[3 * len(codons):], n_tol, n_int


def count_gene(B, O, alleles, max_missing_seq=0.5, min_called=1, tolerance_zone=20, allow_internal_bc=0):
    kept = [s for s in alleles if sum(ch not in BASES for ch in s) / max(len(s), 1) <= max_missing_seq]
    r = dict(status="OK", n_alleles_kept=len(kept), n_codons=len(B) // 3, n_codons_masked=0,
             n_codons_used=0, n_poly_positions=0, n_unpolarized_positions=0, n_codons_changed=0,
             n_codons_multi_change=0, n_codons_stop=0, n_stops_tolerated_zone=0,
             n_stops_internal_alleles_masked=0, n_stops_internal_BO=0, Dn_D=0, Ds_D=0)
    masked_alleles = []
    for s in kept:
        m, nt, ni = mask_stops(s, tolerance_zone)
        masked_alleles.append(m)
        r["n_stops_tolerated_zone"] += nt
        r["n_stops_internal_alleles_masked"] += ni
    kept = masked_alleles
    B, ntb, nib = mask_stops(B, tolerance_zone)
    O, nto, nio = mask_stops(O, tolerance_zone)
    r["n_stops_tolerated_zone"] += ntb + nto
    r["n_stops_internal_BO"] = nib + nio
    if r["n_stops_internal_BO"] and not allow_internal_bc:
        r["status"] = "REJECTED_INTERNAL_STOP"
        return r
    for k in range(len(B) // 3):
        b, o = B[3*k:3*k+3], O[3*k:3*k+3]
        called = [s[3*k:3*k+3] for s in kept if is_clean(s[3*k:3*k+3])]
        if not (is_clean(b) and is_clean(o)) or len(called) < min_called:
            r["n_codons_masked"] += 1
            continue
        r["n_codons_used"] += 1
        a = consensus(called)
        x = list(a)
        for p in range(3):
            if len({c[p] for c in called}) > 1:
                r["n_poly_positions"] += 1
                continue
            bases = (a[p], b[p], o[p])
            shared = [z for z in set(bases) if bases.count(z) >= 2]
            if shared:
                x[p] = shared[0]
            else:
                r["n_unpolarized_positions"] += 1
        x = "".join(x)
        if x == a:
            continue
        if is_stop(x) or is_stop(a):
            r["n_codons_stop"] += 1
            continue
        n, s = classify_change(x, a)
        r["n_codons_changed"] += 1
        r["n_codons_multi_change"] += (n + s) >= 2
        r["Dn_D"] += n
        r["Ds_D"] += s
    return r


def self_test():
    pad = "ATG"
    cases = [  # (name, focal alleles, B, O, expected (Dn, Ds, n_unpolarized))
        ("synonyme simple", ["CTC", "CTC"], "CTT", "CTT", (0, 1, 0)),
        ("non-synonyme simple", ["ATT"], "CTT", "CTT", (1, 0, 0)),
        ("changement sur O", ["CTT"], "CTT", "CTC", (0, 0, 0)),
        ("changement sur B", ["CTT"], "CTC", "CTT", (0, 0, 0)),
        ("exemple O=CTC B=TTC A=TTG", ["TTG"], "TTC", "CTC", (1, 0, 0)),
        ("3 etats a une position", ["CTA"], "CTC", "CTT", (0, 0, 1)),
        ("position polymorphe exclue", ["CTC", "CTT"], "CTT", "CTA", (0, 0, 0)),
        ("polymorphe pos3, fixe pos1", ["ATC", "ATT"], "CTC", "CTC", (1, 0, 0)),
        ("gap chez B -> codon masque", ["CTC"], "---", "CTT", (0, 0, 0)),
        ("N chez O -> codon masque", ["CTC"], "CTT", "CTN", (0, 0, 0)),
        ("N chez un allele seulement", ["CTC", "CTN"], "CTT", "CTT", (0, 1, 0)),
        ("2 changements sur A (max synonymes)", ["ATG"], "CTT", "CTT", (1, 1, 0)),
    ]
    # stop-codon rules (tolerance_zone=0 so that the tested codon is internal)
    stop_cases = [  # (name, alleles, B, O, kwargs, expected (status, Dn, Ds))
        ("stop interne chez un allele -> allele ignore", ["CTC", "TAA"], "CTT", "CTT",
         dict(tolerance_zone=0), ("OK", 0, 1)),
        ("stop interne chez B -> gene rejete", ["CTC"], "TAA", "CTT",
         dict(tolerance_zone=0), ("REJECTED_INTERNAL_STOP", 0, 0)),
        ("stop interne chez B, allow_internal_bc=1 -> codon NNN", ["CTC"], "TAA", "CTT",
         dict(tolerance_zone=0, allow_internal_bc=1), ("OK", 0, 0)),
        ("stop chez O en zone de tolerance -> tolere (manquant)", ["CTC"], "CTT", "TAA",
         dict(tolerance_zone=20), ("OK", 0, 0)),
    ]
    ok = True
    for name, al, b, o, kw, exp in stop_cases:
        r = count_gene(pad + b + pad, pad + o + pad, [pad + s + pad for s in al], **kw)
        got = (r["status"], r["Dn_D"], r["Ds_D"])
        flag = "OK " if got == exp else "FAIL"
        ok &= got == exp
        print(f"[{flag}] {name}: attendu {exp}, obtenu {got}")
    for name, al, b, o, exp in cases:
        r = count_gene(pad + b, pad + o, [pad + s for s in al])
        got = (r["Dn_D"], r["Ds_D"], r["n_unpolarized_positions"])
        flag = "OK " if got == exp else "FAIL"
        ok &= got == exp
        print(f"[{flag}] {name}: attendu {exp}, obtenu {got}")
    print("self-test:", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignments", help="directory of *.fasta or .tar.gz archive")
    ap.add_argument("--focal", help="focal species name as in the reference header, e.g. Aegilops_speltoides "
                                    "(used only to recognise which reference to ignore)")
    ap.add_argument("--out", help="output TSV")
    ap.add_argument("--max-missing-seq", type=float, default=0.5)
    ap.add_argument("--min-called-alleles", type=int, default=1)
    ap.add_argument("--tolerance-zone", type=int, default=20,
                    help="codons from each sequence end where a stop is tolerated (dNdSpiNpiS Galaxy default 20; unit assumed = codons)")
    ap.add_argument("--allow-internal-bc", type=int, default=0, choices=(0, 1),
                    help="0: internal stop in B or O rejects the gene (dNdSpiNpiS default); 1: stop codon -> NNN")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        sys.exit(self_test())
    if not (a.alignments and a.focal and a.out):
        ap.error("--alignments, --focal and --out are required (or --self-test)")
    n_ok = n_err = 0
    with open(a.out, "w") as fo:
        fo.write("\t".join(COLUMNS) + "\n")
        for fname, records in read_alignments(a.alignments):
            try:
                gene_id, _focal_ref_unused, others, alleles = split_records(records, a.focal)
                (nb, B), (no, O) = others
                r = count_gene(B, O, alleles, a.max_missing_seq, a.min_called_alleles,
                               a.tolerance_zone, a.allow_internal_bc)
                if r["status"] != "OK":
                    r["Dn_D"] = r["Ds_D"] = "NA"
            except Exception as e:  # noqa: BLE001
                print(f"[SKIP] {fname}: {type(e).__name__}: {e}", file=sys.stderr)
                n_err += 1
                continue
            r.update(file=fname, gene_id=gene_id, focal=a.focal, ref_B=nb, ref_O=no)
            fo.write("\t".join(str(r[c]) for c in COLUMNS) + "\n")
            n_ok += 1
    print(f"{a.focal}: {n_ok} genes written to {a.out} ({n_err} skipped)")


if __name__ == "__main__":
    main()
