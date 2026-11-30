#!/usr/bin/env python3
"""Shared codon utilities for the branch-specific divergence counts (option D).

`n_synonymous_max` is a line-by-line port of Bio++ (bpp-seq commit 267144a, 2013-01-29)
`CodonSiteTools::numberOfSynonymousDifferences(i, j, gc, minchange=true)`, the function that
dNdSpiNpiS 1.0 calls to split fixed differences into synonymous / non-synonymous
(verified: Python port reproduces dNdSpiNpiS fixN/fixS exactly on 3320/3320 genes, see
RAPPORT_expertise_comptage_branche.md section 2). Rule: among the mutational orders between two
codons, take the one with the MOST synonymous steps; orders whose intermediate codon is a stop
are skipped. As in Bio++, in the 3-difference case a partially counted stop-passing order is
not discarded before taking the maximum (kept identical on purpose, for consistency).

Standard genetic code only (nuclear genes).

Also provides `read_alignments`, which reads per-gene FASTA files from a directory OR directly
from a .tar.gz archive (the Zenodo dataset `alignments_branch_specific_<species>.tar.gz`).
"""
import io
import tarfile
from pathlib import Path

BASES = "ACGT"
_T = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
GENETIC_CODE = {a + b + c: _AAS[16 * i + 4 * j + k]
                for i, a in enumerate(_T) for j, b in enumerate(_T) for k, c in enumerate(_T)}


def is_clean(codon):
    return len(codon) == 3 and all(ch in BASES for ch in codon)


def is_stop(codon):
    return GENETIC_CODE[codon] == "*"


def _syn(a, b):
    return GENETIC_CODE[a] == GENETIC_CODE[b]


def n_synonymous_max(ci, cj):
    """Bio++ numberOfSynonymousDifferences(minchange=true): max synonymous steps over orders."""
    nd = sum(ci[k] != cj[k] for k in range(3))
    if nd == 0:
        return 0
    if nd == 1:
        return 1 if _syn(ci, cj) else 0
    if nd == 2:
        if _syn(ci, cj):
            return 2
        if ci[0] == cj[0]:
            t1, t2 = ci[0] + cj[1] + ci[2], ci[0] + ci[1] + cj[2]
        elif ci[1] == cj[1]:
            t1, t2 = cj[0] + ci[1] + ci[2], ci[0] + ci[1] + cj[2]
        else:
            t1, t2 = cj[0] + ci[1] + ci[2], ci[0] + cj[1] + ci[2]
        path = [0, 0]
        for k, t in enumerate((t1, t2)):
            if not is_stop(t):
                path[k] += _syn(ci, t) + _syn(t, cj)
        return max(path)
    t100, t010, t001 = cj[0] + ci[1] + ci[2], ci[0] + cj[1] + ci[2], ci[0] + ci[1] + cj[2]
    t110, t101, t011 = cj[0] + cj[1] + ci[2], cj[0] + ci[1] + cj[2], ci[0] + cj[1] + cj[2]
    path = [0] * 6
    for first, seconds, idx in ((t100, (t110, t101), (0, 1)),
                                (t010, (t110, t011), (2, 3)),
                                (t001, (t101, t011), (4, 5))):
        if not is_stop(first):
            if _syn(ci, first):
                path[idx[0]] += 1
                path[idx[1]] += 1
            for sec, k in zip(seconds, idx):
                if not is_stop(sec):
                    path[k] += _syn(first, sec) + _syn(sec, cj)
    return max(path)


def classify_change(anc, der):
    """(N, S) for the change ancestral codon -> derived codon, dNdSpiNpiS rule."""
    nd = sum(anc[k] != der[k] for k in range(3))
    s = int(n_synonymous_max(anc, der))
    return nd - s, s


def parse_fasta_text(text):
    records, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(buf).upper()))
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name is not None:
        records.append((name, "".join(buf).upper()))
    return records


def read_alignments(path):
    """Yield (file_name, records) for every *.fasta in a directory or a .tar.gz archive."""
    path = Path(path)
    if path.is_dir():
        for f in sorted(path.glob("*.fasta")):
            yield f.name, parse_fasta_text(f.read_text())
    else:
        with tarfile.open(path, "r:gz") as tar:
            members = sorted((m for m in tar.getmembers()
                              if m.isfile() and m.name.endswith(".fasta")), key=lambda m: m.name)
            for m in members:
                text = io.TextIOWrapper(tar.extractfile(m), encoding="utf-8").read()
                yield Path(m.name).name, parse_fasta_text(text)


def split_records(records, focal):
    """Return (gene_id, focal_ref, [other refs (name, seq)], [allele seqs]).

    Reference records have exactly one '|' (e.g. 'Aegilops_mutica|Ammut_...'); allele records
    have more ('<gene_id>|sp|<individual>|Allele_1|CDS'). The gene_id is the first field of the
    allele headers, which is the gene_id used in Files S7-S10.
    """
    refs = [(h.split("|")[0], s) for h, s in records if h.count("|") == 1]
    alleles = [(h, s) for h, s in records if h.count("|") != 1]
    focal_refs = [s for n, s in refs if n == focal]
    if len(focal_refs) != 1:
        raise ValueError(f"expected exactly one '{focal}|...' reference, found {len(focal_refs)}")
    others = [(n, s) for n, s in refs if n != focal]
    if len(others) != 2:
        raise ValueError(f"expected 2 non-focal references, found {len(others)}")
    gene_id = alleles[0][0].split("|")[0] if alleles else None
    return gene_id, focal_refs[0], others, [s for _, s in alleles]


def fixed_differences_bpp(site_in, site_out, i, j):
    """Port of Bio++ (bpp-seq 267144a) CodonSiteTools::fixedDifferences -> (N, S).

    site_in / site_out: codons of each group at this codon site; i / j: consensus codons.
    A position where either group is polymorphic is not a fixed difference; the N/S split of the
    remaining positions follows Bio++'s own (ad hoc) rules. This is what dNdSpiNpiS uses for
    fixN / fixS (reproduced exactly on 3320/3320 genes).
    """
    ntot = sum(i[k] != j[k] for k in range(3))
    if ntot == 0:
        return 0, 0
    ns = int(n_synonymous_max(i, j)); na = ntot - ns; nfix = ntot
    t = [False] * 3
    for p in range(3):
        if (len({c[p] for c in site_in}) > 1 or len({c[p] for c in site_out}) > 1) and i[p] != j[p]:
            t[p] = True; nfix -= 1
    test1, test2, test3 = t
    if nfix == 0:
        return 0, 0
    if nfix < ntot:
        if na == 0:
            ns = nfix
        if ns == 0:
            na = nfix
        else:
            if ntot == 3 and nfix == 1:
                if test1 and test2: na, ns = 0, 1
                if test1 and test3: na, ns = 1, 0
                if test2 and test3: na -= 1; ns -= 1
            if nfix == 2:
                if test1: na, ns = 1, 1
                if test2: na -= 1
                if test3: ns -= 1
        if ntot == 2:
            if test1:
                if i[1] == j[1]: na -= 1
                else: ns -= 1
            if test2: na -= 1
            if test3: ns -= 1
    return na, ns
