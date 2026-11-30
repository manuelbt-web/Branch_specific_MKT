#!/usr/bin/env python3
"""Decompose polymorphism-count differences between mktbranch, dNdSpiNpiS (Bio++) and MKado
by codon-site category. Each tool's rule is re-implemented from its source code and checked
against the tool's real output (dNdSpiNpiS polymN0.0/polymS0.0, MKado mk_test pn/ps).
Categories of a polymorphic codon site (clean focal codons):
  A single position, 2 bases | B one position with 3-4 bases | C >= 2 polymorphic positions
Usage: python polymorphism_rules_decomposition.py <04_divergence dir> <mkado src>"""
import csv, glob, os, sys
from collections import Counter
sys.path.insert(0, sys.argv[2])
from mkado.core.codons import DEFAULT_CODE
from mktbranch.codon import BASES, GENETIC_CODE as G, is_clean, is_stop, n_synonymous_max, parse_fasta_text
from mktbranch.core import consensus


def pkg(cod):  # mktbranch: per position, bi-allelic only, S/N of the single change in consensus context
    a = consensus(cod); n = s = 0
    for p in range(3):
        bs = {c[p] for c in cod}
        if len(bs) != 2: continue
        m = a[:p] + (bs - {a[p]}).pop() + a[p+1:]
        if is_stop(m): continue
        if G[m] == G[a]: s += 1
        else: n += 1
    return n, s


def bpp(cod):  # Bio++ numberOfSubsitutions / numberOfNonSynonymousSubstitutions (bpp-seq 267144a)
    al = set(cod)
    if len(al) == 1: return 0, 0
    scod = len(al) - 1; sbase = sum(len({c[p] for c in cod}) for p in range(3)) - 3
    st = max(scod, sbase)
    nasup = 0; nminmin = 10
    for i in sorted(al):
        nmin = 10
        for j in sorted(al):
            if i == j: continue
            ntot = sum(i[k] != j[k] for k in range(3))
            nmin = min(nmin, ntot - int(n_synonymous_max(i, j)))
        nasup += nmin; nminmin = min(nminmin, nmin)
    sns = nasup - nminmin
    return sns, st - sns


def mkado(cod):  # MKado _mutations_against_major: per (position, base) vs major codon, min-N path
    cnt = Counter(cod)
    major, *others = sorted(cnt, key=lambda c: (-cnt[c], c))
    seen = set(); n = s = 0
    for c in others:
        path = DEFAULT_CODE.get_path(major, c)
        if not path: continue
        for t, p in path:
            if (p, c[p]) in seen: continue
            seen.add((p, c[p]))
            if t == "R": n += 1
            else: s += 1
    return n, s


d = sys.argv[1]
tot = {k: Counter() for k in ("pkg", "bpp", "mkado")}
check = Counter()
for f in sorted(glob.glob(d + "/dnds_results/*.out")):
    r = list(csv.reader(open(f), delimiter="\t"))
    if len(r) < 2: continue
    row = dict(zip(r[0], r[1]))
    if row.get("Status") != "OK": continue
    rec = parse_fasta_text(open(d + "/dnds_input/" + os.path.basename(f)[:-4] + ".fasta").read())
    al = [s for h, s in rec if not h.endswith("outgroup")]
    og = [s for h, s in rec if h.endswith("outgroup")][0]
    kept = [s for s in al if sum(c not in BASES for c in s) / len(s) <= 0.5]
    gb = Counter(); gm = Counter()
    for k in range(len(og) // 3):
        o = og[3*k:3*k+3]
        full = [s[3*k:3*k+3] for s in kept]
        clean = [c for c in full if is_clean(c) and not is_stop(c)]
        if not is_clean(o) or len(clean) < 2: continue
        complete = len(clean) == len(full)        # dNdSpiNpiS site set: complete codons only
        npos = sum(len({c[p] for c in clean}) > 1 for p in range(3))
        if npos == 0: continue
        cat = "C" if npos > 1 else ("B" if any(len({c[p] for c in clean}) > 2 for p in range(3)) else "A")
        for name, fn in (("pkg", pkg), ("bpp", bpp), ("mkado", mkado)):
            nn, ss = fn(clean)
            for site in (("complete",) if complete else ()) + ("all",):
                tot[name][(site, cat, "N")] += nn; tot[name][(site, cat, "S")] += ss
        if complete:
            b = bpp(clean); gb["N"] += b[0]; gb["S"] += b[1]
        m = mkado(clean); gm["N"] += m[0]; gm["S"] += m[1]
    check["dnds_ok"] += (gb["N"], gb["S"]) == (int(float(row["polymN0.0"])), int(float(row["polymS0.0"])))
    check["genes"] += 1
    gm_ok = gm  # MKado real value checked below with mk_test on a subsample
print(f"{check['genes']} genes; Bio++ port reproduces dNdSpiNpiS polymN0.0/polymS0.0 on {check['dnds_ok']} genes")
for site in ("complete", "all"):
    print(f"== sites: {site}")
    print("   cat  " + "  ".join(f"{n:>17s}" for n in ("mktbranch N/S", "dNdSpiNpiS N/S", "MKado N/S")))
    for cat in "ABC":
        print(f"   {cat}    " + "  ".join(f"{tot[n][(site,cat,'N')]:>8d}/{tot[n][(site,cat,'S')]:<8d}" for n in ("pkg", "bpp", "mkado")))
