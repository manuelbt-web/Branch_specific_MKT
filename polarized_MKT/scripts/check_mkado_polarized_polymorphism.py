"""How many polymorphic codons would MKado's polarized MK test leave out of Pn/Ps?

MKado (analysis/polarized.py, core/alignment.py `ingroup_ancestral_codons`, v0.7.0) counts an ingroup
polymorphism in the polarized test only if the ancestral codon can be set with the outgroups:
outgroup-1 codon == outgroup-2 codon, or outgroup-2 codon is one of the ingroup codons. Otherwise the
polymorphism is "unpolarized" and not used for the ingroup-lineage test (pn_unpolarized / ps_unpolarized).
mktbranch uses the same Pn/Ps for the two-species and the branch-specific tests.

This script applies mktbranch's filters, then counts the polymorphic codons kept by mktbranch that
MKado's rule would leave out (codon-level count; with one sequence per outgroup, MKado's
"ancestral polymorphism" case cannot occur).

Usage: pixi run python scripts/check_mkado_polarized_polymorphism.py config/four_species.yaml
"""
import sys
from pathlib import Path

import yaml

from mktbranch.cli import split_roles
from mktbranch.codon import BASES, is_clean, read_alignments
from mktbranch.core import Filters

cfgp = Path(sys.argv[1])
cfg = yaml.safe_load(cfgp.read_text())
for spname, sp in cfg["species"].items():
    sp = dict(sp)
    if not sp.get("outgroup2"):
        continue
    flt = Filters(**{**cfg.get("filters", {}), **sp.get("filters", {})})
    poly = left_out = 0
    for fname, records in read_alignments(str((cfgp.parent / sp["alignments"]).resolve())):
        try:
            _, alleles, o1, o2 = split_roles(records, sp, fname)
        except ValueError:
            continue
        seqs = [s for _, s in alleles if sum(ch not in BASES for ch in s) / max(len(s), 1) <= flt.max_missing_seq]
        n = len(seqs)
        if n < 2:
            continue
        for k in range(len(o1) // 3):
            b, o = o1[3*k:3*k+3], o2[3*k:3*k+3]
            called = [s[3*k:3*k+3] for s in seqs if is_clean(s[3*k:3*k+3])]
            if (not is_clean(b) or not is_clean(o) or len(called) < flt.min_called_alleles
                    or n - len(called) > flt.max_missing_site * n):
                continue
            alle = set(called)
            if len(alle) < 2:
                continue
            nb = [len({c[p] for c in called}) for p in range(3)]
            if flt.biallelic_only and max(nb) > 2:
                continue
            poly += 1
            if not (b == o or o in alle):
                left_out += 1
    print(f"{spname}: polymorphic codons used by mktbranch {poly}; left out of MKado's polarized test "
          f"{left_out} ({100 * left_out / max(poly, 1):.1f} %)")
