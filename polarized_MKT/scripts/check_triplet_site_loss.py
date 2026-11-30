"""Codons usable with focal + outgroup 1 (pair) but lost when outgroup 2 is required (triplet).
Same filters as mktbranch (clean outgroup codons, missing-site filter on focal alleles).

Answers: do three-sequence methods use fewer sites than pairwise methods?
Result (four species, 2026-11-19): 3 / 189 / 16 / 48 codons lost (speltoides / mutica / tauschii / urartu), < 0.02 %.

Usage: pixi run python scripts/check_triplet_site_loss.py config/four_species.yaml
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
    flt = Filters(**{**cfg.get("filters", {}), **sp.get("filters", {})})
    pair = trip = 0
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
            b = o1[3*k:3*k+3]
            called = sum(1 for s in seqs if is_clean(s[3*k:3*k+3]))
            if not is_clean(b) or called < flt.min_called_alleles or n - called > flt.max_missing_site * n:
                continue
            pair += 1
            if is_clean(o2[3*k:3*k+3]):
                trip += 1
    print(f"{spname}: codons usable with outgroup 1 only {pair}; with both outgroups {trip}; "
          f"lost {pair - trip} ({100 * (pair - trip) / pair:.1f} %)")
