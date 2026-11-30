"""Count non-ACGT characters (other than gaps) in outgroups and focal alleles of the mktbranch inputs.

Answers: do ambiguity codes (N, R, Y...) explain the codeml / counting differences?
Result (four species, 2026-11-19): outgroups contain no N and no IUPAC code; focal alleles contain only N.

Usage: pixi run python scripts/check_ambiguities.py config/four_species.yaml
"""
import sys
from collections import Counter
from pathlib import Path

import yaml

from mktbranch.cli import split_roles
from mktbranch.codon import read_alignments

cfgp = Path(sys.argv[1])
cfg = yaml.safe_load(cfgp.read_text())
for spname, sp in cfg["species"].items():
    sp = dict(sp)
    path = (cfgp.parent / sp["alignments"]).resolve()
    out_chars, all_chars, n_codons, out_amb_codons, all_N = Counter(), Counter(), 0, 0, 0
    allele_codons = allele_amb = 0
    for fname, records in read_alignments(str(path)):
        try:
            gid, alleles, o1, o2 = split_roles(records, sp, fname)
        except ValueError:
            continue
        for o in (o1, o2):
            if o is None:
                continue
            out_chars.update(ch for ch in o if ch not in "ACGT-")
            for k in range(0, len(o) - 2, 3):
                c = o[k:k + 3]
                n_codons += 1
                if any(ch not in "ACGT-" for ch in c):
                    out_amb_codons += 1
        for _, s in alleles:
            all_chars.update(ch for ch in s if ch not in "ACGT-")
            for k in range(0, len(s) - 2, 3):
                c = s[k:k + 3]
                allele_codons += 1
                if any(ch not in "ACGTN-" for ch in c):
                    allele_amb += 1
    print(f"{spname}: outgroup non-ACGT chars {dict(out_chars)} ; codons with them {out_amb_codons}/{n_codons}")
    print(f"   alleles non-ACGT chars {dict(all_chars.most_common(8))} ; allele codons with IUPAC (not N) {allele_amb}/{allele_codons}")
