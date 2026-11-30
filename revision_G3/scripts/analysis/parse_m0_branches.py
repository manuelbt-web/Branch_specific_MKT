#!/usr/bin/env python3
"""
parse_m0_branches.py
====================
Parse the per-branch table of codeml M0 runs (model=0, NSsites=0) and write
one row per (gene x branch) with the UNROUNDED expected substitution counts
N*dN and S*dS printed by codeml.

Companion to parse_results.py, which only extracts lnL and omega from M0.
Needed for the G3 revision (reviewer points 2, 3, 5, 6): divergence for both
the "two-species" arm (focal + outgroup branches) and the "branch-specific"
arm (focal branch only) is taken from the SAME M0 fit, so only branch
assignment varies.

DIRECTORY STRUCTURE EXPECTED (same as parse_results.py)
  <input-dir>/Inferred_Genetree_<HOG>/<gene_id>/Codeml_Setup_codeml_input/
      cleaned/m0/Omega0_5/out

OUTPUT
  m0_branches_results.tsv
    gene_id         canonical gene id (pipeline suffixes stripped, same rule
                    as merge_mkt_results.py so it joins on gene_id)
    ortholog        HOG identifier
    branch          PAML branch label (e.g. 4..1)
    species_branch  species at the child node (or node_<N> for internal)
    t, N, S, dNdS, dN, dS
    NdN, SdS        N*dN and S*dS as printed by codeml (computed internally at
                    full precision, printed with 1 decimal; preferred over
                    N x dN recomputed from the 4-decimal dN)
    tree_length_dN, tree_length_dS
    lnL, omega_m0   (omega_m0 empty for --model branch)
    species_focal   foreground species (--model branch only)

USAGE
  python parse_m0_branches.py \\
      --input-dir  split_out/divergence/ \\
      --output     codeml_results/m0_branches_results.tsv

DEPENDENCIES
  pip install pandas
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import sys
from typing import Dict, List, Optional

import pandas as pd

# Reuse helpers from the existing pipeline scripts instead of duplicating them.
# PYTHONPATH must contain run_codeml/parse_results/ and branch_specific_MKT/.
from parse_results import (  # noqa: E402
    extract_path_info, _extract_lnL, _extract_node_species_map,
    _safe_float, parse_m0_out,
)
from merge_mkt_results import _canonical_id  # noqa: E402


_NUM = r"([\-0-9\.eE+NnAa]+)"

def _parse_m0_branch_table(txt: str, node_map: Dict[int, str]) -> List[Dict]:
    """
    Parse the 'dN & dS for each branch' table, including N*dN and S*dS:
      branch   t       N       S   dN/dS      dN      dS  N*dN  S*dS
      4..1   0.019  1475.9   579.1  0.0584  0.0011  0.0194   1.7  11.3
    """
    m = re.search(
        r"^\s*branch\s+t\s+N\s+S\s+dN/dS\s+dN\s+dS\s+N\*dN\s+S\*dS\s*$(.+?)(?:\n\s*\n\s*\n|tree length|\Z)",
        txt, re.MULTILINE | re.DOTALL | re.IGNORECASE,
    )
    if not m:
        return []
    rows: List[Dict] = []
    row_re = re.compile(r"(\d+)\.\.(\d+)" + (r"\s+" + _NUM) * 8)
    for line in m.group(1).splitlines():
        mm = row_re.match(line.strip())
        if not mm:
            continue
        child = int(mm.group(2))
        t, N, S, dnds, dN, dS, NdN, SdS = (_safe_float(mm.group(i)) for i in range(3, 11))
        rows.append({
            "branch": f"{mm.group(1)}..{child}",
            "species_branch": node_map.get(child, f"node_{child}"),
            "t": t, "N": N, "S": S, "dNdS": dnds, "dN": dN, "dS": dS,
            "NdN": NdN, "SdS": SdS,
        })
    return rows


def _tree_length(txt: str, which: str) -> Optional[float]:
    m = re.search(rf"tree length for {which}:\s*([0-9\.eE+\-]+)", txt)
    return _safe_float(m.group(1)) if m else None


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input-dir", required=True, metavar="DIR")
    p.add_argument("-o", "--output", required=True, metavar="TSV")
    p.add_argument("--model", choices=("m0", "branch"), default="m0",
                   help="m0: cleaned/m0 runs (one omega for all branches). "
                        "branch: cleaned_<species>/model_branch runs "
                        "(foreground omega on the focal branch).")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    base_dir = os.path.abspath(args.input_dir)
    if not os.path.isdir(base_dir):
        sys.exit(f"ERROR: Input directory not found: {base_dir}")

    run_dir = ("cleaned", "m0") if args.model == "m0" else ("cleaned_*", "model_branch")
    pattern = os.path.join(base_dir, "**", "Inferred_Genetree_*", "*",
                           "Codeml_Setup_codeml_input", *run_dir,
                           "Omega0_5", "out")
    files = glob.glob(pattern, recursive=True)
    print(f"Found {len(files)} {args.model} out file(s)")

    out_rows: List[Dict] = []
    n_no_table = 0
    for f in files:
        info = extract_path_info(f)
        if not info["hog"] or not info["gene_id"]:
            continue
        with open(f, encoding="utf-8", errors="replace") as fh:
            txt = fh.read()
        branches = _parse_m0_branch_table(txt, _extract_node_species_map(txt))
        if not branches:
            n_no_table += 1
            print(f"  [WARN] no N*dN/S*dS table in {f}", file=sys.stderr)
            continue
        m0 = parse_m0_out(f)
        for b in branches:
            out_rows.append({
                "gene_id": _canonical_id(info["gene_id"]),
                "ortholog": info["hog"],
                "species_focal": info["species"],   # None for M0 runs
                **b,
                "tree_length_dN": _tree_length(txt, "dN"),
                "tree_length_dS": _tree_length(txt, "dS"),
                "lnL": m0.get("lnL_m0"),
                "omega_m0": m0.get("omega_m0") if args.model == "m0" else None,
            })

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    pd.DataFrame(out_rows).to_csv(args.output, sep="\t", index=False)
    print(f"Written: {args.output}  ({len(out_rows)} rows)")
    if n_no_table:
        print(f"  {n_no_table} file(s) without branch table — check warnings.")


if __name__ == "__main__":
    main()
