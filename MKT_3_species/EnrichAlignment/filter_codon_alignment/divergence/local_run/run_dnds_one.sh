#!/usr/bin/env bash
# ==============================================================================
# run_dnds_one.sh — dNdSpiNpiS for ONE gene, parallel-safe
# ==============================================================================
#
# Companion to ../divergence_two_species/dNdSpiNpiS.sbatch for machines
# without SLURM. Each call is fully isolated (distinct input/output paths),
# so it is safe to run many in parallel via `xargs -P`.
#
# The clean per-contig TSV table is written DIRECTLY to <output_dir>/<gene>.out
# via -out= (dNdSpiNpiS writes exactly the path it is given, with no extra
# suffix appended) — this is the file merge_mkt_results.py --divergence-dir
# expects. The run banner/parameters go to <output_dir>/logs/<gene>.log
# instead, so the two are never confused (an earlier version of this pipeline
# captured both to the same <gene>.out file via shell redirection, which
# merge_mkt_results.py cannot parse as a TSV table).
#
# USAGE (single gene)
#   bash run_dnds_one.sh <fasta_path> <output_dir> <ingroup> <outgroup>
#
# USAGE (all genes, parallel — recommended)
#   find <input_dir> -maxdepth 1 -name '*.fasta' \
#     | xargs -P 12 -I{} bash run_dnds_one.sh {} <output_dir> <ingroup> <outgroup>
#
# <input_dir> is the output of
# ../divergence_two_species/input_preparation_for_dNdSpNpS.py.
# Safe to re-run — genes with a non-empty <gene>.out already present are
# skipped, so this resumes cleanly after an interruption.
#
# See also: ../README.md#local-parallel-execution-no-slurm
# ==============================================================================
set -uo pipefail

FASTA="$1"
OUT_DIR="$2"
INGROUP="$3"
OUTGROUP="$4"

BASENAME="$(basename "$FASTA" .fasta)"
OUT_FILE="${OUT_DIR}/${BASENAME}.out"
LOG_DIR="${OUT_DIR}/logs"
mkdir -p "$LOG_DIR"

if [ -s "$OUT_FILE" ]; then
    echo "[SKIP] $BASENAME"
    exit 0
fi

dNdSpiNpiS \
    -alignment_file="$FASTA" \
    -ingroup="$INGROUP" \
    -outgroup="$OUTGROUP" \
    -gc_bin=8 \
    -gapN_site=10 \
    -kappa=1 \
    -compute_distances=yes \
    -out="$OUT_FILE" > "${LOG_DIR}/${BASENAME}.log" 2>&1

if [ -s "$OUT_FILE" ]; then
    echo "[OK] $BASENAME"
    exit 0
fi

echo "[FAIL] $BASENAME"
exit 1
