#!/usr/bin/env bash
# ==============================================================================
# run_codeml_setup_one.sh — VESPA codeml_setup for ONE gene, SEQUENTIAL ONLY
# ==============================================================================
#
# Unlike gene_tree.sh/run_gene_tree_one.sh, codeml_setup CANNOT be safely
# parallelized: it goes through `micromamba run -n <env>` (or an equivalent
# environment activation) to reach the Python-2.7 VESPA runtime, and
# micromamba/conda take an exclusive lock while activating an environment.
# Running more than ~2-3 codeml_setup calls concurrently causes most of them
# to silently fail (exit code 0, but no Codeml_Setup_codeml_input/ produced)
# due to lock contention — confirmed empirically, not a hypothetical risk.
#
# Run this SEQUENTIALLY over every gene directory instead:
#   find <root_dir> -mindepth 2 -maxdepth 2 -type d -name '*' \
#       | while read -r d; do bash run_codeml_setup_one.sh "$d"; done
# (~10-15 genes/min typical; a few thousand genes take on the order of an
# hour — this is the dominant wall-clock cost of the whole divergence
# pipeline on a single machine.)
#
# It is safe to re-run this over the same gene list — completed genes are
# skipped — so if the process is interrupted (including a full machine
# reboot), just re-launch the same loop to resume.
#
# USAGE
#   bash run_codeml_setup_one.sh <gene_dir>
# where <gene_dir> is a directory produced by gene_tree.sh + branch_table.sh,
# i.e. <root>/Inferred_Genetree_<HOG>/<gene_stem>/
#
# See also: ../README.md#local-parallel-execution-no-slurm
# ==============================================================================
set -uo pipefail

GENE_DIR="$1"
OUT_DIR="${GENE_DIR}/Codeml_Setup_codeml_input"

if [ -d "$OUT_DIR" ] && [ -n "$(find "$OUT_DIR" -mindepth 1 -print -quit 2>/dev/null)" ]; then
    echo "[SKIP] $(basename "$GENE_DIR")"
    exit 0
fi

for attempt in 1 2 3; do
    rm -rf "$OUT_DIR" "${GENE_DIR}/vespa_codeml_setup.log" "${GENE_DIR}/codeml_setup.log"
    (cd "$GENE_DIR" && vespa codeml_setup -input=codeml_input -branch_file=branch_table.txt \
        >"${GENE_DIR}/vespa_codeml_setup.log" 2>&1)
    if [ -d "$OUT_DIR" ] && [ -n "$(find "$OUT_DIR" -mindepth 1 -print -quit 2>/dev/null)" ]; then
        echo "[OK] $(basename "$GENE_DIR")"
        exit 0
    fi
    sleep 0.5
done

echo "[FAIL] $(basename "$GENE_DIR")"
cat "${GENE_DIR}/codeml_setup.log" 2>/dev/null >&2
exit 1
