#!/usr/bin/env bash
# ==============================================================================
# run_gene_tree_one.sh — VESPA infer_genetree for ONE gene, parallel-safe
# ==============================================================================
#
# gene_tree.sh (../codeml_inputs/gene_tree.sh) processes every gene from the
# SAME working directory, one at a time. VESPA itself writes a shared
# "infer_genetree.log" (and other transient state) into the current working
# directory during infer_genetree, so running several genes concurrently from
# that same directory silently corrupts or loses results for some genes —
# `docker run`/`vespa` may report exit code 0 with no output produced.
#
# This script gives each gene call its OWN throwaway working directory
# (a mktemp'd sibling of ROOT_DIR) so it is safe to run in parallel via
# `xargs -P`. Requires the `vespa` command to already be on PATH in the
# calling shell (e.g. inside a container built to include it — see
# ../Dockerfile.vespa or ../../../../../branch_specific_mkt image).
#
# USAGE (single gene)
#   bash run_gene_tree_one.sh <divergence_fasta_path> <species_tree_path> <root_output_dir>
#
# USAGE (all genes, parallel — recommended)
#   find <root_output_dir> -maxdepth 1 -name '*.fasta' \
#     | xargs -P 12 -I{} bash run_gene_tree_one.sh {} <species_tree_path> <root_output_dir>
#
# The HOG id is extracted from the input filename (must contain "HOG<digits>",
# which split_sequences_polymorphism_divergence.py's output always does).
# Output layout matches gene_tree.sh's convention:
#   <root_output_dir>/Inferred_Genetree_<HOG>/<gene_stem>/<gene_stem>.fasta
#   <root_output_dir>/Inferred_Genetree_<HOG>/<gene_stem>/<gene_stem>.tre
# so branch_table.sh can be run on <root_output_dir> exactly as documented.
#
# See also: ../README.md#local-parallel-execution-no-slurm
# ==============================================================================
set -euo pipefail

FASTA="$1"
SPECIES_TREE="$2"
ROOT="$3"

BASENAME="$(basename "$FASTA" .fasta)"
HOG="$(echo "$BASENAME" | grep -oE 'HOG[0-9]+' | head -1)"

if [ -z "$HOG" ]; then
    echo "[FAIL] no HOG id found in filename: $BASENAME"
    exit 1
fi

if [ -d "${ROOT}/Inferred_Genetree_${HOG}" ]; then
    echo "[SKIP] $HOG — already exists"
    exit 0
fi

WORKDIR="$(mktemp -d "${ROOT}/_tmp_${HOG}_XXXXXX")"
mkdir -p "${WORKDIR}/${HOG}"
cp "$FASTA" "${WORKDIR}/${HOG}/"

set +e
(cd "$WORKDIR" && vespa infer_genetree -input="${HOG}" -species_tree="$SPECIES_TREE" >"${WORKDIR}/vespa.log" 2>&1)
VESPA_RC=$?
set -e

if [ "$VESPA_RC" -eq 0 ] && [ -d "${WORKDIR}/Inferred_Genetree_${HOG}" ]; then
    # mv can transiently fail on some networked/bind-mounted filesystems under
    # concurrent load — retry a few times before giving up.
    MOVED=false
    for attempt in 1 2 3 4 5; do
        if mv "${WORKDIR}/Inferred_Genetree_${HOG}" "${ROOT}/" 2>"${WORKDIR}/mv.err"; then
            MOVED=true
            break
        fi
        sleep 0.3
    done
    if [ "$MOVED" = true ]; then
        echo "[OK] $HOG"
    else
        echo "[FAIL] $HOG — mv failed after retries"
        cat "${WORKDIR}/mv.err" >&2
    fi
else
    echo "[FAIL] $HOG — vespa exited $VESPA_RC or no output dir"
    cat "${WORKDIR}/vespa.log" >&2
fi

rm -rf "$WORKDIR" 2>/dev/null || true
