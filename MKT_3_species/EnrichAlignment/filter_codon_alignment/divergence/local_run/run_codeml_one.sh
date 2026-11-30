#!/usr/bin/env bash
# ==============================================================================
# run_codeml_one.sh — codeml for ONE workspace directory, parallel-safe
# ==============================================================================
#
# Companion to run_codeml/run_codeml.sbatch for machines without SLURM. Each
# codeml call is fully isolated in its own workspace directory with no shared
# external state (no environment activation, unlike codeml_setup), so it is
# safe to run many in parallel via `xargs -P`.
#
# IMPORTANT: codeml normally exits with a NON-ZERO status after printing
# "end of tree file" even on a fully successful single-tree run (this is
# PAML's own end-of-input signal, not a failure). Do NOT gate success on the
# exit code — this script instead checks the 'out' file for a completed
# log-likelihood line, which is what actually indicates success.
#
# USAGE (single workspace)
#   bash run_codeml_one.sh <workspace_dir>
# where <workspace_dir> contains codeml.ctl, align.phy, tree (i.e. one of the
# Omega0_5/ directories produced by correction_codeml.sh).
#
# USAGE (all workspaces from both taskfarm files, parallel — recommended)
#   sed -n 's/^cd \(.*\); codeml$/\1/p' \
#       <root>/codeml_taskfarm_fullpath.sh \
#       <root>/codeml_taskfarm_fullpath_site_model.sh \
#     | xargs -P 12 -I{} bash run_codeml_one.sh {}
#
# Safe to re-run over the same list — workspaces with a valid 'out' already
# present are skipped, so this resumes cleanly after an interruption.
#
# See also: ../README.md#local-parallel-execution-no-slurm
# ==============================================================================
set -uo pipefail

DIR="$1"

if [ -s "${DIR}/out" ] && grep -q '^lnL' "${DIR}/out" 2>/dev/null; then
    echo "[SKIP] $DIR"
    exit 0
fi

(cd "$DIR" && codeml > /dev/null 2>&1)

if [ -s "${DIR}/out" ] && grep -q '^lnL' "${DIR}/out"; then
    echo "[OK] $DIR"
    exit 0
fi

echo "[FAIL] $DIR"
exit 1
