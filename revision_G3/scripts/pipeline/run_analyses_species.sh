#!/usr/bin/env bash
# ==============================================================================
# run_analyses_species.sh — all R analyses for one species (after the CODEML run)
# ==============================================================================
# Run from revision_G3/ on the host (R >= 4.2 with dplyr, readr, tidyr, purrr,
# ggplot2, patchwork, ggrepel, coin, ComplexUpset). Requires
# outputs/codeml/<species>/03_parsed/ (scripts/pipeline/run_codeml_species.sh).
#
# USAGE   bash scripts/pipeline/run_analyses_species.sh <species> [n_boot] [seed]
# ==============================================================================
set -euo pipefail
SPECIES="${1:?species required}"
NBOOT="${2:-10000}"
SEED="${3:-20261103}"
mkdir -p outputs/logs
for s in revision_analyses reevaluation_A_vs_B shortlist_and_concordance; do
    echo "[$(date '+%F %T')] $s $SPECIES"
    Rscript "scripts/analysis/$s.R" "$SPECIES" "$NBOOT" "$SEED" > "outputs/logs/${s}_${SPECIES}.log" 2>&1
done
echo "[$(date '+%F %T')] check_B_vs_C $SPECIES"
Rscript scripts/analysis/check_B_vs_C.R "$SPECIES" > "outputs/logs/check_B_vs_C_${SPECIES}.log" 2>&1
echo "[$(date '+%F %T')] done $SPECIES"
