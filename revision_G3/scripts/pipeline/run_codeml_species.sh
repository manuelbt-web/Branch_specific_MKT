#!/usr/bin/env bash
# ==============================================================================
# run_codeml_species.sh — CODEML branch model + M0 for one focal species
# ==============================================================================
# Runs INSIDE the container built from environment/Dockerfile, with
# revision_G3/ mounted as /work. Chains the scripts of scripts/codeml/ in the
# order of scripts/codeml/README.md:
#
#   1  split      divergence sequences (3 species) from the enriched alignments
#   2  gene_tree  VESPA infer_genetree, one gene per call (parallel)
#   3  branch     branch_table.sh --target-species <focal> (+ NNN masking)
#   4  setup      VESPA codeml_setup, one gene per call (SEQUENTIAL ONLY)
#   5  correct    correction_codeml.sh --mode all --models m0
#   6  codeml     branch model + M0 workspaces (parallel)
#   7  parse      per-branch N·dN, S·dS, t for both models
#
# Every step skips work already done, so the script can be re-run after an
# interruption with the same arguments.
#
# USAGE (from the host)
#   docker exec mkt_g3 bash /work/scripts/pipeline/run_codeml_species.sh \
#       <species> <out_dir> [n_genes] [n_parallel] [final_dir]
#
#   species     speltoides | mutica | tauschii | urartu (inputs/species_config.tsv)
#   out_dir     working directory. Use the container disk (e.g. /scratch/…):
#               on the Windows-mounted /work, codeml_setup and the corrections
#               are ~10–80× slower (10-gene test, 2026-11-03).
#   n_genes     0 = all alignments (default); N = first N alignments (tests)
#   n_parallel  parallel workers for steps 2 and 6 (default 8)
#   final_dir   optional, e.g. /work/outputs/codeml/<species>: at the end,
#               parsed tables, logs, versions and an archive of every codeml
#               `out` + `codeml.ctl` are copied there.
# ==============================================================================
set -euo pipefail

SPECIES="${1:?species required}"
OUT="${2:?out_dir required}"
N_GENES="${3:-0}"
NPAR="${4:-8}"
FINAL="${5:-}"

WORK=/work
CODEML_DIR="$WORK/scripts/codeml"
LOCAL_RUN="$CODEML_DIR/local_run"
CFG="$WORK/inputs/species_config.tsv"

row="$(awk -F'\t' -v s="$SPECIES" 'NR > 1 && $1 == s' "$CFG")"
[ -n "$row" ] || { echo "ERROR: species '$SPECIES' not in $CFG" >&2; exit 1; }
IFS=$'\t' read -r _ FOCAL_H FOCAL_C OUT_H OUT_C THIRD_H TREE ALN <<< "$row"
TREE="$WORK/$TREE"
ALN="$WORK/$ALN"

SPLIT="$OUT/01_split"
ROOT="$OUT/02_codeml_inputs"
PARSED="$OUT/03_parsed"
LOGS="$OUT/logs"
mkdir -p "$SPLIT" "$ROOT" "$PARSED" "$LOGS"

log() { echo "[$(date '+%F %T')] $*"; }

log "species=$SPECIES focal=$FOCAL_C outgroup=$OUT_C tree=$(cat "$TREE")"
log "n_genes=$N_GENES n_parallel=$NPAR out=$OUT"

# ── 1. split ─────────────────────────────────────────────────────────────────
if [ ! -f "$SPLIT/split_summary.tsv" ]; then
    log "1 split"
    IN="$ALN"
    if [ "$N_GENES" -gt 0 ]; then
        IN="$OUT/00_subset"
        mkdir -p "$IN"
        # mapfile instead of `| head`: head closing the pipe would trip pipefail
        mapfile -t ALL < <(find "$ALN" -maxdepth 1 -name '*.fasta' | sort)
        cp "${ALL[@]:0:$N_GENES}" "$IN/"
    fi
    python3 "$CODEML_DIR/split_sequences_polymorphism_divergence.py" \
        --input-dir "$IN" --output-dir "$SPLIT" \
        --divergence-pattern "^(${FOCAL_H}|${OUT_H}|${THIRD_H})\|" \
        > "$LOGS/01_split.log" 2>&1
fi
N_DIV=$(find "$SPLIT/divergence" -maxdepth 1 -name '*.fasta' | wc -l)
log "  divergence alignments: $N_DIV"

# VESPA writes its output next to its input: work on a copy.
find "$SPLIT/divergence" -maxdepth 1 -name '*.fasta' -exec cp -n {} "$ROOT/" \;

# ── 2. gene trees ────────────────────────────────────────────────────────────
log "2 gene_tree"
find "$ROOT" -maxdepth 1 -name '*.fasta' | sort \
    | xargs -P "$NPAR" -I{} bash "$LOCAL_RUN/run_gene_tree_one.sh" {} "$TREE" "$ROOT" \
    > "$LOGS/02_gene_tree.log" 2>&1 || true
log "  $(grep -c '^\[OK\]' "$LOGS/02_gene_tree.log" || true) OK, $(grep -c '^\[SKIP\]' "$LOGS/02_gene_tree.log" || true) SKIP, $(grep -c '^\[FAIL\]' "$LOGS/02_gene_tree.log" || true) FAIL"

# ── 3. branch table (focal species only as foreground) ──────────────────────
log "3 branch_table"
bash "$CODEML_DIR/branch_table.sh" --root-dir "$ROOT" --target-species "$FOCAL_C" \
    > "$LOGS/03_branch_table.log" 2>&1

# ── 4. codeml_setup (sequential) ────────────────────────────────────────────
log "4 codeml_setup (sequential)"
find "$ROOT" -mindepth 2 -maxdepth 2 -type d -path '*/Inferred_Genetree_*/*' | sort \
    | while read -r d; do bash "$LOCAL_RUN/run_codeml_setup_one.sh" "$d" || true; done \
    > "$LOGS/04_codeml_setup.log" 2>&1
log "  $(grep -c '^\[OK\]' "$LOGS/04_codeml_setup.log" || true) OK, $(grep -c '^\[SKIP\]' "$LOGS/04_codeml_setup.log" || true) SKIP, $(grep -c '^\[FAIL\]' "$LOGS/04_codeml_setup.log" || true) FAIL"

# ── 5. corrections (branch model + M0) ──────────────────────────────────────
log "5 correction_codeml (--mode all --models m0)"
bash "$CODEML_DIR/correction_codeml.sh" --root-dir "$ROOT" --mode all --models m0 \
    > "$LOGS/05_correction.log" 2>&1

# ── 6. codeml ────────────────────────────────────────────────────────────────
log "6 codeml (branch + M0)"
sed -n 's/^cd \(.*\); codeml$/\1/p' \
    "$ROOT/codeml_taskfarm_fullpath.sh" \
    "$ROOT/codeml_taskfarm_fullpath_site_model.sh" \
    | xargs -P "$NPAR" -I{} bash "$LOCAL_RUN/run_codeml_one.sh" {} \
    > "$LOGS/06_codeml.log" 2>&1 || true
log "  $(grep -c '^\[OK\]' "$LOGS/06_codeml.log" || true) OK, $(grep -c '^\[SKIP\]' "$LOGS/06_codeml.log" || true) SKIP, $(grep -c '^\[FAIL\]' "$LOGS/06_codeml.log" || true) FAIL"

# ── 7. parse ─────────────────────────────────────────────────────────────────
log "7 parse"
export PYTHONPATH="$CODEML_DIR:$WORK/scripts/analysis"
python3 "$WORK/scripts/analysis/parse_m0_branches.py" --model branch \
    --input-dir "$ROOT" --output "$PARSED/branch_branches_results.tsv" \
    > "$LOGS/07_parse_branch.log" 2>&1
python3 "$WORK/scripts/analysis/parse_m0_branches.py" --model m0 \
    --input-dir "$ROOT" --output "$PARSED/m0_branches_results.tsv" \
    > "$LOGS/07_parse_m0.log" 2>&1
log "  $(tail -n 2 "$LOGS/07_parse_branch.log" | head -1)"
log "  $(tail -n 2 "$LOGS/07_parse_m0.log" | head -1)"

# ── versions ─────────────────────────────────────────────────────────────────
{
    echo "date	$(date '+%F %T')"
    echo "vespa_commit	$(cat /opt/vespa/COMMIT 2>/dev/null || echo NA)"
    echo "paml	$(basename "$(ls -d /opt/conda/envs/tools/conda-meta/paml-*.json 2>/dev/null | head -1)" .json)"
    echo "python3	$(python3 --version 2>&1)"
    echo "pandas	$(python3 -c 'import pandas; print(pandas.__version__)')"
} > "$OUT/versions.tsv"

# ── copy results to the mounted output directory ────────────────────────────
if [ -n "$FINAL" ]; then
    log "copy results to $FINAL"
    mkdir -p "$FINAL"
    cp -r "$PARSED" "$LOGS" "$OUT/versions.tsv" "$SPLIT/split_summary.tsv" "$FINAL/"
    cp "$ROOT"/codeml_taskfarm_fullpath*.sh "$FINAL/" 2>/dev/null || true
    (cd "$ROOT" && find . \( -name out -o -name codeml.ctl \) -path '*Omega0_5*' -print0 \
        | tar --null -czf "$FINAL/codeml_out_and_ctl.tar.gz" -T -)
    log "  $(du -sh "$FINAL" | cut -f1) in $FINAL"
fi
log "done"
