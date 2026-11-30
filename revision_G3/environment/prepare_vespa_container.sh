#!/usr/bin/env bash
# ==============================================================================
# prepare_vespa_container.sh — idempotent VESPA readiness check/fix
# ==============================================================================
#
# Run this ONCE inside any running container before using gene_tree.sh,
# codeml_setup / run_gene_tree_one.sh / run_codeml_setup_one.sh:
#
#   docker exec <container> bash /path/to/prepare_vespa_container.sh
#
# WHY THIS EXISTS
#   ../Dockerfile.vespa (the standalone `vespa:latest` image) bakes in two
#   fixes that VESPA needs but does not ship with by default:
#     1. dendropy — VESPA's infer_genetree imports it directly; if the image
#        was built without pinning dendropy==4.4.0 into the Python-2.7 env,
#        infer_genetree fails immediately with ImportError.
#     2. GenerateCodemlWorkspace.pl on PATH as a standalone executable —
#        VESPA's codeml_setup invokes it by bare name via subprocess. If it
#        is only present as a bare .pl file (not wrapped as an executable
#        with the right -I include path), codeml_setup fails with
#        "Can't open perl script ... No such file or directory".
#     3. MIN_SEQUENCES / MIN_GENES lowered from 7 to 3 — VESPA's default
#        refuses alignments with fewer than 7 sequences/genes, which is
#        always true for the standard 1-focal + 2-outgroup branch-specific
#        MKT setup (3 sequences). Needed for BOTH infer_genetree (Tree.pm)
#        and codeml_setup (Alignment.pm).
#
#   If you are running inside a DIFFERENT/combined image that bundles VESPA
#   alongside other tools (rather than the dedicated vespa:latest image),
#   these three things may be missing even though `vespa` itself is on PATH.
#   This script detects and fixes all three, and is a safe no-op if they are
#   already in place — run it any time you are unsure.
#
# REQUIRES: the container must have internet access for the dendropy
# install step (pip install) if dendropy is missing. Nothing here is
# persisted to the image — re-run after any `docker start` on a container
# that was created fresh (patches applied in a previous `docker exec` DO
# persist across `docker stop`/`docker start` of the SAME container, since
# they land in its writable layer — but not across `docker rm` + recreate).
# ==============================================================================
set -euo pipefail

echo "=== prepare_vespa_container.sh ==="

# ── Locate vespa.py and its Python-2.7 interpreter ───────────────────────────
VESPA_WRAPPER="$(command -v vespa 2>/dev/null || true)"
VESPA_PY=""
if [ -n "$VESPA_WRAPPER" ]; then
    VESPA_PY="$(grep -oE '/[^ ]+vespa\.py' "$VESPA_WRAPPER" 2>/dev/null | head -1 || true)"
fi
if [ -z "$VESPA_PY" ]; then
    VESPA_PY="$(find / -maxdepth 6 -name 'vespa.py' 2>/dev/null | head -1 || true)"
fi
if [ -z "$VESPA_PY" ] || [ ! -f "$VESPA_PY" ]; then
    echo "ERROR: could not locate vespa.py — is VESPA installed in this container?" >&2
    exit 1
fi
VESPA_HOME="$(dirname "$VESPA_PY")"
echo "  VESPA install : $VESPA_HOME"

# Find the Python-2.7 interpreter VESPA actually runs under (from the vespa
# wrapper script itself, e.g. "micromamba run -n py2 python vespa.py").
PY2_BIN=""
if command -v vespa &>/dev/null; then
    WRAPPER="$(command -v vespa)"
    if grep -q 'micromamba run' "$WRAPPER" 2>/dev/null; then
        PY2_ENV="$(grep -oE '\-n [A-Za-z0-9_.-]+' "$WRAPPER" | head -1 | awk '{print $2}')"
        PY2_BIN="micromamba run -n ${PY2_ENV} python"
        echo "  Python 2.7 env : micromamba env '${PY2_ENV}'"
    else
        # environment/Dockerfile wrapper: "exec /opt/conda/envs/<env>/bin/python vespa.py"
        PY2_BIN="$(grep -oE '/[^ ]+/bin/python[0-9.]*' "$WRAPPER" 2>/dev/null | head -1 || true)"
        [ -n "$PY2_BIN" ] && echo "  Python 2.7 env : $PY2_BIN"
    fi
fi
if [ -z "$PY2_BIN" ]; then
    PY2_BIN="$(command -v python2 || true)"
    echo "  Python 2.7 env : $PY2_BIN"
fi
[ -n "$PY2_BIN" ] || { echo "ERROR: could not determine the Python 2.7 interpreter for VESPA." >&2; exit 1; }

# ── 1. dendropy ───────────────────────────────────────────────────────────────
if $PY2_BIN -c 'import dendropy' &>/dev/null; then
    echo "  [OK] dendropy already installed"
else
    echo "  [FIX] Installing dendropy==4.4.0 ..."
    $PY2_BIN -m pip install --quiet 'dendropy==4.4.0'
    $PY2_BIN -c 'import dendropy; print("  [OK] dendropy", dendropy.__version__, "installed")'
fi

# ── 2. GenerateCodemlWorkspace.pl wrapper on PATH ────────────────────────────
if command -v GenerateCodemlWorkspace.pl &>/dev/null; then
    echo "  [OK] GenerateCodemlWorkspace.pl already on PATH"
else
    echo "  [FIX] Installing GenerateCodemlWorkspace.pl wrapper -> /usr/local/bin"
    printf '#!/bin/sh\nexec perl -I%s %s/GenerateCodemlWorkspace.pl "$@"\n' \
        "$VESPA_HOME" "$VESPA_HOME" > /usr/local/bin/GenerateCodemlWorkspace.pl
    chmod +x /usr/local/bin/GenerateCodemlWorkspace.pl
    echo "  [OK] wrapper installed"
fi

# ── 3. MIN_SEQUENCES / MIN_GENES patch (7 -> 3) ──────────────────────────────
ALIGNMENT_PM="${VESPA_HOME}/CodemlWrapper/Alignment.pm"
TREE_PM="${VESPA_HOME}/CodemlWrapper/Tree.pm"

if [ -f "$ALIGNMENT_PM" ]; then
    if grep -q 'MIN_SEQUENCES => 3' "$ALIGNMENT_PM"; then
        echo "  [OK] MIN_SEQUENCES already patched to 3"
    else
        sed -i 's/use constant MIN_SEQUENCES => [0-9]\+/use constant MIN_SEQUENCES => 3/' "$ALIGNMENT_PM"
        echo "  [FIX] MIN_SEQUENCES patched to 3 in $ALIGNMENT_PM"
    fi
else
    echo "  [WARN] $ALIGNMENT_PM not found — cannot patch MIN_SEQUENCES" >&2
fi

if [ -f "$TREE_PM" ]; then
    if grep -q 'MIN_GENES => 3' "$TREE_PM"; then
        echo "  [OK] MIN_GENES already patched to 3"
    else
        sed -i 's/use constant MIN_GENES => [0-9]\+/use constant MIN_GENES => 3/' "$TREE_PM"
        echo "  [FIX] MIN_GENES patched to 3 in $TREE_PM"
    fi
else
    echo "  [WARN] $TREE_PM not found — cannot patch MIN_GENES" >&2
fi

echo "=== VESPA is ready (3-taxon branch-specific MKT trees supported) ==="
