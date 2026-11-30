# local_run — Divergence Pipeline Without SLURM

Steps 1–6 of the divergence pipeline (see `../README.md`) are written as SLURM
scripts (`gene_tree.sh --docker-image`, `codeml_set_up.sh`, `run_codeml.sbatch`,
`dNdSpiNpiS.sbatch`) because that is the original target environment. This
directory is a fully equivalent, **tested at 3500+ gene scale**, non-SLURM
path: run everything inside one long-lived Docker container using `xargs -P`
for parallelism, with SLURM's array-job bookkeeping replaced by simple
skip-if-already-done resumability (safe across interruptions, including a
full machine reboot mid-run).

Use this when you don't have a SLURM cluster, or want to iterate locally
before submitting a full cluster run.

---

## Contents

| Script | Parallel-safe? | Role |
|---|---|---|
| `prepare_vespa_container.sh` | — | Run once per container: fixes VESPA gaps (see below) |
| `run_gene_tree_one.sh` | **Yes** (`xargs -P`) | Step 1 — VESPA `infer_genetree`, one gene per call |
| `run_codeml_setup_one.sh` | **No — sequential only** | Step 3 — VESPA `codeml_setup`, one gene per call |
| `run_codeml_one.sh` | **Yes** (`xargs -P`) | Step 5 — `codeml`, one workspace per call |
| `run_dnds_one.sh` | **Yes** (`xargs -P`) | dNdSpiNpiS, one gene per call |

`branch_table.sh` (step 2) and `correction_codeml.sh` (step 4) are already
plain sequential bash and used as-is from `../codeml_inputs/` — no local_run
equivalent needed.

---

## Why `codeml_setup` cannot be parallelized

Every other step here is safe to parallelize because each call only touches
files inside its own private directory. `codeml_setup`/`run_gene_tree_one.sh`
additionally have to defend against VESPA's own shared-cwd state
(`infer_genetree.log` written into the current directory), which is why
`run_gene_tree_one.sh` gives every call an isolated `mktemp -d` workspace.

`codeml_setup` has one more layer: reaching VESPA's Python-2.7 runtime goes
through `micromamba run -n <env>` (or `conda run`), and environment
activation takes an **exclusive lock**. Running more than ~2-3 concurrent
`codeml_setup` calls causes most of them to silently fail — exit code 0, but
no `Codeml_Setup_codeml_input/` produced — because they're serialized on that
lock and time out or race on the same temp files. This was confirmed
empirically (all 20/20 calls failed at `-P 8`, all succeeded at `-P 1`), not
a theoretical concern. Run `run_codeml_setup_one.sh` **sequentially**
(a plain `while read` loop) — expect roughly 10-15 genes/minute; a few
thousand genes take on the order of an hour and this is the dominant
wall-clock cost of the whole divergence pipeline on a single machine.

---

## Setup

1. Start a long-lived container with the repo mounted:
   ```bash
   docker run -d --name mkt_pipeline -v "$(pwd)":/work -w /work <your-image> tail -f /dev/null
   ```
   Any image with `vespa`, `codeml`, and `dNdSpiNpiS` on `PATH` works
   (`vespa:latest` built from `../Dockerfile.vespa` covers VESPA; codeml
   comes from PAML; dNdSpiNpiS from
   https://kimura.univ-montp2.fr/PopPhyl/index.php?section=tools — combine
   into one image, or run steps 1-4 in a VESPA-only container and steps 5-6
   in a codeml/dNdSpiNpiS-only container, adjusting paths accordingly).

2. Make sure VESPA is actually usable — **do this every time you start a
   fresh container** (fixes do not survive `docker rm`, only `docker stop`/
   `docker start` of the *same* container):
   ```bash
   docker exec mkt_pipeline bash /work/.../local_run/prepare_vespa_container.sh
   ```
   This installs `dendropy` if missing, wires up
   `GenerateCodemlWorkspace.pl` on `PATH`, and lowers VESPA's
   `MIN_SEQUENCES`/`MIN_GENES` from 7 to 3 (required for the standard
   1-focal + 2-outgroup, 3-taxon branch-specific MKT tree). Safe to re-run —
   it only applies whatever is missing and reports what it did.

---

## Full recipe

```bash
IMG=mkt_pipeline    # container name
ROOT=/work/<project>/04_divergence/codeml_inputs
TREE=/work/<project>/SpeciesTree_topology.txt
LOCAL_RUN=/work/MKT_3_species/EnrichAlignment/filter_codon_alignment/divergence/local_run

# Step 0 — copy the divergence split FASTAs into codeml_inputs/ (VESPA writes
# its Inferred_Genetree_*/ output alongside its input, so use a copy, not the
# original 02_split/divergence/, to keep that directory pristine)
docker exec $IMG bash -c "mkdir -p $ROOT && cp <02_split/divergence>/*.fasta $ROOT/"

# Step 1 — gene trees (parallel)
docker exec $IMG bash -c "
  find $ROOT -maxdepth 1 -name '*.fasta' \
    | xargs -P 12 -I{} bash $LOCAL_RUN/run_gene_tree_one.sh {} $TREE $ROOT
"

# Step 2 — branch_table.sh (sequential, fast — pure bash; also runs the
# all-gap-codon NNN-masking pass automatically, see ../codeml_inputs/README)
docker exec $IMG bash /work/.../codeml_inputs/branch_table.sh \
    --root-dir "$ROOT" --target-species "<CleanedFocalSpeciesName>"

# Step 3 — codeml_setup (SEQUENTIAL — see "Why codeml_setup cannot be
# parallelized" above)
docker exec $IMG bash -c "
  find $ROOT -mindepth 2 -maxdepth 2 -type d \
    | while read -r d; do bash $LOCAL_RUN/run_codeml_setup_one.sh \"\$d\"; done
"

# Step 4 — correction_codeml.sh (sequential, fast — pure bash)
docker exec $IMG bash /work/.../codeml_inputs/correction_codeml.sh \
    --root-dir "$ROOT" --mode all --models m0

# Step 5 — codeml (parallel — branch model + M0 taskfarm lines combined)
docker exec $IMG bash -c "
  sed -n 's/^cd \(.*\); codeml\$/\1/p' \
      $ROOT/codeml_taskfarm_fullpath.sh \
      $ROOT/codeml_taskfarm_fullpath_site_model.sh \
    | xargs -P 12 -I{} bash $LOCAL_RUN/run_codeml_one.sh {}
"

# Step 6 — parse results (needs pandas)
docker exec $IMG micromamba run -n py3 python \
    /work/.../run_codeml/parse_results/parse_results.py \
    --input-dir "$ROOT" --output-dir <05_codeml>

# dNdSpiNpiS (parallel, independent of steps 1-6 — same input_dir as
# input_preparation_for_dNdSpNpS.py's output)
docker exec $IMG bash -c "
  find <dnds_input> -maxdepth 1 -name '*.fasta' \
    | xargs -P 12 -I{} bash $LOCAL_RUN/run_dnds_one.sh {} <dnds_output> <INGROUP> <OUTGROUP>
"
```

Pick `-P` (parallel worker count) based on available CPU cores — `nproc`
inside the container. 12-16 works well on a 20-core machine; each `codeml`/
`dNdSpiNpiS`/`vespa infer_genetree` call is lightweight and single-threaded.

---

## Resuming after an interruption

Every script here checks for its own completed output before doing any work
and skips it (`[SKIP]` in its stdout) — this is what makes the whole pipeline
safe to interrupt (including a full machine/container restart) and just
re-run the exact same command. Nothing needs to be cleaned up first.

To check true progress after a resume (rather than trusting a `[OK]`/`[SKIP]`
count in an appended log file, which double-counts across resumes), count
the actual output artifacts directly, e.g.:

```bash
# gene trees done
find $ROOT -maxdepth 1 -type d -name 'Inferred_Genetree_*' | wc -l
# codeml_setup done
find $ROOT -mindepth 3 -maxdepth 3 -type d -name 'Codeml_Setup_codeml_input' | wc -l
# codeml runs done
find $ROOT -name out -type f | wc -l
# dNdSpiNpiS done
find <dnds_output> -maxdepth 1 -name '*.out' | wc -l
```
