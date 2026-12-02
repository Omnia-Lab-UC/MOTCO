#!/bin/bash
#SBATCH --job-name=motco-cfc
#SBATCH --output=logs/motco-cfc-%A_%a.out
#SBATCH --error=logs/motco-cfc-%A_%a.err
#SBATCH --partition=512x1024
#SBATCH --exclude=n11
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

# Candidates at feature count — SLURM array template for one profile at one width and an arms selection.
#
# The memory request is set from the local smoke's peaks (notes.md, task 5.1): at most 677 MB for one unit, the
# production call on n500 at 10,528 features (565 MB weighted, 556 MB sparse_block), about three times under 2G;
# pass `--mem=<n>G` to sbatch to override it.
#
# Usage (from a clean worktree at the run's pushed commit, submitted from the worktree's root; every path absolute;
# pre-create each profile-width's settings.json with the tier's selection so no two tasks race to write it, and
# mkdir logs before sbatch — SLURM opens --output before the script runs). Width 1 first for every arm: merge it and
# check both reproductions before the wide arrays are merged.
#   mkdir -p logs
#   ARMS=production,weighted                              # tier 1 (each tier on its own approval and cap)
#   for P in core band small; do for W in 1 4 16; do
#     PYTHONPATH=$PWD/src python scripts/candidate_feature_count_check.py run --profile $P --width $W \
#       --arms $ARMS --out-dir /abs/run --shard 0/1 --limit 0
#   done; done
#   # CFC_ARMS and CFC_DESIGNS go in the environment, never inside --export: sbatch --export splits its list on
#   # commas, so CFC_ARMS=production,weighted there would reach the task as production alone.
#   CFC_ARMS=$ARMS sbatch --array=0-199%64 \
#     --export=ALL,CFC_PROFILE=core,CFC_WIDTH=1,CFC_OUT=/abs/run,N_SHARDS=200 \
#     scripts/candidate_feature_count_array.sbatch
#   # ... band and small at width 1, then every profile at widths 4 and 16. Tier 2 appends sparse_block
#   # (CFC_ARMS=sparse_block; at width 16 CFC_DESIGNS=n80 on core and the small profile), tier 3 the rest of width
#   # 16 (CFC_DESIGNS=n200,n200_delta0.5,n500 on core; band_n320 on band) unless the stop is recorded first:
#   #   python scripts/candidate_feature_count_check.py lever --arm sparse_block --take stop --out-dir /abs/run
#   # A resume reads only its own shard file, so every selection keeps one N_SHARDS for its resubmissions; give a
#   # selection that runs beside another an N_SHARDS of its own, so no two tasks write one file (merge reads every
#   # shard file and drops duplicates).
#   # after every task of a profile-width completes:
#   python scripts/candidate_feature_count_check.py merge --profile core --width 1 --out-dir /abs/run
#   python scripts/candidate_feature_count_check.py decide --out-dir /abs/run   # once all nine are merged
#
# Required environment variables (passed via --export, except CFC_ARMS and CFC_DESIGNS: see above):
#   CFC_PROFILE   core | band | small.
#   CFC_WIDTH     1 | 4 | 16.
#   CFC_ARMS      'all' or a comma list of production, weighted, sparse_block, set in the submitting environment and
#                 carried by --export=ALL.
#   CFC_OUT       Absolute run root; shards land in $CFC_OUT/<profile>/width_<w>/records/.
#   N_SHARDS      Total shards = --array width.
# Optional:
#   CFC_DESIGNS   A comma list of the profile's designs to run (default: all), set like CFC_ARMS.
#   CFC_ARGS      Extra run flags ("--limit 1" for timing). They must not change the settings between
#                 submissions: a resume into a directory with different settings is refused.
#   CFC_DRY_RUN   When set, print the run command instead of executing it.
#
# PYTHONPATH is set here to the submitting worktree's src/, so the run measures that revision's package.
# Each task runs its shard's units one at a time (one unit per CPU, BLAS pinned to one thread): `production` is the
# feature-count validation's unit and the predictive arm on production refitted at its rank; `weighted` and
# `sparse_block` are their own cross-validated fits, every arm at the unit's RRPP seed. Shards are round-robin over
# a design-major order and resumable by (unit, arm): resubmitting failed array ids skips complete keys. The `%64`
# throttle caps concurrent tasks (one node must not cold-start ~100 Python processes from /home1); change it
# mid-run with `scontrol update JobId=<array> ArrayTaskThrottle=<n>`.

set -euo pipefail

: "${CFC_PROFILE:?CFC_PROFILE environment variable is required (core, band or small).}"
: "${CFC_WIDTH:?CFC_WIDTH environment variable is required (1, 4 or 16).}"
: "${CFC_ARMS:?CFC_ARMS environment variable is required ('all' or a comma list of selections).}"
: "${CFC_OUT:?CFC_OUT environment variable is required.}"
: "${N_SHARDS:?N_SHARDS environment variable is required.}"
: "${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required (submit with sbatch --array).}"

case "$CFC_PROFILE" in
    core | band | small) ;;
    *)
        echo "CFC_PROFILE must be core, band or small, got '$CFC_PROFILE'." >&2
        exit 2
        ;;
esac
case "$CFC_WIDTH" in
    1 | 4 | 16) ;;
    *)
        echo "CFC_WIDTH must be 1, 4 or 16, got '$CFC_WIDTH'." >&2
        exit 2
        ;;
esac
case "$CFC_OUT" in
    /*) ;;
    *)
        echo "CFC_OUT must be an absolute path, got '$CFC_OUT'." >&2
        exit 2
        ;;
esac

REPO_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$REPO_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$REPO_DIR/src"

DESIGNS=()
if [ -n "${CFC_DESIGNS:-}" ]; then
    DESIGNS=(--designs "$CFC_DESIGNS")
fi

# shellcheck disable=SC2206
COMMAND=(python "$REPO_DIR/scripts/candidate_feature_count_check.py" run --profile "$CFC_PROFILE"
         --width "$CFC_WIDTH" --arms "$CFC_ARMS" ${DESIGNS[@]+"${DESIGNS[@]}"} --out-dir "$CFC_OUT"
         --shard "${SLURM_ARRAY_TASK_ID}/${N_SHARDS}" ${CFC_ARGS:-})

if [ -n "${CFC_DRY_RUN:-}" ]; then
    printf 'PYTHONPATH=%q ' "$PYTHONPATH"
    printf '%q ' "${COMMAND[@]}"
    printf '\n'
    exit 0
fi

mkdir -p "$CFC_OUT" logs
if [ -f .venv/bin/activate ]; then
    # shellcheck source=/dev/null
    source .venv/bin/activate
fi
"${COMMAND[@]}"
