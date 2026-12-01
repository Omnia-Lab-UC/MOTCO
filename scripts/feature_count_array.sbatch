#!/bin/bash
#SBATCH --job-name=motco-fcc
#SBATCH --output=logs/motco-fcc-%A_%a.out
#SBATCH --error=logs/motco-fcc-%A_%a.err
#SBATCH --partition=512x1024
#SBATCH --exclude=n11
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

# Feature count — SLURM array template for one profile at one width.
#
# The memory request is set from the local smoke's peak at width 16 (notes.md, task 6.1): 691 MB for one n500
# unit at 10,528 features, about three times under 2G; pass `--mem=<n>G` to sbatch to override it.
#
# Usage (from a clean worktree at the run's pushed commit, submitted from the worktree's root; every path
# absolute; pre-create each profile-width's settings.json so no two tasks race to write it, and mkdir logs before
# sbatch — SLURM opens --output before the script runs). Width 1 first: merge it and check its reproduction before
# widths 4 and 16 are merged.
#   mkdir -p logs
#   for P in core band small; do for W in 1 4 16; do
#     PYTHONPATH=$PWD/src python scripts/feature_count_check.py run --profile $P --width $W --out-dir /abs/run \
#       --shard 0/1 --limit 0
#   done; done
#   sbatch --array=0-199%64 --export=ALL,FCC_PROFILE=core,FCC_WIDTH=1,FCC_OUT=/abs/run,N_SHARDS=200 \
#     scripts/feature_count_array.sbatch
#   # ... band and small at width 1, then every profile at widths 4 and 16
#   # after every task of a profile-width completes:
#   python scripts/feature_count_check.py merge --profile core --width 1 --out-dir /abs/run
#   python scripts/feature_count_check.py decide --out-dir /abs/run   # once all nine are merged
#
# Required environment variables (passed via --export):
#   FCC_PROFILE   core | band | small.
#   FCC_WIDTH     1 | 4 | 16.
#   FCC_OUT       Absolute run root; shards land in $FCC_OUT/<profile>/width_<w>/records/.
#   N_SHARDS      Total shards = --array width.
# Optional:
#   FCC_ARGS      Extra run flags ("--limit 1" for timing). They must not change the settings between
#                 submissions: a resume into a directory with different settings is refused.
#   FCC_DRY_RUN   When set, print the run command instead of executing it.
#
# PYTHONPATH is set here to the submitting worktree's src/, so the run measures that revision's package.
# Each task runs its shard's units one at a time (one unit per CPU, BLAS pinned to one thread): a unit
# generates its dataset (with the width's null feature copies), fits production once, evaluates it, then runs the
# split test, the interaction scan (and the false-discovery reading from its F values) and the matched-PCA
# evaluation at the unit's RRPP seed. Shards are round-robin over a design-major order, so each mixes the costly
# designs with the cheap ones, and resumable: resubmitting failed array ids skips complete units. The `%64`
# throttle caps concurrent tasks; change it mid-run with `scontrol update JobId=<array> ArrayTaskThrottle=<n>`.

set -euo pipefail

: "${FCC_PROFILE:?FCC_PROFILE environment variable is required (core, band or small).}"
: "${FCC_WIDTH:?FCC_WIDTH environment variable is required (1, 4 or 16).}"
: "${FCC_OUT:?FCC_OUT environment variable is required.}"
: "${N_SHARDS:?N_SHARDS environment variable is required.}"
: "${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required (submit with sbatch --array).}"

case "$FCC_PROFILE" in
    core | band | small) ;;
    *)
        echo "FCC_PROFILE must be core, band or small, got '$FCC_PROFILE'." >&2
        exit 2
        ;;
esac
case "$FCC_WIDTH" in
    1 | 4 | 16) ;;
    *)
        echo "FCC_WIDTH must be 1, 4 or 16, got '$FCC_WIDTH'." >&2
        exit 2
        ;;
esac
case "$FCC_OUT" in
    /*) ;;
    *)
        echo "FCC_OUT must be an absolute path, got '$FCC_OUT'." >&2
        exit 2
        ;;
esac

REPO_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$REPO_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$REPO_DIR/src"

# shellcheck disable=SC2206
COMMAND=(python "$REPO_DIR/scripts/feature_count_check.py" run --profile "$FCC_PROFILE" --width "$FCC_WIDTH"
         --out-dir "$FCC_OUT" --shard "${SLURM_ARRAY_TASK_ID}/${N_SHARDS}" ${FCC_ARGS:-})

if [ -n "${FCC_DRY_RUN:-}" ]; then
    printf 'PYTHONPATH=%q ' "$PYTHONPATH"
    printf '%q ' "${COMMAND[@]}"
    printf '\n'
    exit 0
fi

mkdir -p "$FCC_OUT" logs
if [ -f .venv/bin/activate ]; then
    # shellcheck source=/dev/null
    source .venv/bin/activate
fi
"${COMMAND[@]}"
