#!/bin/bash
#SBATCH --job-name=motco-ib
#SBATCH --output=logs/motco-ib-%A_%a.out
#SBATCH --error=logs/motco-ib-%A_%a.err
#SBATCH --partition=512x1024
#SBATCH --exclude=n11
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

# Independent basis at a weak stage effect — SLURM array template (one run, no profile).
#
# Usage (from a clean worktree at the run's pushed commit, submitted from the worktree's root; every path
# absolute; pre-create settings.json so no two tasks race to write it, and mkdir logs before sbatch — SLURM
# opens --output before the script runs):
#   mkdir -p logs
#   # the dispersion diagnosis's committed settings and tables are read from the worktree's results/ and bound
#   # by sha256
#   PYTHONPATH=$PWD/src python scripts/independent_basis_check.py run --out-dir /abs/run --shard 0/1 --limit 0
#   sbatch --array=0-139%48 --export=ALL,IB_OUT=/abs/run,N_SHARDS=140 scripts/independent_basis_array.sbatch
#   # after every task completes:
#   python scripts/independent_basis_check.py merge --out-dir /abs/run
#   python scripts/independent_basis_check.py decide --out-dir /abs/run
#
# Required environment variables (passed via --export):
#   IB_OUT        Absolute run root; shards land in $IB_OUT/records/.
#   N_SHARDS      Total shards = --array width.
# Optional:
#   IB_ARGS       Extra run flags ("--limit 1" for timing). They must not change the settings between
#                 submissions: a resume into a directory with different settings is refused.
#   IB_DRY_RUN    When set, print the run command instead of executing it.
#
# PYTHONPATH is set here to the submitting worktree's src/, so the run measures that revision's package.
# Each task runs its shard's units one at a time (one unit per CPU, BLAS pinned to one thread). A gate unit is
# the dispersion diagnosis's unit (production's cross-validated fit, the split test, the scan, matched PCA, the
# within-group draws, the independent basis and the refit null), then production refitted at its rank; a fresh
# unit generates its dataset, fits production with cross-validation and evaluates it. Both then build the
# independent sample, fit it at the unit's rank and at ranks 2 and 19, and read the nulls on the four bases, all
# at the unit's RRPP seed. Shards are round-robin over a design-major order (the 1,000 gate units first), so
# each mixes the gate's slower units with the fresh ones, and resumable: resubmitting failed array ids skips
# complete units. The `%48` throttle caps concurrent tasks; change it mid-run with
# `scontrol update JobId=<array> ArrayTaskThrottle=<n>`.

set -euo pipefail

: "${IB_OUT:?IB_OUT environment variable is required.}"
: "${N_SHARDS:?N_SHARDS environment variable is required.}"
: "${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required (submit with sbatch --array).}"

case "$IB_OUT" in
    /*) ;;
    *)
        echo "IB_OUT must be an absolute path, got '$IB_OUT'." >&2
        exit 2
        ;;
esac

REPO_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$REPO_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$REPO_DIR/src"

# shellcheck disable=SC2206
COMMAND=(python "$REPO_DIR/scripts/independent_basis_check.py" run --out-dir "$IB_OUT"
         --shard "${SLURM_ARRAY_TASK_ID}/${N_SHARDS}" ${IB_ARGS:-})

if [ -n "${IB_DRY_RUN:-}" ]; then
    printf 'PYTHONPATH=%q ' "$PYTHONPATH"
    printf '%q ' "${COMMAND[@]}"
    printf '\n'
    exit 0
fi

mkdir -p "$IB_OUT" logs
if [ -f .venv/bin/activate ]; then
    # shellcheck source=/dev/null
    source .venv/bin/activate
fi
"${COMMAND[@]}"
