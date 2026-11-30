#!/bin/bash
#SBATCH --job-name=motco-dd
#SBATCH --output=logs/motco-dd-%A_%a.out
#SBATCH --error=logs/motco-dd-%A_%a.err
#SBATCH --partition=512x1024
#SBATCH --exclude=n11
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

# Dispersion diagnosis — SLURM array template (one run, no profile).
#
# Usage (from a clean worktree at the run's pushed commit, submitted from the worktree's root; every path
# absolute; pre-create settings.json so no two tasks race to write it, and mkdir logs before sbatch — SLURM
# opens --output before the script runs):
#   mkdir -p logs
#   # the group-dispersion run's committed core and columns tables are read from the worktree's results/ and
#   # bound by sha256
#   PYTHONPATH=$PWD/src python scripts/dispersion_diagnosis_check.py run --out-dir /abs/run --shard 0/1 --limit 0
#   sbatch --array=0-159%48 --export=ALL,DD_OUT=/abs/run,N_SHARDS=160 scripts/dispersion_diagnosis_array.sbatch
#   # after every task completes:
#   python scripts/dispersion_diagnosis_check.py merge --out-dir /abs/run
#   python scripts/dispersion_diagnosis_check.py decide --out-dir /abs/run
#
# Required environment variables (passed via --export):
#   DD_OUT        Absolute run root; shards land in $DD_OUT/records/.
#   N_SHARDS      Total shards = --array width.
# Optional:
#   DD_ARGS       Extra run flags ("--limit 1" for timing). They must not change the settings between
#                 submissions: a resume into a directory with different settings is refused.
#   DD_DRY_RUN    When set, print the run command instead of executing it.
#
# PYTHONPATH is set here to the submitting worktree's src/, so the run measures that revision's package.
# Each task runs its shard's units one at a time (one unit per CPU, BLAS pinned to one thread): a unit
# generates its dataset, fits production once, evaluates it, then runs the split test, the interaction scan
# (and the false-discovery reading from its F values), the matched-PCA evaluation and the within-group draws on a
# refit at the recorded rank (the group-dispersion run's unit), and last the diagnosis: another refit at that
# rank, the independent sample's fit and the projection read under within-group and unrestricted draws, and the
# refit null (one stage-PLS fit per permutation), all at the unit's RRPP seed. Shards are round-robin over a
# design-major order, so each mixes the band's units (the slowest refit null) with the cheaper ones, and
# resumable: resubmitting failed array ids skips complete units. The `%48` throttle caps concurrent tasks;
# change it mid-run with `scontrol update JobId=<array> ArrayTaskThrottle=<n>`.

set -euo pipefail

: "${DD_OUT:?DD_OUT environment variable is required.}"
: "${N_SHARDS:?N_SHARDS environment variable is required.}"
: "${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required (submit with sbatch --array).}"

case "$DD_OUT" in
    /*) ;;
    *)
        echo "DD_OUT must be an absolute path, got '$DD_OUT'." >&2
        exit 2
        ;;
esac

REPO_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$REPO_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$REPO_DIR/src"

# shellcheck disable=SC2206
COMMAND=(python "$REPO_DIR/scripts/dispersion_diagnosis_check.py" run --out-dir "$DD_OUT"
         --shard "${SLURM_ARRAY_TASK_ID}/${N_SHARDS}" ${DD_ARGS:-})

if [ -n "${DD_DRY_RUN:-}" ]; then
    printf 'PYTHONPATH=%q ' "$PYTHONPATH"
    printf '%q ' "${COMMAND[@]}"
    printf '\n'
    exit 0
fi

mkdir -p "$DD_OUT" logs
if [ -f .venv/bin/activate ]; then
    # shellcheck source=/dev/null
    source .venv/bin/activate
fi
"${COMMAND[@]}"
