# Notes

## Pre-check (2026-12-10; not a result)

Run before the proposal was finished, on the workstation (16 threads) on `main` at `88c3f83` with nothing committed, MOTCO 0.30.0, the repository's venv. BLAS pinned to one thread in the shell, 13 workers. 750 units, none failed, 47 s per unit in the mean (64 s at most).

**What it ran.** Null datasets (the anchor cell) of three designs, the generators read from the dispersion diagnosis's settings: the band (`band_n320_r0.8`: n = 320, δ = 0.05, share 0.8), the same generator with the share set to 0.5, and `n200_delta0.5_r0.8`. 300, 300 and 150 replicates, 999 permutations. The seeds are a hash of `["independent-basis-probe", 990031, design, replicate, role]` with the roles `generator`, `rrpp`, `twin` and `mean`, so no dataset or draw is one of any run's or of an earlier probe's.

**What differs from the proposed run.**
- **Forced ranks.** Each unit was fitted at ranks 2, 10 and 19 with no cross-validation, on its own samples and on the second sample.
- **Unrestricted draws only**, one set of indices per unit and basis for the two residual nulls and a second generator at the same seed for the exchange.
- **The population means were a Monte Carlo mean** of 30 further samples of the population under the unit's preprocessing, pooled over the groups by stage, not the generator's analytic means.
- **Three nulls.** `fl`: the reduced model's fitted values plus its permuted residuals. `means`: the population stage means plus the same permuted residuals (the proposal's `population_means`). `exchange`: the rows permuted within stage. The proposal's `population_null` and its draws within group were not run, and neither was a scale of 2.

### Rejections at p < 0.05

`delta` / `angle` / `shape`. A test of exact size expects 15 of 300 and 7.5 of 150; at 300 units a rate of 0.05 has a standard error of 0.013.

**Band, share 0.8 (of 300):**

| rank | own, `fl` | own, `exchange` | independent, `fl` | independent, `means` | independent, `exchange` |
|---|---|---|---|---|---|
| 2 | 16 / 12 / 11 | 17 / 15 / 12 | 17 / 16 / 15 | 16 / 19 / 14 | 17 / 15 / 16 |
| 10 | 17 / 14 / 11 | 14 / 13 / 8 | 16 / 24 / 14 | 16 / 21 / 22 | 14 / 19 / 14 |
| 19 | 17 / 16 / 9 | 15 / 16 / 8 | 17 / 24 / 17 | 17 / 19 / 19 | 15 / 19 / 20 |

**Band, share 0.5 (of 300):**

| rank | own, `fl` | own, `exchange` | independent, `fl` | independent, `means` | independent, `exchange` |
|---|---|---|---|---|---|
| 2 | 11 / 11 / 9 | 11 / 11 / 16 | 4 / 5 / 17 | 13 / 11 / 15 | 9 / 8 / 15 |
| 10 | 10 / 13 / 15 | 13 / 13 / 17 | 7 / 22 / 14 | 19 / 17 / 15 | 11 / 14 / 13 |
| 19 | 14 / 14 / 15 | 15 / 12 / 16 | 7 / 26 / 14 | 17 / 16 / 14 | 15 / 12 / 15 |

**δ = 0.5, share 0.8 (of 150):**

| rank | own, `fl` | own, `exchange` | independent, `fl` | independent, `means` | independent, `exchange` |
|---|---|---|---|---|---|
| 2 | 6 / 5 / 3 | 7 / 4 / 3 | 4 / 4 / 7 | 4 / 4 / 6 | 4 / 4 / 4 |
| 10 | 8 / 4 / 5 | 7 / 4 / 4 | 7 / 3 / 5 | 7 / 3 / 5 | 7 / 3 / 8 |
| 19 | 7 / 2 / 5 | 7 / 3 / 4 | 7 / 3 / 6 | 8 / 3 / 6 | 6 / 3 / 8 |

- **With balanced groups the pattern is the guessed one at ranks 10 and 19.** On the independent basis `angle` reads 22 and 26 under `fl` against 14 and 12 under the exchange, and `delta` 7 and 7 against 11 and 15.
- **At a share of 0.8 the gap is smaller and within the noise of 300 units:** `angle` 24 and 24 against 19 and 19, with every null a little above 15.
- **At rank 2 nothing exceeds.** With balanced groups `fl` reads `delta` and `angle` at 4 and 5 of 300, below the exchange.
- **The own basis reads 8 to 17 of 300** under both of its nulls.
- **At δ = 0.5 the nulls agree.**

### The same units, paired

On the independent basis, units that reject `angle` under one null and not under the other:

| design | rank | `fl` only / `means` only | `fl` only / `exchange` only | median p: `fl`, `means`, `exchange` |
|---|---|---|---|---|
| band, share 0.8 | 2 | 4 / 7 | 4 / 3 | 0.425, 0.524, 0.504 |
| band, share 0.8 | 10 | 4 / 1 | 5 / 0 | 0.423, 0.548, 0.492 |
| band, share 0.8 | 19 | 5 / 0 | 5 / 0 | 0.398, 0.527, 0.521 |
| band, share 0.5 | 2 | 2 / 8 | 3 / 6 | 0.354, 0.454, 0.500 |
| band, share 0.5 | 10 | 8 / 3 | 8 / 0 | 0.361, 0.452, 0.492 |
| band, share 0.5 | 19 | 12 / 2 | 14 / 0 | 0.348, 0.477, 0.499 |

- **The median p-value of `angle` under `fl` is 0.35 to 0.43 in the band** at every rank, against 0.45 to 0.55 under the other two. At δ = 0.5 it is 0.47 to 0.53 under all three.
- **`delta` with balanced groups:** at ranks 2, 10 and 19 no unit, or one, rejects under `fl` alone, and 9, 12 and 10 reject with the population means alone.

### The common trajectory

The squared length of the net displacement pooled over the two groups on the independent basis, mean over units: in the projected population means, in the data, and as the mean over each null's draws.

| design | rank | population | data | `fl` | `means` | `exchange` |
|---|---|---|---|---|---|---|
| band, share 0.8 | 2 | 0.92 | 3.47 | 4.84 | 3.26 | 3.38 |
| band, share 0.8 | 10 | 3.39 | 6.85 | 8.87 | 6.74 | 6.78 |
| band, share 0.8 | 19 | 4.80 | 9.15 | 11.71 | 9.04 | 9.06 |
| band, share 0.5 | 2 | 0.86 | 2.05 | 3.48 | 2.29 | 2.05 |
| band, share 0.5 | 10 | 3.41 | 5.24 | 7.33 | 5.50 | 5.24 |
| band, share 0.5 | 19 | 4.86 | 7.25 | 9.88 | 7.50 | 7.24 |
| δ = 0.5 | 2 | 131.7 | 131.3 | 132.6 | 133.6 | 131.5 |
| δ = 0.5 | 10 | 207.8 | 211.1 | 214.5 | 213.9 | 210.9 |
| δ = 0.5 | 19 | 209.0 | 213.5 | 217.7 | 216.4 | 213.2 |

- **In the band most of the data's common trajectory is noise** (the population's 0.9 to 4.9 against the data's 2.1 to 9.2), and the Freedman–Lane draws add that much again: 1.28 to 1.70 times the data's. The two other nulls read 0.94 to 1.12 times.
- **At δ = 0.5 the stage program is 130 to 210** and every null reads 1.00 to 1.02 times the data's.

### Checks

- The `fl` p-values on the own basis at rank 2 equal those of `group_dispersion_check.strata_reading` with one stratum exactly, in 750 of 750 units.
- The joint matrix rebuilt from the unit's preprocessor equals the fit's pooled-standardized features exactly in every unit.
- The exchange's common trajectory equals the data's with balanced groups (2.05, 5.24, 7.24 against 2.05, 5.24, 7.25), as it must: the pooled stage means are unchanged by it.

### What the pre-check is not

Three designs at 150 or 300 replicates, at probe seeds and forced ranks, read by a scratch script and not by the driver. At 300 units the counts cannot separate a rate of 0.05 from 0.08 on one reading. It motivated the population-means nulls, the exchange, the fixed-rank readings, the balanced band design, the ladder and the common-trajectory table. The run's rule is the standing size rule, with no threshold taken from these counts.

Scratch script and records: `ib_probe.py`, `ib_summary.py` and `ib_probe.jsonl` in the session scratchpad (not committed). The probe seeds above are spent.

## Smoke (2026-12-18; task 3.1)

On the workstation (16 threads) on `feat/independent-basis-weak-stage-diagnosis` at `e551e7c` with the driver, its sbatch and its tests uncommitted, MOTCO 0.30.0, numpy 2.3.5, scikit-learn 1.8.0, the repository's venv. BLAS pinned to one thread in the shell, 8 workers. `run --reps 2 --gate-reps 2` at 999 permutations on every design: 16 units, none failed, no failed block, basis or null; 77 s wall. Every unit's own basis reproduced production's statistics and p-values exactly (16 of 16).

**Per-unit timing (mean of 2 units, seconds):**

| design | unit | CV fit, or the diagnosis's unit | evaluation, or own refit | independent sample | three fits | nulls: own / independent / r2 / r19 |
|---|---|---|---|---|---|---|
| `band_n320_r0.8` (gate) | 50.8 | 45.5 | 0.5 | 0.5 | 0.1 | 1.0 / 1.6 / 0.6 / 0.8 |
| `band_n320_r0.5_s2` (gate) | 55.5 | 50.2 | 0.5 | 0.5 | 0.2 | 1.0 / 1.7 / 0.6 / 0.8 |
| `ib_band_r0.8` | 13.2 | 6.6 | 1.0 | 0.5 | 0.2 | 1.1 / 1.7 / 0.6 / 0.8 |
| `ib_band_r0.5` | 12.8 | 6.5 | 1.0 | 0.5 | 0.1 | 1.0 / 1.6 / 0.6 / 0.8 |
| `ib_band_r0.5_s2` | 12.9 | 6.5 | 1.0 | 0.5 | 0.2 | 1.0 / 1.7 / 0.6 / 0.8 |
| `ib_delta0.1_r0.8` | 12.6 | 6.3 | 1.0 | 0.5 | 0.2 | 1.0 / 1.6 / 0.6 / 0.8 |
| `ib_delta0.2_r0.8` | 12.3 | 6.1 | 0.9 | 0.5 | 0.1 | 1.0 / 1.6 / 0.6 / 0.8 |
| `ib_delta0.5_r0.8` | 11.2 | 5.4 | 0.9 | 0.5 | 0.1 | 0.9 / 1.4 / 0.6 / 0.8 |

A gate unit is 53.1 s in the mean (75.3 at most), nearly all of it the diagnosis's unit; a fresh unit 12.5 s (13.7 at most). The independent-basis block adds about 5 s to either.

**Projection.** At workstation times: 1,000 gate units × 53.1 s = 14.8 core-hours, plus 6,000 fresh units × 12.5 s = 20.8, so 35.6 core-hours. The dispersion diagnosis ran on `ing` at 0.55 times its workstation projection (51 recorded core-hours against 93), so about 20 recorded core-hours on `ing`.

**Proposed cap and array.** A cap of 60 recorded core-hours: 1.7 times the workstation projection, 3 times the `ing` one. 140 shards at `%48` (`--array=0-139%48`, 1 CPU and 4 GB per task, 24 h limit, `n11` excluded). Each shard holds 50 units, 7 or 8 of them gate units, about 15 min at workstation times and about 9 min at the diagnosis's `ing` ratio. Pre-flight as the diagnosis did it: this driver's tests and the diagnosis's on an `ing` compute node before the array.

**The smoke's outputs.** `merge`, the reproduction check and `decide` ran. The reproduction compared 64 rows (32 per gate design: 30 rate arms, the within-group row and the diagnosis row) and found 56 differing. Every difference is the smoke's size: 2 units against the committed 500. The 8 rows that agree are the `concat` arms, unrecorded in both runs. `decide` read `reproduction_failed`, with every family reading unavailable (2 units against 900).

**Amendment.** None.

**Approval.** Approved by the user on 2026-12-18: commit and push, then the array on `ing` at 140 shards and `%48`, capped at 60 recorded core-hours, with no amendment.

## Resume (2026-12-18; task 3.2 not started)

**Why the array is not running.** The `sbatch` on `ing` failed with "Required partition not available (inactive or drain)". The cluster stopped taking new jobs on Monday 2026-12-14 for a maintenance: every partition `State=DRAIN`, running jobs kept. It is down all day Monday 2026-12-21. After it, RAM is a consumable resource and every job must declare `#SBATCH --mem=`. The user chose to wait for `ing` rather than run on the workstation.

**What is ready on `ing`.**
- `/home1/tgonza/MOTCO-independent-basis` is a clean detached worktree at `3b12fa9`, with `.venv` linked to `/home1/tgonza/MOTCO/.venv` and `logs/` made. Its driver and the four bound parent files have the workstation's sha256. It imports motco 0.30.0 from its own `src`, with numpy 2.3.5, scikit-learn 1.8.0, scipy 1.16.3, pandas 2.3.3 and Python 3.11.16.
- `/home1/tgonza/MOTCO-independent-basis-run` holds only `settings.json` (settings hash `d836b50d…`, equal to the workstation's; 7,000 units). It was written on the login node with `run --shard 0/1 --limit 0`, and its empty `records/` was removed.
- `logs/preflight.sh` in the worktree is the pre-flight job: this driver's tests and the dispersion diagnosis's, serially (the `ing` venv has no pytest-xdist), on a `512x1024` node with `n11` excluded.

**Steps.**
1. `scontrol show partition 512x1024 | grep State` reads `State=UP`. Check `sinfo -p 512x1024 -N -o "%N %T %C %e"` for memory-starved nodes.
2. From the worktree root: `sbatch logs/preflight.sh`. Every test passes.
3. From the worktree root: `sbatch --array=0-139%48 --export=ALL,IB_OUT=/home1/tgonza/MOTCO-independent-basis-run,N_SHARDS=140 scripts/independent_basis_array.sbatch`, under the approved cap of 60 recorded core-hours.
4. Once every task completes: `merge`, then `decide`, on the login node. Then tasks 3.2 to 3.4.

**Memory.** The array asks `--mem=4G` per task. A shard process running three gate units and three fresh units in a row peaked at 243 MB on the workstation.

**Fallback.** The workstation reproduced the cluster's records of the smoke's four gate units field for field. A workstation run (about 36 core-hours, 3 to 4 hours at 13 workers) is possible if `ing` stays down, but it amends task 3.2 and needs the user's approval first.

## Amendment (2026-12-19; task 3.2)

**What changes.** The run happens on the workstation, not on `ing`. On 2026-12-19 the `512x1024` partition still read `State=DRAIN`, and the maintenance takes the cluster down all day on 2026-12-21. Everything else in task 3.2 stands: the same settings (hash `d836b50d…`, 7,000 units, 999 permutations), the same seeds, the reproduction of both gate designs before the families are read, and the cap of 60 recorded core-hours, counted as the sum of the units' recorded runtimes.

**How it runs.**
- The code is a clean detached worktree at `be7e5f0`, at `/home/tomas/Documents/Repos/MOTCO-independent-basis`. Its driver and parent files are the same as at `3b12fa9`, the revision on `ing`, because `be7e5f0` only adds these notes. It runs on the main checkout's venv with `PYTHONPATH` on the worktree's `src`.
- The run root is `/home/tomas/Documents/Repos/MOTCO-independent-basis-run`, outside both git trees. It holds a single shard (`--shard 0/1`) run by 13 worker processes, with BLAS pinned to one thread in the shell.
- `settings.json` is written first with `--limit 0`, and its hash must equal the one on `ing`.
- An interruption is resumed by running the same command again, which skips complete units.

**What task 3.3 commits instead.** There is no job id and no `sacct.txt`. `PROVENANCE.txt` names the workstation, the worktree's revision, the package versions, the wall time and the summed unit runtime, and it includes the run log's first and last lines.

**Approval.** Approved by the user on 2026-12-19.

## Run (2026-12-19; task 3.2)

On the workstation under the amendment above, from 13:52:04 to 17:10:58 (−03), with 13 workers. All 7,000 units completed: none failed, missing or duplicated, and no basis or null failed. Recorded cost was 43.08 core-hours against the cap of 60. The reproduction passed: 64 rows, none differing. The verdict is `estimated_null`. Provenance is in `results/independent-basis-2026-12-19/PROVENANCE.txt`.

**The conditional consequence on production's own `angle`** (Migration Plan, `estimated_null`). The decision records `band_angle_exceeds: true`. That comes only from `ib_band_r0.5_s2`, the band design at unequal dispersion (s = 2), where production's `angle` reads 441 of 1,000 (the committed parent `band_n320_r0.5_s2` read 229 of 500). At equal dispersion production holds: 58 and 46 of 1,000, under the bound of 63. The user decided on 2026-12-19 to put the count in the "Not yet established" entry on the stage effect, and to give the question of what a null would need there to open item 17, the unequal-dispersion item that this verdict names a reference for, instead of opening a new item.
