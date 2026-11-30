# Notes

## Smoke (2026-11-30, task 3.1)

Run on the workstation (`nixos-home`, 16 threads) in the worktree of `feat/dispersion-delta-excess-diagnosis` at `04e1418` with the driver uncommitted: Python 3.11.15, numpy 2.3.5, scipy 1.16.3, scikit-learn 1.8.0, pandas 2.3.3, MOTCO 0.27.0. BLAS pinned to one thread in the shell, 12 workers, `run --reps 2` (every design, the anchor, 999 permutations), then `merge` and `decide`. 32 units in 2 min 19 s of wall time.

- **Failures:** none. No unit, own refit, independent fit or refit arm failed, and no refit was inconsistent (32 of 32 reproduced the production statistics exactly). The within-group arm was consistent in all 32.
- **Reproduction:** 352 rows compared, none unresolved. All 288 that differ are the smoke's size (2 units against the committed 500: 272 rate rows and the 16 within-group rows). The 64 that match are the four `concat` arms, which neither run records (count 0 in both).
- **Decision:** `reproduction_failed`, with every judged reading unavailable (2 of the 450 units required), as a smoke must read.
- **Ranks:** 2 or 3 at δ = 2.0 and n = 80; 3 to 5 at δ = 0.5; 3, 6 and 19 (twice) in the band.

**Timing** (mean of 2 units per design, seconds, 12 concurrent workers):

| design | group-dispersion unit | own refit | independent arms | refit arm | unit |
|---|---|---|---|---|---|
| n = 200, δ = 2.0 (9 designs) | 21 to 32 | 0.3 to 0.5 | 1.1 to 1.9 | 3.6 to 8.0 | 26 to 42 |
| `n80_r0.5_s2` | 28.1 | 0.4 | 1.6 | 3.8 | 33.9 |
| `n500_r0.8`, `n500_r0.5_s2` | 48.3, 52.1 | 0.5 | 2.0, 2.1 | 11.4, 9.5 | 62.2, 64.2 |
| `n200_delta0.5_r0.8`, `n200_delta0.5_r0.5_s2` | 29.0, 29.6 | 0.4 | 1.6 | 7.4, 7.6 | 38.4, 39.2 |
| `band_n320_r0.8`, `band_n320_r0.5_s2` | 38.1, 43.5 | 0.4 | 1.7, 1.4 | 22.4, 19.0 | 62.6, 64.2 |
| mean over designs | 32.1 | 0.4 | 1.5 | 8.0 | 42.0 |

The refit arm at the band's rank 19 took 35.5 s and 27.9 s (the two slowest units, 68.7 s and 74.8 s in all), against 21 to 24 s in the pre-check's band mean.

**Projection.**
- At workstation times: 8,000 × 42.0 s = 93 core-hours, 22 of them the diagnosis arms.
- On `ing`: the group-dispersion run recorded a mean unit of 16.2 s in `core` and 27.2 s in `columns`, and the same designs' parent unit took about 1.6 times that here under 12-way load. Scaled by 1.6: about 45 core-hours for the parent unit and 14 for the diagnosis, near 60 core-hours, in line with the proposal's 65.
- **Proposed cap: 100 core-hours**, the workstation-time projection with margin, which covers saturated nodes.
- **Proposed array:** 160 shards of 50 units (`--array=0-159%48`). Round-robin over the design-major order gives every shard about three units of each design, so the band's slow refits are spread. About 25 minutes of compute per shard at `ing` times, and near 1.5 hours of wall time at 48 concurrent tasks.

**Amendments:** none. The run waits on the user's approval of the cap.

## Pre-check (2026-11-30; not a result)

Run before the proposal was written, on the workstation (`nixos-home`, 16 threads) in the worktree of `feat/dispersion-delta-excess-diagnosis` at `04e1418` with nothing committed: Python 3.11.15, numpy 2.3.5, scipy 1.16.3, scikit-learn 1.8.0, pandas 2.3.3, MOTCO 0.27.0. BLAS pinned to one thread in the shell.

**What it ran.** Null datasets of group-dispersion designs, with the generator parameters read from that run's committed `settings.json`, on the anchor cell. Each unit took the production cross-validated fit and 999 permutations. The seeds are a hash of `["dispersion-diagnosis-probe", 990017, design, replicate, role]` with the roles `generator`, `rrpp` and `twin`, so no dataset or draw is one of any run's or of the earlier probes' (bases 990008 and 990009).

**Five readings per unit**, `delta` / `angle` / `shape` at p < 0.05 with the harness's p-value rule:

- `own, unrestricted`: the unit's own scores under RRPP's unrestricted draws (production).
- `own, within group`: the same scores under draws within group (the group-dispersion run's recorded arm).
- `independent, unrestricted` and `independent, within group`: the unit's pooled-standardized features projected on a stage PLS fitted, at the unit's CV rank, to a second sample of the same population. The second sample follows the generator's own steps for the unit's parameters and seed, with both groups' noise drawn from another generator.
- `refit, within group`: the production statistics against a null that permutes the reduced model's feature residuals within group and refits the stage PLS at the unit's rank in every draw.

### n = 200, δ = 2.0 (50 replicates per design)

Rejections of 50 (`delta` / `angle` / `shape`). The scale s is the second group's and the share the first group's.

| design | own, unrestricted | own, within group | independent, unrestricted | independent, within group | refit, within group |
|---|---|---|---|---|---|
| `n200` (equal dispersion) | 3 / 4 / 1 | 2 / 3 / 1 | 1 / 4 / 2 | 1 / 3 / 2 | 0 / 1 / 0 |
| `n200_r0.5_s2` | 32 / 1 / 3 | 31 / 0 / 2 | 1 / 3 / 0 | 0 / 2 / 1 | 2 / 0 / 2 |
| `n200_r0.8_s2` | 42 / 13 / 15 | 31 / 4 / 0 | 11 / 7 / 18 | 1 / 4 / 2 | 0 / 0 / 0 |
| `n200_r0.2_s2` | 6 / 0 / 0 | 22 / 2 / 3 | 0 / 0 / 0 | 3 / 2 / 1 | 2 / 1 / 1 |

- **The own-score readings match the committed rates.** `delta` at s = 2 reads 0.64 / 0.84 / 0.12 under the unrestricted draws and 0.62 / 0.62 / 0.44 within group, against the committed 0.66 / 0.82 / 0.22 and 0.64 / 0.58 / 0.45.
- **On the independent basis `delta` under draws within group reads 0, 1 and 3 of 50** where the own scores read 31, 31 and 22.
- **The unrestricted draws on the independent basis still fail where the wider group is the smaller** (11 / 7 / 18 at share 0.8) and reject nothing where it is the larger. That is the exchange of residuals between groups, which does not depend on the basis.
- **The refit null reads 0 to 2 of 50** on every statistic. At 50 replicates a rate of 0.05 has a standard error of 0.031, so this cannot tell exact size from a conservative test.

**Path lengths.** The second group's path length over the first's, minus one, and the two groups' within-cell SD in the coordinates (root mean within-cell variance, summed over coordinates):

| design | basis | mean | median | share of units above zero | SD ratio (median) | mean path length |
|---|---|---|---|---|---|---|
| `n200` | own | −0.004 | −0.004 | 0.42 | 0.99 | 44.5 |
| `n200` | independent | −0.001 | −0.002 | 0.40 | 1.00 | 43.2 |
| `n200_r0.5_s2` | own | 0.042 | 0.042 | 0.98 | 1.97 | 39.1 |
| `n200_r0.5_s2` | independent | −0.002 | −0.000 | 0.50 | 1.98 | 37.6 |
| `n200_r0.8_s2` | own | 0.062 | 0.058 | 1.00 | 1.97 | 42.5 |
| `n200_r0.8_s2` | independent | −0.001 | −0.003 | 0.44 | 1.98 | 40.3 |
| `n200_r0.2_s2` | own | 0.026 | 0.028 | 0.82 | 2.03 | 36.4 |
| `n200_r0.2_s2` | independent | −0.006 | −0.004 | 0.40 | 2.01 | 35.4 |

- **On its own scores the wider group's path is the longer one in 82 to 100 % of units**, by 2.6 to 6.2 % in the mean. On the independent basis it is the longer in 40 to 50 %, as at equal dispersion.
- **The dispersion ratio is 2 in both bases**, as the scale implies for any linear coordinate. The two bases differ in which group's path is longer, not in the noise each group carries.
- **The independent basis keeps 0.95 to 0.97 of the own-score path length.**

**Checks.**
- Handed the generator's own stream, the builder of the second sample returned the unit's dataset exactly (the three blocks and the metadata) on replicate 0 of each design. At the `twin` seed the expression block differed in every unit.
- The own model's `transform` of the pooled-standardized features equals its stored training scores to 7.1e-14 at most.
- The refit of the unpermuted features reproduced the production statistics in 200 of 200 units.
- No unit failed. The CV rank was 2 in 170 units and 3 in 30, the latter only under a scale.

**Timing** (10 workers; the last minutes shared the machine with the second pre-check). A unit took 28 to 30 s: the CV fit 21 to 23 s, the independent fit 0.3 s, the four RRPP readings 2.2 s together and the refit arm 4.3 to 4.6 s. The unbalance diagnosis's units ran in about half the workstation's time on `ing`.

### The other columns (25 replicates per design)

The same script on six designs of the group-dispersion run's `columns` profile. Rejections of 25 (`delta` / `angle` / `shape`):

| design | own, unrestricted | own, within group | independent, unrestricted | independent, within group | refit, within group |
|---|---|---|---|---|---|
| `n80_r0.5_s2` | 19 / 1 / 1 | 19 / 1 / 0 | 1 / 1 / 0 | 1 / 1 / 0 | 0 / 1 / 0 |
| `n500_r0.5_s2` | 19 / 1 / 3 | 19 / 1 / 3 | 1 / 1 / 0 | 1 / 0 / 0 | 0 / 0 / 1 |
| `n200_delta0.5_r0.8` (equal dispersion) | 1 / 3 / 1 | 1 / 4 / 1 | 0 / 2 / 1 | 0 / 2 / 2 | 0 / 5 / 1 |
| `n200_delta0.5_r0.5_s2` | 10 / 1 / 0 | 10 / 0 / 0 | 3 / 0 / 0 | 2 / 0 / 0 | 0 / 3 / 2 |
| `band_n320_r0.8` (equal dispersion) | 0 / 1 / 0 | 0 / 1 / 0 | 0 / 0 / 0 | 0 / 1 / 0 | 0 / 2 / 0 |
| `band_n320_r0.5_s2` | 25 / 8 / 4 | 25 / 7 / 5 | 4 / 1 / 0 | 0 / 2 / 0 | 11 / 6 / 5 |

- **The independent basis reads `delta` at 1, 1, 2 and 0 of 25 under draws within group** where the own scores read 19, 19, 10 and 25. At 25 replicates a rate of 0.05 has a standard error of 0.044.
- **The refit null does not hold in the band at s = 2:** 11 / 6 / 5 of 25. Of the 17 units whose CV rank is below 10 it rejects `delta` in 11, and of the 8 at rank 12 to 19 in none (`angle` 5, `shape` 3). At δ = 0.5 and equal dispersion it reads `angle` at 5 of 25, where the own scores read 3 and 4 under the two sets of draws.
- **A guess about the refit null, not tested.** Its draws keep the reduced model's fitted values, so the noise of the pooled stage means is in every draw and each refit leans on it again, while the draw's own residuals add a second layer. At δ = 2.0 that noise is small beside the stage program. In the band it is most of what the fit follows.

**Path lengths** (as above):

| design | basis | mean | median | share of units above zero | SD ratio (median) | mean path length |
|---|---|---|---|---|---|---|
| `n80_r0.5_s2` | own | 0.111 | 0.096 | 1.00 | 2.05 | 40.9 |
| `n80_r0.5_s2` | independent | 0.031 | 0.017 | 0.64 | 1.99 | 37.4 |
| `n500_r0.5_s2` | own | 0.019 | 0.020 | 1.00 | 2.00 | 38.7 |
| `n500_r0.5_s2` | independent | −0.001 | 0.001 | 0.60 | 1.99 | 38.1 |
| `n200_delta0.5_r0.8` | own | 0.009 | −0.000 | 0.48 | 1.00 | 29.2 |
| `n200_delta0.5_r0.8` | independent | 0.030 | 0.023 | 0.52 | 0.99 | 27.3 |
| `n200_delta0.5_r0.5_s2` | own | 0.152 | 0.171 | 0.96 | 2.10 | 24.9 |
| `n200_delta0.5_r0.5_s2` | independent | 0.037 | 0.026 | 0.64 | 2.01 | 20.9 |
| `band_n320_r0.8` | own | 0.056 | 0.071 | 0.76 | 1.00 | 14.3 |
| `band_n320_r0.8` | independent | 0.343 | 0.232 | 0.80 | 1.00 | 5.4 |
| `band_n320_r0.5_s2` | own | 1.672 | 1.841 | 1.00 | 1.99 | 12.9 |
| `band_n320_r0.5_s2` | independent | 0.782 | 0.670 | 0.92 | 1.98 | 3.6 |

- **The independent basis keeps less of the path as the stage effect weakens:** 0.98 of the own-score path at n = 500, 0.91 at n = 80, 0.84 and 0.93 at δ = 0.5, and 0.28 and 0.38 in the band.
- **A path difference remains on the independent basis where the cell means are noisy.** In the band at s = 2 the wider group's path is the longer in 92 % of units, by 78 % in the mean, and `delta` rejects 0 of 25 under draws within group and 4 of 25 under the unrestricted ones. At `band_n320_r0.8` the second group is the smaller one at equal dispersion, and its path is the longer in 80 %. Fixed coordinates carry this difference into a null that keeps each group's dispersion and cell sizes.

**Checks.** The builder returned the unit's dataset exactly on replicate 0 of each of the six designs. `transform` against the stored scores: 9.0e-14 at most. The refit of the unpermuted features reproduced the production statistics in 150 of 150 units, and no unit failed. The band's CV rank ran from 2 to 19, and 12 of its 50 units were at the cap of 19.

**Timing** (11 workers on 16 threads). Mean unit 28 s at n = 80, 34 and 40 s at δ = 0.5, 51 s at n = 500 and 60 s in the band (122 s at most). The refit arm took 3.4 s at n = 80, 5.8 and 8.0 s at δ = 0.5, 9.3 s at n = 500 and 21 to 24 s in the band (59 s at most, at rank 19). Over the sixteen designs at 500 replicates the new arms come to about 21 core-hours at these workstation times.

### What the pre-check is not

Ten designs at 25 or 50 replicates, at probe seeds, with the readings taken by a scratch script and not by the driver. It motivated the judged arm, the families, the recorded refit arm and the path-length table. The run's rule is the standing size rule, with no threshold taken from these counts.

Scratch scripts and records: `dd_probe.py`, `dd_summary.py`, `dd_probe.jsonl` and `dd_probe_columns.jsonl` in the session scratchpad (not committed). The probe seeds above are spent.
