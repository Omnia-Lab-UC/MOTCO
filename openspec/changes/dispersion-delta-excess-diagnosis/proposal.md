# Proposal

## Why

Under unequal group dispersion the trajectory test loses its size, and draws within each group do not restore `delta` (roadmap items 26 and 27, re-read `dispersion_excess`; [group-dispersion report](../../../docs/reports/group-dispersion-2026-11-24.md)). Where that excess comes from is unread (roadmap open item 17), so a rejection of `delta` is evidence of a difference in trajectory or in dispersion, and no change can say what would repair it.

- **What the within-group draws leave.** They keep each group's own dispersion in every draw. With balanced groups at n = 200 and δ = 2.0, `delta` rejects 86, 219 and 332 times of 500 at scales of 1.25, 1.5 and 2 under the unrestricted draws, and 80, 215 and 319 times under draws within group. Where the wider group is the larger they raise it (109 to 223 at a share of 0.2 and a scale of 2).
- **The guess is untested.** The group-dispersion design (D7) guessed that the in-sample stage fit follows the wider group's noise more, so that group's path is longer in scores that no residual permutation refits. The run recorded the guess and did not test it.
- **The committed tables agree with it and cannot decide it.** PCA at the production rank reads `delta` at 8, 23 and 78 of 500 on the same units, against 10 at equal dispersion. That arm was read under the unrestricted draws only, and its basis differs from production's in more than its supervision.
- **A pre-check agrees** (2026-11-30, `notes.md`; scratch, at seeds outside every run; not a result). On 50 null datasets per design at n = 200 and δ = 2.0, `delta` under draws within group rejected 31 times with balanced groups at a scale of 2 on the units' own scores, and never on a basis fitted to a second sample of the same population. At shares of 0.8 and 0.2 it read 31 and 22 against 1 and 3. On its own scores the wider group's path was the longer in 98 % of the balanced units, by 4.2 % in the mean. On the independent basis it was the longer in 50 %, by −0.2 %. Six designs at the other sample sizes and stage effects agreed at 25 replicates.
- **What waits on it.** A change for a null or a fit that holds size under unequal dispersion needs to know which of the two to change. Open item 3's bias correction needs to know whether a per-group trace is the whole of what it must correct.
- **The records are gone.** The group-dispersion run's per-unit records were removed from the cluster, so its units are regenerated, and a gate ties the new readings to its committed counts.

## What Changes

- **A validation driver.** `scripts/dispersion_diagnosis_check.py` (`run` | `merge` | `decide`, an sbatch array beside it). No package change. Every unit is a committed null unit of the group-dispersion run, rerun at its name and seeds through that run's unit, imported unchanged: three blocks, three stages, the anchor cell, base seed 2043, 500 replicates, 999 permutations.
- **Sixteen committed designs, 8,000 units** (s is the second group's noise scale; committed `delta` rejections of 500 under the unrestricted draws and under draws within group):

  | family | design | n | δ | share | s | unrestricted | within group |
  |---|---|---|---|---|---|---|---|
  | `control` | `n200` | 200 | 2.0 | 0.5 | 1 | 34 | 36 |
  | `control` | `n200_r0.8` | 200 | 2.0 | 0.8 | 1 | 27 | 27 |
  | `control` | `n500_r0.8` | 500 | 2.0 | 0.8 | 1 | 19 | 17 |
  | `control` | `n200_delta0.5_r0.8` | 200 | 0.5 | 0.8 | 1 | 21 | 19 |
  | `control` | `band_n320_r0.8` | 320 | 0.05 | 0.8 | 1 | 24 | 23 |
  | `balanced` | `n200_r0.5_s1.25` | 200 | 2.0 | 0.5 | 1.25 | 86 | 80 |
  | `balanced` | `n200_r0.5_s1.5` | 200 | 2.0 | 0.5 | 1.5 | 219 | 215 |
  | `balanced` | `n200_r0.5_s2` | 200 | 2.0 | 0.5 | 2 | 332 | 319 |
  | `balanced` | `n80_r0.5_s2` | 80 | 2.0 | 0.5 | 2 | 334 | 298 |
  | `balanced` | `n500_r0.5_s2` | 500 | 2.0 | 0.5 | 2 | 295 | 291 |
  | `balanced` | `n200_delta0.5_r0.5_s2` | 200 | 0.5 | 0.5 | 2 | 287 | 277 |
  | `balanced` | `band_n320_r0.5_s2` | 320 | 0.05 | 0.5 | 2 | 498 | 497 |
  | `unbalanced` | `n200_r0.8_s1.5` | 200 | 2.0 | 0.8 | 1.5 | 249 | 173 |
  | `unbalanced` | `n200_r0.8_s2` | 200 | 2.0 | 0.8 | 2 | 412 | 288 |
  | `unbalanced` | `n200_r0.2_s1.5` | 200 | 2.0 | 0.2 | 1.5 | 66 | 137 |
  | `unbalanced` | `n200_r0.2_s2` | 200 | 2.0 | 0.2 | 2 | 109 | 223 |

- **The gate.** For every design, every arm of the group-dispersion run must reproduce its committed counts exactly.
- **The judged arm: a basis the measured samples did not fit.** For each unit a second sample is drawn from the same population: the unit's differential indicators, cell sizes and dispersion scales, with noise from a separate stream. The production stage space is fitted to it at the unit's cross-validated rank. The unit's own samples are projected on that basis, and `delta`, `angle` and `shape` are read under draws within group at the unit's RRPP seed. Only the sample that fitted the basis differs from the committed within-group arm.
- **Recorded arms**, which decide nothing:
  - the independent basis under the unrestricted draws;
  - the refit arm: the production statistics against a null that refits the stage space, at the unit's rank, in every within-group draw of the feature residuals. It is the one arm here that a cohort could run. The pre-check read it within size at δ = 2.0 and above it in the band;
  - the group-dispersion run's own arms.
- **A predeclared decision.** `dispersion_diagnosis_decision.json` (rule version 1). `delta`, `angle` and `shape` of the judged arm at p < 0.05, judged by `judge_rates` in three families: `control` (m = 15), `balanced` (m = 21) and `unbalanced` (m = 12). The verdict is the first that applies: `reproduction_failed` | `reference_failed` (`control` fails) | `excess_remains` (`balanced` fails) | `unbalanced_excess_remains` (`unbalanced` fails) | `in_sample_fit`.
- **Beside the verdict.** The in-sample within-group arm's label on the same families; both bases' counts by design; per design and basis, the second group's path-length excess over the first's, the within-cell dispersion ratio and the mean path length; the recorded arms' labels.
- **Documentation and records.** A dated report `docs/reports/dispersion-diagnosis-<date>.md`; aggregates under `results/dispersion-diagnosis-<date>/`; the measurement-visibility section on group dispersion; roadmap open item 17 and the "Not yet established" entry on noise; `AGENTS.md`.

**Non-goals.**
- **A remedy.** The refit arm is recorded only. A null or a fit is adopted on size, power and specificity together, and this run has no plant.
- **Any default or package change.** `motco analyze` and the harness run what they ran, and the within-group draws stay outside both.
- **Power of any arm.** Every unit is a null unit.
- **A split-sample or cross-fitted basis.** It halves the measured sample, so its reading is not comparable with the committed counts. It belongs to the change the verdict opens (roadmap open item 5 lists it as an arm).
- **Other dispersion patterns.** A dispersion that differs by stage, by feature or in correlation structure is not read.
- **A cohort's own dispersion.** Reading the two case studies' residual dispersion belongs to their repositories.

## Capabilities

### New Capabilities
- `dispersion-diagnosis-validation`: the judged null-only reading of the trajectory statistics on a stage basis fitted to an independent sample of the population, on the group-dispersion validation's own units. It covers the reproduction of the committed designs, the three families and the verdict, the recorded arms, the path-length readings and the dated report.

### Modified Capabilities
- `latent-space-metric-compatibility`: the measurement-visibility documentation states where the excess that within-group draws leave comes from, and what that means for a permutation null at a fixed basis.

## Impact

- **Scripts:** `scripts/dispersion_diagnosis_check.py` and `scripts/dispersion_diagnosis_array.sbatch`. They import unchanged `group_dispersion_check` (the unit, the within-group arm and its reading helper, the merge helpers), `univariate_baseline_check`, `latent_space_comparison` (seeds, settings binding) and `stage_span_paper_grade_decision` (`judge_rates`).
- **Committed parents bound by sha256:** `settings.json`, `rate_table.csv`, `cell_table.csv` and `within_group_table.csv` of `core/` and `columns/` under `results/group-dispersion-2026-11-24/`.
- **Tests:** `tests/test_dispersion_diagnosis_check.py`.
- **Package code:** none. MOTCO stays at 0.27.0. The independent sample is built in the driver from the generator's own steps, and a test requires that it reproduce the unit's dataset exactly when handed the generator's stream.
- **Compute:** 8,000 units. The group-dispersion run recorded a mean of 16 s per unit in `core` and 27 s in `columns`, which puts the parent's unit near 47 core-hours; the pre-check measured the new arms at 6 s per unit at n = 200 and 24 s in the band on the workstation, about 21 core-hours over the run. The estimate is near 65 core-hours. A local smoke replaces it, and launch waits on the user's approval with a cap.
- **Compatibility:** every committed configuration, fixture, record and report is unchanged.
