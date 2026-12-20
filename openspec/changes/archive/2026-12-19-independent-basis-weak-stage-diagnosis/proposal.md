# Proposal

## Why

The dispersion diagnosis measured null units on a stage basis fitted to a second sample of the same population, to learn whether the `delta` excess under unequal group dispersion comes from fitting the stage space on the measured samples (roadmap item 29; [report](../../../docs/reports/dispersion-diagnosis-2026-11-30.md)). It read `reference_failed`: the independent basis lost size at equal dispersion, so by its rule nothing was read about the source, and open item 17 waits on a diagnosis of the reference (open item 18).

- **The failure is two readings in one column.** `angle` in the weak-stage band (δ = 0.05, n = 320) read 42 of 500 at equal dispersion against a ceiling of 39, and 49 against 40 with balanced groups at a scale of 2. The other 46 readings held, at most 34.
- **The band's `angle` is high on every basis.** On the same equal-dispersion units the own basis reads 37 and 34, the refit null 51 and PCA at the production rank 71. On the stage-effect scaling run's balanced band anchors PCA reads 73, 108 and 87 of 500 where production reads 25, 26 and 35.
- **On the independent basis `delta` errs the other way.** It reads 13 and 14 of 500 in the band, where an exact test expects 25.
- **A guess fits all three.** RRPP's draws keep the reduced model's fitted stage means, which carry the pooled means' noise, and add each cell's noise again. The trajectory the two groups share is then longer in a draw than in the data. That narrows the null of `angle` and widens the null of `delta`, on any fixed basis, once the stage program is no longer large beside the noise of the cell means. If so, the excess is the permutation null's and not the independent basis's.
- **The committed tables cannot decide it.** The diagnosis read one null per basis, on units that are now seen.
- **A pre-check agrees** (2026-12-10, `notes.md`; scratch, at seeds outside every run; not a result). On 300 null datasets per design at forced ranks of 2, 10 and 19, on a basis fitted to a second sample, the common trajectory's squared length in the Freedman–Lane draws was 1.3 to 1.7 times the data's in the band, and 0.94 to 1.12 times with the population means in place of the fitted values or with the labels exchanged within stage. With balanced groups `angle` rejected 22 and 26 times of 300 at ranks 10 and 19 under Freedman–Lane draws, against 17 and 16 with the population means and 14 and 12 under the exchange, and `delta` 7 and 7 against 19 and 17 and 11 and 15. At a share of 0.8 the gap was smaller (`angle` 24 and 24 against 21 and 19 and 19 and 19), and at rank 2 no null exceeded. At δ = 0.5 the three nulls agreed within one rejection of 150 on `angle`.
- **What waits on it.** Open item 17: with a reference, the source of the `delta` excess can be read on fresh units, and the trajectory test's dispersion clause either gets an explanation or keeps its "unexplained". The band is also where the case studies sit: their held-out stage AUROC is 0.60 and 0.64, the band's 0.58 to 0.66.

## What Changes

- **A validation driver.** `scripts/independent_basis_check.py` (`run` | `merge` | `decide`, an sbatch array beside it). No package change. Every unit is a null unit on three blocks and three stages, the anchor cell, base seed 2043, 999 permutations.
- **A gate: the two committed designs that failed, 1,000 units.** `band_n320_r0.8` and `band_n320_r0.5_s2` are rerun at their names and seeds through the diagnosis's unit, imported unchanged, at 500 replicates. Every arm must reproduce the diagnosis's committed counts exactly, the 42 and the 49 included.
- **Six fresh designs, 6,000 units**, under new names and seeds at 1,000 replicates (s is the second group's noise scale, the share the first group's):

  | design | n | δ | share | s |
  |---|---|---|---|---|
  | `ib_band_r0.8` | 320 | 0.05 | 0.8 | 1 |
  | `ib_band_r0.5` | 320 | 0.05 | 0.5 | 1 |
  | `ib_band_r0.5_s2` | 320 | 0.05 | 0.5 | 2 |
  | `ib_delta0.1_r0.8` | 320 | 0.1 | 0.8 | 1 |
  | `ib_delta0.2_r0.8` | 320 | 0.2 | 0.8 | 1 |
  | `ib_delta0.5_r0.8` | 320 | 0.5 | 0.8 | 1 |

  Each is the committed band generator with the share, the scale or the stage effect replaced.
- **Two bases per unit.** The unit's production scores, and the diagnosis's independent basis: production fitted to a second sample of the unit's population at the unit's cross-validated rank, with the unit's own features projected on it. The independent sample is also fitted at ranks 2 and 19, which the measured samples did not select.
- **Four nulls on one set of draws**, at the unit's RRPP seed:
  - `fl_within` and `fl_unrestricted`: Freedman–Lane, the reduced model's fitted values plus its permuted residuals, within group (the diagnosis's judged arm) and unrestricted (production's draws);
  - `population_means`: the population cell means plus the same permuted residuals;
  - `population_null`: the population cell means plus the samples' permuted deviations from them. On a basis the samples did not fit, each draw is a draw of the data's own distribution;
  - `exchange`: the group labels exchanged within stage, on both bases.
- **Recorded per unit and basis.** The squared length of the net displacement common to both groups, in the data, in the population means and in each null's draws.
- **A predeclared decision.** `independent_basis_decision.json` (rule version 1). `delta`, `angle` and `shape` at p < 0.05 on the independent basis, judged by `judge_rates` on the fresh units in two families: `reference` (`population_null` on the six designs, m = 18) and `replication` (`fl_within` on the three designs at δ = 0.05, m = 9). The verdict is the first that applies: `reproduction_failed` | `reference_invalid` (`reference` fails) | `not_replicated` (both hold) | `estimated_null` (`reference` holds, `replication` fails).
- **Beside the verdict.** A label per null and basis; the stage-effect ladder by δ; the fixed-rank readings; the common-trajectory ratios; the gate units' counts under the new nulls beside their committed ones; production's own readings on every fresh design.
- **Documentation and records.** A dated report `docs/reports/independent-basis-<date>.md`; aggregates under `results/independent-basis-<date>/`; the measurement-visibility section on group dispersion; roadmap open items 18 and 17 and the history; `AGENTS.md`.

**Non-goals.**
- **Open item 17's reading.** The source of the `delta` excess is read on fresh units of the eleven unequal-dispersion designs in the change this verdict opens.
- **A remedy.** The population null and the independent basis need the population and a second sample of it. The exchange within stage tests the absence of any group effect, and it is recorded only: a null is adopted on size, power and specificity together, and this run has no plant.
- **Any default or package change.** `motco analyze` and the harness run what they ran.
- **Power of any null.** Every unit is a null unit.
- **Other designs.** Four stages, covariates, other feature counts, larger samples at δ = 0.05 and a cohort's own table are not read.

## Capabilities

### New Capabilities
- `independent-basis-validation`: the judged null-only reading of the trajectory statistics on a stage basis fitted to an independent sample, under Freedman–Lane draws and under draws about the population means, on fresh units at a weak stage effect and up a stage-effect ladder. It covers the gate on the dispersion diagnosis's failing designs, the two families and the verdict, the recorded nulls, the common-trajectory readings and the dated report.

### Modified Capabilities
- `latent-space-metric-compatibility`: the measurement-visibility documentation states whether an independent basis holds size at a weak stage effect, and what a fixed basis reads there under residual permutation.

## Impact

- **Scripts:** `scripts/independent_basis_check.py` and `scripts/independent_basis_array.sbatch`. They import unchanged `dispersion_diagnosis_check` (the gate's unit, the independent sample's builder and seed, the path readings), `group_dispersion_check` (design generators, the strata reading, merge helpers), `univariate_baseline_check`, `latent_space_comparison` (seeds, settings binding) and `stage_span_paper_grade_decision` (`judge_rates`).
- **Committed parents bound by sha256:** `settings.json`, `rate_table.csv`, `within_group_table.csv` and `diagnosis_table.csv` under `results/dispersion-diagnosis-2026-11-30/`, and through that driver the group-dispersion run's files it binds.
- **Tests:** `tests/test_independent_basis_check.py`.
- **Package code:** none. MOTCO stays at 0.30.0.
- **Compute:** 7,000 units. The gate's unit took 63 s in the band on the workstation, about 18 core-hours for its 1,000. A fresh unit drops the split test, the scan and the refit null and adds twelve null readings on four bases. The pre-check's unit (fifteen such readings and no cross-validation) took 47 s in the mean under a full workstation, which puts a fresh unit near 65 s with its cross-validated fit, about 108 core-hours for 6,000. The estimate is near 126 core-hours at workstation times; the diagnosis ran on `ing` in 0.55 of its workstation projection, which would be about 70. A local smoke replaces it, and launch waits on the user's approval with a cap.
- **Compatibility:** every committed configuration, fixture, record and report is unchanged.
