# An independent basis at a weak stage effect — report (2026-12-19)

**Change:** `independent-basis-weak-stage-diagnosis` (roadmap open item 18; no package change, MOTCO 0.30.0).
**Reads:** `results/independent-basis-2026-12-19/` (`independent_basis_decision.json`, `settings.json`,
`rate_table.csv`, `cell_table.csv`, `geometry_table.csv`, `diagnosis_table.csv`, `accounting.json`,
`reproduction.json`, `PROVENANCE.txt`). **Parent:** the [dispersion diagnosis](dispersion-diagnosis-2026-11-30.md)
(its settings, rate, within-group and diagnosis tables, bound by sha256). **Concept page:**
[measurement visibility](../measurement-visibility.md#unequal-group-dispersion-and-unbalance).

The dispersion diagnosis read the group-dispersion null units on a stage basis fitted to a second sample of the same
population. In the weak-stage band (δ = 0.05, n = 320) that basis's `angle` exceeded under within-group draws, at
equal dispersion (42 of 500) and with balanced groups at s = 2 (49 of 500). That made the basis no reference, and the
source of the dispersion excess stayed unread (item 29, `reference_failed`). The design of this change guessed why.
RRPP's draws are Freedman–Lane's: the reduced model's fitted values plus its permuted residuals. With no group effect
the fitted values are the stage means pooled over the groups, and they carry the pooled means' noise. Every draw keeps
that noise and adds each cell's own, so the trajectory common to both groups is longer in the null than in the data.
A longer common part narrows the null of `angle` and widens that of `delta`. This run tests the guess on fresh units
under nulls that keep the basis and change what is permuted. Every unit is a null unit.

- **The units.** Six fresh designs, 1,000 units each: the band three ways and a stage-effect ladder. The diagnosis's
  two failing designs are rerun at their names and seeds as a gate, 500 units each.
- **The bases.** The unit's own production scores (`own`), and production fitted to a second sample of the unit's
  population at the unit's cross-validated rank (`independent`). The same second sample is also fitted at ranks 2 and
  19 (`independent_r2`, `independent_r19`).
- **The nulls**, on one loop of 999 draws per basis at the unit's RRPP seed:
    - `fl_within`: Freedman–Lane, with draws within group (the diagnosis's judged arm).
    - `fl_unrestricted`: Freedman–Lane with unrestricted draws (production's own null on the own basis).
    - `population_means`: the projected population cell means plus the reduced model's permuted residuals.
    - `population_null`: the projected population cell means plus the samples' permuted deviations from them.
    - `exchange`: the rows permuted within stage.
- **The decision**, fixed before any unit ran, judges two families on the independent basis at the cross-validated
  rank: `reference` (`population_null` on the six fresh designs), then `replication` (`fl_within` on the three band
  designs).

**In one paragraph.**

- **The verdict is `estimated_null`.** `reference` holds: 18 readings, none above the bound, at most 61 of 1,000.
  `replication` fails: `angle` reads 76, 69 and 103 of 1,000 in the three band designs, all above the ceiling of 68.
- **What the rule reads from it.** On the same units, basis and indices, a stage basis the measured samples did not
  fit holds size under draws about the population means. It loses size under Freedman–Lane draws. The excess belongs
  to the null's fitted values, not to the basis.
- **Replacing only the fitted values removes the excess.** `population_means` keeps the Freedman–Lane residuals and
  puts the population means where the reduced model's fitted values were. Its `angle` reads 60, 49 and 43 in the band.
  On the gate units, where `fl_within` read the committed 42 and 49 of 500, `population_null` reads 24 and 23.
- **The common trajectory is where the design said to look.** In the band, the Freedman–Lane draws make the common
  trajectory's squared length 1.30 to 1.72 times the data's on the independent basis. The population nulls make it 0.98
  to 1.03 times, and the exchange 0.99 to 1.00. The ratio falls to 1.09 at δ = 0.1, 1.02 at 0.2 and 1.01 at 0.5.
- **The ladder.** `fl_within`'s `angle` on the independent basis reads 76 at δ = 0.05 and 52, 51 and 52 at 0.1, 0.2
  and 0.5. The Freedman–Lane draws come back between the first two steps.
- **It grows with the measured dimension.** At a fixed rank of 2, `fl_within`'s `angle` holds in the band (54, 35,
  59). At 19 it exceeds (81, 76, 120). `population_null` holds at both ranks.
- **Production at equal dispersion holds.** On its own scores and draws, production reads at most 58 of 1,000 on every
  statistic in every fresh equal-dispersion design. In the band at s = 2 it reads `delta` 989, `angle` 441 and `shape` 217
  of 1,000, which is the dispersion excess of item 26, larger in the band than at δ = 2.0.
- **The gate passed.** All 64 compared rows reproduce the diagnosis's committed counts exactly. 7,000 of 7,000 units
  completed, with no failed basis or null, in 43.1 recorded core-hours against the approved cap of 60.
- **What it holds for.** Simulated Gaussian noise at 658 features, three stages and no covariates. Every unit is a
  null unit, so no null's power was read. The independent basis and the population means need what no cohort has, a
  second sample and the population itself: they locate the excess and repair nothing. The exchange within stage tests
  the absence of any group effect and was recorded only. The rule was written after a pre-check that saw rejection
  rates.

## 1. Configuration and provenance

- **One run, no profile.** Methylation, expression and proteomics (658 features), three stages, the anchor cell, base
  seed 2043, 999 permutations.
- **The designs** (s is the second group's noise scale, the share the first group's):

  | role | design | n | δ | share | s | units |
  |---|---|---|---|---|---|---|
  | gate | `band_n320_r0.8` | 320 | 0.05 | 0.8 | 1 | 500 |
  | gate | `band_n320_r0.5_s2` | 320 | 0.05 | 0.5 | 2 | 500 |
  | band | `ib_band_r0.8` | 320 | 0.05 | 0.8 | 1 | 1,000 |
  | band | `ib_band_r0.5` | 320 | 0.05 | 0.5 | 1 | 1,000 |
  | band | `ib_band_r0.5_s2` | 320 | 0.05 | 0.5 | 2 | 1,000 |
  | ladder | `ib_delta0.1_r0.8` | 320 | 0.1 | 0.8 | 1 | 1,000 |
  | ladder | `ib_delta0.2_r0.8` | 320 | 0.2 | 0.8 | 1 | 1,000 |
  | ladder | `ib_delta0.5_r0.8` | 320 | 0.5 | 0.8 | 1 | 1,000 |

  - **The gate units** are the diagnosis's: its generators, names and seeds, through
    `dispersion_diagnosis_check.evaluate_unit`, imported unchanged.
  - **The fresh designs** take the group-dispersion run's committed `band_n320` generator, with the share and the
    scale set by `group_dispersion_check.design_generator`. On the ladder the three stage-effect keys are replaced.
  - **Every fresh name and seed is new.** No dataset, draw or second sample is a committed one.
- **A fresh unit** generates its dataset, fits production with cross-validation (`pls_cv`, rank floor 2, net
  displacement) and evaluates it at the unit's RRPP seed. A gate unit runs the diagnosis's unit and refits production
  at its recorded rank. Every own basis reproduced production's statistics and p-values exactly (7,000 of 7,000).
- **The independent basis** is the diagnosis's:
  - It uses that run's builder and `basis_seed`, imported unchanged.
  - Production is fitted to the second sample at the unit's cross-validated rank (and at 2 and 19), with no
    cross-validation and under its own pooled preprocessing.
  - The unit's pooled-standardized features are projected by each fit.
- **The population means** are the generator's population trajectories under the unit's own fitted preprocessor, one
  row per sample, projected by the basis's model.
- **Every null on a basis shares one loop of draws** and one observed statistic, so a difference between two nulls'
  p-values on a unit is a difference in what was permuted.
- **Code and host.**
  - Revision `be7e5f0`, pushed before any unit ran, run from a clean detached worktree. The driver is byte-identical
    to the one at `3b12fa9`, the revision prepared on `ing`.
  - Python 3.11.15, numpy 2.3.5, scipy 1.16.3, scikit-learn 1.8.0, pandas 2.3.3, BLAS pinned to one thread.
- **Where it ran: the workstation, by amendment.** On the day of the run `ing`'s partition was drained for a
  maintenance. The user approved running task 3.2 on the workstation before any unit ran, with settings, seeds, gate
  and cap unchanged (the change's `notes.md`).
  - The settings hash equals the one written on `ing` (`d836b50d…`).
  - The run used one shard with 13 workers and took 3 h 19 min.
  - It cost **43.08 recorded core-hours** against the cap of 60, from a smoke projection of 35.6. A gate unit took
    70.5 s in the mean and a fresh unit 14.1 s.

## 2. Accounting and the reproduction

- **Units.** 7,000 of 7,000 complete: no failed unit, no missing unit, no duplicate.
- **Bases and nulls.** Every basis completed on every unit, and so did every null on it. Nothing failed.
- **Reproduction: passed.** 64 rows compared, 32 per gate design: every arm's available and rejected counts, equal to
  the committed `rate_table.csv`, its within-group row, equal to `within_group_table.csv`, and its diagnosis row, equal
  to `diagnosis_table.csv`. None differ, none are unresolved. The committed 42 and 49 are among them.
- **The workstation reproduces the cluster.** The gate's records were produced on `ing` and are reproduced here
  count for count.
- **The decision regenerates.** `decide` on the committed aggregates alone, in an empty directory, writes a decision
  byte-identical to the run's (sha256 `c983efac…`).

## 3. The decision

- **The readings.** `delta`, `angle` and `shape` at p < 0.05 on the independent basis at the cross-validated rank, on
  the fresh designs.
- **The rule.** `judge_rates` of the stage-span paper grade, imported unchanged.
  - At 1,000 replicates a reading is above the per-reading bound (0.0638) at 64 or more rejections.
  - A family holds when its readings above the bound stay within the count a run of exact size stays within, and
    none is above the family's Bonferroni ceiling.
  - A reading with fewer than 900 available units would be unavailable and fail its family. None was.
- **The verdict** is the first that applies: `reproduction_failed`, `reference_invalid` (`reference` fails),
  `not_replicated` (both hold), `estimated_null` (`reference` holds and `replication` fails). Both families are
  recorded whatever the verdict.

| family | null | m | allowed above the bound | ceiling (of 1,000) | above the bound | above the ceiling | holds |
|---|---|---|---|---|---|---|---|
| `reference` | `population_null` | 18 | 2 | 70 | 0 | 0 | yes |
| `replication` | `fl_within` | 9 | 1 | 68 | 3 | **3** | no |

**Verdict: `estimated_null`.** The reproduction passed, `reference` held and `replication` failed.

- **The family readings** (rejections of 1,000, `delta` / `angle` / `shape`; bold is above the ceiling):

  | design | `population_null` (`reference`) | `fl_within` (`replication`) |
  |---|---|---|
  | `ib_band_r0.8` | 42 / 61 / 49 | 46 / **76** / 37 |
  | `ib_band_r0.5` | 55 / 48 / 46 | 19 / **69** / 39 |
  | `ib_band_r0.5_s2` | 56 / 41 / 54 | 40 / **103** / 51 |
  | `ib_delta0.1_r0.8` | 51 / 40 / 49 | — |
  | `ib_delta0.2_r0.8` | 54 / 48 / 53 | — |
  | `ib_delta0.5_r0.8` | 53 / 53 / 52 | — |

- **The failing readings are all `angle`, one per band design.** `delta` under `fl_within` reads 19 of 1,000 with
  balanced groups, under its size, the sign the design predicted.
- **The consequence** (the design's Migration Plan). A stage basis the measured samples did not fit holds size at a
  weak stage effect under draws about the population means, and Freedman–Lane draws on it do not. The reduced model's
  fitted stage means carry noise that every draw keeps, and that noise lengthens the trajectory common to both groups.
  Open item 18 moves to Done, and open item 17 names its reference (§11).

## 4. The stage-effect ladder

Rejections of 1,000 at p < 0.05, `delta` / `angle` / `shape`, at share 0.8 and equal dispersion. The independent basis
is at the cross-validated rank. Bold is above the bound (64 or more).

| δ | independent, `fl_within` | independent, `population_means` | independent, `population_null` | own, `fl_unrestricted` (production) | own, `exchange` |
|---|---|---|---|---|---|
| 0.05 (`ib_band_r0.8`) | 46 / **76** / 37 | 45 / 60 / 47 | 42 / 61 / 49 | 53 / 58 / 53 | 57 / 53 / 50 |
| 0.1 | 49 / 52 / 43 | 58 / 40 / 51 | 51 / 40 / 49 | 46 / 47 / 49 | 46 / 37 / 54 |
| 0.2 | 51 / 51 / 58 | 54 / 50 / 53 | 54 / 48 / 53 | 47 / 50 / 52 | 50 / 47 / 53 |
| 0.5 | 52 / 52 / 49 | 55 / 53 / 55 | 53 / 53 / 52 | 42 / 55 / 38 | 44 / 51 / 39 |

- **Freedman–Lane draws on the independent basis hold from δ = 0.1.** Its `angle` falls from 76 to 52 between the
  first two steps and stays at 51–52. The ladder's steps do not say where between 0.05 and 0.1 it comes back.
- **The two population nulls hold at every step**, at most 61.
- **The own basis holds at every step under both of its nulls**, at most 58.
- **At δ = 0.1 the held-out AUROC is already 0.93** (§10), against 0.66 at 0.05.

## 5. The common trajectory

The squared length of the net displacement pooled over the two groups, mean over units: in the projected population
means, in the data, and each null's mean over its draws divided by the data's (`geometry_table.csv`).

| design | basis | population | data | `fl_within` | `population_means` | `population_null` | `exchange` |
|---|---|---|---|---|---|---|---|
| `ib_band_r0.8` | independent | 3.44 | 7.08 | 1.301 | 0.976 | 0.979 | 0.991 |
| `ib_band_r0.5` | independent | 3.33 | 5.48 | 1.403 | 1.010 | 1.012 | 1.000 |
| `ib_band_r0.5_s2` | independent | 0.94 | 3.09 | 1.715 | 1.025 | 1.030 | 0.996 |
| `ib_delta0.1_r0.8` | independent | 24.2 | 27.0 | 1.092 | 1.027 | 1.028 | 1.009 |
| `ib_delta0.2_r0.8` | independent | 83.1 | 85.9 | 1.021 | 1.002 | 1.003 | 0.999 |
| `ib_delta0.5_r0.8` | independent | 197.2 | 199.3 | 1.010 | 1.005 | 1.005 | 1.001 |
| `ib_band_r0.8` | own | 3.40 | 49.9 | 1.044 | — | — | 0.999 |
| `ib_band_r0.5` | own | 3.38 | 49.1 | 1.046 | — | — | 1.000 |
| `ib_band_r0.5_s2` | own | 0.95 | 40.4 | 1.053 | — | — | 0.996 |
| `ib_delta0.1_r0.8` | own | 24.0 | 72.0 | 1.032 | — | — | 1.000 |
| `ib_delta0.2_r0.8` | own | 82.4 | 121.3 | 1.013 | — | — | 0.995 |
| `ib_delta0.5_r0.8` | own | 193.5 | 208.8 | 1.009 | — | — | 0.999 |

- **In the band, noise is a large part of the data's common trajectory on the independent basis.** The population's
  is 3.4 of the data's 7.1 at share 0.8, 3.3 of 5.5 with balanced groups and 0.9 of 3.1 at s = 2. The Freedman–Lane
  draws lengthen it by a further 30 to 72 %.
- **The draws that replace the fitted values with the population means** read 0.98 to 1.03 times the data's. So does
  the exchange, which leaves the pooled stage means unchanged.
- **As the stage program grows against the same noise, the ratio falls**: 1.09 at δ = 0.1, 1.02 at 0.2, 1.01 at 0.5.
- **The own basis reads 1.01 to 1.05 under Freedman–Lane draws at every step.** Its fit puts the samples' noise into
  the stage directions, so the data's common trajectory on it is 14.7 times the population's in the band (49.9
  against 3.4). Beside that apparent program, the pooled means' noise is small.

## 6. The fixed ranks

The same second sample fitted at ranks 2 and 19, with no cross-validation (rejections of 1,000, `delta` / `angle` /
`shape`; bold is above the bound):

| design | r2, `fl_within` | r2, `population_null` | r19, `fl_within` | r19, `population_null` |
|---|---|---|---|---|
| `ib_band_r0.8` | 41 / 54 / 47 | 41 / 50 / 42 | 43 / **81** / 33 | 37 / 61 / 45 |
| `ib_band_r0.5` | 17 / 35 / 58 | 53 / 47 / 50 | 23 / **76** / 40 | 54 / 45 / 48 |
| `ib_band_r0.5_s2` | 39 / 59 / 45 | 53 / 52 / 41 | 40 / **120** / 49 | 54 / 53 / 50 |
| `ib_delta0.1_r0.8` | 46 / 38 / 47 | 48 / 47 / 49 | 47 / 56 / 42 | 50 / 38 / 49 |
| `ib_delta0.2_r0.8` | 50 / 44 / 52 | 59 / 41 / 54 | 53 / 50 / 58 | 57 / 43 / 52 |
| `ib_delta0.5_r0.8` | **67** / 46 / 39 | **66** / 47 / 41 | 51 / **64** / 47 | 57 / 59 / 51 |

- **The Freedman–Lane excess grows with the measured dimension.** At rank 2 it is absent in the band. At rank 19 it
  is 76 to 120, above the cross-validated rank's 69 to 103.
- **`population_null` holds in the band at both ranks.** Neither the rank selected on the measured samples nor the
  pooled scalers carry the excess.
- **`delta` at rank 2 and δ = 0.5 reads 67 and 66 under both nulls**, one reading above the bound on the ladder. It
  is the same under the population null, so it belongs to that basis at that rank (the cross-validated rank there is
  3), not to the draws. The ladder's labels hold with it (§7).

## 7. The recorded labels

Labels per basis and null under the same rule, on the three band designs and on the three ladder designs (m = 9 each;
readings above the bound, above the ceiling). They decide nothing.

| basis, null | band | ladder |
|---|---|---|
| independent, `fl_within` | exceeds (3, 3) | holds (0, 0) |
| independent, `fl_unrestricted` | exceeds (4, 3) | holds (0, 0) |
| independent, `population_means` | holds (0, 0) | holds (0, 0) |
| independent, `population_null` | holds (0, 0) | holds (0, 0) |
| independent, `exchange` | exceeds (2, 1) | holds (0, 0) |
| independent r19, `fl_within` | exceeds (3, 3) | holds (1, 0) |
| independent r19, `population_null` | holds (0, 0) | holds (0, 0) |
| independent r2, `fl_within` | holds (0, 0) | holds (1, 0) |
| independent r2, `population_null` | holds (0, 0) | holds (1, 0) |
| own, `fl_unrestricted` | exceeds (3, 3) | holds (0, 0) |
| own, `fl_within` | exceeds (3, 3) | holds (0, 0) |
| own, `exchange` | exceeds (3, 3) | holds (0, 0) |

- **Every null on the independent basis that keeps the reduced model's fitted values fails in the band**
  (`fl_within`, `fl_unrestricted`), and every null that replaces them holds.
- **`fl_unrestricted` on the independent basis** reads `angle` 79, 68 and 85 in the band, and at s = 2 `delta` 133.
  That is the excess of exchanging residuals between groups of unequal dispersion, as in the diagnosis.
- **The exchange within stage on the independent basis** reads `angle` 66 at share 0.8 (above the bound, under the
  ceiling) and `delta` 283 at s = 2. Its labels are not exchangeable at unequal dispersion, so that reading was
  expected to fail.
- **The own basis's three labels fail in the band on one design only**, `ib_band_r0.5_s2`, on every statistic (§9).

## 8. The gate under the new nulls

Rejections of 500 on the diagnosis's units, `delta` / `angle` / `shape`. The committed columns reproduce exactly (§2),
and the new ones are read on the same units and indices.

| design | basis | `fl_within` (committed) | `fl_unrestricted` (committed) | `population_means` | `population_null` | `exchange` |
|---|---|---|---|---|---|---|
| `band_n320_r0.8` | independent | 13 / 42 / 19 | 20 / 40 / 20 | 17 / 24 / 24 | 14 / 24 / 24 | 16 / 23 / 24 |
| `band_n320_r0.8` | own | 23 / 34 / 26 | 24 / 37 / 30 | — | — | 24 / 33 / 28 |
| `band_n320_r0.5_s2` | independent | 14 / 49 / 26 | 76 / 43 / 23 | 20 / 26 / 24 | 18 / 23 / 23 | 149 / 34 / 26 |
| `band_n320_r0.5_s2` | own | 497 / 233 / 113 | 498 / 229 / 120 | — | — | 498 / 228 / 133 |

At fixed ranks on the gate units, `fl_within`'s `angle` reads 21 and 32 at rank 2 and 48 and 58 at rank 19. Under
`population_null` it reads 23 and 27 at rank 2 and 28 and 27 at rank 19.

- **On the units whose `angle` read 42 and 49 under `fl_within`, `population_null` reads 24 and 23.** The diagnosis's
  two failing readings are the excess this run locates.
- **The common trajectory on the gate** matches the fresh band's. On the independent basis the Freedman–Lane draws
  read 1.30 and 1.71 times the data's, the population null 0.98 and 1.02.

## 9. Production's own readings

Production's statistics on its own scores under its own draws (`fl_unrestricted` on the own basis), with the exchange
beside them (rejections of 1,000, `delta` / `angle` / `shape`):

| design | production | exchange within stage |
|---|---|---|
| `ib_band_r0.8` | 53 / 58 / 53 | 57 / 53 / 50 |
| `ib_band_r0.5` | 44 / 46 / 46 | 55 / 50 / 50 |
| `ib_band_r0.5_s2` | **989** / **441** / **217** | **991** / **430** / **234** |
| `ib_delta0.1_r0.8` | 46 / 47 / 49 | 46 / 37 / 54 |
| `ib_delta0.2_r0.8` | 47 / 50 / 52 | 50 / 47 / 53 |
| `ib_delta0.5_r0.8` | 42 / 55 / 38 | 44 / 51 / 39 |

- **At equal dispersion production holds in the band and on the ladder**: at most 58 of 1,000.
- **At s = 2 in the band it exceeds on every statistic.** That is the dispersion excess of item 26.
  - Production's `angle` there reads 441 of 1,000. The committed parent design read 229 of 500, and at δ = 2.0 the
    same scale read 27 of 500 (`n200_r0.5_s2`). Where the stage fit is weak, unequal dispersion moves `angle` too, not
    only `delta`.
  - Within-group draws on the own basis leave it (982 / 438 / 203).
  - On the independent basis `population_null` holds there (56 / 41 / 54).
- **The decision records this as `band_angle_exceeds`.** The Migration Plan's conditional on production's own
  `angle` applies, and its count goes into the stage-effect entry (§11).

## 10. The fit by design

| design | rank (q10 / median / q90) | held-out AUROC | pooled-stage capture | independent path kept |
|---|---|---|---|---|
| `ib_band_r0.8` | 5 / 10 / 19 | 0.663 | 0.285 | 0.42 |
| `ib_band_r0.5` | 5 / 10 / 19 | 0.663 | 0.286 | 0.38 |
| `ib_band_r0.5_s2` | 2 / 9 / 19 | 0.581 | 0.167 | 0.32 |
| `ib_delta0.1_r0.8` | 10 / 14 / 19 | 0.926 | 0.588 | 0.63 |
| `ib_delta0.2_r0.8` | 7 / 9 / 12 | 1.000 | 0.818 | 0.84 |
| `ib_delta0.5_r0.8` | 3 / 3 / 3 | 1.000 | 0.938 | 0.97 |
| `band_n320_r0.8` (gate) | 5 / 10 / 19 | 0.664 | 0.286 | 0.41 |
| `band_n320_r0.5_s2` (gate) | 2 / 9 / 19 | 0.581 | 0.169 | 0.31 |

- **"Independent path kept"** is the independent basis's mean path length over the own basis's.
- **The fresh band reads as the committed one**: the same ranks, AUROC and capture.
- **The second group's path is longer on the independent basis at share 0.8.** It is longer by 60 % in the mean, in
  91 % of units, because the smaller group's cell means are the noisier. With balanced groups it is not (+3.9 % in the
  mean, median −0.4 %, 50 % of units).
- **`fl_within`'s `angle` exceeds with balanced groups too** (69). So the excess does not need the path asymmetry; the
  common trajectory carries it.

## 11. What follows

The design's Migration Plan, under `estimated_null`:

- **The documentation states the finding.** A stage basis the measured samples did not fit holds size at a weak stage
  effect under draws about the population means, and Freedman–Lane draws on it do not. The reduced model's fitted
  stage means carry noise that every draw keeps, and that noise lengthens the trajectory common to both groups. The
  documentation gives the ladder, the common-trajectory ratios and production's own readings
  ([measurement visibility](../measurement-visibility.md#unequal-group-dispersion-and-unbalance)).
- **The roadmap.**
  - The run is recorded as Done item 33, and open item 18 moves to Done.
  - **Open item 17 names its reference:** the independent basis under the population null, read on fresh units of the
    unequal-dispersion designs under a decision written before they run.
  - **Production's `angle` in the band at s = 2.** It reads 441 of 1,000 on a fresh band design, so the stage-effect
    entry under "Not yet established" gives that count, and that production holds there at equal dispersion (58 and
    46). The user decided on 2026-12-19 that the question of what a null would need there goes to open item 17, the
    unequal-dispersion item, and not to a new open item (`notes.md`).
  - The "Not yet established" entry on noise cites this run.
- **What does not change.** `motco analyze` and the harness run what they ran. The population null, the population
  means and the independent basis are not package options, and the exchange within stage is not one either.

## 12. Limitations

- **Simulated Gaussian noise.** Every reading holds at 658 simulated features on three blocks, three stages and no
  covariates, with the second group's noise scaled on every feature at s = 2. No real cohort's stage effect was read
  against these nulls. The case studies' held-out AUROC (0.60 and 0.64) is the band's, which is why the band matters.
- **Size only.** Every unit is a null unit, so no null's power was read. A null that holds size here has no power
  reading.
- **The judged nulls are oracles.** The population null needs the population's cell means and the independent basis
  a second sample of the population, and no cohort has either. They locate the excess and repair nothing.
- **The exchange within stage is the one null a cohort could run, and it tests a wider null.** It tests the absence
  of any group effect, a group offset included, where the trajectory test's null keeps the offset. Its labels are not
  exchangeable at unequal dispersion. It was recorded only, with no power reading.
- **The ladder has three steps between 0.05 and 0.5.** The Freedman–Lane draws come back between 0.05 and 0.1, and
  where in that interval is unread.
- **At the cross-validated rank, the population null still reads two things from the measured samples**: the pooled
  scalers and the rank. The fixed-rank readings remove the rank, and the population null holds at both.
- **The rule was written after a pre-check that saw rejection rates** (the change's `notes.md`), at seeds outside the
  run and at forced ranks. The verdict is the one the pre-check predicted. The rule is the standing size rule, with no
  threshold taken from the pre-check. What the run adds is the grade (1,000 replicates), the cross-validated rank, the
  second failing design, the ladder and the tie to the committed counts.
- **The run used the workstation, not `ing`** (the amendment). The gate reproduces the cluster's committed counts
  exactly. The run's own records were produced on one machine and BLAS build.
