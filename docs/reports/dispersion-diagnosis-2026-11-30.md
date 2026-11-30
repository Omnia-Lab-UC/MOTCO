# The dispersion excess, diagnosed — report (2026-11-30)

**Change:** `dispersion-delta-excess-diagnosis` (roadmap open item 17; no package change, MOTCO 0.27.0).
**Reads:** `results/dispersion-diagnosis-2026-11-30/` (`dispersion_diagnosis_decision.json`, `settings.json`,
`rate_table.csv`, `cell_table.csv`, `within_group_table.csv`, `diagnosis_table.csv`, `path_table.csv`,
`accounting.json`, `reproduction.json`, `PROVENANCE.txt`, `sacct.txt`). **Parent:** the
[group-dispersion run](group-dispersion-2026-11-24.md)'s `core` and `columns` profiles (their settings, rate, cell and
within-group tables, bound by sha256). **Concept page:**
[measurement visibility](../measurement-visibility.md#unequal-group-dispersion-and-unbalance).

Under unequal group dispersion the trajectory test loses its size, and draws that permute residuals within each group
do not bring `delta` back (roadmap items 26 and 27; re-read `dispersion_excess`). The group-dispersion design guessed
why. The stage space is fitted on the measured samples, and each group's stage means carry noise in proportion to its
dispersion, so the fitted directions lean toward the wider group's noise. That group's path is then longer in scores
that no residual permutation refits. This run tests the guess on the same units. Every unit is a null unit.

- **The units.** Sixteen committed group-dispersion designs, rerun at their names and seeds through that run's unit,
  imported unchanged. Every design is a gate: its counts must reproduce the committed ones exactly.
- **The judged arm.** For each unit a second sample of the same population is drawn: the unit's differential
  indicators, cell sizes and dispersion scale, with noise from a separate stream. Production is fitted to it at the
  unit's cross-validated rank. The unit's own samples are projected on that basis, and `delta`, `angle` and `shape` are
  read under within-group draws at the unit's RRPP seed. Only the sample that fitted the basis differs from the
  committed within-group arm.
- **The decision**, fixed before any unit ran, judges that arm in three families and takes the first that fails:
  `control` (equal dispersion; is the independent basis a valid reference?), then `balanced`, then `unbalanced`.

**In one paragraph.**

- **The verdict is `reference_failed`.** `control` fails on one reading: the independent basis's `angle` in the
  weak-stage band (δ = 0.05, n = 320, share 0.8) rejects 42 times of 500 at equal dispersion, against a ceiling of 39.
  `balanced` fails on one reading too, the same statistic in the band at s = 2 (49 against 40). `unbalanced` holds
  (12 of 12 readings, at most 34).
- **What the rule reads from it.** An independent basis does not hold size at equal dispersion in the band, so it is
  no reference there. By the order fixed in advance nothing is read about the source of the excess, and open item 17
  stays open. A diagnosis of the reference comes first.
- **Beside the verdict, deciding nothing.**
    - **`delta`.** On the independent basis under within-group draws, `delta` reads 13–34 of 500 in all sixteen
      designs. On the units' own fitted basis the same draws read 80–497 in the eleven designs at unequal dispersion.
    - **The path lengths.** Outside the band, the wider group's path on the own basis is the longer one in 86–99 % of
      units, by 1.3 % to 16.8 % in the mean. On the independent basis it is the longer one in 44–56 % of units,
      within ±0.4 % at δ = 2.0 and +2.0 % at δ = 0.5.
    - **Why the rule does not read them.** These counts are what `in_sample_fit` would have read, but the order stops
      at the reference.
- **Where the reference fails, the basis measures little.** In the band the independent basis keeps 0.41 and 0.31 of
  the own-score path length (0.88–0.99 elsewhere), and its held-out AUROC is 0.58–0.66 with ranks from 2 to 19. On it
  the second group's path is longer even at equal dispersion, by 61 % in the mean. The design (D9) foresaw that a
  basis fitted elsewhere keeps little of the band's stage program; the rule judged the band all the same.
- **The recorded arms.**
    - **The refit null** refits the stage space in every within-group draw. It holds in `unbalanced` and exceeds in
      `control` and `balanced`, at δ = 0.5 and in the band (up to 198 of 500 on `angle`), so it is not a repair at a
      weak stage effect.
    - **The independent basis under unrestricted draws** exceeds where the wider group is the smaller one (up to 137).
      That excess comes from exchanging residuals between groups, whatever the basis.
- **The gate passed.** All 352 compared rows reproduce the committed counts exactly. 8,000 of 8,000 units completed,
  with no failed arm and no inconsistent refit, in 51.0 recorded core-hours against the approved cap of 100.
- **What it holds for.** Simulated Gaussian noise at 658 features, one scale applied to every feature of one group,
  three stages and no covariates. Every unit is a null unit, so no arm's power was read. The independent basis needs a
  second sample of the population, which no cohort has: it was read to locate the excess, not as a remedy. The rule
  was written after a pre-check that saw rejection rates.

## 1. Configuration and provenance

- **One run, no profile.** Methylation, expression and proteomics (658 features), three stages, the anchor cell, base
  seed 2043, 500 replicates per design, 999 permutations. Each design's generator parameters are read from its
  profile's committed `settings.json`, and its name gives the committed datasets and RRPP draws.
- **The designs** (s is the second group's noise scale, the share the first group's):

  | family | design | n | δ | share | s |
  |---|---|---|---|---|---|
  | `control` | `n200`, `n200_r0.8` | 200 | 2.0 | 0.5, 0.8 | 1 |
  | `control` | `n500_r0.8` | 500 | 2.0 | 0.8 | 1 |
  | `control` | `n200_delta0.5_r0.8` | 200 | 0.5 | 0.8 | 1 |
  | `control` | `band_n320_r0.8` | 320 | 0.05 | 0.8 | 1 |
  | `balanced` | `n200_r0.5_s1.25`, `_s1.5`, `_s2` | 200 | 2.0 | 0.5 | 1.25, 1.5, 2 |
  | `balanced` | `n80_r0.5_s2`, `n500_r0.5_s2` | 80, 500 | 2.0 | 0.5 | 2 |
  | `balanced` | `n200_delta0.5_r0.5_s2` | 200 | 0.5 | 0.5 | 2 |
  | `balanced` | `band_n320_r0.5_s2` | 320 | 0.05 | 0.5 | 2 |
  | `unbalanced` | `n200_r0.8_s1.5`, `_s2` | 200 | 2.0 | 0.8 | 1.5, 2 |
  | `unbalanced` | `n200_r0.2_s1.5`, `_s2` | 200 | 2.0 | 0.2 | 1.5, 2 |

  8,000 units. At share 0.8 the wider group is the smaller, at 0.2 the larger.
- **The unit is the group-dispersion run's, imported unchanged.** One dataset and one production fit (`pls_cv`, rank
  floor 2, net displacement). On the same fit and RRPP seed it reads `delta`, `angle` and `shape`, the omnibus, the
  split test (`total`, `span`, `complement`), the scan (`scan`, `fdr`), PCA at the production rank (`pca_matched`), and
  the within-group draws (`RRPP(..., strata=<group>)`) on a refit at the recorded rank.
- **The diagnosis arms**, after the parent's unit:
    - **`independent_within` (judged) and `independent_unrestricted` (recorded).** The independent sample follows the
      generator's own steps for the unit's parameters and seed, with both groups' noise drawn from a separate stream
      (`basis_seed`). Production is fitted to it at the unit's recorded rank with no cross-validation, under its own
      pooled preprocessing. The unit's pooled-standardized features are projected by that fit, then read under
      within-group draws and under one stratum (the unrestricted draws) at the unit's RRPP seed.
    - **`refit_within` (recorded).** Freedman–Lane on the unit's pooled-standardized features. The reduced model's
      residuals are permuted within group with the indices RRPP draws at the unit's seed. In every draw production's
      estimator is refitted at the recorded rank, and the statistics are read on its training scores against the
      production statistics.
    - **Path lengths** per unit and basis: each group's path length on the full model's LS means, whose absolute
      difference is the basis's `delta`, and each group's within-cell dispersion of the coordinates.
- **Code and host.** Revision `be67bc8`, pushed before any array unit ran, from a clean worktree on `ing`.
  Python 3.11.16, numpy 2.3.5, scipy 1.16.3, scikit-learn 1.8.0, pandas 2.3.3, BLAS pinned to one thread. The new and
  the group-dispersion test files passed on a compute node first (143 passed).
- **Where it ran.** Array 961777 (160 tasks, `%48`), partition `512x1024` with n11 excluded: 160 of 160
  `COMPLETED 0:0`, 15:19–16:41, tasks 18.7–24.9 min.
    - **50.98 recorded core-hours** against the approved cap of 100. The smoke had projected about 60 on `ing` (the
      change's `notes.md`).
    - The median unit took 19.4 s (q90 33.8 s). The diagnosis added a median of 0.28 s for the own refit, 0.80 s for
      the independent arms and 3.47 s for the refit arm.

## 2. Accounting and the reproduction

- **Units.** 8,000 of 8,000 complete: no failed unit, no missing unit, no duplicate.
- **The arms.** The within-group arm, the own refit, the independent arms and the refit arm each completed on 8,000
  units, none failed. Every refit reproduced the production statistics exactly (`same_statistics`), in the
  within-group arm and in the refit arm.
- **Reproduction: passed.** 352 rows compared, 22 per design: its available and rejected counts on every arm of the
  group-dispersion run, equal to its profile's committed `rate_table.csv`, and its within-group row, equal to the
  committed `within_group_table.csv`. None differ, none are unresolved. The `concat` rows are recorded by neither run.
- **The decision regenerates.** `decide` on the committed aggregates alone, on the workstation, writes a decision
  byte-identical to the cluster's (sha256 `04d8f17d…`).

## 3. The decision

- **The readings.** `independent_within`'s `delta`, `angle` and `shape`, each at p < 0.05, on the anchor of every
  design.
- **The rule.** `judge_rates` of the stage-span paper grade, imported unchanged. A family holds when its readings
  above the per-reading bound (0.0695 at 500 replicates, so 35 or more) stay within the count a run with exact size
  stays within, and none is above the family's Bonferroni ceiling. A reading with fewer than 450 available units would
  be unavailable and fail its family; none was.
- **The verdict** is the first that applies: `reproduction_failed`, `reference_failed` (`control` fails),
  `excess_remains` (`balanced` fails), `unbalanced_excess_remains` (`unbalanced` fails), `in_sample_fit`. Every family
  is recorded whatever the verdict.

| family | m | allowed above the bound | ceiling (of 500) | above the bound | above the ceiling | holds |
|---|---|---|---|---|---|---|
| `control` | 15 | 2 | 39 | 1 | **1** | no |
| `balanced` | 21 | 2 | 40 | 1 | **1** | no |
| `unbalanced` | 12 | 1 | 39 | 0 | 0 | yes |

**Verdict: `reference_failed`.** The reproduction passed and `control` failed, so the order stops there.

- **The failing readings are both `angle` in the band.** In `control`: `band_n320_r0.8`, 42 of 500. In `balanced`:
  `band_n320_r0.5_s2`, 49 of 500. No other reading of the 48 is above the bound; the largest is 34.
- **The consequence** (the design's Migration Plan). An independent basis does not hold size at equal dispersion, so
  it is no reference, and nothing is read about the source of the excess. The roadmap records that the independent
  basis loses size at equal dispersion, and a diagnosis of that comes first. Open item 17 stays open.

## 4. Counts on both bases

Rejections of 500 at p < 0.05, `delta` / `angle` / `shape`. The own basis is the unit's own fit (the committed
counts); the independent basis is the fit to the second sample. Bold is a judged reading above its family's ceiling.

| design | own, unrestricted | own, within group | independent, within group (judged) | independent, unrestricted | refit null, within group |
|---|---|---|---|---|---|
| `n200` | 34 / 22 / 23 | 36 / 19 / 22 | 23 / 23 / 19 | 24 / 23 / 22 | 6 / 2 / 3 |
| `n200_r0.8` | 27 / 28 / 30 | 27 / 31 / 30 | 26 / 25 / 25 | 27 / 25 / 27 | 5 / 1 / 2 |
| `n500_r0.8` | 19 / 23 / 23 | 17 / 23 / 23 | 29 / 21 / 21 | 27 / 24 / 19 | 2 / 4 / 4 |
| `n200_delta0.5_r0.8` | 21 / 28 / 21 | 19 / 26 / 20 | 26 / 21 / 19 | 23 / 28 / 21 | 30 / 39 / 47 |
| `band_n320_r0.8` | 24 / 37 / 30 | 23 / 34 / 26 | 13 / **42** / 19 | 20 / 40 / 20 | 24 / 51 / 35 |
| `n200_r0.5_s1.25` | 86 / 27 / 26 | 80 / 25 / 22 | 26 / 19 / 24 | 24 / 24 / 27 | 5 / 5 / 0 |
| `n200_r0.5_s1.5` | 219 / 24 / 30 | 215 / 24 / 27 | 28 / 26 / 18 | 30 / 26 / 17 | 5 / 5 / 2 |
| `n200_r0.5_s2` | 332 / 27 / 27 | 319 / 29 / 28 | 34 / 33 / 22 | 39 / 31 / 24 | 20 / 7 / 14 |
| `n80_r0.5_s2` | 334 / 27 / 15 | 298 / 30 / 12 | 17 / 33 / 20 | 21 / 37 / 22 | 6 / 22 / 12 |
| `n500_r0.5_s2` | 295 / 29 / 28 | 291 / 28 / 28 | 21 / 24 / 28 | 22 / 24 / 29 | 8 / 6 / 6 |
| `n200_delta0.5_r0.5_s2` | 287 / 46 / 15 | 277 / 43 / 13 | 23 / 30 / 20 | 33 / 30 / 22 | 15 / 36 / 33 |
| `band_n320_r0.5_s2` | 498 / 229 / 120 | 497 / 233 / 113 | 14 / **49** / 26 | 76 / 43 / 23 | 139 / 198 / 100 |
| `n200_r0.8_s1.5` | 249 / 56 / 70 | 173 / 22 / 25 | 31 / 28 / 24 | 61 / 63 / 72 | 7 / 3 / 4 |
| `n200_r0.8_s2` | 412 / 94 / 118 | 288 / 22 / 10 | 22 / 32 / 34 | 90 / 103 / 137 | 13 / 13 / 16 |
| `n200_r0.2_s1.5` | 66 / 6 / 5 | 137 / 21 / 16 | 23 / 27 / 13 | 5 / 1 / 5 | 7 / 3 / 4 |
| `n200_r0.2_s2` | 109 / 2 / 0 | 223 / 21 / 30 | 27 / 20 / 25 | 0 / 3 / 0 | 11 / 14 / 21 |

- **`delta` on the independent basis reads 13–34 in every design**, under within-group draws. On the own basis the
  same draws read 80–497 in the eleven designs at unequal dispersion. These counts are recorded beside the verdict; the
  rule reads nothing from them, because the reference fails.
- **The band's `angle` is near its bound on every basis at equal dispersion.** At `band_n320_r0.8` the own basis reads
  37 and 34, the independent basis 42 and 40, the refit null 51, and PCA at the production rank 71 (§6). The judged
  arm is the one whose reading decides.
- **The unrestricted draws on the independent basis** keep the exchange of residuals between groups. They exceed where
  the wider group is the smaller one (61–137) and turn conservative where it is the larger (0–5), as on the own basis.
- **The refit null** reads 0–22 at δ = 2.0. At δ = 0.5 and in the band it reads up to 51 at equal dispersion and up
  to 198 at s = 2.

## 5. Path lengths on both bases

Per design and basis: the second group's path length over the first's, minus one (mean, and the share of units above
zero); the median ratio of the two groups' within-cell SD in the coordinates; and the share of the own-score mean path
length the independent basis keeps (`path_table.csv`, the decision's `paths`).

| design | own: excess (share > 0) | independent: excess (share > 0) | SD ratio, own / independent | path kept |
|---|---|---|---|---|
| `n200` | −0.08 % (0.48) | −0.08 % (0.47) | 1.00 / 1.01 | 0.97 |
| `n200_r0.8` | +0.09 % (0.52) | +0.18 % (0.55) | 1.00 / 1.00 | 0.97 |
| `n500_r0.8` | +0.03 % (0.53) | +0.06 % (0.52) | 1.00 / 0.99 | 0.99 |
| `n200_delta0.5_r0.8` | +2.0 % (0.55) | +2.8 % (0.56) | 0.99 / 0.99 | 0.94 |
| `band_n320_r0.8` | +9.8 % (0.74) | +61.5 % (0.91) | 1.00 / 1.00 | 0.41 |
| `n200_r0.5_s1.25` | +1.3 % (0.86) | +0.01 % (0.48) | 1.25 / 1.25 | 0.97 |
| `n200_r0.5_s1.5` | +2.6 % (0.96) | +0.06 % (0.51) | 1.49 / 1.49 | 0.97 |
| `n200_r0.5_s2` | +4.3 % (0.97) | +0.09 % (0.46) | 2.00 / 1.99 | 0.96 |
| `n80_r0.5_s2` | +9.5 % (0.99) | +0.28 % (0.49) | 1.99 / 1.99 | 0.92 |
| `n500_r0.5_s2` | +1.9 % (0.98) | −0.03 % (0.44) | 1.99 / 2.00 | 0.98 |
| `n200_delta0.5_r0.5_s2` | +16.8 % (0.96) | +2.0 % (0.56) | 2.11 / 2.01 | 0.88 |
| `band_n320_r0.5_s2` | +145.7 % (1.00) | +89.4 % (0.91) | 2.05 / 2.00 | 0.31 |
| `n200_r0.8_s1.5` | +3.1 % (0.91) | −0.03 % (0.50) | 1.50 / 1.48 | 0.96 |
| `n200_r0.8_s2` | +6.8 % (0.99) | +0.40 % (0.51) | 1.99 / 2.00 | 0.95 |
| `n200_r0.2_s1.5` | +2.1 % (0.90) | −0.19 % (0.47) | 1.50 / 1.49 | 0.97 |
| `n200_r0.2_s2` | +2.9 % (0.90) | −0.11 % (0.45) | 2.03 / 2.04 | 0.97 |

- **The dispersion ratio is the scale on both bases**, as it must be for any linear coordinate. The bases differ in
  which group's path is longer, not in the noise each group carries.
- **Outside the band, the own basis lengthens the wider group's path and the independent basis does not.** Under a
  scale the second group's path is the longer one in 86–99 % of units on the own basis, and in 44–56 % on the
  independent one.
- **In the band the independent basis keeps 0.31–0.41 of the path**, and the second group's path is longer on it even
  at equal dispersion (+61.5 %, in 91 % of units). There the second group is the smaller one, so its cell means are the
  noisier, and in fixed coordinates a noise-driven path difference is in the null as well as in the data.
- **The path lengths agree with the statistic.** On each basis the absolute difference of the two path lengths is the
  basis's `delta` (checked to 1e-9 in the tests).

## 6. The recorded arms

Labels per family under the same rule (readings above the bound, above the ceiling). The omnibus and the per-feature
arms have one reading per design (m = 5, 7, 4); the three-statistic arms have three (m = 15, 21, 12).

| arm | `control` | `balanced` | `unbalanced` |
|---|---|---|---|
| in-sample within group (`within_group_*`) | holds (1, 0) | exceeds (10, 10) | exceeds (4, 4) |
| `independent_unrestricted` | exceeds (1, 1) | exceeds (4, 2) | exceeds (6, 6) |
| `refit_within` | exceeds (4, 2) | exceeds (4, 3) | holds (0, 0) |
| omnibus (`production`) | holds (0, 0) | exceeds (7, 7) | exceeds (3, 3) |
| `pca_matched` | holds (1, 0) | exceeds (3, 3) | exceeds (2, 2) |
| `span` | holds (0, 0) | exceeds (7, 6) | exceeds (2, 2) |
| `scan` | holds (0, 0) | exceeds (1, 1) | exceeds (2, 2) |
| `fdr`, `total` | holds (0, 0) | holds (1, 0) | exceeds (2, 2) |
| `complement` | holds (0, 0) | holds (0, 0) | exceeds (2, 2) |

- **The in-sample arm fails where dispersion differs and holds at equal dispersion.** Its readings above the ceiling
  are `delta` in every unequal-dispersion design (80–497 of 500), and `angle` at δ = 0.5 (43) and in the band
  (233, with `shape` at 113).
- **`independent_unrestricted`** exceeds in `control` on the band's `angle` (40). In `balanced` it exceeds on the
  band's `delta` (76) and `angle` (43). In `unbalanced` it exceeds on all three statistics where the wider group is the
  smaller (61–137 of 500).
- **`refit_within`** exceeds in `control` on `shape` at δ = 0.5 (47) and on the band's `angle` (51), and in `balanced`
  on all three statistics in the band (139 / 198 / 100). It holds in `unbalanced` (at most 21) and reads 0–22 at
  δ = 2.0. Its draws keep the reduced model's fitted stage means, noise included; that it fails where the stage fit is
  weak is the pre-check's guess, untested.
- **The parent's arms reproduce the committed counts** (§2). The omnibus, `span` and `pca_matched` share production's
  dispersion excess. The per-feature arms fail where the wider group is the smaller one, and `scan` also at n = 80 with
  balanced groups (56), as committed.

The per-feature and split-test arms, rejections of 500:

| design | omnibus | `scan` | `fdr` | `total` | `span` | `complement` | `pca_matched` |
|---|---|---|---|---|---|---|---|
| `n200` | 24 | 25 | 18 | 20 | 22 | 20 | 10 |
| `n200_r0.8` | 20 | 26 | 18 | 24 | 26 | 24 | 22 |
| `n500_r0.8` | 19 | 16 | 15 | 12 | 16 | 12 | 12 |
| `n200_delta0.5_r0.8` | 15 | 28 | 19 | 21 | 24 | 15 | 11 |
| `band_n320_r0.8` | 26 | 21 | 15 | 27 | 29 | 22 | 35 |
| `n200_r0.5_s1.25` | 48 | 24 | 20 | 22 | 35 | 22 | 10 |
| `n200_r0.5_s1.5` | 144 | 29 | 23 | 24 | 118 | 21 | 13 |
| `n200_r0.5_s2` | 259 | 29 | 23 | 36 | 212 | 32 | 29 |
| `n80_r0.5_s2` | 269 | 56 | 36 | 21 | 199 | 17 | 48 |
| `n500_r0.5_s2` | 207 | 29 | 22 | 26 | 177 | 25 | 18 |
| `n200_delta0.5_r0.5_s2` | 237 | 31 | 24 | 26 | 39 | 0 | 82 |
| `band_n320_r0.5_s2` | 490 | 18 | 14 | 22 | 52 | 0 | 73 |
| `n200_r0.8_s1.5` | 217 | 360 | 356 | 216 | 202 | 224 | 76 |
| `n200_r0.8_s2` | 386 | 497 | 498 | 435 | 362 | 442 | 125 |
| `n200_r0.2_s1.5` | 21 | 0 | 0 | 0 | 16 | 0 | 2 |
| `n200_r0.2_s2` | 64 | 0 | 0 | 0 | 21 | 0 | 0 |

`pca_matched` is the omnibus of PCA at the production rank; its `angle` at `band_n320_r0.8` reads 71 of 500
(`rate_table.csv`, `pca_matched_angle`).

## 7. The fit by design

| design | rank (q10 / median / q90) | held-out AUROC | pooled-stage capture |
|---|---|---|---|
| δ = 2.0 (every n = 200 and n = 500 design) | 2 / 2 / 2–3 | 1.000 | 0.959–0.988 |
| `n80_r0.5_s2` | 2 / 2 / 3 | 1.000 | 0.917 |
| `n200_delta0.5_r0.8` | 3 / 3 / 3 | 1.000 | 0.905 |
| `n200_delta0.5_r0.5_s2` | 4 / 5 / 6 | 1.000 | 0.853 |
| `band_n320_r0.8` | 5 / 10 / 19 | 0.664 | 0.286 |
| `band_n320_r0.5_s2` | 2 / 9 / 19 | 0.581 | 0.169 |

The band is the one column where the cross-validation selects ranks from 2 to the cap of 19 and the held-out AUROC is
far from 1. There the own fit keeps 0.17–0.29 of the pooled stage program, and the independent basis 0.31–0.41 of the
own-score path. The values are in `cell_table.csv`, `path_table.csv` and the decision's `fit` and `paths`.

## 8. What follows

The design's Migration Plan, under `reference_failed`:

- **Nothing is read about the source of the excess.** The guess that the in-sample stage fit produces the `delta`
  excess the within-group draws leave is neither confirmed nor refuted by this run's rule. The documentation states the
  verdict and both bases' rates by family, and that what the within-group draws leave stays unexplained
  ([measurement visibility](../measurement-visibility.md#unequal-group-dispersion-and-unbalance)).
- **The roadmap.**
    - The run is recorded as Done item 29.
    - Open item 17 stays open, now waiting on a diagnosis of the reference.
    - Open item 18 holds that diagnosis. An independent basis's `angle` at a weak stage effect exceeds at equal
      dispersion (42 of 500 in the band), so whether a basis the measured samples did not fit holds size where the
      stage fit is weak comes first. Reading the source on the δ ≥ 0.5 columns alone would be a new decision, written
      before its units run, on fresh units: this run's counts there are seen.
    - The "Not yet established" entry on noise cites this run.
- **What does not change.** `motco analyze` and the harness run what they ran. The within-group draws stay outside
  both, and the interpretability statement keeps its dispersion clause. The refit null is not a package option, and
  its labels decide nothing.

## 9. Limitations

- **Simulated Gaussian noise.** Every reading holds at 658 simulated features on three blocks, one scale applied to
  every feature of one group, three stages and no covariates. A dispersion that differs by feature, by stage or in
  correlation structure was not read, and neither was a real cohort's.
- **Size only.** Every unit is a null unit; no arm's power was read. A basis or a null that holds size here has no
  power reading.
- **The judged arm is an oracle.** It needs a second sample of the population, which no cohort has. It was read to
  locate the excess, not as a remedy, and a split-sample version was not read.
- **The verdict rests on two readings in one column.** `control` and `balanced` each fail on one reading, both the
  band's `angle` (42 against 39 and 49 against 40). The rule judged every column, the band included, and is applied as
  written.
- **The rule was written after a pre-check that saw rejection rates** (the change's `notes.md`), at seeds outside the
  run. At 25 replicates the pre-check read the band's `angle` on the independent basis at 1 and 2 of 25. The rule is
  the standing size rule, with no threshold taken from it.
- **The recorded arms are readings on refits at the recorded rank.** Their observed statistics equal production's on
  every unit, and their labels decide nothing. The refit null fixes the rank inside the draws, which is cheaper than
  production's cross-validation and not the same procedure.
