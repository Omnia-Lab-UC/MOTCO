# Candidates at feature count — report (2026-12-02)

**Change:** `candidates-at-feature-count` (MOTCO 0.29.0: one sparse fit per inner fold and keep fraction; roadmap
open item 19). **Reads:** `results/candidate-feature-count-2026-12-02/` (`candidate_feature_count_decision.json`; per
profile and width `settings.json`, `rate_table.csv`, `paired_table.csv`, `cell_table.csv`, `rank_table.csv`,
`candidate_rate_table.csv`, `candidate_paired_table.csv`, `candidate_cell_table.csv`, `accounting.json`,
`reproduction.json`; `PROVENANCE.txt`, `sacct.txt`). **Parents:** the [feature-count validation](feature-count-2026-12-01.md)
(every profile-width's settings, rate and paired tables) and the [simulation-only candidate
comparison](candidate-simulation-2026-11-25.md)'s `committed` profile (its settings and rate table), bound by sha256.
**Concept page:** [measurement visibility](../measurement-visibility.md#many-null-features).

The feature-count validation found that production loses its detection advantage as null features are added: at 16
times the reference features (10,528) the per-feature test leads on 18 of 33 signal cells and production on none
(`baseline_leads`). This run reads the three measurement candidates on the same units: `predictive_orthonormal`
(production's fit measured on its K − 1 stage-predictive directions), `weighted` (its own fit on blocks scaled to equal
total variance) and `sparse_block` (its own sparse stage-PLS fit with a feature budget per block). Every arm reads the
same datasets under the same permutations as production and the per-feature test, so each comparison is within unit.
The decision was fixed before any unit ran.

**In one paragraph.** **The verdict is `candidate_restores`.** At 10,528 features `sparse_block` leads the per-feature
test on 11 of 33 signal cells and `predictive_orthonormal` on 7. `weighted` leads on none, as production. Every arm
holds size at every width.

- **The sparse fit leads where production led at 658 features.** At 10,528 features it leads on every cell production
  led on at 658 features among the three designs read at width 16 (9 cells), and on two more. All 11 are stretches and
  bends. The per-feature test still leads on 6 rotations, 4 of them outside the span.
- **It keeps the stage program.** At width 16 the sparse fit's span holds 0.84 to 0.94 of the pooled stage program at
  rank 2 or 3, where production's holds 0.35 to 0.84 at ranks 4 to 8. Against its own units at 658 features it loses
  the omnibus on 8 of 33 cells at width 16, 6 of them at δ = 0.5, where 93 % of its units sit at the ladder's floor.
- **Its size does not drift.** On the `n80` anchor at width 16 its `delta`, `angle` and `shape` read 31, 28 and 26 of
  500, where production's read 0, 31 and 0. The `width_16` family has one reading above the bound (`band_n80`'s anchor
  `angle`, 35 of 500), and none above the ceiling.
- **`predictive_orthonormal` restores less.** It measures production's own fit, so it inherits production's width cost
  (the omnibus lost on 22 of 33 cells against width 1) from a higher start. It leads on 7 cells and trails on 9.
- **`weighted` reads like production at width 16**: 0 led, 17 trailing. At 658 features it leads on 13.
- **The gates passed.** The baseline reproduced the feature-count validation's committed tables at all nine
  profile-widths, and each candidate reproduced the candidate comparison's committed counts at 658 features. 183,200
  (unit, arm) records completed, with no failed or inconsistent unit.
- **What it holds for.** The added features are independent null copies of the reference, with no signal. No real
  cohort was read, and every candidate keeps its recorded real-noise and specificity limits (§12). No verdict changes
  what `motco analyze` runs.

## 1. Configuration and provenance

- **The units are the feature-count validation's.** Three profiles at widths 1, 4 and 16 (658, 2,632 and 10,528
  features: null copies of the reference appended by `null_feature_copies`), base seed 2043, three stages, equal
  groups, 999 permutations, controls at 500 replicates and other cells at 200:
    - `core`: `n80`, `n200`, `n500` at δ = 2.0 and `n200_delta0.5`, thirteen cells each (anchor, translation, stretches
      at e = 0.05 / 0.1 / 0.25, in-span rotations and bends at e = 0.1 / 0.25 / 0.5, the out-of-span rotation at
      e = 0.5, φ = 90 and its 20-feature form). Width 16 keeps every cell of `n80`, `n200` and `n200_delta0.5` and
      `n500`'s controls.
    - `band`: `band_n320` (δ = 0.05, n = 320) and its eleven cells; controls only at width 16.
    - `small`: `band_n80`, controls only.
- **The arms**, on one dataset and one RRPP seed per unit:
    - `baseline`: the feature-count validation's unit, imported unchanged. It gives production (the omnibus, min p ≤
      0.05 / 3, and `delta` / `angle` / `shape` at p < 0.05), the per-feature arms `fdr` and `total`, and the rank.
    - `predictive_orthonormal`: production refitted at the baseline's rank (no second cross-validation) and measured
      on its predictive subspace. The refit's statistics and p-values must equal the baseline's; a unit that differs
      is `inconsistent`. None did.
    - `weighted` (`equal_variance` block weighting) and `sparse_block` (block-scope sparse stage-PLS over the keep
      fractions 1.0 / 0.5 / 0.2 / 0.1 / 0.05): each its own cross-validated fit through the candidate comparison's
      unit, imported unchanged.
- **Units.** 45,800 per arm (16,600 / 16,600 / 12,600 at widths 1 / 4 / 16), 183,200 (unit, arm) records.
- **The run** (`PROVENANCE.txt`, `sacct.txt`). The pushed commit `e69926b` in a clean worktree on `ing`, in three tiers,
  each on its own approval and core-hour cap: `production` and `weighted` at every width (827.8 recorded core-hours,
  cap 900); `sparse_block` at widths 1 and 4 and at width 16 on `n80` and `band_n80` (385.6, cap 650); `sparse_block`
  at width 16 on the other designs (684.6, cap 1,400). Width 1 was merged and reproduced before any wide array. The
  predeclared stop after tier 2 was not valid: the sparse arm's `width_16` family held with every unread reading at its
  best case. All 1,048 tasks completed. In all, 1,898.0 recorded core-hours, 1,070.2 of them `sparse_block`'s. The
  tables and the decision regenerate byte for byte on the workstation from the merged records.

## 2. The gates

**G1: the baseline is the feature-count validation**, at every profile-width: its rate and paired tables equal the
committed ones in every row (at width 1, `core` 936 rate and 156 paired rows, `band` 198 and 33, `small` 36 and 6).

**G2: each candidate is the candidate comparison** at 658 features: its `delta`, `angle` and `shape` counts equal that
run's committed rate table on every design it read there.

| arm | `core` rows | `band` rows | status |
|---|---|---|---|
| `predictive_orthonormal` | 156 | 33 | passed |
| `weighted` | 156 | 33 | passed |
| `sparse_block` | 78 | 33 | passed |

So the cost change of 0.29.0 (one sparse fit per inner fold and keep fraction), the refit route of the predictive arm
and the cluster's environment leave every committed count where it was. The predictive arm's refit reproduced the
baseline's statistics and p-values in all 45,800 units.

## 3. Size by arm and width

`delta`, `angle` and `shape` (p < 0.05) on the anchor and translation of every design the arm ran, under the
stage-span paper grade's count-plus-ceiling rule. A reading exceeds above 34 of 500 rejections; a family of 36 readings
allows 3 such readings and none above 41. `band_n80`'s six width-1 readings (1 allowed, ceiling 37) decide whether it
enters the wide families.

| arm | `band_n80` at width 1 | width 1 | width 4 | width 16 |
|---|---|---|---|---|
| production (the feature-count validation) | holds, 0 above | — | holds, 3 above: `angle` `n80` anchor 39, translation 41, `n500` translation 37 | holds, 1 above: `angle` `n80` translation 41 |
| `predictive_orthonormal` | holds, 0 above | holds, 0 above | holds, 0 above | holds, 2 above: `shape` `n80` anchor 37, `delta` `n80` translation 38 |
| `weighted` | holds, 0 above | holds, 2 above: `delta` `n200` anchor 35, translation 37 | holds, 0 above | holds, 2 above: `angle` `n80` anchor 37, translation 38 |
| `sparse_block` | holds, 0 above | holds, 1 above: `delta` `n200` anchor 35 | holds, 1 above: `angle` `n500` translation 36 | holds, 1 above: `angle` `band_n80` anchor 35 |

`band_n80` enters every arm's wide families. No candidate's reading comes within 3 of the ceiling; production's
`angle` on the `n80` translation sits at it (41).

**Production's statistics turn conservative at width; the sparse arm's and the predictive arm's do not.** Anchor
rejections of 500 for `delta` / `angle` / `shape` at width 16:

| design | production | `predictive_orthonormal` | `weighted` | `sparse_block` |
|---|---|---|---|---|
| `n80` | 0 / 31 / 0 | 32 / 34 / 37 | 1 / 37 / 0 | 31 / 28 / 26 |
| `n200` | 2 / 28 / 0 | 25 / 28 / 23 | 12 / 24 / 8 | 24 / 19 / 31 |
| `n200_delta0.5` | 2 / 29 / 1 | 20 / 29 / 22 | 1 / 26 / 0 | 18 / 22 / 16 |
| `n500` | 7 / 31 / 12 | 21 / 25 / 25 | 17 / 27 / 22 | 26 / 25 / 27 |

Production's `delta` and `shape` fall to 0 or near it on every δ ≥ 0.5 design but `n500`; the sparse arm's stay
between 16 and 31. The predictive arm sits near nominal and, at `n80`, at the edge of its family: 37 and 38 of 500 are two of
its three allowed exceedances.

## 4. The maps at three widths

Each signal cell is labelled by the univariate baseline's rule, imported unchanged, with the candidate's omnibus in
production's place: exact paired tests against each admissible per-feature arm on the same units, with a 0.10 margin.
The admissible arms are `fdr` and `total` at widths 1 and 16 and `fdr` alone at width 4 (`total` fails size at width
4). The level is 0.025 over the signal cells times the three candidates: 0.025 / 159 at widths 1 and 4 and 0.025 / 99
at width 16. Production's labels are the feature-count validation's, at 0.025 / 53 and 0.025 / 33, a level three
times as lenient.

| arm | width 1 (53 cells): leads / per-feature test leads / unresolved | width 4 (53) | width 16 (33) | verdict at width 16 |
|---|---|---|---|---|
| production | 12 / 8 / 33 | 5 / 17 / 31 | 0 / 18 / 15 | (`baseline_leads`) |
| `predictive_orthonormal` | 17 / 5 / 31 | 16 / 6 / 31 | **7** / 9 / 17 | **`restores_leads`** |
| `weighted` | 13 / 4 / 36 | 9 / 9 / 35 | 0 / 17 / 16 | `baseline_leads` |
| `sparse_block` | 13 / 6 / 34 | 15 / 7 / 31 | **11** / 6 / 16 | **`restores_leads`** |

By plant family (candidate leads / per-feature test leads / unresolved):

| plant family | arm | width 1 | width 4 | width 16 |
|---|---|---|---|---|
| stretch of the stage program | production | 8 / 0 / 7 | 4 / 1 / 10 | 0 / 2 / 7 |
| | `predictive_orthonormal` | 10 / 0 / 5 | 8 / 0 / 7 | 3 / 1 / 5 |
| | `weighted` | 8 / 0 / 7 | 6 / 0 / 9 | 0 / 1 / 8 |
| | `sparse_block` | 8 / 0 / 7 | 9 / 0 / 6 | 6 / 0 / 3 |
| rotation inside the span | production | 0 / 3 / 12 | 0 / 8 / 7 | 0 / 7 / 2 |
| | `predictive_orthonormal` | 2 / 0 / 13 | 2 / 0 / 13 | 1 / 2 / 6 |
| | `weighted` | 0 / 1 / 14 | 0 / 4 / 11 | 0 / 7 / 2 |
| | `sparse_block` | 1 / 1 / 13 | 1 / 1 / 13 | 0 / 2 / 7 |
| bend inside the span | production | 4 / 0 / 11 | 1 / 2 / 12 | 0 / 3 / 6 |
| | `predictive_orthonormal` | 5 / 0 / 10 | 6 / 0 / 9 | 3 / 1 / 5 |
| | `weighted` | 5 / 0 / 10 | 3 / 0 / 12 | 0 / 3 / 6 |
| | `sparse_block` | 4 / 0 / 11 | 5 / 0 / 10 | 5 / 0 / 4 |
| rotation outside the span | production | 0 / 5 / 3 | 0 / 6 / 2 | 0 / 6 / 0 |
| | `predictive_orthonormal` | 0 / 5 / 3 | 0 / 6 / 2 | 0 / 5 / 1 |
| | `weighted` | 0 / 3 / 5 | 0 / 5 / 3 | 0 / 6 / 0 |
| | `sparse_block` | 0 / 5 / 3 | 0 / 6 / 2 | 0 / 4 / 2 |

- **The sparse arm's map barely moves with width.** It leads on 13, 15 and 11 cells at widths 1, 4 and 16, where
  production goes from 12 to 5 to 0. It never trails on a stretch or a bend.
- **The per-feature test keeps the rotations.** No candidate leads on a rotation outside the span at any width, and at
  width 16 only the predictive arm leads on an in-span one (`n200_delta0.5`, e = 0.1).
- **`weighted` follows production down.** It starts level with production at 658 features (13 leads against 12) and
  leads on nothing at 10,528.

## 5. The led cells at 10,528 features

| design | production at 658 features | `sparse_block` at 10,528 | `predictive_orthonormal` at 10,528 |
|---|---|---|---|
| `n80` | stretch e = 0.05, 0.1; bend e = 0.1 | stretch e = 0.05, 0.1; bend e = 0.1, **0.25** | — |
| `n200` | stretch e = 0.05; bend e = 0.1 | stretch e = 0.05, **0.1**; bend e = 0.1 | stretch e = 0.05, 0.1; bend e = 0.1 |
| `n200_delta0.5` | stretch e = 0.1, 0.25; bend e = 0.25, 0.5 | stretch e = 0.1, 0.25; bend e = 0.25, 0.5 | stretch e = 0.25; bend e = 0.25, 0.5; in-span rotation e = 0.1 |

Production at 658 features also led on `n500`'s stretch at e = 0.05 and the band's stretches at e = 1 and 2, designs
read on their controls only at width 16. On the three designs read at width 16, the sparse arm at 10,528 features
leads on all nine of production's cells at 658 features and on two more (bold), at a level three times as strict.

Rates on cells the text cites (widths 1 / 4 / 16): the omnibus of each arm, the sparse arm's target statistic and the
per-feature arms.

| design, cell | production | `predictive_orthonormal` | `weighted` | `sparse_block` | its target statistic | `fdr` | `total` |
|---|---|---|---|---|---|---|---|
| `n80`, stretch e = 0.05 | 0.345 / 0.045 / 0.030 | 0.390 / 0.225 / 0.110 | 0.595 / 0.180 / 0.050 | 0.385 / 0.270 / 0.235 | `delta` 0.520 / 0.400 / 0.345 | 0.060 / 0.050 / 0.060 | 0.050 / 0.090 / 0.065 |
| `n80`, stretch e = 0.1 | 0.750 / 0.185 / 0.040 | 0.780 / 0.630 / 0.230 | 0.955 / 0.500 / 0.060 | 0.790 / 0.690 / 0.590 | `delta` 0.875 / 0.800 / 0.680 | 0.310 / 0.170 / 0.095 | 0.045 / 0.095 / 0.070 |
| `n200`, stretch e = 0.05 | 0.815 / 0.255 / 0.050 | 0.835 / 0.555 / 0.425 | 0.955 / 0.620 / 0.160 | 0.835 / 0.630 / 0.640 | `delta` 0.870 / 0.780 / 0.750 | 0.235 / 0.090 / 0.075 | 0.045 / 0.055 / 0.050 |
| `n200_delta0.5`, stretch e = 0.25 | 0.810 / 0.625 / 0.110 | 1.000 / 1.000 / 0.655 | 0.985 / 0.845 / 0.190 | 0.875 / 0.925 / 0.760 | `delta` 0.910 / 0.955 / 0.885 | 0.345 / 0.190 / 0.120 | 0.090 / 0.060 / 0.040 |
| `n80`, bend e = 0.25 | 0.880 / 0.290 / 0.055 | 0.885 / 0.820 / 0.315 | 0.985 / 0.640 / 0.095 | 0.890 / 0.780 / 0.810 | `shape` 0.930 / 0.845 / 0.865 | 0.885 / 0.650 / 0.425 | 0.055 / 0.095 / 0.080 |
| `n200`, bend e = 0.1 | 0.860 / 0.305 / 0.075 | 0.865 / 0.615 / 0.470 | 0.980 / 0.615 / 0.185 | 0.865 / 0.685 / 0.760 | `shape` 0.915 / 0.770 / 0.860 | 0.420 / 0.195 / 0.145 | 0.055 / 0.045 / 0.050 |
| `n200_delta0.5`, bend e = 0.5 | 0.725 / 0.385 / 0.095 | 1.000 / 0.945 / 0.340 | 0.965 / 0.670 / 0.150 | 0.750 / 0.845 / 0.460 | `shape` 0.855 / 0.905 / 0.585 | 0.390 / 0.155 / 0.080 | 0.085 / 0.060 / 0.040 |
| `n80`, rotation e = 0.1 | 0.820 / 0.040 / 0.095 | 0.885 / 0.815 / 0.340 | 0.990 / 0.555 / 0.110 | 0.885 / 0.835 / 0.775 | `angle` 0.955 / 0.900 / 0.840 | 0.970 / 0.835 / 0.635 | 0.055 / 0.100 / 0.075 |
| `n200_delta0.5`, rotation e = 0.1 | 0.090 / 0.035 / 0.060 | 0.990 / 0.820 / 0.180 | 0.130 / 0.060 / 0.060 | 0.270 / 0.515 / 0.115 | `angle` 0.265 / 0.575 / 0.150 | 0.095 / 0.055 / 0.035 | 0.070 / 0.055 / 0.040 |
| `n200_delta0.5`, rotation e = 0.25 | 0.410 / 0.450 / 0.225 | 1.000 / 0.995 / 0.780 | 0.190 / 0.475 / 0.280 | 0.500 / 0.415 / 0.100 | `angle` 0.490 / 0.460 / 0.165 | 0.995 / 0.895 / 0.695 | 0.125 / 0.100 / 0.045 |
| `n80`, out-of-span rotation | 0.255 / 0.040 / 0.040 | 0.300 / 0.155 / 0.080 | 0.785 / 0.175 / 0.085 | 0.310 / 0.560 / 0.760 | `angle` 0.040 / 0.130 / 0.150 | 1.000 / 1.000 / 1.000 | 0.860 / 0.305 / 0.140 |
| `n200`, out-of-span rotation | 0.720 / 0.145 / 0.065 | 0.725 / 0.350 / 0.260 | 1.000 / 0.735 / 0.215 | 0.730 / 0.830 / 0.975 | `angle` 0.055 / 0.080 / 0.200 | 1.000 / 1.000 / 1.000 | 1.000 / 0.935 / 0.435 |
| `n200`, out-of-span rotation, 20 features | 0.995 / 0.930 / 0.425 | 0.995 / 0.990 / 0.930 | 1.000 / 1.000 / 0.865 | 0.995 / 0.990 / 0.995 | `angle` 0.035 / 0.050 / 0.095 | 1.000 / 1.000 / 1.000 | 0.995 / 0.370 / 0.125 |

- **At 658 features the sparse arm is production in most units.** It keeps the full budget in 78–88 % of the `core`
  designs' units (§8), and its omnibus is at or above production's on every cell above, within 0.07 on the stretches
  and bends.
- **The predictive arm's in-span rotation at δ = 0.5** is item 28's gain where the CV rank exceeds K − 1: 0.990
  against production's 0.090 at 658 features, 0.180 at 10,528 (still a lead over `fdr`'s 0.035).
- **The sparse arm reads a rotation outside the span by `shape` and `delta`.** On `n80` its omnibus rises from 0.310 to
  0.760 with width while its `angle` reads 0.150; at width 16 `shape` reads 0.805 and `delta` 0.345 of the 200 units
  (`candidate_rate_table.csv`). The detection is real, the statistic that names it is not the one the plant changes.

## 6. Against production on the same units

Each candidate's omnibus and its cell's target statistic against production's on the same units, at widths 4 and 16:
`candidate_gains`, `candidate_loses` or `unresolved` by the exact test on discordant pairs at 0.025 / 258 with the 0.10
margin. Recorded, deciding nothing.

| arm | width 4 omnibus (53 cells): gains / loses / unresolved | width 4 target | width 16 omnibus (33) | width 16 target |
|---|---|---|---|---|
| `predictive_orthonormal` | 28 / 0 / 25 | 22 / 0 / 31 | 20 / 0 / 13 | 22 / 2 / 9 |
| `weighted` | 22 / 0 / 31 | 15 / 0 / 38 | 6 / 0 / 27 | 7 / 0 / 26 |
| `sparse_block` | 30 / 0 / 23 | 21 / 0 / 32 | 23 / 0 / 10 | 21 / 2 / 10 |

- **No candidate loses the omnibus to production anywhere.** The four target-statistic losses at width 16 are `angle`
  readings: the 20-feature out-of-span rotation at `n80` and `n200` for the predictive arm and at `n200` for the
  sparse arm, and the in-span rotation at e = 0.25 at δ = 0.5 for the sparse arm.
- **The predictive arm gains on 20 of 33 cells over production** at width 16 and leads the per-feature test on 7: it
  lifts production, which has fallen below the per-feature test, without overtaking it.

## 7. Against width 1

Each arm's omnibus and target statistic at widths 4 and 16 against its own units at 658 features: `width_costs`,
`width_gains` or `unresolved` at 0.025 / 258 with the 0.10 margin. Production's row is the feature-count validation's,
at 0.025 / 86.

| arm | width 4 omnibus (53 cells): costs / gains / unresolved | width 4 target | width 16 omnibus (33) | width 16 target |
|---|---|---|---|---|
| production | 26 / 0 / 27 | 19 / 1 / 33 | 25 / 0 / 8 | 23 / 2 / 8 |
| `predictive_orthonormal` | 16 / 0 / 37 | 14 / 0 / 39 | 22 / 0 / 11 | 16 / 0 / 17 |
| `weighted` | 19 / 1 / 33 | 15 / 2 / 36 | 25 / 0 / 8 | 20 / 2 / 11 |
| `sparse_block` | 5 / 3 / 45 | 2 / 1 / 50 | 8 / 2 / 23 | 7 / 2 / 24 |

- **The sparse arm's width cost sits at δ = 0.5.** Six of its eight omnibus costs at width 16 are `n200_delta0.5`'s
  (stretch e = 0.1, rotations at e = 0.1, 0.25 and 0.5, bends at e = 0.25 and 0.5), the design where its keep fraction
  sits at the ladder's floor (§8). The other two are `n80`'s stretch at e = 0.1 (0.790 → 0.590) and `n200`'s at
  e = 0.05 (0.835 → 0.640).
- **Its gains at width 16 are the out-of-span rotation** at `n80` (0.310 → 0.760) and `n200` (0.730 → 0.975), on the
  omnibus and on `angle` (§5).
- **`weighted` costs as production does** (25 of 33 at width 16), and the predictive arm nearly so (22).

## 8. The fit by design, width and arm

From `recorded.fit` in the decision (the anchor's rank, held-out stage AUROC and share of the pooled stage program
inside the fitted span; the sparse arm's keep fractions over all cells of the design). The predictive arm measures
production's fit, so its rank and capture are production's.

| design | width | features per sample | production: rank (q10–q90), capture | `weighted` | `sparse_block` | sparse modal keep fraction (share of units) | at the floor 0.05 |
|---|---|---|---|---|---|---|---|
| `n80` | 1 | 8.2 | 2 (2–2), 0.934 | 2 (2–2), 0.940 | 2 (2–2), 0.934 | 1.0 (0.83) | 0.008 |
| | 4 | 32.9 | 3 (3–4), 0.767 | 2 (2–2), 0.752 | 2 (2–2), 0.886 | 0.5 (0.68) | 0.019 |
| | 16 | 131.6 | 6 (5–7), 0.433 | 4 (4–5), 0.440 | 2 (2–2), 0.844 | 0.2 (0.55) | 0.181 |
| `n200` | 1 | 3.3 | 2 (2–2), 0.973 | 2 (2–2), 0.976 | 2 (2–2), 0.973 | 1.0 (0.88) | 0.011 |
| | 4 | 13.2 | 3 (2–3), 0.889 | 2 (2–2), 0.883 | 2 (2–2), 0.951 | 0.5 (0.73) | 0.013 |
| | 16 | 52.6 | 5 (4–6), 0.675 | 3 (3–4), 0.668 | 2 (2–2), 0.938 | 0.2 (0.76) | 0.037 |
| `n500` | 1 | 1.3 | 2 (2–2), 0.989 | 2 (2–2), 0.990 | 2 (2–2), 0.989 | 1.0 (0.87) | 0.023 |
| | 4 | 5.3 | 2 (2–3), 0.945 | 2 (2–2), 0.950 | 2 (2–2), 0.946 | 1.0 (0.71) | 0.008 |
| | 16 | 21.1 | 4 (3–4), 0.839 | 2 (2–3), 0.820 | 2 (2–2), 0.928 | 0.2 (0.50) | 0.019 |
| `n200_delta0.5` | 1 | 3.3 | 3 (3–3), 0.905 | 3 (2–3), 0.910 | 3 (2–3), 0.902 | 1.0 (0.78) | 0.011 |
| | 4 | 13.2 | 7 (5–9), 0.712 | 5 (4–8), 0.719 | 2 (2–3), 0.874 | 0.2 (0.49) | 0.102 |
| | 16 | 52.6 | 8 (7–8), 0.352 | 6 (6–7), 0.365 | 3 (3–4), 0.836 | **0.05 (0.93)** | **0.928** |
| `band_n320` | 1 | 2.1 | 10 (5–19), 0.288 | 10 (5–19), 0.302 | 9 (4–19), 0.272 | 1.0 (0.65) | 0.017 |
| | 4 | 8.2 | 3 (2–8), 0.038 | 3 (2–6), 0.045 | 2 (2–6), 0.036 | 1.0 (0.41) | 0.301 |
| | 16 | 32.9 | 2 (2–6), 0.009 | 2 (2–5), 0.013 | 2 (2–4), 0.008 | 0.05 (0.34) | 0.345 |
| `band_n80` | 1 | 8.2 | 2 (2–4), 0.034 | 2 (2–4), 0.040 | 2 (2–3), 0.030 | 1.0 (0.64) | 0.137 |
| | 4 | 32.9 | 2 (2–4), 0.009 | 2 (2–4), 0.013 | 2 (2–4), 0.008 | 1.0 (0.64) | 0.190 |
| | 16 | 131.6 | 2 (2–4), 0.003 | 2 (2–4), 0.003 | 2 (2–4), 0.002 | 1.0 (0.55) | 0.355 |

- **The sparse fit holds the stage program at the floor rank.** At width 16 its capture is 0.844, 0.938, 0.928 and
  0.836 at rank 2 or 3, against production's 0.433, 0.675, 0.839 and 0.352 at ranks 4 to 8. Its held-out AUROC is
  1.000 on the four δ ≥ 0.5 designs at every width; production's falls to 0.988 at `n80` and 0.934 at δ = 0.5 at width
  16 (`weighted` 0.998 and 0.955).
- **Its budget shrinks with width**, as the probe found: at `n80` and `n200` the modal fraction is the full budget at
  658 features, a half at 2,632 and a fifth at 10,528. Block scope keeps round(f · p_b) features per block, so at width 16 the median support is 2,105 of 10,528
  features at `n80` and `n200`, 5,264 at `n500` and 527 at δ = 0.5, against 658 reference features
  (`candidate_cell_table.csv`).
- **At δ = 0.5 the floor binds.** 93 % of `n200_delta0.5`'s units at width 16 select 0.05, the smallest fraction on the
  ladder. Its capture is still 0.836, but that design carries six of its eight width costs (§7).
- **`weighted` keeps production's capture at a lower rank**, as the probe found; the lower rank did not keep its map.
- **On the band nothing is recovered.** Every fit's AUROC is 0.503–0.542 at widths 4 and 16 and every capture below
  0.05: with almost no stage signal out of fold, no fit finds the program, and the sparse budget is spread across the
  ladder.

## 9. The grade

The parent's characterization grade on each arm's view, per design and width (the off-target statistics of the in-span
cells the arm detects in at least 0.80 of units, one `judge_rates` family each). `n500` and the band are read on their
controls only at width 16.

| design | production | `predictive_orthonormal` | `weighted` | `sparse_block` |
|---|---|---|---|---|
| `n80` | `names_kind` / `detects_only` / `no_detected_cell` | `names_kind` / `detects_only` / `detects_only` | `names_kind` / `detects_only` / `names_kind` | `names_kind` / `names_kind` / `names_kind` |
| `n200` | `names_kind` / `names_kind` / `detects_only` | `names_kind` / `names_kind` / `detects_only` | `names_kind` / `names_kind` / `detects_only` | `names_kind` / `names_kind` / `names_kind` |
| `n500` | `names_kind` / `names_kind` / controls | `names_kind` / `names_kind` / controls | `names_kind` / `names_kind` / controls | `names_kind` / `names_kind` / controls |
| `n200_delta0.5` | `detects_only` / `detects_only` / `no_detected_cell` | `detects_only` / `detects_only` / `detects_only` | `detects_only` / `detects_only` / `names_kind` | `detects_only` / `names_kind` / `no_detected_cell` |
| `band_n320` | `detects_only` / `no_detected_cell` / controls | `detects_only` / `names_kind` / controls | `detects_only` / `no_detected_cell` / controls | `detects_only` / `detects_only` / controls |

The sparse arm names the kind of change on every in-span cell it detects at `n80` and `n200` at every width. At δ = 0.5
and width 16 it detects no in-span cell in 0.80 of units (its largest stretch reads 0.760). The grade covers in-span
cells only; the out-of-span rotation read by `shape` (§5) is outside it.

## 10. Recorded readings

- **Inconsistent units.** None: the predictive arm's refit equalled the baseline's fit in all 45,800 units.
- **First readings at 658 features** (designs the candidate comparison did not read for the arm): `sparse_block` on
  `n80` and `n500`, and every candidate on `band_n80`. On their controls every statistic reads 12 to 32 of 500, and the
  omnibus 15 to 28.
- **The iteration cap.** The run does not count sparse fits that reach the estimator's 1,000 iterations. The smoke did
  (`openspec/changes/archive/2026-12-04-candidates-at-feature-count/notes.md`): 4 of 89,820 sparse fits, none at width 16.
- **Cost.** `sparse_block` recorded a median 14.5 / 29.5 / 143.5 s per `core` unit at widths 1 / 4 / 16, against 3.8 /
  7.3 / 81.3 s for the baseline unit (`accounting.json`); the cost change of 0.29.0 made the run affordable.

## 11. The probe, against the run

The probe (2026-12-02, `openspec/changes/archive/2026-12-04-candidates-at-feature-count/notes.md`; seeds outside the run, six replicates
per design, no permutation drawn) saw the fit only. The run reads the same direction:

| design at width 16 | sparse capture, probe / run | production capture, probe / run | sparse keep fraction, probe / run |
|---|---|---|---|
| `n80` | 0.877 / 0.844 | 0.424 / 0.433 | 0.2 × 3, 0.1 × 3 / 0.2 in 0.55, 0.1 in 0.27, 0.05 in 0.18 |
| `n200` | 0.937 / 0.938 | 0.669 / 0.675 | 0.2 × 6 / 0.2 in 0.76 |
| `n200_delta0.5` | 0.838 / 0.836 | 0.364 / 0.352 | 0.05 × 5, 0.1 / 0.05 in 0.93 |
| `n500` | 0.938 / 0.928 | 0.844 / 0.839 | 0.5 × 2 / 0.2 in 0.50, 0.5 in 0.45 |

The decision was written after the probe, which saw captures, ranks and keep fractions but no rejection. The size rule
and the labels are the repository's standing ones, and the tiers were cut from its timings.

## 12. Limits

- **The added features are null copies of the reference**, independent and with no signal. A sparse fit is built for
  exactly this case; real features carry weak signal and share factors, which a per-block budget may keep or spend.
  Not simulated: a stage program spread thinly over many features, shared noise between copies, blocks widened
  unequally, unbalanced groups and four stages at width. No real cohort was read (roadmap open item 2).
- **Each candidate keeps its recorded limits.**
    - `sparse_block`: `size_excess` on the SEA-AD plasmode anchor's `delta` (0.11 against the ceiling 0.10, where
      production also reads 0.11; item 17), and off-target `shape` at a weak stage effect (the band's 0.050 → 0.135;
      item 28). Its selection is made in sample and no permutation draw refits it; size held here on 500 controls per
      design and width, which is all this run can say about it.
    - `predictive_orthonormal`: specificity failures at the unbalanced and ADNI designs and size failure under
      stage-unequal noise (item 28), and `size_excess` on the SEA-AD plasmode (item 18), which within-stage draws
      restore on `delta` (item 19).
    - `weighted` does not restore and keeps item 28's size failures at a weak stage effect and under stage-unequal
      noise.
- **The sparse arm names an out-of-span rotation as a change of shape** (§5). A detection by `shape` or `delta` on a
  real cohort is not evidence that the change lies along the stage program.
- **The floor binds at δ = 0.5.** The arm restores there on four cells and loses most of its width cost there. A deeper
  ladder is not opened by the rule (the arm restores), but it is the change that would read that design better.
- **The maps are existence readings** at 200 replicates per cell, and width 16 covers three designs with signal. The
  candidates' level (0.025 / 99) is three times as strict as production's (0.025 / 33), so a candidate's lead is
  harder to earn than production's was, not easier.

## 13. What follows

Under the predeclared consequence of `candidate_restores`:

- The documentation names the restoring arms, `sparse_block` (11 cells at 10,528 features: 6 stretches, 5 bends) and
  `predictive_orthonormal` (7: 3 stretches, 3 bends, 1 in-span rotation), beside production's 12 at 658 features and
  none at 10,528, with their size readings and the limits above
  ([measurement visibility](../measurement-visibility.md#many-null-features)).
- Both arms stay opt-in. No default moves: `motco analyze` and the harness run what they ran.
- The roadmap opens a rule that would recommend `sparse_block` from a cohort's features per sample, with real-noise size
  at that design as its condition, since the arm's one real-noise reading (SEA-AD, item 17) failed size.
- Under any verdict: the captures, ranks and keep fractions by features per sample (§8) go to the "Many null features"
  section of the measurement-visibility page, roadmap open item 19 moves to Done, and open item 1's "what a default
  would now need" gains what the candidates read at width.
