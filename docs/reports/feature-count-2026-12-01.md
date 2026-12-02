# Feature count — report (2026-12-01)

**Change:** `feature-count-axis` (MOTCO 0.28.0; roadmap open item 15). **Reads:** `results/feature-count-2026-12-01/`
(`feature_count_decision.json`, `width_pairs.csv`; per profile and width `settings.json`, `rate_table.csv`,
`paired_table.csv`, `cell_table.csv`, `rank_table.csv`, `accounting.json`; `core` and `band` at width 1
`reproduction.json`; `PROVENANCE.txt`, `sacct.txt`). **Parents:** the [univariate baseline](univariate-baseline-2026-11-23.md)'s
`stage_span` profile and the [stage-effect scaling](stage-effect-scaling-2026-11-24.md) run's `band` profile (their
settings, rate, paired and cell tables, bound by sha256). **Concept page:**
[measurement visibility](../measurement-visibility.md#many-null-features).

Every simulated reading so far sat at the generator's 658 features, 1 to 8 per sample. The data MOTCO is meant for
holds far more. This run asks what features with no signal do to the trajectory test and to the per-feature test on
the same units. Null copies of the reference are appended to committed designs (`null_feature_copies`), at widths 1, 4
and 16: 658, 2,632 and 10,528 features. A design keeps its name at every width, so each unit at width 4 or 16 is its
width-1 dataset with null features appended, read under the same permutations. The decision was fixed before any
unit ran.

**In one paragraph.** **The verdict is `baseline_leads`.** At 16 times the reference features, the per-feature test
leads in 18 of 33 signal cells and production in none. Size holds at every width.

- **The map closes from one side.** At 658 features the two analyses are complementary: production leads on 12
  cells (small stretches and bends), the per-feature test on 8 (rotations), as the committed runs found. At width 4
  production still leads on 5 stretches and bends and the per-feature test on 17. At width 16 production leads on
  none.
- **Production loses more than the per-feature test.** Against its own units at 658 features, the production omnibus
  loses power in 26 of 53 signal cells at width 4 and 25 of 33 at width 16 (exact paired test, 0.025 / 86, margin
  0.10). `fdr` loses in 11 and 10. A small stretch at n = 200 reads 0.815, 0.255 and 0.050 for production, against
  0.235, 0.090 and 0.075 for `fdr`.
- **The span loses the stage program.** The share of the pooled stage program inside the fitted span falls from 0.934
  to 0.767 and 0.433 at n = 80, and from 0.905 to 0.712 and 0.352 at n = 200 with a weak stage effect. The held-out
  AUROC stays at 0.934 or above at δ = 0.5 and 2.0, and the selected rank rises. The case-study regime (δ = 0.05) loses
  its stage signal by width 4: AUROC 0.664, 0.536 and 0.506.
- **Size holds.** `delta`, `angle` and `shape` hold in both width families (36 readings each), though at width 4 the
  family uses all three of its allowed exceedances, all on `angle` at n = 80 and 500. `delta` and `shape` turn
  conservative at width 16 (0 of 500 on the `n80` anchor), and `angle` does not. `fdr` holds at every width, and `total` fails at width 4.
- **The gate passed.** At width 1 the units are the committed runs': their rate tables equal the committed
  univariate-baseline and band rate tables on every design, cell and arm (936 and 198 rows), and the paired tables
  too. 45,800 of 45,800 units completed.
- **What it holds for.** The added features are independent null copies of the reference, with its covariance and no
  signal. Noise shared between copies, a weak signal spread over many features and blocks widened unequally were not
  simulated, and no real cohort was read (roadmap open item 2). No verdict changes what `motco analyze` runs.

## 1. Configuration and provenance

- **The setting.** `SemiSyntheticTrajectoryParams.null_feature_copies = c` appends c null copies of the reference
  to every block: one `generate_omics` call per group at zero indicators with the group's effect sizes, cell sizes
  and noise scales, on the copy's own stream. The reference features of a widened dataset are the unwidened dataset
  byte for byte, and the copies at width 4 are the first three at width 16. Width w is c = w − 1. A null copy matches
  InterSIM at `p.DMP` = 0 on the committed fidelity battery (`simulations/FIDELITY.md`).
- **The unit** is the univariate baseline's, imported unchanged: one dataset, one cross-validated production fit
  (stage PLS on the three blocks, rank floor 2, net displacement, span capture), the trajectory statistics, the split
  test, the interaction scan and the false-discovery reading on the fit's standardized features, and PCA at the
  production rank, all at the unit's RRPP seed with 999 permutations.
- **Profiles** (base seed 2043; three stages, equal groups; controls at 500 replicates, other cells at 200):
    - `core`: the univariate baseline's four stage-span designs (`n80`, `n200`, `n500` at δ = 2.0 and
      `n200_delta0.5`) and its thirteen cells: the anchor, a translation, stretches at e = 0.05, 0.1 and 0.25, in-span
      rotations and bends at e = 0.1, 0.25 and 0.5 (planted scale), and the out-of-span rotation at e = 0.5, φ = 90,
      and its 20-feature form (null scale). Width 16 keeps every cell of `n80`, `n200` and `n200_delta0.5` and the two
      controls of `n500`.
    - `band`: the stage-effect scaling run's `band_n320` (δ = 0.05 at n = 320, held-out AUROC 0.664) and its eleven
      cells. Width 16 keeps the two controls.
    - `small`: `band_n80`, the band's stage effect at n = 80, the anchor and the translation at every width. It is the
      design nearest SEA-AD's 125 features per donor with almost no stage signal out of fold.
- **Units.** 16,600 at width 1, 16,600 at width 4 and 12,600 at width 16: 45,800.
- **The run** (`PROVENANCE.txt`, `sacct.txt`). The pushed commit `7d181e5` in a clean worktree on `ing`; width 1 first,
  merged and reproduced, then widths 4 and 16. Every task placed on node `n1` hung in an NFS wait and wrote nothing;
  those 107 tasks were cancelled and resubmitted with `n1` excluded. 500 tasks completed and no unit failed. The run
  recorded 301.3 core-hours against the cap of 850 (25.7 at width 1, 51.4 at width 4, 224.2 at width 16). The tables
  and the decision regenerate byte for byte on the workstation from the merged records.

## 2. The gate: width 1 is the committed runs

| profile | rate rows compared | differing | unresolved | paired rows compared | differing |
|---|---|---|---|---|---|
| `core` (univariate baseline, `stage_span`) | 936 | 0 | 0 | 156 | 0 |
| `band` (stage-effect scaling, `band_n320`) | 198 | 0 | 0 | 33 | 0 |

The three cost changes of this change (one PLS fit per inner fold, arrays for the inner fits, wide checkpoints in their
row space), the changed generator and the cluster's environment leave every committed count where it was. The width-1
labels below equal the parents' committed labels in all 53 signal cells (44 of `core`, 9 of `band`), though the parents
judged them in families of other sizes.

## 3. Size by width

`delta`, `angle` and `shape` (p < 0.05) on the anchor and the translation of every design, under the stage-span paper
grade's count-plus-ceiling rule; at 500 replicates a reading exceeds above 34 rejections.

| family | readings | allowed above 34 | observed | ceiling | holds | readings above 34 |
|---|---|---|---|---|---|---|
| `band_n80` at width 1 (its reference) | 6 | 1 | 0 | 37 | yes | — |
| `width_4` | 36 | 3 | 3 | 41 | yes | `angle`: `n80` anchor 39, `n80` translation 41, `n500` translation 37 |
| `width_16` | 36 | 3 | 1 | 41 | yes | `angle`: `n80` translation 41 |

- `band_n80`'s reference holds, so it enters both width families.
- **`angle` sits at the edge at `n80`.** At width 4 the family uses all three of its allowed exceedances, and the
  translation's 41 equals the ceiling at both wide widths. A rate of 0.082 on a control is what a cohort at 33 to 132
  features per sample and n = 80 risks on `angle`.
- **`delta` and `shape` turn conservative.** On the `n80` anchor they read 30 and 23 of 500 at width 1, 4 and 0 at
  width 4, and 0 and 0 at width 16; on the `n200` anchor 2 and 0 at width 16. `angle` does not fall (27, 39 and 31
  on the `n80` anchor).

**The per-feature arms** (the same rule over the same designs' controls, one family per arm and width):

| arm | width 1 | width 4 | width 16 |
|---|---|---|---|
| `fdr` | holds | holds | holds |
| `total` | holds | **fails**: 3 above 34 (1 allowed): `n80` anchor 38, translation 39, `n200_delta0.5` translation 35 | holds |

At width 4 the map is read against `fdr` alone.

## 4. The map at three widths

Each signal cell is labelled by the univariate baseline's rule: exact paired tests of the production omnibus against
each admissible per-feature arm on the same units, at 0.025 divided by the cells of that width, with a margin of 0.10.

| width | features | signal cells | production leads | per-feature test leads | unresolved | the same rule's verdict |
|---|---|---|---|---|---|---|
| 1 | 658 | 53 | 12 | 8 | 33 | `complementary` |
| 4 | 2,632 | 53 | 5 | 17 | 31 | `complementary` |
| 16 | 10,528 | 33 | 0 | 18 | 15 | **`baseline_leads`** (the verdict) |

By plant family (production leads / per-feature test leads / unresolved):

| plant family | width 1 | width 4 | width 16 |
|---|---|---|---|
| stretch of the stage program | 8 / 0 / 7 | 4 / 1 / 10 | 0 / 2 / 7 |
| rotation inside the span | 0 / 3 / 12 | 0 / 8 / 7 | 0 / 7 / 2 |
| bend inside the span | 4 / 0 / 11 | 1 / 2 / 12 | 0 / 3 / 6 |
| rotation outside the span | 0 / 5 / 3 | 0 / 6 / 2 | 0 / 6 / 0 |

- **Production's last leads at width 4** are stretches at n = 200, 500 and δ = 0.5, a bend at δ = 0.5 and the band's
  largest stretch. At n = 500 a stretch at e = 0.05 reads 0.885 against `fdr`'s 0.465.
- **At width 16 the per-feature test leads in every family**, and leads on every in-span rotation at `n80`. Width 16
  holds `n80`, `n200` and `n200_delta0.5`; `n500` and the band were run on their controls only.

Production omnibus, its target statistic, `fdr` and `total` at widths 1 / 4 / 16 on cells the text cites:

| design, cell | production | target statistic | `fdr` | `total` |
|---|---|---|---|---|
| `n200`, stretch e = 0.05 | 0.815 / 0.255 / 0.050 | `delta` 0.870 / 0.460 / 0.075 | 0.235 / 0.090 / 0.075 | 0.045 / 0.055 / 0.050 |
| `n80`, stretch e = 0.1 | 0.750 / 0.185 / 0.040 | `delta` 0.865 / 0.390 / 0.000 | 0.310 / 0.170 / 0.095 | 0.045 / 0.095 / 0.070 |
| `n80`, rotation e = 0.1 | 0.820 / 0.040 / 0.095 | `angle` 0.890 / 0.095 / 0.185 | 0.970 / 0.835 / 0.635 | 0.055 / 0.100 / 0.075 |
| `n80`, rotation e = 0.25 | 0.855 / 0.080 / 0.315 | `angle` 0.870 / 0.185 / 0.495 | 1.000 / 1.000 / 1.000 | 0.270 / 0.190 / 0.110 |
| `n200`, rotation e = 0.25 | 0.990 / 0.210 / 0.645 | `angle` 0.995 / 0.670 / 0.735 | 1.000 / 1.000 / 1.000 | 0.995 / 0.410 / 0.155 |
| `n80`, bend e = 0.25 | 0.880 / 0.290 / 0.055 | `shape` 0.925 / 0.475 / 0.000 | 0.885 / 0.650 / 0.425 | 0.055 / 0.095 / 0.080 |
| `n200`, bend e = 0.1 | 0.860 / 0.305 / 0.075 | `shape` 0.910 / 0.440 / 0.065 | 0.420 / 0.195 / 0.145 | 0.055 / 0.045 / 0.050 |
| `n200_delta0.5`, bend e = 0.5 | 0.725 / 0.385 / 0.095 | `shape` 0.845 / 0.325 / 0.010 | 0.390 / 0.155 / 0.080 | 0.085 / 0.060 / 0.040 |
| `n200`, out-of-span rotation, 20 features | 0.995 / 0.930 / 0.425 | `angle` 0.030 / 0.065 / 0.395 | 1.000 / 1.000 / 1.000 | 0.995 / 0.370 / 0.125 |

## 5. Costs and gains against width 1

Every signal cell at widths 4 and 16 against its own units at width 1 (86 pair-cells): `width_costs`, `width_gains`
or `unresolved` by the exact paired test on the units where the two widths disagree, at 0.025 / 86 with a 0.10
margin (`width_pairs.csv`). No unit failed, so every pair-cell holds all of its units.

| arm | width 4 (53 cells): costs / gains / unresolved | width 16 (33 cells) |
|---|---|---|
| production omnibus | 26 / 0 / 27 | 25 / 0 / 8 |
| target statistic | 19 / 1 / 33 | 23 / 2 / 8 |
| `fdr` | 11 / 0 / 42 | 10 / 0 / 23 |
| `total` | 9 / 0 / 44 | 12 / 0 / 21 |

By plant family at width 16 (production omnibus; `fdr`): stretches cost 7 of 9 (4), in-span rotations 7 of 9 (2),
bends 7 of 9 (3), out-of-span rotations 4 of 6 (1).

- **The gains are on `angle`.** The 20-feature out-of-span rotation gains `angle` at width 16: 0.060 → 0.255 at `n80`
  and 0.030 → 0.395 at `n200`. At width 4 the in-span rotation at δ = 0.5, e = 0.25 gains `angle` (0.405 → 0.590).
  The production omnibus gains nowhere.
- **`total` loses where its pooled sum was production-like.** `total` rejects the in-span rotation at e = 0.25,
  n = 200 and the 20-feature out-of-span rotation at width 1 (0.995 each) and loses them by width 16 (0.155 and
  0.125).

## 6. The fit by design and width, and where a cohort sits

From the anchor cell (`cell_table.csv`): features per sample, the held-out stage AUROC, the CV rank and the share of
the pooled stage program inside the fitted span.

| design | δ, n | width | features per sample | AUROC | rank median (q10–q90) | pooled-stage capture |
|---|---|---|---|---|---|---|
| `n80` | 2.0, 80 | 1 / 4 / 16 | 8.2 / 32.9 / 131.6 | 1.000 / 1.000 / 0.988 | 2 (2–2) / 3 (3–4) / 6 (5–7) | 0.934 / 0.767 / 0.433 |
| `n200` | 2.0, 200 | 1 / 4 / 16 | 3.3 / 13.2 / 52.6 | 1.000 | 2 (2–2) / 3 (2–3) / 5 (4–6) | 0.973 / 0.889 / 0.675 |
| `n500` | 2.0, 500 | 1 / 4 / 16 | 1.3 / 5.3 / 21.1 | 1.000 | 2 (2–2) / 2 (2–3) / 4 (3–4) | 0.989 / 0.945 / 0.839 |
| `n200_delta0.5` | 0.5, 200 | 1 / 4 / 16 | 3.3 / 13.2 / 52.6 | 1.000 / 1.000 / 0.934 | 3 (3–3) / 7 (5–9) / 8 (7–8) | 0.905 / 0.712 / 0.352 |
| `band_n320` | 0.05, 320 | 1 / 4 / 16 | 2.1 / 8.2 / 32.9 | 0.664 / 0.536 / 0.506 | 10 (5–19) / 3 (2–8) / 2 (2–6) | 0.288 / 0.038 / 0.009 |
| `band_n80` | 0.05, 80 | 1 / 4 / 16 | 8.2 / 32.9 / 131.6 | 0.541 / 0.513 / 0.503 | 2 (2–4) / 2 (2–4) / 2 (2–4) | 0.034 / 0.009 / 0.003 |

- **At δ = 2.0 the capture follows the features per sample** across sample sizes: 0.989 at 1.3, 0.945 at 5.3, 0.889
  at 13, 0.839 at 21, 0.767 at 33, 0.675 at 53 and 0.433 at 132. A weaker stage effect falls faster: 0.712 at 13 and
  0.352 at 53 for δ = 0.5.
- **The AUROC does not show the loss.** At δ = 0.5 and 2.0 it stays at 0.934 or above while the capture halves; the
  fit still separates the stages, along directions that carry noise from the null features.
- **At the case studies' stage signal** the fit has nothing left to find by width 4: the AUROC is at chance, the rank
  falls to the floor, and the capture to 0.038.

## 7. Rotations and the selected rank

The in-span rotation's power follows the selected rank, not the width. From `rank_table.csv`, `angle` rejections
by rank:

| design, rotation | width 1 | width 4 | width 16 |
|---|---|---|---|
| `n80`, e = 0.1 | rank 2: 178 / 187; rank 3: 0 / 13 | rank 3: 13 / 142; rank 4: 6 / 57 | rank 6: 19 / 118; rank 7: 10 / 45 |
| `n80`, e = 0.25 | rank 2: 170 / 170; rank 3: 4 / 30 | rank 3: 17 / 89; rank 4: 19 / 107 | rank 6: 55 / 124; rank 7: 27 / 41; rank 8: 11 / 12 |
| `n200`, e = 0.25 | rank 2: 193 / 193; rank 3: 6 / 7 | rank 2: 8 / 8; rank 3: 125 / 188 | rank 6: 80 / 99; rank 7: 28 / 29; rank 8: 12 / 12 |

- **At rank 2 the rotation is detected at every width it occurs**, and at rank 3 it mostly is not, already at width
  1. The null copies move the selected rank from 2 to 3 at width 4, which is where `n80`'s rotations collapse, and to
  5–8 at width 16, where they partly recover.
- **This is the stage-effect run's rank-3 cost** in another guise: there the one in-span cost sat at rank 3 (roadmap,
  On hold). Production's rotation reading is non-monotone in the width because it follows the rank the fit selects.

## 8. The grade

The parent's characterization grade per design and width (the off-target statistics of the in-span cells production
detects in at least 0.80 of units, one `judge_rates` family each):

| design | width 1 | width 4 | width 16 |
|---|---|---|---|
| `n80` | `names_kind` | `detects_only` | `no_detected_cell` |
| `n200` | `names_kind` | `names_kind` | `detects_only` |
| `n500` | `names_kind` | `names_kind` | controls only |
| `n200_delta0.5` | `detects_only` | `detects_only` | `no_detected_cell` |
| `band_n320` | `detects_only` | `no_detected_cell` | controls only |

At width 16 production detects no in-span cell at 0.80 at `n80` or δ = 0.5; at `n200` a 45° rotation is read as
`shape` in 83 of 200 units and a bend as `angle` in 148.

## 9. Recorded arms and the small profile

**Recorded arms' size** (the same rule per family; deciding nothing): `production`, `span`, `complement` and
`pca_matched` hold in every family. `scan` fails at width 1 (2 exceedances, the max-T excess at n = 80 the committed
run found) and holds at widths 4 and 16. `total` fails at width 4 (above). `fdr` holds everywhere.

**`band_n80`** (n = 80, δ = 0.05; rejections of 500 at widths 1 / 4 / 16):

| cell | production | `delta` | `angle` | `shape` | `scan` | `fdr` | `total` |
|---|---|---|---|---|---|---|---|
| anchor | 20 / 17 / 22 | 14 / 19 / 22 | 17 / 26 / 26 | 19 / 21 / 24 | 28 / 23 / 23 | 22 / 21 / 22 | 24 / 14 / 25 |
| translation | 19 / 19 / 25 | 14 / 21 / 25 | 17 / 29 / 22 | 17 / 20 / 24 | 26 / 23 / 22 | 22 / 21 / 22 | 25 / 12 / 23 |

At up to 132 features per sample with almost no stage signal, every arm holds its size.

## 10. The probe, against the run

The probe (2026-12-01, `openspec/changes/archive/2026-12-01-feature-count-axis/notes.md`; 199 permutations, 10 or 11 replicates, seeds
outside the run) read the same direction: capture 0.94 / 0.77 / 0.43 at `n80` and 0.91 / 0.71 / 0.36 at
`n200_delta0.5` (the run: 0.934 / 0.767 / 0.433 and 0.905 / 0.712 / 0.352), production's stretch and bend lost by
width 4, the band's AUROC at chance by width 4. Its 3 of 10 `angle` rejections on the `n200_delta0.5` anchor at width
16 read 29 of 500 here. The decision was written after the probe, which saw rejection rates on a handful of replicates; its
size rule and labels are the repository's standing ones, and the width-16 trim (controls only for `n500` and the
band) was chosen from its timings.

## 11. Limits

- **The added features are null copies of the reference**: independent of each other and of the reference features,
  each with the reference's covariance and no signal. Real features carry weak signal and share factors. The copies
  are the worst case for a variance-following fit in one respect (pure noise) and a mild one in another (no factor
  runs through every feature).
- **Not simulated**: a stage program spread over many features at a weaker effect each, noise shared between copies,
  blocks widened unequally, unbalanced groups and four stages at width. No real cohort was read (roadmap open item 2).
- **The candidates were not read at width.** Sparse stage-PLS, built for many null features, and the other candidates
  of item 28 are a follow-up on these seeds.
- **The map is an existence reading** at 200 replicates per cell: an unresolved cell is not an agreement, and the
  width-16 map covers three designs.

## 12. What follows

Under the predeclared consequence of `baseline_leads`:

- The documentation states that the trajectory test keeps no detection advantage at 16 times the reference features,
  with the width-4 map beside it: production still led on five stretches and bends at 5 to 13 features per sample, and
  on no cell read at 33 or more ([measurement visibility](../measurement-visibility.md#many-null-features)); `n500`
  at 21 per sample was read on its controls only. A cohort above
  the features per sample at which production still led is read by the per-feature test first, or filtered label-blind
  upstream.
- The roadmap opens the candidates at width on these seeds, sparse stage-PLS first.
- Size holds, so no statistic's interpretability statement gains a dimension clause; `angle` at n = 80 sits at the edge
  of its family (§3) and is reported beside any reading there.
