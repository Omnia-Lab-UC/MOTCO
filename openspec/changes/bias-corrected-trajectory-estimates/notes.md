# Notes

## Exploratory probes (2026-12-03; not results)

Run on the workstation from `main` at `8649f26` (MOTCO 0.28.0) while the proposal was written, with BLAS pinned to one thread. The scripts were scratch files outside the repository and are not committed. They import `scripts/bias_corrected_trajectory_precheck.py` and `scripts/latent_space_comparison.py` unchanged.

Every dataset is one of the latent-space comparison's, regenerated at base seed 2035 through `latent_space_comparison.generator_seed`: replicates 0–99 (the comparison's own units) in probes 1 and 2, and replicates 100–399 in probe 3. Those seeds are spent. The validation derives its fresh units from base seed 2044, which no committed run and no probe has used. The engines' own draws used the hash bases 990301 and 990302.

Each unit is the pre-check's: `concat` features through the unit's scalers, the saturated group × stage model, and the truth from the population stage means through the same scalers. The corrected Gram was computed from the n × n row Gram and the cell sizes, and agreed with the script's `ls_mean_gram` to 2e-14 relative on every unit.

Coverage counts below are out of 100 units per cell unless stated, so a count has a standard error of about 2 at a true coverage of 0.95. They chose the design; they are not the validation.

### 1. Which resampling engine gives the spread of the corrected Gram

**Question.** The roadmap sketched "a bootstrap interval within design strata, as attribution has". Does a row bootstrap within the group × stage cells reproduce the sampling spread of the corrected estimates?

**Construction.** 900 units: `n200` (anchor, magnitude, 45° rotation at φ = 0 and 90, half-step bend), `seaad` (anchor, 45° rotation at φ = 0 and 90) and `seaad_weak` (45° rotation at φ = 0). Three engines around the pooled-trace estimate, each within the cells:
- the row bootstrap, 400 draws with replacement;
- half-sampling, 400 draws of half of each cell without replacement;
- the delete-one jackknife.

Each engine's SD of the corrected Gram's parts (the two squared net displacements and their cross product) was compared with the SD of the real error across the cell's 100 units, and several intervals were read against the truth.

**Reading.**
- **Every engine overstates the spread, the jackknife least.** Over `n200` and `seaad`, the mean engine SD over the real SD was 1.52–2.26 for the bootstrap, 1.62–2.43 for half-sampling and 1.23–1.76 for the jackknife.
- **The bootstrap's percentile interval is centred on the wrong value.** A resample's corrected estimate is unbiased for the sample's uncorrected statistic, not for the population's. The percentile interval covered a planted 45° in 82 and 82 of 100 units at `n200` and the null's 0° in 25.
- **The bootstrap's basic interval** (errors taken about the uncorrected statistic) covered 100 and 100 at `n200`'s rotations and 94 and 97 on the SEA-AD table, at 1.0–1.3 times the real-spread width. It covered the null's 0° in 92 and 88, and at the weak design it gave a bounded interval in 15 units and covered in 5.
- **Reflecting the corrected Gram** about the bootstrap or half-sample draws covered everywhere but at about twice the real-spread width for the angle (18–19° against 9–10° at `n200`).
- **`shape` near zero.** Any interval built from quantiles of drawn Gram matrices excluded a true `shape` of 0 in 100 of 100 units, since every draw's `shape` is positive.
- **A mechanism, reasoned and not measured:** a row drawn twice contributes its own squared norm to the cross products, which the trace does not remove.

### 2. The jackknife read three ways, at 16 times the features and under unequal dispersion

**Question.** Which reading of the jackknife gives an interval for each statistic, and what happens where the noise is large?

**Construction.** 1,500 units, 100 per cell:
- the base designs: `n200` (anchor, 22.5° and 45° rotations), `seaad` (anchor, 45° rotations) and `seaad_weak`;
- `n200` with `group_dispersion_scale = 2`, under the pooled and the per-group trace;
- `n200` and `seaad` with `null_feature_copies = 15` (7,968 features).

Engines: a symmetric interval on each statistic (± 1.96 jackknife standard errors), the same on the unclipped cosine mapped to the angle, 400 normal draws of the corrected Gram from its jackknife covariance, and the bootstrap's basic interval as the comparator. Each unit also recorded, for the squared net displacements and the squared stage steps, the corrected value over its jackknife standard error.

**Reading.**
- **Signed path-length difference.** The symmetric interval covered 100 of 100 in every cell of `n200` and `seaad`, 99–100 at 7,968 features and 96 at the weak design, at 1.3–1.6 times the real-spread width. Its standardized error has an SD of 0.57–0.63 at `n200` and `seaad`, so the standard error is too large, not too small.
- **Unequal group dispersion.** With one trace the anchor's difference is off by −1.96 (population 0) and the interval covered 89. With a trace per group the error is +0.16 and it covered 98; on the rotation, 96.
- **`shape`.** The symmetric interval covered 98–100 at `n200` and `seaad` and 96–97 at `n200` with 7,968 features. The corrected `shape` stays above the truth by 0.3–0.9 standard errors at every cell, and the interval holds because the standard error is 1.6–2.6 times too large.
- **`angle`, on the cosine.** It covered the null's 0° in 100 of 100 at `n200`, on the SEA-AD table, under dispersion and at `n200` with 7,968 features, with an upper bound near 20° at `n200` and 35° on the SEA-AD table. On planted rotations it covered 91 (22.5°), 91 and 97 (45°) at `n200`, 96 and 97 on the SEA-AD table, 91 under dispersion and 100 at `n200` with 7,968 features.
- **Its misses are one-sided.** All 37 misses over the planted cells had the truth above the interval: the corrected angle was too narrow. On the cosine scale the standardized error of the 45° cells has a mean of +0.36 to +0.49 and an SD of 0.78–0.96.
- **`angle`, on the angle itself.** Where the corrected angle is 0° in every delete-one sample the standard error is 0: the median interval width at `n200`'s anchor was 4°, and at the weak design 5 units got a bounded interval and none covered.
- **Normal draws of the Gram** covered like the cosine interval for the angle (88, 93, 97 at `n200`) and failed for `shape` as in probe 1.
- **The bootstrap fails at width.** At 7,968 features its basic interval covered the angle in 63 and 56 of 100 at `n200`, at 0.4 times the real-spread width.
- **Resolution.** The smallest ratio of a corrected squared length to its standard error:

  | design | net displacement (median) | stage step (median) | units with both nets ≥ 2 | units with every step ≥ 2 |
  |---|---|---|---|---|
  | `n200` | 16–18 | 13–15 | 100 | 100 |
  | `seaad` | 6.2–6.6 | 5.1–5.5 | 100 | 100 |
  | `n200`, dispersion 2 | 8.0–8.7 | 6.1–6.6 | 100 | 100 |
  | `n200`, 7,968 features | 3.5 | 3.3 | 100 | 100 |
  | `seaad`, 7,968 features | 1.1 | 0.8 | 7 | 0 |
  | `seaad_weak` | −0.9 | −1.2 | 0 | 0 |

  A floor of 2 keeps every unit where the pre-check measured and drops the weak design, where the corrected angle exists in 16 of 100 units. A floor of 3 would drop 10–24 of 100 units at `n200` with 7,968 features, where the intervals covered.

### 3. The scale of the angle's symmetric interval, on fresh replicates

**Question.** Probe 2's misses for the angle were all on one side. Is that the 100 units, and does another scale remove it?

**Construction.** 3,000 units, 300 per cell, replicates 100–399: `n200` and `seaad` (anchor, 22.5° and 45° rotations at φ = 0, 45° at φ = 90) and `n200` with 7,968 features (anchor, 45° at φ = 0). Three symmetric jackknife intervals at ± 1.96 standard errors, on units whose net displacements pass a floor of 2 (2,998 of 3,000): on the unclipped cosine, on the clipped angle, and on a signed angle that continues the arccosine below zero for a cosine above one.

**Reading** (misses of 300; the nominal count is 15).

| cell | cosine | clipped angle | signed angle |
|---|---|---|---|
| `n200` anchor | 0 | 7 | 7 |
| `n200` 22.5° | 32 | 19 | 19 |
| `n200` 45°, φ = 0 / 90 | 19 / 17 | 18 / 15 | 18 / 15 |
| `seaad` anchor | 0 | 10 | 10 |
| `seaad` 22.5° | 26 | 30 | 11 |
| `seaad` 45°, φ = 0 / 90 | 19 / 24 | 14 / 17 | 14 / 17 |
| `n200`, 7,968 features, anchor / 45° | 1 / 1 | 19 / 12 | 19 / 7 |

- **The cosine scale** holds the null and misses every planted rotation at the base width on one side: all 137 misses there had the truth above the interval.
- **The angle scales** miss less on the rotations but fail at the null. The clipped angle's interval was the point 0° in 176 and 127 of 300 units at the two anchors, and the signed angle's in 93 and 74.
- **Why the misses are one-sided** (the cosine's error against its standard error, per cell at the base width):
  - the error has a mean of +0.002 to +0.004 and a median of +0.012 to +0.028, with a skewness of −1.5 to −2.3;
  - the standard error's coefficient of variation across units is 0.52–0.64, and it correlates −0.81 to −0.89 with the error;
  - the standardized error's 2.5 % and 97.5 % quantiles are −0.9 to −1.2 and +2.3 to +2.8, against ±1.96.
- **At 7,968 features** the skewness is −0.1 to −0.3, the standard error's coefficient of variation 0.17–0.19, and the quantiles about −1.4 and +1.4: the null copies are independent, so the noise has sixteen times the effective dimensions.

### 4. A split interval for the angle

**Question.** Does an interval that reads the quadratic noise term as a chi-square, scaled by the correction itself, remove the one-sided misses?

**Construction.** Probe 3's 3,000 units. With Δ the corrected minus the uncorrected cosine and ν̂ the effective degrees of freedom of the noise from the residual Gram (design D5), the cosine's bounds are `ĉ − √((Δ·(1 − u_lo))² + z²·rest)` and `ĉ + √((Δ·(u_hi − 1))² + z²·rest)`, with `rest = max(SE² − 4·Δ²/ν̂, 0)`. A variant subtracting `2·Δ²/ν̂` was recorded beside it.

**Reading** (misses of 300, and the median width in degrees against the symmetric cosine interval's).

| cell | symmetric | split | width, symmetric → split |
|---|---|---|---|
| `n200` anchor | 0 | 0 | 19.2 → 15.8 |
| `n200` 22.5° | 32 | 0 | 29.0 → 27.1 |
| `n200` 45°, φ = 0 / 90 | 19 / 17 | 7 / 10 | 10.6 → 9.9 / 10.7 → 10.3 |
| `seaad` anchor | 0 | 0 | 35.4 → 26.8 |
| `seaad` 22.5° | 26 | 0 | 41.6 → 34.6 |
| `seaad` 45°, φ = 0 / 90 | 19 / 24 | 5 / 7 | 35.4 → 33.2 / 36.1 → 36.7 |
| `n200`, 7,968 features, anchor / 45° | 1 / 1 | 1 / 2 | 60.0 → 58.1 / 70.4 → 68.8 |

- **Coverage.** The split interval misses at most 10 of 300 in any cell. Its misses at the base width are still all on the wide side (29 of 29).
- **Width.** It is narrower in nine of ten cells, and one interval has zero width against 62.
- **ν̂.** Its median is 7.5–7.9 at 498 features (6.9–9.4 between the 10th and 90th percentiles) and 128 at 7,968.
- **The variant** subtracting `2·Δ²/ν̂` missed 0–9 and was 0.6–6.2° wider at the base width.
- **What this does not show.** The interval's form came from probe 3's diagnosis and was read on the same units, with one trace, the saturated model and equal dispersion. Nothing here reads it under a trace per group or per cell, with covariates, or on real noise.

## Approval (2026-12-03)

The user approved the proposal as written on 2026-12-03, after the three decisions the pull request (#124) put to the reviewer were explained to them:

- the split interval is the proposed interval for the angle, with the validation on fresh seeds as its first independent reading;
- the decision rule keeps its numbers: a resolution floor of 2, a usefulness bound of 1.5 times the real-spread width, and 100 resolved units to judge a reading;
- a failure on real noise demotes a trace to `simulation_only` and does not veto it.

Nothing is implemented. Rule version 1 can still be amended before any validation unit runs.

## Implementation (from 2026-12-09)

Worktree `/home/tomas/Documents/Repos/MOTCO-bcte`, branch `feat/corrected-estimates`, off `main` at `3289f8d`. The package version becomes 0.30.0.

### Choices the artifacts left open

- **The jackknife's cells are read from the model.** `estimate_corrected_difference` has no cell argument in design D1, but the stratified jackknife needs each sample's group × stage cell. A row belongs to the LS mean whose row it equals on the columns that differ between the LS-mean rows, which is its cell for a dummy-coded design with covariates held at one reference row. A row that equals none or several raises. An optional `cells=` (one label per row) overrides the reading, for a coding the rule cannot read. `motco analyze` does not pass it.
- **Statistics with no value.** A statistic whose corrected value is undefined in the sample, or in a delete-one sample (so that its standard error is undefined), is reported as unresolved with that reason. At the default floor this cannot happen to a statistic whose squared lengths are resolved, except by rounding.
- **The angle's `standard_error` is `None`.** Its interval is built on the cosine, whose corrected value and standard error are given beside it (`angle.cosine` in the mapping).
- **The record block** is `{"trace", "metric", "group_levels"}` followed by the estimator's own mapping. The trace strata are labelled with the group names, and for `cell` with `"<group> × <stage>"`.
- **The estimates are computed before the latent fit**, so an error of the estimator (a row of leverage 1, for example) stops the analysis before any fit.

### An observation on the pre-check's shape rule (not changed)

`gram_statistics` reads `shape` from each group's centred configuration after clipping its negative eigenvalues, and leaves `shape` without a value when no positive energy remains (`total <= 0.0`). A centred configuration always has one eigenvalue that is zero up to rounding. When every other eigenvalue of a corrected configuration is negative, the reading depends on the sign of that rounding-size eigenvalue: `None` when it is not positive, and a value computed from it otherwise. On 2,000 constructed negative semi-definite configurations the rule returned `None` in 1,051 and the value 1.414 (√2, no overlap) in 949.

- **Where it shows.** Only where a corrected configuration has no positive energy, which is the weak design: in the committed pre-check table `shape_available` is 66–78 of 100 at `seaad_weak` and 100 everywhere else. Some of those available shapes are therefore rounding readings.
- **Why it is kept.** Design D1 moves the estimator unchanged, and the validation must rebuild the committed table byte for byte. A relative threshold would change `shape_available` and the shape medians at `seaad_weak`, so the table could not be rebuilt.
- **What shields the estimates.** `estimate_corrected_difference` reports `shape` only when every squared stage step of both groups is resolved, and a configuration with resolved steps has positive energy.
- **What depends on it.** The byte-for-byte reproduction holds on one machine and one LAPACK build. On another, `shape_available` at `seaad_weak` may differ.

### The validation driver: what the artifacts left open

- **A family with no reading left.** Rule version 1 sets aside a reading with fewer than 100 resolved units, and does not say what a family means when every one of its readings is set aside. The driver reads such a family as `unread`, which does not hold: a trace cannot be `validated` on real noise where no interval was read. The settings record it (`decision.family_without_readings`). The local smoke (below) shows this is the likely case for `real_noise`, so the choice was put to the user before any validation unit ran.
- **A complete profile** has no missing and no duplicated unit. A failed unit is recorded with its error and listed in the accounting; it does not make the profile incomplete.
- **A miss** is a truth outside the interval by more than the pre-check's identity tolerances (1e-8 relative for the lengths, 1e-4° for the angle, 1e-6 for the shape), so that a population angle of 0° that rounding reads as 1e-6° does not miss an interval that ends at 0°.
- **The measurement criterion** is the pre-check's: beside the Wilcoxon test at 0.05 / 8, the median paired difference of the absolute errors must be below zero.
- **SEA-AD's label draws** are fresh: `plasmode_check.draw_labels` at this run's base seed 2044 with the stream name `paper`. ADNI's units are the anchor's own, through `adni_anchor_check.build_unit` on the anchor's committed base seed, attempts and design points.
- **Wide units.** `estimate_difference` decomposes a features × features matrix, which takes 16 s at 1,992 features and minutes at 7,968. Above the harness's column threshold (1,000) the identity check reads the LS means through `geometry_from_means`, the harness's own route for wide means.
- **Group dispersion designs** are named `n200_r<share>_s<scale>` and stage dispersion designs `<design>_<pattern>`, each with its own seeds. Width designs are named `<design>_w<width>` and keep the seeds of `<design>`.
- **Imports.** The stage patterns come from `candidate_simulation_check`. The group-dispersion and width designs are written in the driver (two generator keys and one), so `group_dispersion_check` and `feature_count_check` are not imported.

### Local smoke (task 4.1, 2026-12-09)

On the workstation (16 threads), BLAS pinned to one thread in the shell, MOTCO 0.30.0 from the worktree. Scratch directories outside the repository; nothing committed.

- **`simulation`, `--reps 1`, 8 workers:** 126 units (44 + 42 + 18 + 8 + 2 + 12), 0 failed, 11.6 s wall and 71 CPU-seconds. `merge` and `decide` ran; the verdict was `reproduction_failed` on the smoke's size alone (44 of 4,400 units).
- **`real_noise`, `--reps 2`, 5 workers, both exports read in place:** 10 units, 0 failed, 3.1 s wall. Every export file's sha256 equalled its parent's committed settings.
- **The package rebuilds the pre-check's unit records bit for bit** on 28 sampled units (23 of them at `seaad_weak`).

Median seconds per unit, with 8 workers running:

| family | units | seconds per unit | core-hours |
|---|---|---|---|
| `reproduction` | 4,400 | 0.35 | 0.43 |
| `equal` | 16,800 | 0.34 | 1.59 |
| `group_dispersion` | 9,000 | 0.40 | 1.00 |
| `stage_dispersion` | 4,000 | 0.39 | 0.43 |
| `covariates` | 1,000 | 0.43 | 0.12 |
| `width` | 6,000 | 2.2 (about 1 at width 4, 3 at width 16) | 3.67 |
| `real_noise`, SEA-AD | 500 | 0.33 | 0.05 |
| `real_noise`, ADNI | 2,000 | 0.16 / 0.15 / 0.20 / 1.1 at 80 / 200 / 500 / 1,501 | 0.22 |

- **Projection:** about 7.5 core-hours in all (7.2 simulated, 0.3 on real noise), against the proposal's estimate of 20–40. Records take about 6 KB per unit, 250 MB in all.
- **Workers for the full run:** 10 of the 16 threads, so about 45 minutes of wall time for `simulation` and under 5 for `real_noise`.
- **What the real-noise smoke showed.** In all 10 units, on both exports and at every ADNI design point including the full cohort of 1,501, no squared net displacement was resolved: the ratios to their standard errors ran from −0.8 to 1.0 against the floor of 2. The uncorrected angle between the two label-permuted halves read 58–89°. The stage signal of both exports is below the noise of the full feature space, so the estimator reports nothing there, and `real_noise` is likely to hold no reading with 100 resolved units.

### The user's decision on an unread family (2026-12-09)

Put to the user after the smoke and the trial of the reproduction block, before any validation unit ran: a family in which no reading has 100 resolved estimates **does not hold**. With real noise unread a trace reaches at most `simulation_only`, and the decision file records `unread`, distinct from `fails`. The alternatives were to let an unread family impose no constraint, or to stop before the runs.

### Trial of the reproduction block (2026-12-09)

In a scratch directory, before the runs: 4,400 units on 10 workers in 3 min 20 s (0.55 core-hours), 0 failed. The rebuilt `cell_table.csv` has the committed file's sha256 (`9ec58413…`).

### The runs (tasks 4.2 to 4.5, 2026-12-09)

On the workstation, 10 workers, BLAS pinned in the shell, from the worktree at `3289f8d` plus this change's working tree. Output directory `results/corrected-estimates-2026-12-09/`; the per-unit records stay under its `records/` directories, which git ignores.

- **4.2, reproduction** (13:57–14:01): 4,400 units, 0 failed, 0.53 core-hours. `reproduction.json` reports the committed `cell_table.csv` rebuilt byte for byte (sha256 `9ec58413…`), before any other family ran.
- **4.3, the other five families** (14:01–14:51): 36,800 units, 0 failed, 0 missing, 8.37 core-hours, 50 min 17 s of wall time. The accounting reports all 41,200 units complete.
- **4.4, real noise** (14:52–14:54): 2,500 units, 0.40 core-hours. Every export file's sha256 equalled its parent's committed settings. One unit failed: `adni_n80`, replicate 369, `ValueError`: a row has leverage 1 in the model, so the jackknife cannot delete it. That subsample holds one participant alone at a level of a categorical covariate. The accounting is complete (no missing, no duplicate).
- **4.5, decide:** `undercoverage`, with every trace labelled `undercoverage`. Reproduction and measurement hold. Coverage fails in `width` for every trace and in `covariates` for `pooled` and `group`; `real_noise` is unread (0 resolved estimates of 2,499 units). The readings are in the report, `docs/reports/corrected-estimates-2026-12-09.md`.
- **An amendment after the units ran.** A failure message of the real-noise profile named a row position of the failing unit's sample. The driver now records it masked, and both profiles were merged again: every table and the decision regenerated byte for byte, and `real_noise/accounting.json` changed in that one message.
- **Cost against the plan.** 9.3 core-hours against the proposal's 20–40 and the smoke's projection of 7.5.

### What the run found that the plan did not expect

- **Real noise holds no resolved estimate.** The plan expected coverage readings on both exports. At their designs the stage signal is below the full-space noise, so the family is unread and no trace can be validated, whatever the simulated families read.
- **The `angle`'s interval fails between the two widths it was designed on.** Probe 4 read it at the reference width and at 16 times the features. The validation added 4 times the features, where the noise has about 32 effective dimensions, and there it misses planted feature reweightings in 7.8–9.1 % of the units, on one side.
- **Covariates cost resolution and coverage at 80 samples.** The `angle` is resolved in 207–209 of 500 units and misses in 20 of 209 under one trace. The `cell` trace holds there at its bound (16 of 200).

### The second run (2026-12-09, 15:07–16:02), which the committed aggregates are

The section above describes the first run. After it, the fast test suite failed in two guards of earlier validations, each of which scans every committed `settings.json`:

- `tests/test_candidate_simulation_check.py::test_new_names_and_datasets_are_fresh`: no other run may carry the candidate comparison's design names. The first run's stage-dispersion designs `n200_last_narrow_strong` and `n200_last_wide_strong` had those names for different designs (two blocks at base seed 2044, against three blocks at 2043), so no seed collided, but the names did.
- `tests/test_within_stage_permutation_check.py::test_no_committed_run_reads_a_fresh_label_draw`: any settings block naming the label stream `paper` must give a replicate count within the plasmode's. The first run drew SEA-AD's labels at base seed 2044 under the stream name `paper`.

Both names enter the seeds, so renaming them changes the units. The driver now names stage-dispersion designs `<design>_stage_<pattern>` and SEA-AD's stream `corrected_estimates`, its tests check both guards on its own settings, and **every unit was run again in a fresh directory** (the first run's was moved out of the repository and is not committed).

- **Unchanged families regenerate row for row.** `reproduction`, `equal`, `group_dispersion`, `covariates`, `width` and ADNI's units keep their seeds. Their rows of the estimate tables (1,368 and 72) and of the trace comparisons (228 and 12), the measurement table and the rebuilt pre-check table are identical in the two runs.
- **What is fresh:** the 4,000 stage-dispersion units and SEA-AD's 500 label draws. First run: `stage_dispersion` held for every trace (24 readings, none above the bound, at most 23 misses of 500), and SEA-AD had no resolved estimate. Second run: the same statuses (at most 22 misses of 500; no resolved estimate).
- **Verdict and labels are the same:** `undercoverage`, every trace `undercoverage`.
- **Accounting:** 41,200 simulated units, 0 failed; 2,500 on real noise, the same one failed (`adni_n80`, replicate 369). 9.22 core-hours, 56 minutes on 10 workers. Settings hashes `a5db9a11…` (`simulation`) and `99775a3a…` (`real_noise`).
- **The rule was not touched** between the runs, and nothing in the renamed parts could have moved the verdict: the readings that fail are in `width` and `covariates`, whose units are the same in both runs.

**Lesson for a later driver:** before any unit runs, run the fast test suite with a settings file of the new driver in place under `results/`. Two earlier validations guard their names against every committed settings file, and a design name or stream name enters the seeds.
