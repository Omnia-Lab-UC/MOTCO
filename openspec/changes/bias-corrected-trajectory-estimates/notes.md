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
