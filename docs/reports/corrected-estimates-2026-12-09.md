# Bias-corrected trajectory estimates — validation report (2026-12-09)

**Change:** `bias-corrected-trajectory-estimates` (MOTCO 0.30.0: `motco.stats.corrected` and
`motco analyze --corrected-estimates`; roadmap open item 3). **Reads:** `results/corrected-estimates-2026-12-09/`
(`corrected_estimates_decision.json`; per profile `settings.json`, `accounting.json`, `estimate_table.csv` and
`trace_comparison.csv`; for `simulation` also `measurement_table.csv` and `reproduction.json`; `resolved_share.csv`,
`uncorrected_error.csv`, `covariates_unadjusted.csv`, `real_noise_readings.csv`; `PROVENANCE.txt`). **Parents:** the
estimator's pre-check (`results/bias-corrected-trajectory-precheck-2026-12-03/`, its cell table), the
[latent-space comparison](latent-space-comparison-2026-11-04.md) (its designs and cells), the
[covariate validation](covariate-type-i-2026-10-16.md) (its covariates and injection), the
[plasmode demonstration](plasmode-2026-11-02.md) and the [ADNI anchor](adni-real-noise-anchor-2026-11-17.md) (the
exports' file hashes and ADNI's units), bound by sha256. **Concept page:**
[measurement visibility](../measurement-visibility.md#measuring-in-the-full-feature-space).

The trajectory statistics are measured in a fitted span, which holds a group difference only through its component
inside it. In the full standardized feature space the whole difference is there, but the sample statistics read the
noise of every feature as geometry. The estimator removes that noise in closed form: the statistics are read from the
Gram matrix of the LS means minus its expected excess, each with an interval, or reported as unresolved. This run
reads those estimates and intervals against known truths: on simulated data at equal and unequal dispersion, with
covariates and at 4 and 16 times the features, and on the null of two real exports. Nothing is permuted, and the
decision was fixed before any unit ran.

**In one paragraph.** **The verdict is `undercoverage`.** The corrected estimates measure, and the intervals of the
path lengths and of `shape` cover in every family. The `angle`'s interval misses a planted feature reweighting too often at 4
times the features and with covariates in the model, so no trace is validated and the estimates stay available
without an interval claim.

- **The estimator measures on fresh units.** On the eight cells with a planted 45° feature reweighting the corrected `angle` is
  0.9° narrow in the median at 200 samples and 2.1–2.4° narrow on the SEA-AD table, where the uncorrected one is
  3.2–3.4° and 7.6–7.8° wide. With no group difference the uncorrected `angle` reads 19.9° and 31.3° in the median, and the
  corrected one 0°.
- **The `angle`'s interval is what fails.** At 4 times the features it misses the planted reweighting in 39 and 44 of
  500 units at 200 samples and in 33 of 404 and 38 of 418 on the SEA-AD table (7.8–9.1 %, against a level of 5 %).
  With three covariate columns on the SEA-AD table it misses in 20 of 209 (9.6 %). Every reading above its bound is
  an `angle` on a planted feature reweighting.
- **The misses are on one side.** In 169 of those 174 misses the true angle is wider than the interval. They sit
  where the noise has about 32 effective dimensions. At the reference width (about 8) and at 16 times the features
  (about 128) the same interval misses in 1.2–3.4 % and 3.0 % of the units.
- **The lengths and `shape` cover everywhere they are judged.** The signed path-length difference misses in at most
  3.5 % of the units and `shape` in at most 6.3 %, and no reading of either is above its bound.
- **A trace per group repairs the lengths under unequal group dispersion.** With one trace the signed difference
  misses in 36 to 445 of about 500 units where the second group's noise SD is doubled. With a trace per group or per
  cell it misses in at most 15.
- **Real noise is unread.** In 2,499 units on SEA-AD's and ADNI's exports, at every design point up to 1,501
  participants, no statistic was resolved under any trace. The stage signal of both exports is below the noise of
  the full feature space, so the estimator reports nothing there and no interval was read.
- **The intervals are not wide for what they cover.** At 200 samples the `angle`'s interval is 0.98 to 1.03 times as
  wide as one built from the real spread.
- **The gates passed.** The package rebuilt the pre-check's committed table byte for byte, and every unit of both
  profiles is recorded (41,200 simulated, none failed; 2,500 on real noise, one failed).

## 1. Configuration and provenance

- **The unit** is one dataset, standardized with pooled per-feature scalers on methylation (M-values) and expression,
  on which `estimate_corrected_difference` runs once per noise trace with the unit's full model: `pooled` (one trace
  for every sample), `group` (one per group) and `cell` (one per group × stage cell). The truth is the statistics of
  the population stage means through the unit's own scalers. The uncorrected statistics of every unit agreed with
  `estimate_difference` within the pre-check's identity tolerances.
- **Profile `simulation`**, 41,200 units in six families:
    - `reproduction`: the pre-check's 4,400 units at their own seeds.
    - `equal`: the latent-space comparison's three designs and fourteen cells at base seed 2044. `n200` (200 samples,
      equal groups) and `seaad` (the SEA-AD table of 80, cells 11/10/28 and 9/10/12) at 500 replicates, `seaad_weak`
      (the same table at a stage effect of 0.11) at 200 (16,800 units).
    - `group_dispersion`: `n200` with the second group's noise SD scaled by 1.5 and 2, at first-group shares of 0.5,
      0.8 and 0.2, on the anchor, the 5 % stage-effect scaling and the 45° feature reweighting within the stage program (9,000 units).
    - `stage_dispersion`: `n200` and `seaad` under the candidate comparison's two strong stage patterns (stage SD
      multipliers 1.120 / 1.278 / 0.802 and 0.805 / 0.921 / 1.137), on the anchor and the 45° feature reweighting within the stage program (4,000).
    - `covariates`: the SEA-AD table with the covariate validation's numeric and three-level categorical covariates
      and their injection at its committed strengths, on the anchor and the 45° feature reweighting within the stage program. Each unit is read
      with the three covariate columns in the model, which is judged, and without them, which is recorded (1,000).
    - `width`: `n200` and `seaad` with 3 and 15 null copies of the reference features (1,992 and 7,968 features), on
      the anchor and the 45° feature reweightings at φ = 0 (within the stage program) and φ = 90 (onto stage-constant
      features). A design keeps its seeds, so a unit's reference features are
      those of its `equal` unit (6,000).
- **Profile `real_noise`**, 2,500 units on two exports read in place under their parents' contracts, with the group
  labels permuted within stage so that the signed difference, `angle` and `shape` are truly zero:
    - SEA-AD's astrocyte `cohort_30` export (80 donors, 10,000 features, six covariates), 500 label draws.
    - ADNI's metabolomics export (1,501 participants, 298 features, five covariates), on the ADNI anchor's own units
      at 80, 200 and 500 participants and the full cohort, 500 each.
- **Rule version 1.** One point the written rule left open was settled by the user after the smoke and before any
  validation unit ran: a family in which no reading has 100 resolved estimates is `unread` and does not hold.
- **Cost.** 9.2 core-hours on the workstation (8.8 simulated, 0.4 on real noise), 56 minutes on 10 workers. The
  proposal estimated 20–40.
- **The run was made twice, and this report reads the second.** After the first run two guards of earlier
  validations failed: they scan every committed settings file, one for the candidate comparison's design names
  and one for the plasmode's label stream. Two stage-dispersion designs had the candidate comparison's names for
  different designs, and SEA-AD's label draws used the stream name `paper` at another base seed. Both names enter
  the seeds, so they were changed and every unit was run again in a fresh directory.
    - **What did not change.** The other four simulated families, the reproduction block and ADNI's units keep
      their seeds: their 1,368 and 72 rows of the estimate tables, the measurement table and the rebuilt pre-check
      table are identical in both runs, row for row.
    - **What did.** The 4,000 stage-dispersion units and SEA-AD's 500 label draws are fresh. In the first run the
      stage-dispersion family also held for every trace with no reading above its bound (at most 23 misses of
      500), and SEA-AD also had no resolved estimate in 500 units. The verdict and every label are the same.
- **Provenance:** `PROVENANCE.txt`. The units ran from `main` at `3289f8d` plus this change's working tree.

## 2. The gates

- **Reproduction holds.** The 4,400 units of the pre-check, rerun through the package's `ls_mean_gram` and
  `gram_statistics`, rebuild its committed `cell_table.csv` byte for byte (132 rows, sha256 `9ec58413…`). The rebuild
  holds on this machine and BLAS build: the pre-check's `shape` reading at a configuration with no positive energy
  depends on rounding, which shows only at `seaad_weak` (see §9).
- **Both profiles are complete.** `simulation`: 41,200 units recorded, none failed, missing or duplicated.
  `real_noise`: 2,500 recorded, one failed. That unit (`adni_n80`, replicate 369) holds a participant who is alone
  at a level of a categorical covariate, so the model fits that row exactly and the delete-one jackknife cannot
  delete it.

## 3. Measurement

The pre-check's rule on fresh units, for the `pooled` angle on the eight cells with a planted 45° feature reweighting
(500 units each, level 0.05 / 8). Errors are in degrees against the unit's population angle.

| design | φ | resolved | corrected, median error | uncorrected, median error | paired \|error\| difference, median | Wilcoxon p |
|---|---|---|---|---|---|---|
| `n200` | 0 | 500 | −0.86 | +3.35 | −2.41 | 1.9e-60 |
| `n200` | 30 | 500 | −0.92 | +3.23 | −2.28 | 7.5e-58 |
| `n200` | 60 | 500 | −0.96 | +3.21 | −2.24 | 5.7e-55 |
| `n200` | 90 | 500 | −0.96 | +3.25 | −2.27 | 3.4e-53 |
| `seaad` | 0 | 500 | −2.11 | +7.74 | −5.01 | 5.5e-55 |
| `seaad` | 30 | 500 | −2.11 | +7.63 | −4.91 | 3.6e-54 |
| `seaad` | 60 | 500 | −2.30 | +7.62 | −4.82 | 1.0e-52 |
| `seaad` | 90 | 500 | −2.45 | +7.79 | −4.97 | 6.3e-51 |

- **All eight cells measure.** Every unit is resolved, every median error is within the 4.5° margin, and the
  corrected angle is closer than the uncorrected one in every cell.
- **A reweighting onto stage-constant features reads like one within the stage program.** The corrected error at φ = 90 is within 0.4° of the one at
  φ = 0 on both designs.
- **With no group difference** the uncorrected angle's median is 19.9° at `n200` and 31.3° on the SEA-AD table. The corrected
  angle's median is 0° on both.

## 4. Coverage by trace and family

A resolved estimate misses when its interval excludes the truth. For each trace and family the miss counts of the
signed path-length difference, `angle` and `shape` over the family's cells are judged at a nominal 0.05 by the
count-plus-ceiling rule. A reading with fewer than 100 resolved units is set aside. The entries give the readings
judged, those above their bound against the number allowed, and those above the ceiling.

| family | `pooled` | `group` | `cell` |
|---|---|---|---|
| `equal` | holds: 84 judged, 0 of 5, 0 | holds: 84, 0 of 5, 0 | holds: 84, 0 of 5, 0 |
| `group_dispersion` | not judged (fails: 54, 14 of 4, 11) | holds: 54, 0 of 4, 0 | holds: 54, 0 of 4, 0 |
| `stage_dispersion` | not judged (holds) | not judged (holds) | holds: 24, 0 of 2, 0 |
| `covariates` | **fails**: 6, 1 of 1, 1 | **fails**: 6, 1 of 1, 1 | holds: 6, 0 of 1, 0 |
| `width` | **fails**: 27, 4 of 2, 2 | **fails**: 27, 4 of 2, 1 | **fails**: 27, 4 of 2, 2 |
| `real_noise` | unread: 0 judged, 15 set aside | unread | unread |
| **label** | `undercoverage` | `undercoverage` | `undercoverage` |

- **Set aside:** the 42 readings of `seaad_weak` in `equal`, the 9 of `seaad` at 16 times the features in `width`,
  and all 15 of `real_noise`, in each case because fewer than 100 units were resolved (§7).
- **The `cell` trace's hold in `covariates` is at its bound.** Its reweighting `angle` misses in 16 of 200 units, and 16
  is the largest count the bound allows at 200.

## 5. The readings above their bound

Every one is the `angle`'s interval on a planted 45° feature reweighting.

| family | design | φ | `pooled` | `group` | `cell` |
|---|---|---|---|---|---|
| `width` | `n200`, 4× | 0 | 39 / 500 (7.8 %) | 39 / 500 | 41 / 500 |
| `width` | `n200`, 4× | 90 | 44 / 500 (8.8 %) | 44 / 500 | 43 / 500 |
| `width` | `seaad`, 4× | 0 | 33 / 404 (8.2 %) | 28 / 380 | 29 / 370 |
| `width` | `seaad`, 4× | 90 | 38 / 418 (9.1 %) | 33 / 395 | 28 / 379 |
| `covariates` | `seaad` | 0 | 20 / 209 (9.6 %) | 22 / 208 | 16 / 200 (at its bound) |

For comparison, the same reading elsewhere under the `pooled` trace:

| design | features | noise effective df, median | reweighting at φ = 0 | reweighting at φ = 90 | anchor |
|---|---|---|---|---|---|
| `n200` | 498 | 7.6 | 9 / 500 (1.8 %) | 17 / 500 (3.4 %) | 1 / 500 |
| `n200` | 1,992 | 31.7 | 39 / 500 (7.8 %) | 44 / 500 (8.8 %) | 2 / 500 |
| `n200` | 7,968 | 128 | 15 / 499 (3.0 %) | 15 / 499 (3.0 %) | 5 / 499 |
| `seaad` | 498 | 7.7 | 10 / 500 (2.0 %) | 6 / 500 (1.2 %) | 2 / 500 |
| `seaad` | 1,992 | 32.6 | 33 / 404 (8.2 %) | 38 / 418 (9.1 %) | 2 / 405 |

- **The misses are one-sided.** Under the `pooled` trace the truth is wider than the interval in 38 of 39 and 43 of
  44 misses at `n200`, in 31 of 33 and 37 of 38 on the SEA-AD table, and in all 20 with covariates. The corrected
  angle is 1.7° narrow in the median at `n200` with 4 times the features and 5.7–6.4° narrow on the SEA-AD table.
- **The null is covered at every width.** With no group difference the interval misses 0° in at most 5 of 499 units.
- **Why 4 times the features, as far as this run shows.** The interval reads the part of the cosine's error that the
  correction accounts for as a chi-square on the noise's effective degrees of freedom. It was designed on units with
  about 8 and about 128, and the misses appear between the two, at about 32. With covariates the effective degrees of
  freedom stay near 8 and the corrected angle is 5.0° narrow in the median, so that reading has another cause that
  this run does not isolate.

## 6. The lengths and `shape`

- **No reading of the signed path-length difference or of `shape` is above its bound** in any family a trace is
  judged in.
- **Signed difference.** Its worst reading is 3 of 374 (0.8 %) under `pooled`, and 11 of 321 and 11 of 313 (3.4 % and
  3.5 %) under `group` and `cell`, the last two at a first-group share of 0.8 with the second group's SD doubled.
  Elsewhere it misses in at most 15 of 500. The interval is conservative: at `n200` it misses in at most 1 of 500.
- **`shape`.** Its worst reading is the covariate family's anchor: 26 of 464 (5.6 %) under `pooled`, 29 of 463
  (6.3 %) under `group` and 26 of 457 (5.7 %) under `cell`, each within its bound. The corrected `shape` stays above a
  true 0 (median error +0.02 at `n200`, +0.05 on the SEA-AD table), and its interval's lower bound stops at 0.

## 7. Resolution

A statistic is reported only where the corrected squared lengths it is built from are at least twice their jackknife
standard error. Resolved units of those run, under the `pooled` trace:

| design | units | `angle` | lengths and `shape` |
|---|---|---|---|
| `n200` | 500 per cell | 500 | 500 |
| `seaad` | 500 | 479–500 | 500 |
| `seaad_weak` | 200 | 0 | 0 |
| `n200`, group dispersion, share 0.8, scale 2 | 500 | 493–499 | 486–493 |
| `seaad` with covariates in the model | 500 | 207–209 | 464–465 |
| `n200`, 4× and 16× features | 500 | 500 and 499 | 500 and 497–499 |
| `seaad`, 4× features | 500 | 404–418 | 374–403 |
| `seaad`, 16× features | 500 | 15–18 | 0 |
| SEA-AD export | 500 | 0 | 0 |
| ADNI export, 80 / 200 / 500 / 1,501 participants | 499 / 500 / 500 / 500 | 0 | 0 |

- **At a weak stage signal nothing is resolved.** `seaad_weak` has no resolved estimate in 2,800 units, which is the
  pre-check's reading that the full space measures nothing there, now stated by the estimator itself.
- **Covariates cost resolution at 80 samples.** With three covariate columns in the model the `angle` is resolved in
  207–209 of 500 units, against 479–500 without covariates on the same table.
- **A trace per group or per cell costs resolution where a group is small and wide.** At a share of 0.8 with the
  second group's SD doubled, the lengths are resolved in 321–381 of 500 units under `group` and 309–363 under `cell`,
  against 486–493 under `pooled`.

## 8. The three traces side by side

On the units where all three traces resolve the statistic (`trace_comparison.csv`).

- **At equal dispersion the traces agree.** The signed difference's median interval width is 3.85 / 3.91 / 3.90
  (`pooled` / `group` / `cell`) at `n200` and 11.2 / 11.6 / 12.0 on the SEA-AD table. The `angle`'s is 10.2 / 10.2 /
  10.2° and 33.3 / 32.7 / 33.0° on the planted reweighting. More traces cost up to 8 % of width on the small table.
- **Under unequal group dispersion one trace is the wrong correction.** With the second group's SD at 1.5 and 2 and
  equal group sizes, the `pooled` signed difference is off by −1.19 and −1.98 in the mean (population 0 or 0.04) and
  misses in 12–13 and 73–83 of 500 units. Where the wider group is the larger (share 0.2) it misses in 271–273 and
  443–445 of 500, and its `angle` misses the reweighting in 61 and 207. Under `group` and `cell` the signed difference
  is off by at most 0.17 at equal sizes and misses in at most 15 of 500, and the `angle` in at most 10.
- **Under unequal stage dispersion every trace holds**, and the `cell` trace removes most of a bias the others
  keep: at `n200` with the last stage narrow, the reweighting's `angle` is 1.16° narrow in the mean under `pooled` and
  `group` and 0.19° under `cell`, with 21, 22 and 16 misses of 500.

## 9. Recorded readings

- **Without the covariates in the model** (the covariate family's second reading, not judged) the estimates are
  confounded, as the covariate validation found for the tests. `shape` misses a true 0 in 163 of 500 units and the
  reweighting's `shape` in 126; the anchor's `angle` reads 19.9° in the median where the truth is 0°; the signed
  difference is off by −1.8.
- **The uncorrected statistics.** With no group difference the uncorrected `angle`'s median is 19.9° at `n200`, 42.0° and
  66.9° at 4 and 16 times its features, 31.3° on the SEA-AD table and 57.6° at 4 times its features
  (`uncorrected_error.csv`).
- **The pre-check's `shape` rule depends on rounding where a configuration has no positive energy.** A centred
  configuration has one eigenvalue that is zero up to rounding. When every other eigenvalue of a corrected
  configuration is negative, `gram_statistics` returns no `shape` or a value computed from that rounding, by its
  sign. This shows at `seaad_weak` alone, where the pre-check's committed table counts 66–78 available shapes of 100.
  The estimator is the pre-check's, moved unchanged, so the rule is kept and the table is rebuilt. No reported
  statistic depends on it: `shape` is reported only where every squared stage step is resolved.

## 10. Real noise

- **Nothing was resolved.** Of 500 SEA-AD units and 1,999 ADNI units, none has a resolved net displacement or stage
  step under any trace, so no corrected value and no interval was reported, and the family is `unread`.
- **Why.** Under labels permuted within stage the two groups share one stage program, so the true angle between
  them is 0°. The uncorrected angle reads 78.1° in the median on SEA-AD and 86.0°, 84.3°, 81.0° and 71.4° on ADNI at
  80, 200, 500 and 1,501 participants. The net displacements of both exports are dominated by noise in the full
  feature space, even at the full ADNI cohort.
- **What this says and does not say.** The estimator behaves as designed where it has nothing to measure: it reports
  no value. It does not say that the intervals cover on real noise: no interval was read. It is consistent with the
  ADNI latent plasmode's diagnosis that the cohort's stage program is information-limited.

## 11. Limits

- **Real noise was read at the null only**, on two exports that are convenience data, and nothing was resolved
  there. Coverage of any estimate on real noise, zero or not, is unread.
- **The simulated noise is Gaussian**, with one covariance shape for every cell, scaled by group or by stage in the
  dispersion families. The added features of the `width` family are independent null copies with no signal.
- **The truth is conditional on the unit's scalers**, as the harness's population checkpoint is.
- **The split interval was designed on units from two of the widths read here** (the reference and 16 times its
  features), with one trace and no covariates. The width between them and the covariate family are where it fails.
- **The cause of the covariate family's misses is not isolated.** It has 80 samples, nine model columns and about 200
  resolved units per cell.
- **One machine.** The byte-for-byte rebuild of the pre-check's table holds on this workstation's BLAS build (§9).

## 12. What follows

- **The verdict's consequence.** The estimates stay available in `motco.stats.corrected` and through
  `motco analyze --corrected-estimates`, without an interval claim. No trace is one a case study may report
  intervals under. The repair of the `angle`'s interval is its own change, not proposed here.
- **What a repair would have to read.** The interval at intermediate effective degrees of freedom (4 times the
  reference features) and with covariates in the model at 80 samples, on fresh seeds. The misses are one-sided, with
  the truth wider than the interval.
- **What is established and stays.** The corrected `angle` measures a feature reweighting, within the stage program or onto stage-constant features,
  where the uncorrected one reads noise. The intervals of the signed path-length difference and of `shape` covered in
  every family they were judged in, and a trace per group or per cell is needed where the groups' noise dispersion
  differs.
- **Roadmap.** Open item 3 stays open with this verdict. Open item 5 still reads its payoff against this
  estimator's point estimate, and open item 17's per-group trace is read here for the lengths' intervals in the full
  space, not for a test.
- **Real data.** Neither export gives the estimator anything to report at its design. A case study on them would
  record the block as unresolved.
