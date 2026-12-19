# Glossary

The terms, symbols and verdict labels used in the [roadmap](roadmap.md), the
[measurement visibility](measurement-visibility.md) page and the dated reports. A verdict label
is the outcome a run's decision rule returned, written in code font; the rule was fixed before
the run, and the report states it in full.

## The measurement

| Term | Meaning |
|---|---|
| production measurement | One PLS-DA fitted to the stage label on both groups pooled, its rank chosen by double cross-validation with a floor of 2, and `delta`, `angle` and `shape` measured on the group × stage means of its scores. Its arm name in comparisons is `pls_cv`. |
| `delta`, `angle`, `shape` | The three trajectory statistics: the difference in path length, the angle between the groups' directions, and the Procrustes distance between their shapes. |
| omnibus | The trajectory test read as one test: the smallest of the three p-values at 0.05 / 3. |
| stage program | How the pooled stage means move across the stages: the stage-associated pattern both groups share. |
| fitted span, stage span | The subspace of the features spanned by the fitted PLS rotations. The measurement sees a group difference only through its component inside it. |
| capture | The share of a difference's energy (squared norm) inside the fitted span. `group_difference` is the capture of the population group difference, `pooled_stage` that of the stage program. |
| net displacement | The orientation estimator `motco analyze` uses: the unit vector from the first to the last stage mean. |
| RRPP | Residual randomization in a permutation procedure: the reduced model's residuals are permuted and the statistics re-estimated in every draw. |

## Designs and plants

| Term | Meaning |
|---|---|
| unit | One dataset analysed once. "500 × 999" is 500 units per cell at 999 permutations each. |
| paper grade, pilot grade | 500 × 999 per cell, against 100 × 199. |
| cell | One design with one plant at one effect size. |
| anchor | A design's cell with no group difference. Its rejection rate is the size reading. |
| control | An anchor, or a `translation` cell (a constant offset, which the statistics do not test). |
| plant | A known group difference added to one group, named by what it changes in that group's features ([Plants](#plants)). |
| feature-set surgery | The generator's default construction: the plant edits which features change at each stage. |
| stage-span construction | The opt-in construction that plants the difference inside the span of the stage configuration, where the measurement looks. |
| in span, out of span | Whether a plant's direction lies inside the stage span or orthogonal to it. A feature reweighting within the stage program is in span; one onto stage-constant features is out of span. |
| target statistic, target cell | The statistic a plant is intended to move (`delta` for a stage-effect scaling, `angle` for a feature reweighting or relocation, `shape` for a single-stage shift or relocation), and a cell read on it. |
| off-target | A rejection by a statistic the plant was not intended to move. Off-target rates measure specificity. |
| plasmode | Real data with the group labels permuted within stage, so the null is true, with or without a plant added. |
| in sample, held out | A plasmode plant built from the analysed sample's own stage configuration, or from participants outside it. |
| SEA-AD table | The astrocyte case study's cell sizes, 11 / 10 / 28 and 9 / 10 / 12 samples per stage. |
| weak design | The SEA-AD table at a stage effect calibrated to SEA-AD's held-out stage AUROC. |
| the band | Designs at a stage effect near 0.05, calibrated to the case studies' held-out AUROC of about 0.6. |
| width | The number of features as a multiple of the generator's 658, reached by appending null copies. |
| convenience data | The two real exports read so far (SEA-AD RNA and ATAC, ADNI metabolomics), which are not the multi-omic blocks MOTCO was designed for. |

## Plants

A plant is named by what it changes in the second group's features, never by its geometry. The
mode names in code font are the `trajectory_mode` values of the generator and stay as they are.
The dated reports written before 2026-12-09 use the earlier names in the last column.

| Term | Mode and construction | What changes in the second group's features | Earlier name |
|---|---|---|---|
| stage-effect scaling | `magnitude`, both constructions | Every feature's change across the stages is 1 + e times the first group's. | stretch |
| methylation stage-effect scaling | `magnitude` with `magnitude_kind="all"` | The same, in the methylation block only. | stretch |
| endpoint scaling | `magnitude` with `magnitude_kind="extremes"` | The methylation effects of the first and last stages only are scaled. | |
| feature relocation | `orientation`, surgery | A fraction e of the stage-changing CpGs is swapped for other CpGs, the same swap at every stage. | rotation |
| feature reweighting within the stage program | `orientation`, stage span | The stage profiles are unchanged; the first-to-last trend is carried by another weighting of the features that already change with stage, turned by 90°·e. | in-span rotation |
| feature reweighting onto stage-constant features | `orientation`, stage span with `span_alignment` above 0 | Part of the trend moves onto features that do not change with stage under the null. | out-of-span rotation |
| single-stage relocation | `shape` with `shape_kind="relocate"`, surgery | The swap of CpGs is made at one interior stage only. | bend |
| single-stage scaling | `shape` with `shape_kind="magnitude"`, surgery | The methylation effect of one interior stage is scaled. | bend |
| single-stage shift | `shape`, stage span | The means of one interior stage move by e mean steps, and the total change across the stages is restored to the first group's. | bend |
| constant offset | `translation`, both constructions | Surgery: extra CpGs differ at every stage. Stage span: every stage shifts by the same amount along the first-to-last trend. | translation |

On a plasmode the same edits are made to the cohort's own stage configuration, and the
out-of-span plant is a reweighting toward a direction orthogonal to the sample's stage span.

## Symbols

| Symbol | Meaning |
|---|---|
| δ | The generator's stage effect. 2.0 is the core value, where the held-out stage AUROC is 1. |
| e | The effect size of a plant: a stage-effect scaling multiplies the stage effects by 1 + e, a feature relocation moves a fraction e of the stage-changing CpGs, a feature reweighting turns the first-to-last trend by 90°·e (so e = 0.5 is the 45° reweighting), a single-stage shift moves a stage by e mean steps. |
| φ | The alignment of a feature reweighting: at 0° it stays within the stage program, at 90° it goes onto stage-constant features, orthogonal to the stage span. |
| s | The multiplier on the second group's noise SD (`group_dispersion_scale`). |
| n, K | The number of samples and of stages. |
| share | The first group's share of the samples. |
| A | The fit rank, the number of PLS components. |

## Decision rules

| Term | Meaning |
|---|---|
| size | The rejection rate under the null, to be compared with 0.05. |
| bound | The per-cell limit on a rejection rate under the null: 0.0695 at 500 units and 0.0936 at 100. |
| ceiling | The stricter limit, corrected for the number of readings in a family, that no reading may pass. |
| family | The readings judged together. A family holds when at most an allowed number of readings are above the bound and none is above the ceiling. |
| protected power | The cells where production detects the plant. A candidate must not lose power there. |
| gain | A cell where a candidate rejects more often than production by the run's paired test. |
| leads | In a comparison with the per-feature test: one side rejects more often by a paired exact test with a 0.10 margin. A cell where neither leads is unresolved. |
| `scan`, `fdr`, `total` | The three readings of the per-feature interaction test: its maximum under max-T permutation, any Benjamini–Hochberg discovery at 0.05, and its sum. |
| resolved | Of a bias-corrected statistic: the corrected squared lengths it is built from are at least twice their jackknife standard error. An unresolved statistic has no corrected value and no interval. |
| trace | The noise term the bias-corrected estimates subtract: one for every sample (`pooled`), one per group (`group`) or one per group × stage cell (`cell`). |
| recorded, not judged | Measured and reported, but outside the decision the run fixed in advance. |
| item N, open item N | A finished change in the [history](history.md#done), and an entry of the roadmap's [Open list](roadmap.md#open). |

## Arms and spaces

| Name | Meaning |
|---|---|
| `pls_cv` | The production measurement. |
| `concat` | The standardized, concatenated features with no projection. A baseline and ceiling reference. |
| `pca_matched`, `pca_fixed` | Label-free PCA at the production rank, or at a fixed rank. |
| `pls_residual_pca` | The production scores plus stage-residual principal components orthogonal to the span. |
| `pls_within_group` | Stage PLS fitted per group and merged into one basis. Invalid without a refit per permutation. |
| `weighted` | Production with `equal_variance` block weighting. |
| `sparse_block` | Sparse stage-PLS with one feature budget per block. |
| `predictive`, `predictive_orthonormal`, `predictive_fitted` | Three coordinate systems on the K − 1 stage-predictive directions of the production fit. |
| `core`, `weak_stage`, `four_stages`, `unbalanced`, `adni_design` | The design families of the simulation-only candidate comparison (item 28). |

## Verdict labels

Each label is listed with the item that returned it; the roadmap's
[Done table](roadmap.md#done) links every item to its report.

### Adopted or validated

| Label | Item | Meaning |
|---|---|---|
| `covariates_validated` | 2 | Covariates in the trajectory model hold size. |
| `adopt_stage` | 3 | Of the two latent adjustments, only `stage` conditioning holds size. |
| `adopt_floor` | 4 | The rank floor of 2 holds size and defines `angle` and `shape`. |
| `adopt_df` | 8 | The `df` residual correction holds size where the uncorrected null was liberal. |
| `adopt_net_displacement` | before item 1 | Net displacement replaces PC1 as the default orientation estimator. |
| `adjusted_attribution_validated` | 11 | Attribution from covariate-adjusted means removes an injected confounder. |
| `sensitivity_established` | 13 (a) | Given a difference inside the span, the tests detect it. |
| `split_validated` | 16 | The split interaction test holds size and detects a reweighting onto stage-constant features. |
| `scan_validated`, `by_block_validated` | 16 | The per-feature interaction scan, joint and by block, holds size and familywise control. |
| `keep_cv` | Phase 5 | The cross-validated rank rule stays. |

### A candidate measured against production

| Label | Item | Meaning |
|---|---|---|
| `keep_production` | 17, 18 | No candidate replaces the production measurement. |
| `no_gain` | 17, 28 | The candidate holds size, power and specificity and gains nothing. |
| `size_excess` | 17, 18, 28 | The candidate rejects too often under the null. |
| `specificity_excess` | 20, 28 | The candidate adds off-target rejections beyond the rule. |
| `power_loss` | 15, 22 | The candidate loses protected power. |
| `candidate_fails` | 3 | The latent adjustment does not beat the unadjusted basis on power. |
| `document_tradeoff` | 14 | No space sees a reweighting onto stage-constant features without losing what production sees. |
| `scoped_candidates`, `scoped_candidate` | 28 | No arm qualifies in every design family; an arm that qualifies in some. |
| `candidate_restores`, `restores_leads` | 31 | At 16 times the features, a candidate leads the per-feature test on cells where production no longer does. |

### Production against the per-feature test

| Label | Item | Meaning |
|---|---|---|
| `complementary` | 24 | Each analysis holds size and leads somewhere. |
| `baseline_leads` | 30, 31 | The per-feature test leads and production (or the arm) leads on no cell. |
| `names_kind` | 24, 25 | Production's off-target rates hold on the cells it detects, so the rejecting statistic names the kind of difference. |
| `detects_only` | 24, 25 | Production detects, but the rejecting statistic is not a reliable name for the kind. |
| `no_detected_cell` | 30 | Production detects no signal cell at 0.80. |
| `mixed` | 25 | A weaker stage effect at the same δ√n costs some plants and gains others. |
| `weak_stage_costs` | 25 | The outcome that would have reopened a stricter rank rule; not returned. |

### Limits and diagnoses

| Label | Item | Meaning |
|---|---|---|
| `non_rejections_uninformative` | 9 | At ADNI's design size holds and no statistic reaches the power floor. |
| `attribution_leg_failed` | 12 | A sparse planted orientation on real blocks was not detected, so attribution had nothing to trace. |
| `revise_construction` | 13 | The stage-span construction works at moderate effects and needs revising at e = 1.0. The same pilot showed that the surgeries' low power is a visibility limit. |
| `diagnose_configuration_excess` | 7 (c) | Size is exceeded at the case study's configuration and needs a diagnosis. |
| `residual_df_shrinkage` | 7 (c) | That excess in `delta` comes from permuted residuals shrinking with the reduced model's column count. |
| `residualized_basis` | 7 (c) | The `stage` latent adjustment's excess belongs to its residualized basis. |
| `both_restore` | 19 | Within-stage draws, or out-of-fold coordinates, each remove the predictive coordinates' size excess on SEA-AD. |
| `excess_absent` | 21 | That excess does not appear on ADNI's noise. |
| `reference_exceeds` | 21 | At forced ranks production's own scores exceed size, so the comparison at those ranks reads nothing. |
| `leaks` | 22 | Production's off-target family fails on ADNI's in-sample plants. |
| `gate_failed` | 23 | The latent plasmode's estimator failed its calibration gate, so no capture is stated. |
| `information_limited` | 23 (a) | The estimator is sound; one cohort does not hold enough information to bound the capture. |
| `unbalance_excess` | 26 | One equal-dispersion reading at unequal group sizes exceeded size, which stopped the verdict there. |
| `small_cells` | 27 | That excess follows very small cells, not unbalance. |
| `dispersion_excess` | 27 | A difference in the groups' noise dispersion alone loses size. |
| `reference_failed` | 29 | The basis meant as a reference lost size itself, so the source of the dispersion excess is unread. |
| `estimated_null` | 33 | A basis the samples did not fit holds size at a weak stage effect under draws about the population means, and not under Freedman–Lane draws, so the excess comes from the null's fitted values. |
| `undercoverage` | 32 | The bias-corrected estimates measure, but an interval misses the truth more often than its level in a family it is judged in (the `angle`'s, at 4 times the features and with covariates), so they carry no interval claim. |

### Pre-checks of open items

| Label | Open item | Meaning |
|---|---|---|
| `corrected_measures` | 3 | The bias-corrected angle estimates the population angle better than the uncorrected one. |
| `capture_rises` | 4 | Noise-aware stage supervision raises the capture at the weak design. |
| `well_conditioned`, `separates` | 5 | The merged per-group basis is well conditioned, and separates a planted reweighting onto stage-constant features at n = 200. |
