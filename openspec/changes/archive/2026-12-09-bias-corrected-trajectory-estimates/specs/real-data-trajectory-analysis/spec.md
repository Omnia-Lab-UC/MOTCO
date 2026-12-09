# Spec Delta

## ADDED Requirements

### Requirement: Real-data analysis offers bias-corrected trajectory estimates

The analysis parameters SHALL accept a corrected-estimates setting (`corrected_estimates`: absent, `pooled`, `group` or `cell`), absent by default. When set, the analysis SHALL compute the bias-corrected trajectory estimates on the joint features it fits its latent space on, with the full trajectory model and LS-mean rows including any covariates, and with one noise trace for all samples, one per group or one per group × stage cell. Every other output SHALL be unchanged.

#### Scenario: Other outputs are unchanged
- **WHEN** the same analysis runs with and without the setting on the same inputs, permutation count and seed
- **THEN** the latent scores, loadings, selected rank, statistics, p-values, null summary, stage means, and any split-test, scan or attribution output are identical

#### Scenario: Analysis uses the primitive
- **WHEN** an analysis with six covariates runs with `cell`
- **THEN** its corrected-estimates block equals the bias-corrected estimator applied to the analysis's joint features, its full model and LS-mean rows with covariates, the contrast, and the group × stage labels as trace strata

#### Scenario: The features are in the analysis's metric
- **WHEN** an analysis runs with the setting and block weighting `equal_variance`
- **THEN** the estimates are computed on the block-weighted standardized features, and the block names that metric

#### Scenario: No permutation is needed
- **WHEN** an analysis runs with the setting and zero permutations
- **THEN** the corrected-estimates block is complete, with its intervals

#### Scenario: Absent setting
- **WHEN** the committed identity analyses run without the setting
- **THEN** their records, minus the runtime, and their tables equal the committed fixtures, and neither the resolved parameters nor the record carries a corrected-estimates key

### Requirement: The corrected-estimates setting is validated before any fitting

The analysis SHALL reject, before any fitting and with a message naming the setting, an unknown value of `corrected_estimates`, the setting requested with the `pc1` orientation estimator, and a design in which a group × stage cell has fewer than three samples. The setting SHALL combine with covariates, the latent adjustment, the residual correction, the permutation strata, block weighting, sparsity, the latent coordinates, attribution, the split interaction test and the interaction scan.

#### Scenario: Unknown value
- **WHEN** the analysis parameters name `corrected_estimates` as `stage`
- **THEN** the analysis raises a validation error naming the value and the allowed values before any fitting

#### Scenario: PC1 orientation
- **WHEN** the setting is requested with `orientation_estimator="pc1"`
- **THEN** the analysis raises a validation error stating that the corrected angle is the net-displacement angle, before any fitting

#### Scenario: Latent adjustment
- **WHEN** the same analysis runs with the setting, once without latent adjustment and once with latent adjustment `stage`
- **THEN** the two corrected-estimates blocks are identical

### Requirement: Real-data analysis records the corrected estimates

When the setting is set, the record SHALL carry a `corrected_estimates` block after `measurement` and after any `span_split` and `interaction_scan` block. It SHALL give the feature count, the metric and the traces, and for every statistic the uncorrected value, the corrected value, whether it is resolved, and its interval when resolved. The resolved parameters SHALL carry the setting only when it is set.

#### Scenario: Record contents
- **WHEN** an analysis of two blocks of 5,000 features runs with `pooled`
- **THEN** the block gives 10,000 features, one trace with the sample count, each group's uncorrected and corrected path length, and for the signed difference, `delta`, `angle` and `shape` the uncorrected and corrected values with their resolution and intervals
- **AND** the resolved parameters carry `corrected_estimates: "pooled"`

#### Scenario: The uncorrected values are the full-space statistics
- **WHEN** the block's uncorrected `delta`, `angle` and `shape` are compared with the trajectory statistics of the same features, model, LS-mean rows and contrast under net displacement
- **THEN** they agree to 1e-8 relative for `delta`, 1e-4 degrees for `angle` and 1e-6 for `shape`

#### Scenario: Unresolved statistic
- **WHEN** a group's corrected squared net displacement is not resolved above its noise
- **THEN** the block records `angle` as unresolved with the reason, gives no corrected angle and no interval for it, and still gives the uncorrected angle

#### Scenario: Resolution is recorded
- **WHEN** the block is written
- **THEN** it gives, per group, the corrected squared net displacement, its noise term and the resolution ratios of the net displacement and of the shortest step, with the floor they were read against, and the noise's effective degrees of freedom

#### Scenario: No p-value
- **WHEN** the block is written with permutations drawn
- **THEN** it carries no p-value, and the trajectory statistics' p-values are those of the analysis without the setting

### Requirement: motco analyze exposes the corrected estimates

`motco analyze` SHALL accept `--corrected-estimates {pooled,group,cell}`, absent by default, and pass it to the analysis. The command's summary SHALL print the corrected `angle` and signed path-length difference with their intervals, or that they are unresolved. A rejected value or combination SHALL exit with the analysis's message.

#### Scenario: Flag given
- **WHEN** `motco analyze` runs with `--corrected-estimates cell`
- **THEN** `result.json` carries the `corrected_estimates` block, equal to that of the analysis called with the same setting

#### Scenario: Flag absent
- **WHEN** `motco analyze` runs without the flag
- **THEN** every written file equals the pre-change output

#### Scenario: Help text
- **WHEN** `motco analyze --help` is printed
- **THEN** it lists the flag with its three values and states that the estimates measure and do not test
