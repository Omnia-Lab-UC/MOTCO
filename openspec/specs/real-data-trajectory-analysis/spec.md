# real-data-trajectory-analysis Specification

## Purpose

Defines the real-data entry point of MOTCO: how caller-supplied multi-omic blocks and sample metadata are analysed with the same validated pipeline the simulation harness measures — pooled standardization, stage-supervised PLS latent space, net-displacement trajectory statistics with RRPP — what the analysis records, how it is written down, and the `motco analyze` command that exposes it.

## Requirements

### Requirement: Real-data analysis accepts named omic blocks with declared unit transforms

The analysis SHALL accept one or more omic blocks, each identified by a caller-chosen name and holding a samples × features table with string feature names, together with a per-block unit transform that is either `identity` or `beta_to_mvalue` (the logit of methylation beta values). Blocks SHALL be processed in the order the caller declares them, and that order SHALL define the joint feature order, with every joint feature name prefixed by its block name so names cannot collide across blocks. Every block MUST have the same number of rows as the metadata, rows aligned to the metadata's sample identifiers in the same order, at least one feature, and only finite values; the analysis SHALL reject a violation with an error naming the block and the problem. The `beta_to_mvalue` transform SHALL reject values outside the open interval (0, 1). The analysis SHALL NOT normalize counts, filter features or impute values: the blocks are taken in the units the caller supplies.

#### Scenario: Two blocks are concatenated in declared order

- **WHEN** blocks named `rna` (200 features) and `atac` (300 features) are declared in that order
- **THEN** the joint feature matrix has 500 columns, the first 200 named `rna__<feature>` and the next 300 named `atac__<feature>`

#### Scenario: Methylation beta values are analysed on the M-value scale

- **WHEN** a block declares the `beta_to_mvalue` transform
- **THEN** every value is mapped through the logit before pooled standardization, and the record states that block's units as M-values

#### Scenario: Misaligned block is rejected

- **WHEN** a block's row order differs from the metadata's sample identifiers
- **THEN** the analysis raises an error naming that block and stating the rows are not aligned

#### Scenario: Non-finite value is rejected

- **WHEN** a block contains a missing or infinite value
- **THEN** the analysis raises an error naming the block, and no imputation is performed

### Requirement: Real-data analysis takes an explicit stage order and exactly two groups

The analysis SHALL require the metadata to carry a sample-identifier column, a group column and a stage column, all named by the caller. The caller MUST supply the stage order explicitly as a sequence of the distinct stage labels; the analysis SHALL NOT infer stage order by sorting labels. The supplied order MUST list every observed stage label exactly once and nothing else, and SHALL define the first and last stages used by the net-displacement orientation estimator and the order of stages reported everywhere. The group column MUST have exactly two distinct labels; the caller MAY supply their order, and otherwise they are ordered by sorted string representation. Every group × stage cell MUST be observed. Reported levels SHALL be the caller's original labels.

#### Scenario: Stage order drives the orientation measurement

- **WHEN** the stages are labelled `Low`, `Intermediate`, `High` and the caller declares the order `["Low", "Intermediate", "High"]`
- **THEN** net displacement is measured from the `Low` stage mean to the `High` stage mean, and the record lists the stages in that order

#### Scenario: Incomplete stage order is rejected

- **WHEN** the declared stage order omits an observed label or names an unobserved one
- **THEN** the analysis raises an error listing the declared and the observed labels

#### Scenario: Three groups are rejected

- **WHEN** the group column has three distinct labels
- **THEN** the analysis raises an error stating exactly two groups are required and naming the labels found

#### Scenario: Missing group-by-stage cell is rejected

- **WHEN** some group has no sample at some stage
- **THEN** the analysis raises an error naming the missing combination

### Requirement: Real-data analysis measures with the validated production pipeline

The analysis SHALL standardize every feature with pooled per-feature location and scale fitted on all samples (a feature with zero variance is left centered and unscaled), concatenate the blocks in declared order, and construct the latent space by stage-supervised PLS-DA whose rank is selected by double cross-validation with the harness's rank rule — the modal selected rank across outer repeats with the smaller rank breaking ties, from the candidate ranks at or above the rank floor, 2 by default — then fitted once on all samples at that rank. The caller MAY instead force a rank; the analysis SHALL then skip cross-validation and record the component selection as forced. The analysis SHALL build the group × stage design with interactions, estimate `delta`, `angle` and `shape` between the two groups in the latent space, and, when a positive permutation count is given, estimate their p-values by residual randomization under the reduced (no-interaction) model with a caller-supplied seed. The orientation estimator SHALL default to net displacement; the PC1 estimator SHALL be selectable by name. `shape` SHALL be reported unavailable with fewer than three stages.

#### Scenario: Cross-validated rank is recorded with its mode

- **WHEN** the analysis runs without a forced rank
- **THEN** the record states the selected rank, the component selection as cross-validated, the cross-validation settings and the mean cross-validated AUROC

#### Scenario: Cross-validated rank is at least 2 by default

- **WHEN** the analysis runs without a forced rank and without naming a floor
- **THEN** the selected rank is at least 2, the latent scores have at least 2 columns, and `angle` is measured in a space of at least two dimensions

#### Scenario: Forced rank skips cross-validation

- **WHEN** the caller forces a rank of 2
- **THEN** no cross-validation is run, the latent space has exactly 2 components, and the record states the component selection as forced

#### Scenario: Net displacement is the default estimator

- **WHEN** the analysis runs without naming an estimator
- **THEN** `angle` is the angle between the groups' latent net-displacement vectors from the first to the last declared stage, and the record states the estimator as net displacement

#### Scenario: Permutation p-values are reproducible

- **WHEN** the analysis runs twice with the same inputs, permutation count and seed
- **THEN** both runs return identical p-values and null summaries

### Requirement: Real-data analysis is equivalent to the simulation harness on identical data

On the same blocks, metadata, stage order and settings, including the rank floor, the real-data analysis SHALL produce the same latent matrix, observed `delta`/`angle`/`shape`, p-values, selected rank and null summary as the simulation evaluation harness's `pls` integration. The validated measurement SHALL exist in one implementation shared by both entry points, and the harness's outputs for every committed fixture and configuration SHALL be unchanged by the change, every committed configuration and fixture naming the floor of 1 under which it was produced.

#### Scenario: Harness and real-data analysis agree on a semi-synthetic dataset

- **WHEN** a semi-synthetic dataset is evaluated by the harness with `pls` integration, and its blocks and metadata are passed to the real-data analysis with the same stage order, cross-validation settings, rank floor, permutation count and seed
- **THEN** the latent matrices are equal, and the observed statistics, p-values, selected rank and null summaries are identical

#### Scenario: Harness and real-data analysis agree at their defaults

- **WHEN** the harness and the real-data analysis both run without naming a floor
- **THEN** both select the rank from candidates at or above 2 and their latent matrices, statistics, p-values and selected rank are identical

#### Scenario: Committed harness identity is preserved

- **WHEN** the committed byte-identity fixtures and committed configuration identity tests run after the change, at the floor of 1 they name
- **THEN** every recorded statistic, signature, cell id and matched seed is unchanged

### Requirement: Real-data analysis records the covariates the interpretability statement requires

The result SHALL carry, in a JSON-safe record: the pair statistics; the p-values; the per-statistic null summary (retained draw count, mean, sd and the 50/90/95/99 % quantiles); the stage-mean configuration spectrum in the latent space, pooled and per group, and the permutation eigengap summary when permutations ran; the selected rank and component selection; the orientation estimator; the group levels and the ordered stage levels; the sample counts per group × stage cell; each block's name, feature count and declared units; the joint feature order signature; the resolved analysis parameters; and the versions of MOTCO and its numerical dependencies. The result SHALL also expose the latent scores per sample, the PLS loadings per joint feature, and the fitted latent stage-mean vectors per group × stage cell.

#### Scenario: Selected rank accompanies the angle result

- **WHEN** an analysis completes
- **THEN** its record states the selected rank and the component-selection mode beside the `angle` statistic and p-value

#### Scenario: Software versions are recorded

- **WHEN** an analysis completes
- **THEN** its record states the MOTCO, numpy, scipy, scikit-learn and pandas versions it ran under

### Requirement: Real-data analysis runs frozen-model orientation attribution

When requested, the analysis SHALL run orientation attribution on the fitted pooled PLS estimator and the standardized joint feature matrix it was fitted to. It SHALL use the caller's stage and group order, a caller-chosen bootstrap count and seed, and a top-k size, and SHALL never refit the latent space. Attribution SHALL be disabled by default. The compact record SHALL mark truth recovery unavailable, and the full tables SHALL be available for writing.

#### Scenario: Attribution reuses the fitted estimator

- **WHEN** attribution is requested
- **THEN** the attribution's model component count equals the analysis's selected rank, and the estimator is not refitted

#### Scenario: Truth recovery is unavailable on real data

- **WHEN** attribution is requested
- **THEN** the compact record marks truth recovery unavailable with a reason, and no driver set is invented

### Requirement: Real-data analysis writes a reproducible analysis artifact

The analysis SHALL be writable to a directory as: `result.json` (the JSON-safe record and resolved parameters), `latent_scores.csv` (samples × components, indexed by sample identifier), `pls_loadings.csv` (joint features × components, with block name and original feature name columns), `stage_means.csv` (group × stage latent LS-mean vectors, in declared stage order), when attribution ran, its tables, and, when the interaction scan ran, `interaction_scan.csv` (its per-feature table). The writer SHALL create the directory if absent and SHALL refuse to overwrite an existing `result.json` unless overwriting is requested.

#### Scenario: Outputs are complete and loadable

- **WHEN** a result with permutations is written to an empty directory
- **THEN** the directory contains `result.json`, `latent_scores.csv`, `pls_loadings.csv` and `stage_means.csv`, and `result.json` parses as JSON holding the p-values and the selected rank

#### Scenario: Existing result is protected

- **WHEN** a result is written to a directory that already holds `result.json` without requesting overwrite
- **THEN** the writer raises an error and leaves the existing files unchanged

#### Scenario: Scan table is written only when the scan ran

- **WHEN** a result with the scan is written, and a result without it is written to another directory
- **THEN** the first directory also contains `interaction_scan.csv` with one row per joint feature, and the second contains no such file

### Requirement: motco analyze subcommand

`motco analyze` SHALL be a CLI subcommand over the real-data analysis. It SHALL accept: a repeatable `--block NAME=PATH` (CSV, first column the sample identifier); a repeatable `--transform NAME=KIND` (default `identity` for any block not named); `--metadata PATH`, `--sample-col`, `--group-col` and `--stage-col`; a required `--stage-order` (comma-separated labels) and an optional `--group-order`; a repeatable `--covariate COL`; a repeatable `--categorical-covariate COL`, which also declares the column a covariate; `--missing-covariates` (`error` default, `complete_case` selectable); `--latent-adjustment` (`stage` or `group_stage`; absent by default, and rejected without a covariate); `--permutations` (default 0), `--seed`, `--n-jobs` and `--forced-components`; `--residual-correction` (`df` or `leverage`; absent by default); `--min-components` (default 2; `1` restores the unfloored rule); `--orientation-estimator` (`net_displacement` default, `pc1` selectable); `--attribution` with `--bootstrap-replicates`, `--bootstrap-seed` and `--top-k`; `--out-dir` (required); and `--overwrite`. Covariates SHALL be declared in the order the flags are given. Cross-validation settings SHALL be exposed with the harness defaults. Input and validation errors SHALL exit non-zero with a descriptive message. A successful run SHALL write the analysis artifact and print the pair statistics, p-values, selected rank, rank floor and estimator. When covariates are declared, it SHALL also print the covariate names and the number of dropped samples. When latent adjustment is requested, it SHALL also print the conditioning. When a residual correction is applied, it SHALL also print the correction and its κ or leverage range. When attribution ran with covariates, it SHALL also print that the attribution used covariate-adjusted means and the number of rank-deficient bootstrap replicates.

#### Scenario: Two-block analysis from CSV files

- **WHEN** `motco analyze --block rna=rna.csv --block atac=atac.csv --metadata meta.csv --sample-col donor --group-col Sex --stage-col ADNC --stage-order "Low,Intermediate,High" --permutations 99 --seed 1 --out-dir out/` runs on aligned files
- **THEN** the command exits zero, `out/result.json` exists with p-values for `delta`, `angle` and `shape`, and the printed summary names the selected rank, the floor of 2 and `net_displacement`

#### Scenario: Unknown block in a transform is rejected

- **WHEN** `--transform methyl=beta_to_mvalue` names a block that was not declared with `--block`
- **THEN** the command exits non-zero and the message names the undeclared block

#### Scenario: Missing stage order is rejected

- **WHEN** `--stage-order` is omitted
- **THEN** the command exits non-zero with a message stating the stage order is required

#### Scenario: Covariate-adjusted analysis from the CLI

- **WHEN** the two-block command above is run with `--covariate age_at_death --covariate pmi --categorical-covariate education_level --missing-covariates complete_case`
- **THEN** the command exits zero, `out/result.json` holds the covariate block naming the three covariates in that order with `education_level` categorical, and the printed summary names the covariates and the dropped-sample count

#### Scenario: Missing covariate column is rejected

- **WHEN** `--covariate rin` names a column absent from the metadata
- **THEN** the command exits non-zero and the message names `rin`

#### Scenario: Latent-adjusted analysis from the CLI

- **WHEN** the covariate-adjusted command above is run with `--latent-adjustment stage`
- **THEN** the command exits zero, `out/result.json` holds a latent-adjustment block with conditioning `stage`, and the printed summary names the conditioning

#### Scenario: Latent adjustment without covariates is rejected

- **WHEN** `--latent-adjustment stage` is given and no `--covariate` or `--categorical-covariate`
- **THEN** the command exits non-zero with a message stating latent adjustment requires declared covariates

#### Scenario: Unfloored rule from the CLI

- **WHEN** the two-block command above is run with `--min-components 1`
- **THEN** the command exits zero and `out/result.json` equals the artifact the 0.9.0 command wrote for the same inputs

#### Scenario: Invalid floor is rejected

- **WHEN** `--min-components 0` is given
- **THEN** the command exits non-zero with a message stating the floor must be at least 1

#### Scenario: Residual-corrected analysis from the CLI

- **WHEN** the covariate-adjusted command above is run with `--residual-correction df`
- **THEN** the command exits zero, `out/result.json` states the `df` correction with its κ in the measurement block, and the printed summary names the correction and κ

#### Scenario: Unknown residual correction is rejected

- **WHEN** `--residual-correction hc3` is given
- **THEN** the command exits non-zero and the message names the allowed corrections

#### Scenario: Covariate-adjusted attribution from the CLI

- **WHEN** the covariate-adjusted command above is run with `--attribution --bootstrap-replicates 20 --bootstrap-seed 3`
- **THEN** the command exits zero, `out/attribution/configuration.csv` states mean source `covariate_adjusted`, `out/result.json` holds the attribution's adjustment block, and the printed summary names covariate-adjusted attribution and the rank-deficient replicate count

#### Scenario: Attribution with latent adjustment is rejected from the CLI

- **WHEN** the covariate-adjusted command above is run with `--latent-adjustment stage --attribution`
- **THEN** the command exits non-zero with a message stating attribution is not available with latent adjustment

### Requirement: Real-data analysis accepts declared covariates

The analysis SHALL accept an optional ordered list of covariate columns from the sample metadata. A covariate whose column has a numeric (non-boolean) dtype SHALL be numeric unless the caller declares it categorical. Every other covariate SHALL be categorical. A numeric covariate SHALL contribute one design column holding its values. A categorical covariate SHALL contribute one indicator column per observed level except the first, with levels ordered by sorted string representation and the first level as reference. A covariate column MUST be distinct from the sample, group and stage columns and MUST appear once. A column the caller declares categorical MUST also be declared a covariate. The analysis SHALL reject the following, each with an error naming the covariate: a constant numeric covariate, a categorical covariate with one observed level, and a non-numeric value in a numeric covariate. All of these checks SHALL apply to the samples that are analysed after the missing-covariate policy has run. When no covariates are declared, the analysis SHALL behave exactly as without this requirement.

#### Scenario: Numeric and categorical covariates build the design columns

- **WHEN** the covariates `age` (numeric) and `education_level` (levels `College`, `Graduate`, `HighSchool`) are declared
- **THEN** the covariate design has three columns: `age`, `education_level[Graduate]` and `education_level[HighSchool]`, with `College` as the reference level

#### Scenario: Numeric-coded factor is declared categorical

- **WHEN** a covariate column holds the integers 1, 2 and 3 and the caller declares it categorical
- **THEN** it contributes two indicator columns and is recorded as categorical

#### Scenario: Constant covariate is rejected

- **WHEN** a declared numeric covariate takes the same value in every analysed sample
- **THEN** the analysis raises an error naming the covariate as constant

#### Scenario: Covariate naming the group column is rejected

- **WHEN** the group column is also declared a covariate
- **THEN** the analysis raises an error stating covariates must differ from the sample, group and stage columns

### Requirement: Real-data analysis applies an explicit missing-covariate policy

The caller SHALL choose a missing-covariate policy, either `error` (the default) or `complete_case`. Under `error`, a missing value in any declared covariate SHALL raise an error naming the column and listing the affected sample identifiers. Under `complete_case`, the analysis SHALL drop every sample with a missing value in any declared covariate from every block and from the metadata before standardization, the latent fit and the design. Every later step SHALL run on the retained samples only. After deletion, every group × stage cell MUST still be observed; otherwise the analysis SHALL raise an error naming the emptied cells. Covariate values SHALL never be imputed. The finite-values requirement on blocks is unchanged. The policy SHALL have no effect when no covariates are declared.

#### Scenario: Missing covariate is an error by default

- **WHEN** one sample has no `pmi` value and the policy is not given
- **THEN** the analysis raises an error naming `pmi` and that sample's identifier

#### Scenario: Complete-case deletion drops the sample everywhere

- **WHEN** two of 80 samples miss `rin` and the policy is `complete_case`
- **THEN** the latent scores have 78 rows, the recorded cell sizes sum to 78, and the record lists the two dropped sample identifiers

#### Scenario: Deletion that empties a cell is rejected

- **WHEN** complete-case deletion removes every sample of one group at one stage
- **THEN** the analysis raises an error naming that group × stage combination

### Requirement: Covariates enter the full and reduced trajectory models

When covariates are declared, the analysis SHALL append the covariate design columns, unchanged, to both the full model (intercept, group, stage, group × stage) and the reduced model (intercept, group, stage). Covariates SHALL enter additively, with no interaction with group or stage. The full model with covariates MUST have full column rank; otherwise the analysis SHALL raise an error naming the covariates, for example when a covariate is collinear with the group × stage design. Every group × stage LS-mean SHALL be evaluated at one reference covariate row: the mean of each covariate design column over the analysed samples, which for a categorical covariate is its observed level proportions. RRPP SHALL permute the residuals of the reduced model with covariates, so every permuted dataset keeps the fitted covariate effects. Unless latent adjustment is requested, the latent space SHALL be built exactly as without covariates, from the standardized features and the stage labels alone. With latent adjustment requested, the latent space SHALL be built as the covariate-residualized latent space capability specifies, and the trajectory models above SHALL be unchanged.

#### Scenario: Statistics do not depend on the reference value

- **WHEN** the same covariate-adjusted analysis is evaluated with its LS-means at the pooled covariate mean and at any other fixed covariate row
- **THEN** `delta`, `angle` and `shape` are equal up to floating-point tolerance, and only the latent stage means differ, by the same vector for every cell

#### Scenario: Adjustment removes a known covariate effect

- **WHEN** a latent matrix is built as a pure group × stage cell-mean structure plus a covariate times a fixed vector, with the covariate distribution differing across group × stage cells
- **THEN** the adjusted statistics equal those of the cell-mean structure alone, and the unadjusted statistics differ from them

#### Scenario: Collinear covariate is rejected

- **WHEN** a numeric covariate equals 1 for every sample of one group and 0 for the other
- **THEN** the analysis raises an error stating the model with covariates is not of full rank and naming the covariates

#### Scenario: Latent space is unchanged by covariates

- **WHEN** the same data are analysed with and without covariates, the same rank selection settings and no latent adjustment
- **THEN** the latent scores, PLS loadings and selected rank are identical

#### Scenario: Latent adjustment changes the basis only

- **WHEN** the same data and covariates are analysed with and without latent adjustment
- **THEN** the two analyses use the same full model, reduced model, LS-mean reference row and contrast, and differ in the latent scores, loadings and possibly the selected rank

#### Scenario: Adjusted permutation p-values are reproducible

- **WHEN** a covariate-adjusted analysis runs twice with the same inputs, permutation count and seed
- **THEN** both runs return identical p-values and null summaries

### Requirement: Real-data analysis records the covariate design

When covariates are declared, the record SHALL carry a covariate block stating: each covariate's name and kind; each categorical covariate's ordered levels and reference level; the design column names in model order; the reference row used for the LS-means; the missing-covariate policy; the number and identifiers of samples it dropped; and the fitted covariate coefficients per latent component. The design block SHALL state the number of analysed samples. The resolved analysis parameters SHALL carry the latent-adjustment setting only when it is set. When no covariates are declared, the record SHALL contain no covariate block, the schema version SHALL be unchanged, and the record and every written output SHALL be identical to an analysis without covariate support, except for the measured runtime. When latent adjustment is not requested, the record and every written output SHALL be identical to an analysis without latent-adjustment support, except for the measured runtime.

#### Scenario: Covariate design is in result.json

- **WHEN** an analysis with covariates `age` and `education_level` is written out
- **THEN** `result.json` holds the covariate block with both names and kinds, the design column names, the reference row and the missing policy

#### Scenario: No covariates means no change

- **WHEN** an analysis without covariates runs on a fixed dataset and settings
- **THEN** its record, minus the runtime, and its CSV outputs equal those produced before covariate support existed, and the record has no covariate key

#### Scenario: No latent adjustment means no change

- **WHEN** an analysis with covariates and without latent adjustment runs on a fixed dataset and settings
- **THEN** its record, minus the runtime, and its CSV outputs equal those produced before latent-adjustment support existed, and the resolved parameters carry no latent-adjustment key

### Requirement: Real-data analysis records the rank floor

The analysis parameters SHALL accept an integer rank floor, default 2, with 1 restoring the unfloored rule. A floor of 1 SHALL be omitted from the resolved parameters and from the latent record, so a floor-1 analysis reproduces every 0.9.0 record and table byte for byte. A floor above 1 SHALL appear in the resolved parameters and in the latent block beside the selected rank. A floor below 1 SHALL be rejected before any fitting.

#### Scenario: Floor of 1 is byte-identical to 0.9.0

- **WHEN** the committed identity analyses run with a floor of 1
- **THEN** their records, including the resolved parameters, and their tables equal the committed 0.9.0 fixtures

#### Scenario: Default floor is recorded

- **WHEN** the analysis runs without naming a floor
- **THEN** the resolved parameters and the latent block state a floor of 2

#### Scenario: Floor below 1 is rejected

- **WHEN** the parameters name a floor of 0
- **THEN** the analysis raises an error before fitting the latent space

### Requirement: Real-data analysis offers the residual-corrected permutation

The analysis parameters SHALL accept a residual correction, absent by default or one of `df` and `leverage`, and pass it to RRPP with the reduced model including any covariates. The observed statistics, latent space, models and LS-means SHALL be unchanged by it. An unknown value SHALL be rejected before any fitting.

#### Scenario: Correction moves only the p-values

- **WHEN** the same covariate-adjusted analysis runs with no correction and with `df`, on the same inputs, permutation count and seed
- **THEN** the latent scores, selected rank, statistics and stage means are identical, and only the p-values and null summary may differ

#### Scenario: Analysis uses the primitive's corrected null

- **WHEN** an analysis with six covariates runs with `leverage`
- **THEN** its p-values equal those computed from RRPP with `leverage` on the analysis's latent scores, full and reduced models with covariates, LS-means, contrast and seed

#### Scenario: Unknown correction is rejected before fitting

- **WHEN** the parameters name the correction `uniform`
- **THEN** the analysis raises an error naming the value and the allowed corrections before fitting the latent space

#### Scenario: Correction without covariates is allowed

- **WHEN** an analysis without covariates runs with `df`
- **THEN** it completes, and κ is computed from the reduced model of intercept, group and stage

### Requirement: Real-data analysis records the residual correction

When a correction is set and permutations run, the measurement block SHALL state the correction's kind, the number of samples and the reduced model's rank. For `df` it SHALL also state κ, and for `leverage` the minimum and maximum leverage and multiplier. The resolved parameters SHALL carry the correction only when it is set. Without a correction, every output SHALL equal 0.12.0's except the runtime.

#### Scenario: df correction is recorded

- **WHEN** an analysis with 80 samples and a reduced model of rank 10 runs with `df` and 99 permutations
- **THEN** the record's measurement block states kind `df`, 80 samples, rank 10 and κ = √(80 / 70), and the resolved parameters carry `residual_correction: "df"`

#### Scenario: No correction means no change

- **WHEN** the committed identity analyses run without a correction
- **THEN** their records, minus the runtime, and their tables equal the committed fixtures, and neither the resolved parameters nor the measurement block carries a residual-correction key

#### Scenario: Correction without permutations is not reported as applied

- **WHEN** an analysis runs with `df` and 0 permutations
- **THEN** the resolved parameters carry the setting and the measurement block carries no residual-correction entry

### Requirement: Attribution is rejected with latent adjustment

The analysis SHALL NOT combine attribution with latent adjustment. That basis is fitted on covariate-residualized features, and its `angle` and `shape` are not admissible at the case study's configuration. A request for both SHALL raise an error before any fitting.

#### Scenario: Attribution with latent adjustment is rejected

- **WHEN** attribution is requested together with a latent adjustment
- **THEN** the analysis raises an error stating attribution is not available with latent adjustment, and no latent space is fitted

### Requirement: Real-data attribution adjusts for declared covariates

With declared covariates and attribution requested, the analysis SHALL attribute from covariate-adjusted cell means. These SHALL be evaluated at the record's covariate reference row, from the trajectory models' covariate design columns, with the bootstrap that refits the adjustment. The compact attribution record SHALL then carry an adjustment block. Without covariates it SHALL carry none, and every attribution output SHALL be unchanged.

#### Scenario: Attribution means project to the stage means

- **WHEN** a covariate-adjusted analysis runs with attribution
- **THEN** the attribution's observed group × stage means, transformed by the fitted estimator, equal the analysis's latent stage means to numerical tolerance

#### Scenario: Adjustment block is recorded

- **WHEN** a covariate-adjusted analysis with attribution is written out
- **THEN** the record's attribution block holds an adjustment block with mean source `covariate_adjusted`, the covariate design columns in model order, a reference row equal to the covariate block's, and the number of rank-deficient bootstrap replicates

#### Scenario: Attribution leaves the measurement unchanged

- **WHEN** the same covariate-adjusted analysis runs with and without attribution, on the same inputs, permutation count and seed
- **THEN** the latent scores, selected rank, statistics, p-values, null summaries and stage means are identical

#### Scenario: No covariates means no change in attribution

- **WHEN** an analysis with attribution and without covariates runs on a fixed dataset and settings
- **THEN** its record's attribution block, minus runtimes, and its attribution tables equal those produced before covariate-adjusted attribution existed, and the attribution block has no adjustment key

### Requirement: Real-data analysis exposes its frozen measurement in memory

The result SHALL expose, in memory, the fitted estimator, the standardized joint feature matrix whose projection the latent scores are, and the per-feature original scales. The written artifact SHALL NOT contain them, no estimator SHALL be serialized, and the record SHALL be unchanged by their presence.

#### Scenario: Exposed measurement reproduces the latent scores

- **WHEN** an analysis completes
- **THEN** transforming the exposed feature matrix with the exposed estimator returns the latent scores to within 1e-10 of the largest absolute score (the default path's scores are the fit's training scores, which agree with the transform only to rounding)

#### Scenario: Exposed measurement is not written

- **WHEN** a result is written to an empty directory
- **THEN** the directory holds the same files as before the measurement was exposed, and none of them serializes the estimator

### Requirement: Real-data analysis offers the split interaction test

The analysis parameters SHALL accept an opt-in split interaction test, off by default. When on, the analysis SHALL run it on its pooled-standardized features in the fitted PLS model's input coordinates, against an orthonormal basis of the model's rotations. It SHALL use the full and reduced models with any covariates, the analysis's seed, permutation count and residual correction, and leave every other output unchanged.

#### Scenario: Other outputs are unchanged
- **WHEN** the same analysis runs with and without the split test on the same inputs, permutation count and seed
- **THEN** the latent scores, selected rank, statistics, p-values, null summary and stage means are identical

#### Scenario: Analysis uses the primitive
- **WHEN** an analysis with six covariates runs with the split test, 99 permutations and `df`
- **THEN** its split results equal the split interaction test applied to the analysis's standardized features in the model's input coordinates, the orthonormalized rotations, the full and reduced models with covariates, the seed and `df`

#### Scenario: Draws follow the serial sequence at the seed
- **WHEN** the analysis runs with more than one job
- **THEN** the split test still draws the serial index sequence at the analysis's seed, and the record states that its draws match RRPP's only when one job is used

### Requirement: Real-data analysis records the split interaction test

When the split test is on, the record SHALL carry a `span_split` block after `measurement`. Per part (`total`, `span`, `complement`) it SHALL give the dimension, the interaction and residual sums of squares, the degrees of freedom, the pseudo-F and, with permutations, the pseudo-F and interaction-SS p-values. It SHALL also give the observed in-span share and the residual correction applied. The resolved parameters SHALL carry the setting only when it is on.

#### Scenario: Block is recorded
- **WHEN** an analysis of 10,000 features at rank 5 runs with the split test and 999 permutations
- **THEN** the `span_split` block gives dimensions 10,000, 5 and 9,995, the observed quantities and both p-values per part, and the in-span share, and the resolved parameters carry `span_split_test: true`

#### Scenario: No setting means no change
- **WHEN** the committed identity analyses run without the split test
- **THEN** their records, minus the runtime, and their tables equal the committed fixtures, and neither the resolved parameters nor the record carries a split-test key

#### Scenario: Without permutations only the observed quantities are recorded
- **WHEN** an analysis runs with the split test and 0 permutations
- **THEN** the `span_split` block gives the observed quantities and the in-span share and no p-values

### Requirement: The split interaction test is rejected with latent adjustment

An analysis that requests both the split test and covariate latent adjustment SHALL raise an error before fitting the latent space, stating that the split test is defined on the covariate-blind basis.

#### Scenario: Both requested
- **WHEN** the parameters set the split test and latent adjustment `stage` on a dataset with covariates
- **THEN** the analysis raises an error naming both settings before any fitting

### Requirement: motco analyze exposes the split interaction test

`motco analyze` SHALL accept `--span-split-test`, off by default, which sets the split test. When it is on, the printed summary SHALL add one line with the three parts' pseudo-F p-values and the observed in-span share. Combining it with `--latent-adjustment` SHALL exit with a clean error message.

#### Scenario: Flag runs the test
- **WHEN** `motco analyze` runs with `--span-split-test` and `--permutations 99`
- **THEN** `result.json` carries the `span_split` block and the printed summary shows the three p-values and the in-span share

#### Scenario: Flag combined with latent adjustment
- **WHEN** `motco analyze` runs with `--span-split-test` and `--latent-adjustment stage`
- **THEN** it exits with an error message naming both options, without a traceback

### Requirement: Real-data analysis offers the per-feature interaction scan

The analysis parameters SHALL accept an opt-in per-feature interaction scan, off by default. When on, the analysis SHALL run it on its standardized features with the full and reduced models including any covariates, and with the analysis's seed, permutation count and residual correction. Every other output SHALL be unchanged. The scan SHALL be available with latent adjustment and with attribution.

#### Scenario: Other outputs are unchanged
- **WHEN** the same analysis runs with and without the scan on the same inputs, permutation count and seed
- **THEN** the latent scores, selected rank, statistics, p-values, null summary, stage means, any split-test block and any attribution output are identical

#### Scenario: Analysis uses the primitive
- **WHEN** an analysis with six covariates runs with the scan, 99 permutations and `df`
- **THEN** its scan results equal the per-feature interaction scan applied to the analysis's standardized features, the full and reduced models with covariates, the seed and `df`

#### Scenario: Latent adjustment does not change the scan
- **WHEN** the same analysis runs with the scan, once without latent adjustment and once with latent adjustment `stage`
- **THEN** the two scan blocks and per-feature tables are identical

#### Scenario: Draws follow the serial sequence at the seed
- **WHEN** the analysis runs with more than one job
- **THEN** the scan still draws the serial index sequence at the analysis's seed, and the record states that its draws match RRPP's only when one job is used

### Requirement: Real-data analysis records the per-feature interaction scan

When the scan is on, the record SHALL carry an `interaction_scan` block after `measurement` and after any `span_split` block, giving the feature and degenerate counts, df, the maximum F with its feature and block, and the residual correction. The resolved parameters SHALL carry the setting only when it is on.

#### Scenario: Observed quantities are recorded
- **WHEN** an analysis of two blocks of 5,000 features runs with the scan
- **THEN** the `interaction_scan` block gives 10,000 features, the degenerate count, df and the maximum F with its feature and block
- **AND** the resolved parameters carry `interaction_scan: true`

#### Scenario: No setting means no change
- **WHEN** the committed identity analyses run without the scan
- **THEN** their records, minus the runtime, and their tables equal the committed fixtures, and neither the resolved parameters nor the record carries a scan key

### Requirement: The scan record carries the permutation results

With permutations, the `interaction_scan` block SHALL add the global p-value, the features with adjusted p ≤ 0.05 (block, feature, F, adjusted p) ordered by F, per block the hit count and the share of null maxima, and whether its draws match RRPP's. Without permutations it SHALL carry none of these.

#### Scenario: Permutation results are recorded
- **WHEN** an analysis runs with the scan and 999 permutations
- **THEN** the block gives the global p-value, the hit list ordered by F, and per block the hit count and the share of null maxima, the shares summing to 1

#### Scenario: Without permutations only the observed quantities are recorded
- **WHEN** an analysis runs with the scan and 0 permutations
- **THEN** the `interaction_scan` block gives the counts, df and the maximum F with its feature, and no p-values, hit list or null-maximum shares

### Requirement: Real-data analysis tabulates the scan for every feature

When the scan is on, the analysis result SHALL carry a per-feature table in the joint feature order. Each row SHALL give the block, the original feature name, the interaction and residual sums of squares, the F, the adjusted p-value (with permutations) and a degenerate flag.

#### Scenario: One row per joint feature
- **WHEN** an analysis of two blocks of 5,000 features runs with the scan and permutations
- **THEN** the table has 10,000 rows in the joint feature order, and each non-degenerate row's F and adjusted p-value equal the primitive's for that column

#### Scenario: Degenerate feature
- **WHEN** one feature is constant across samples
- **THEN** its row is flagged degenerate with no F or adjusted p-value, and the scan's maximum and hit list ignore it

### Requirement: The scan table gives each feature's group difference at each stage

Each row of the scan table SHALL give the group difference at each stage, in declared stage order: the second declared group minus the first, from the full model's LS means at the covariate reference row, in standardized units.

#### Scenario: Group differences are the model's LS-mean differences
- **WHEN** an analysis with covariates runs with the scan
- **THEN** each feature's group difference at each stage equals the difference of the full model's fitted LS means for that stage at the record's covariate reference row, computed on that feature's standardized values

### Requirement: motco analyze exposes the per-feature interaction scan

`motco analyze` SHALL accept `--interaction-scan`, off by default, which sets the scan. When it is on, the printed summary SHALL add one line with the maximum F and its feature, the global p-value and the number of features with adjusted p ≤ 0.05, and the output directory SHALL hold `interaction_scan.csv`.

#### Scenario: Flag runs the scan
- **WHEN** `motco analyze` runs with `--interaction-scan` and `--permutations 99`
- **THEN** `result.json` carries the `interaction_scan` block, the output directory holds `interaction_scan.csv`, and the printed summary shows the maximum F, its feature, the global p-value and the hit count

#### Scenario: Flag combined with latent adjustment
- **WHEN** `motco analyze` runs with `--interaction-scan` and `--latent-adjustment stage` on a dataset with covariates
- **THEN** the analysis runs and the scan line is printed

### Requirement: Real-data analysis offers block weighting

The analysis parameters SHALL accept a block weighting kind (`block_weighting`: absent, `equal_variance` or `mfa`). When set, every declared block is weighted after standardization by the kind's scalar, the latent space is fitted in the weighted metric, and the weight enters the original-scale mapping used by attribution and exposed in the in-memory measurement, so reconstructed features are in their original units. An unknown kind SHALL be rejected before any fitting. The setting SHALL be omitted from the resolved parameters while absent.

#### Scenario: Weighted analysis
- **WHEN** an analysis declares two blocks of unequal feature counts and requests `equal_variance`
- **THEN** the latent space is fitted on blocks of unit total variance and the attribution's reconstructed features are in original units

#### Scenario: Absent weighting
- **WHEN** no weighting is requested
- **THEN** every output equals the pre-change output, and the resolved parameters carry no weighting key

### Requirement: Real-data analysis records block weighting

When weighting is set, the record SHALL carry a `block_weighting` block after `blocks` with the kind and, per block, the weight and the feature count, and `latent.integration_params.block_weighting`. Neither SHALL appear while absent.

#### Scenario: Record contents
- **WHEN** a weighted analysis is recorded
- **THEN** `block_weighting` names the kind and lists every block's weight and feature count, and the latent block's integration parameters name the kind

### Requirement: motco analyze exposes block weighting

`motco analyze` SHALL accept `--block-weighting {equal_variance,mfa}` and print the kind beside the selected rank when given.

#### Scenario: CLI round trip
- **WHEN** `motco analyze --block-weighting mfa` runs
- **THEN** the written record's `block_weighting.kind` is `mfa`

### Requirement: Real-data analysis offers sparse stage-PLS

The analysis parameters SHALL accept a sparsity setting (scope `joint` | `block`; a ladder of keep fractions in (0, 1], distinct, defaulting to 1.0, 0.5, 0.2, 0.1, 0.05). When set, the latent space is the sparse stage-PLS-DA cross-validated over the rank and the ladder jointly, with block membership from the declared blocks, and attribution, the split interaction test and the interaction scan run unchanged on it. A malformed setting SHALL be rejected before any fitting, and the setting SHALL be omitted from the resolved parameters while absent.

#### Scenario: Sparse analysis
- **WHEN** an analysis declares two blocks and requests scope `block`
- **THEN** every component of the fitted space loads on the selected fraction of each block, and the written loadings show the dropped features at zero

#### Scenario: Absent sparsity
- **WHEN** no sparsity is requested
- **THEN** every output equals the pre-change output, and the resolved parameters carry no sparsity key

### Requirement: Real-data analysis records the sparsity setting

When set, the record SHALL carry `latent.integration_params.sparsity` and a `sparsity` block after `latent` with the scope, the ladder, the selected keep fraction and, per component, the support size per block. Neither SHALL appear while absent.

#### Scenario: Record contents
- **WHEN** a sparse analysis is recorded
- **THEN** the `sparsity` block names the scope, lists the ladder, the selected fraction and each component's support per block

### Requirement: motco analyze exposes sparse stage-PLS

`motco analyze` SHALL accept `--sparsity {joint,block}` and an optional `--sparsity-ladder` (comma-separated fractions), print the selected fraction beside the selected rank when given, and reject `--sparsity-ladder` without `--sparsity`.

#### Scenario: CLI round trip
- **WHEN** `motco analyze --sparsity block --sparsity-ladder 1.0,0.2` runs
- **THEN** the written record's `sparsity.scope` is `block` and its ladder is 1.0, 0.2

### Requirement: Real-data analysis offers the scan by block

The analysis parameters SHALL accept an opt-in by-block scan, off by default, that runs the per-feature interaction scan with the declared omic blocks as its block labels. It SHALL require the scan and be rejected without it before any fitting, naming both settings. Every output other than the scan's p-values and hits SHALL be unchanged.

#### Scenario: Scan by block
- **WHEN** an analysis of two declared blocks runs with the scan by block and permutations
- **THEN** its scan results equal the per-feature interaction scan with the two blocks as labels on the analysis's standardized features, models, seed and residual correction

#### Scenario: By block without the scan
- **WHEN** the parameters request the scan by block without the scan
- **THEN** they are rejected before any fitting, naming both settings

#### Scenario: Other outputs are unchanged
- **WHEN** the same analysis runs with the scan, once jointly and once by block, on the same inputs and seed
- **THEN** the latent scores, selected rank, statistics, p-values, stage means, any split-test block, and the scan's per-feature F and group differences are identical

#### Scenario: Absent setting
- **WHEN** the committed identity analyses run with or without the joint scan and without the by-block setting
- **THEN** their records, minus the runtime, and their tables equal the pre-change outputs, and the resolved parameters carry no by-block key

### Requirement: Real-data analysis records the scan by block

With the by-block scan, the `interaction_scan` record block SHALL give the combination and the number of blocks tested, and per block the maximum F with its feature and, with permutations, the block's own global p-value. Its global p-value, hit list and the table's adjusted p-values SHALL be the by-block ones.

#### Scenario: Record contents
- **WHEN** an analysis of two blocks runs with the scan by block and 999 permutations
- **THEN** the block names the combination, gives 2 blocks tested, and each block entry gives its maximum F, that feature and its global p-value, beside its hit count and share of null maxima

#### Scenario: Table holds the by-block adjusted p-values
- **WHEN** the same analysis writes `interaction_scan.csv`
- **THEN** its columns are unchanged and each adjusted p-value equals the primitive's by-block value for that feature

### Requirement: motco analyze exposes the scan by block

`motco analyze` SHALL accept `--interaction-scan-by-block`, off by default, exit with a clean error when it is given without `--interaction-scan`, and name the combination and the number of blocks in the printed scan line when it is on.

#### Scenario: Flag runs the scan by block
- **WHEN** `motco analyze` runs with `--interaction-scan --interaction-scan-by-block --permutations 99`
- **THEN** `result.json`'s `interaction_scan` block names the by-block combination and the printed scan line names it and the number of blocks

#### Scenario: Flag without the scan
- **WHEN** `motco analyze` runs with `--interaction-scan-by-block` and without `--interaction-scan`
- **THEN** it exits non-zero with a message naming both flags, before any fitting

### Requirement: Real-data analysis offers predictive-subspace coordinates

The analysis parameters SHALL accept a measurement coordinate setting (`latent_coordinates`: absent, `predictive`, `predictive_orthonormal` or `predictive_fitted`). When set, the latent space is fitted exactly as without it, and the trajectory statistics, the permutation draws, the latent scores and the latent stage means are computed in that coordinate system on the fitted model's predictive subspace, as the simulation harness defines it. An unknown value, and a value set on fewer than three stages, SHALL be rejected before any fitting. The setting SHALL be omitted from the resolved parameters while absent.

#### Scenario: Predictive analysis
- **WHEN** a three-stage analysis whose cross-validation selects five components requests `predictive`
- **THEN** the selected rank and held-out AUROC equal those of the analysis without the setting
- **AND** the latent scores and stage means have two columns, and the PLS loadings table is that of the five-component fit

#### Scenario: Equivalence with the harness
- **WHEN** the same data are analysed through the real-data entry point and through the simulation harness under the same predictive value, parameters and seed
- **THEN** the latent matrices, statistics, p-values, rank and null summary are identical

#### Scenario: Absent setting
- **WHEN** no coordinate setting is requested
- **THEN** every output equals the pre-change output, and the resolved parameters carry no coordinate key

#### Scenario: Unknown value
- **WHEN** the analysis parameters name an unknown coordinate system, or `orthonormal`
- **THEN** the analysis raises a validation error naming the value and the allowed values before any fitting

#### Scenario: Two stages
- **WHEN** a predictive value is set on a dataset with two stages
- **THEN** the analysis raises a validation error naming the value and the stage count before any fitting

### Requirement: Real-data analysis records the measurement coordinates

When the coordinate setting is set, the record SHALL carry `measurement.latent_coordinates` with the value and the measured dimension, and `latent.integration_params.latent_coordinates`. Neither SHALL appear while absent.

#### Scenario: Record contents
- **WHEN** a three-stage analysis under `predictive` is recorded
- **THEN** `measurement.latent_coordinates` names `predictive` and a measured dimension of two, beside the selected rank

### Requirement: Predictive-subspace coordinates are rejected with attribution and the split interaction test

The analysis SHALL reject a predictive coordinate setting requested together with attribution or with the split interaction test, before any fitting, naming both settings. Both are defined on the fitted span.

#### Scenario: Attribution
- **WHEN** a predictive value is set and attribution is enabled
- **THEN** the analysis raises a validation error naming both settings before any fitting

#### Scenario: Split interaction test
- **WHEN** a predictive value is set and the split interaction test is requested
- **THEN** the analysis raises a validation error naming both settings before any fitting

### Requirement: Real-data analysis offers within-stage permutation draws

The analysis parameters SHALL accept a permutation strata setting (`permutation_strata`: absent or `stage`). When it is `stage`, every permutation draw of the trajectory test SHALL exchange the reduced model's residuals only among samples of the same stage, as the simulation harness defines it, with the covariate-adjusted models and the residual correction of the analysis. The latent fit, the selected rank, the observed statistics, the latent scores and the stage means SHALL be those of the analysis without the setting. The setting SHALL combine with covariates, the latent adjustment, the residual correction, attribution, block weighting, sparsity and the measurement coordinates. An unknown value SHALL be rejected before any fitting. The setting SHALL be omitted from the resolved parameters while absent.

#### Scenario: Only the null moves

- **WHEN** one dataset is analysed with the same parameters and seed, once without the setting and once with `stage`
- **THEN** the selected rank, the held-out AUROC, the observed statistics, the latent scores, the loadings and the stage means are identical
- **AND** the p-values and the null summary of the second analysis are those of draws restricted within stage

#### Scenario: Equivalence with the harness

- **WHEN** the same data are analysed through the real-data entry point and through the simulation harness under `stage`, with the same parameters and seed
- **THEN** the latent matrices, statistics, p-values, rank and null summary are identical

#### Scenario: The case-study configuration equals the diagnosis's construction

- **WHEN** a dataset with covariates is analysed under `stage` and the `df` residual correction, and the predictive size-excess diagnosis's within-stage loop runs on that analysis's latent matrix, covariate-adjusted models and seed
- **THEN** the analysis's p-values equal the loop's exactly

#### Scenario: Absent setting

- **WHEN** no permutation strata are requested
- **THEN** every output equals the pre-change output, and the resolved parameters carry no strata key

#### Scenario: Unknown value

- **WHEN** the analysis parameters name the strata `group`
- **THEN** the analysis raises a validation error naming the value and the allowed values before any fitting

### Requirement: Real-data analysis records the permutation strata

When the permutation strata setting is set and permutations are drawn, the record SHALL carry `measurement.permutation_strata`, naming `stage` and each stage's sample count in the declared stage order. The key SHALL be absent while the setting is absent.

#### Scenario: Record contents

- **WHEN** an analysis of 80 samples in stages of 20, 20 and 40 runs under `stage` with permutations
- **THEN** `measurement.permutation_strata` names `stage` and the counts 20, 20 and 40 in the declared order

#### Scenario: No permutations

- **WHEN** the setting is `stage` and no permutation is requested
- **THEN** the analysis completes, the resolved parameters carry the setting, and the record has no `measurement.permutation_strata`

### Requirement: Within-stage draws are rejected with the split interaction test and the interaction scan

The analysis SHALL reject the permutation strata setting requested together with the split interaction test or with the per-feature interaction scan, before any fitting, naming both settings. Those tests draw their own unrestricted nulls, which is how they were validated.

#### Scenario: Split interaction test

- **WHEN** `stage` is set and the split interaction test is requested
- **THEN** the analysis raises a validation error naming both settings before any fitting

#### Scenario: Interaction scan

- **WHEN** `stage` is set and the interaction scan is requested
- **THEN** the analysis raises a validation error naming both settings before any fitting

### Requirement: motco analyze exposes within-stage draws

`motco analyze` SHALL accept `--permutation-strata stage`, absent by default, and pass it to the analysis. The command's summary SHALL name the strata when they are set. A rejected combination SHALL exit with the analysis's message.

#### Scenario: Flag given

- **WHEN** `motco analyze` runs with permutations and `--permutation-strata stage`
- **THEN** `result.json` carries `measurement.permutation_strata`, and its p-values equal those of the analysis called with the same setting and seed

#### Scenario: Flag absent

- **WHEN** `motco analyze` runs without the flag
- **THEN** every written file equals the pre-change output

#### Scenario: Flag with the interaction scan

- **WHEN** `motco analyze` runs with `--permutation-strata stage` and `--interaction-scan`
- **THEN** it exits with a message naming both settings and writes no output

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
