# Spec Delta

## MODIFIED Requirements

### Requirement: Real-data analysis accepts named omic blocks with declared unit transforms

The analysis SHALL accept one or more omic blocks, each identified by a caller-chosen name and holding a samples × features table with string feature names, together with a per-block unit transform that is either `identity` or `beta_to_mvalue` (the logit of methylation beta values). Blocks SHALL be processed in the order the caller declares them, and that order SHALL define the joint feature order, with every joint feature name prefixed by its block name so names cannot collide across blocks. Every block MUST have the same number of rows as the metadata, rows aligned to the metadata's sample identifiers in the same order, at least one feature, and only finite values; the analysis SHALL reject a violation with an error naming the block and the problem. The `beta_to_mvalue` transform SHALL reject values outside the open interval (0, 1). The analysis SHALL NOT normalize counts or impute values, and SHALL NOT remove a feature from a block: the blocks are taken in the units the caller supplies, and every supplied feature appears in every written table. Every supplied feature SHALL enter the latent fit unless the stage-association filter is requested, in which case the fit keeps the features that filter selects and nothing else changes in the blocks.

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

#### Scenario: No filter requested

- **WHEN** an analysis runs without the stage-association filter
- **THEN** every supplied feature enters the latent fit

## ADDED Requirements

### Requirement: Real-data analysis offers the stage-association filter

The analysis parameters SHALL accept a filter setting (rule `p_value` | `fdr`; a level in (0, 1], defaulting to 0.05). When set, the latent space SHALL be the filtered stage-PLS-DA: each feature tested for association with stage adjusted for the group and the declared covariates, the cut applied within each declared block, and the filter refitted in every fit of the cross-validation and applied to the full sample for the final fit. Attribution and the split interaction test SHALL run on that fit and read every feature; the interaction scan and the corrected estimates SHALL be unchanged by the setting. The setting SHALL be rejected before any fitting together with sparsity, block weighting, latent adjustment or latent coordinates, and for a malformed value, naming the offence. It SHALL be omitted from the resolved parameters while absent.

#### Scenario: Filtered analysis
- **WHEN** an analysis declares two blocks and three covariates and requests the `p_value` rule at 0.01
- **THEN** the latent space is fitted on the features whose stage association, adjusted for the group and the three covariates, has p below 0.01 within its block, and the trajectory statistics and p-values are measured in that space

#### Scenario: The scan and the corrected estimates are unchanged
- **WHEN** the same analysis runs with and without the filter, with the interaction scan and the corrected estimates requested
- **THEN** the scan's and the corrected estimates' outputs are equal in both runs

#### Scenario: Settings it does not compose with
- **WHEN** the filter is requested together with sparsity, block weighting, latent adjustment or latent coordinates
- **THEN** the analysis is rejected before any fitting, naming both settings

#### Scenario: Absent filter
- **WHEN** no filter is requested
- **THEN** every output equals the pre-change output, and the resolved parameters carry no filter key

### Requirement: Real-data analysis records the filter

When set, the record SHALL carry `latent.integration_params.feature_filter` and a `feature_filter` block after `latent` with the rule, the level, the floor, whether the cut was relaxed and, per block, the features tested, kept by the cut, kept after the floor, expected by chance under `p_value`, and π̂0. The written outputs SHALL gain `feature_filter.csv` with one row per supplied feature: its block, its name, its statistic, its p-value and whether it was kept. The written loadings SHALL show the dropped features at zero. Neither the block nor the file SHALL appear while absent.

#### Scenario: Record contents
- **WHEN** a filtered analysis is recorded
- **THEN** the `feature_filter` block names the rule, the level and the floor and gives each block's counts and π̂0, and `feature_filter.csv` has one row per supplied feature

#### Scenario: Nothing written while absent
- **WHEN** an analysis runs without the filter
- **THEN** the record has no `feature_filter` block and no `feature_filter.csv` is written

### Requirement: motco analyze exposes the stage-association filter

`motco analyze` SHALL accept `--feature-filter {p_value,fdr}` and an optional `--feature-filter-level` (a number in (0, 1], default 0.05), print the features kept per block beside the selected rank when given, and reject `--feature-filter-level` without `--feature-filter`.

#### Scenario: CLI round trip
- **WHEN** `motco analyze --feature-filter fdr --feature-filter-level 0.1` runs
- **THEN** the written record's `feature_filter.rule` is `fdr` and its level is 0.1

#### Scenario: Level without a rule
- **WHEN** `motco analyze --feature-filter-level 0.01` runs without `--feature-filter`
- **THEN** it exits with a message naming both options, and nothing is fitted
