# Spec Delta

## ADDED Requirements

### Requirement: The stage-PLS space takes a stage-association filter on request

The harness SHALL accept a filter setting in the integration parameters (`feature_filter`: absent, or a rule `p_value` | `fdr` with a level in (0, 1]). When set, the production PLS space SHALL be cross-validated with the filter refitted in every fit and fitted at the selected rank with the filter applied to the full sample. The filter's adjustment columns SHALL be the group indicator and any covariates the caller's reduced model holds, and never a group × stage term. Block membership SHALL be taken from the measured blocks in concatenation order, and the floor SHALL be the largest candidate rank, or the forced rank when one is forced. The latent metadata SHALL record the rule, the level, the floor, whether the cut was relaxed and the per-block summary. The setting SHALL compose with the rank floor, a forced rank, block selection, within-stage draws and span capture. It SHALL be rejected before any preprocessing with an integration method other than `pls`, with a sparsity setting, with block weighting, with latent adjustment and with latent coordinates other than the scores, and for a malformed value, naming the offence. Absent, nothing changes and no metadata entry is written.

#### Scenario: Filtered evaluation
- **WHEN** an evaluation requests the `fdr` rule at 0.05 on methylation, expression and proteomics
- **THEN** the latent space is fitted on the features the full-sample filter keeps, the latent matrix has the selected rank's columns, and the metadata records the rule, the level, the floor and each block's tested and kept counts and π̂0

#### Scenario: The observed statistics and every draw share one fit
- **WHEN** a filtered evaluation runs its permutation test
- **THEN** the filter and the latent space are fitted once, on the observed data, and no draw refits either

#### Scenario: Other methods reject the setting
- **WHEN** `pca`, `concat`, `snf`, `pls_within_group` or `pls_residual_pca` integration is requested with a filter setting
- **THEN** the evaluation is rejected before any preprocessing, naming the method

#### Scenario: Settings it does not compose with
- **WHEN** a filter setting is given together with a sparsity setting, block weighting, latent adjustment or non-score latent coordinates
- **THEN** the evaluation is rejected before any preprocessing, naming both settings

#### Scenario: Absent filter is byte-identical
- **WHEN** an evaluation runs without the key
- **THEN** its record, cell identifier and signature equal those from before the key existed
