# Spec Delta

## Purpose

Defines the opt-in filter that keeps, within each omic block, the features associated with stage before the stage-PLS latent space is fitted. The filter is part of the fit, so it is refitted wherever the space is fitted, and it never reads the group × stage interaction the trajectory test tests.

## ADDED Requirements

### Requirement: Each feature is tested for association with stage, adjusted for the other reduced-model terms

Each feature SHALL be tested by the F test of the stage indicators in the linear model of that feature on an intercept, the stage indicators and the adjustment columns (the group indicator and any covariates), on the rows being fitted. The test SHALL NOT read the group × stage interaction. It SHALL be unchanged by an affine rescaling of the feature and by adjustment columns that repeat one another. A feature whose test is undefined (no residual variance on those rows) SHALL get no p-value, SHALL be dropped and SHALL be counted.

#### Scenario: The test is the nested-model F test
- **WHEN** a feature is tested with a group indicator and two covariates as adjustment columns
- **THEN** its statistic and p-value equal those of the F test comparing the model with and without the stage indicators, to 1e-10

#### Scenario: No adjustment columns
- **WHEN** features are tested with no adjustment column
- **THEN** each statistic and p-value equals the one-way analysis of variance of the feature across stages

#### Scenario: Rescaling a feature
- **WHEN** a feature is multiplied by a constant and shifted
- **THEN** its p-value is unchanged

#### Scenario: A constant feature
- **WHEN** a feature takes one value on the rows being fitted
- **THEN** it gets no p-value, is dropped and is counted as untested

### Requirement: Two cut rules, applied within each block

The filter SHALL keep features by one of two rules at a level in (0, 1], applied within each declared block:
- `p_value`: every tested feature whose p-value is below the level;
- `fdr`: every tested feature the Benjamini–Hochberg procedure rejects at the level among that block's tested features.

A block's cut SHALL NOT depend on another block's p-values. A block MAY keep no feature.

#### Scenario: The p-value rule
- **WHEN** the rule is `p_value` at level 0.01
- **THEN** exactly the tested features with p below 0.01 are kept

#### Scenario: The false-discovery rule is read per block
- **WHEN** the rule is `fdr` at level 0.05 on two blocks and the second block's values are replaced
- **THEN** the features kept in the first block are unchanged

#### Scenario: A block may keep nothing
- **WHEN** no feature of one block passes the cut and the other block keeps more features than the floor
- **THEN** the fit proceeds on the other block's kept features, and the summary reports zero kept for the first

### Requirement: A floor on the kept features, shared by every fit of one analysis

The filter SHALL take a floor: a number of features no smaller than the largest rank any fit of the analysis may ask for. A fit whose cut keeps fewer features than the floor SHALL keep the cut's features and the tested features with the next smallest p-values, across blocks, until the floor is met, and SHALL report that the cut was relaxed and how many features the cut alone kept. The kept features SHALL NOT depend on the rank being fitted. A fit with fewer tested features than the floor SHALL be rejected naming both counts.

#### Scenario: The cut keeps too few
- **WHEN** the floor is 19 and four features pass the cut
- **THEN** the 19 tested features with the smallest p-values are kept, and the fit reports a relaxed cut that alone kept four

#### Scenario: The kept features do not depend on the rank
- **WHEN** the same rows are fitted at rank 2 and at rank 10 under one floor
- **THEN** the kept features are the same

#### Scenario: Too few features to test
- **WHEN** fewer features have a p-value than the floor
- **THEN** the fit is rejected naming the tested count and the floor

### Requirement: The filter is part of the fit and exposes the PLS surface at full width

The fitted estimator SHALL test and cut the features on the rows it is fitted on, fit the stage-PLS components on the kept features, and expose the fitted surface of the ordinary PLS-DA estimator over every input feature, with zero weight, loading and rotation at each dropped feature, so that every consumer of a fitted PLS-DA model in MOTCO accepts it unchanged and new rows are transformed from the full feature set. Its scores and predictions SHALL equal those of the ordinary PLS-DA fit on the kept features alone. When every feature is kept it SHALL equal the ordinary fit exactly. It SHALL expose the kept features, each feature's statistic and p-value, and the per-block summary of the next requirement. The fit SHALL be deterministic.

#### Scenario: Equal to PLS on the kept features
- **WHEN** a filtered estimator and an ordinary PLS-DA on the kept columns are fitted on the same rows at the same rank
- **THEN** their scores and predictions are equal

#### Scenario: Dropped features carry nothing
- **WHEN** a dropped feature's values are changed in rows passed to the transformation
- **THEN** the latent coordinates of those rows are unchanged

#### Scenario: Every feature kept
- **WHEN** the cut keeps every feature
- **THEN** the fitted attributes equal those of the ordinary PLS-DA fit on the same rows bit for bit

#### Scenario: Consumers accept the filtered model
- **WHEN** a filtered estimator is handed to the latent map, the VIP computation, attribution, the split interaction test and the span-capture measurement
- **THEN** each runs without change, and the latent map's basis lies in the kept features

### Requirement: The fit summarizes each block

For each block the fitted estimator SHALL report the number of features tested, the number the cut kept, the number kept after the floor, under `p_value` the number expected by chance (the level times the number tested), and π̂0, the estimated share of tested features with no stage association: twice the share of tested p-values above 0.5, capped at 1. π̂0 SHALL be a description; no cut and no decision SHALL depend on it.

#### Scenario: A block of null features
- **WHEN** a block of 2,000 features with no stage association is filtered by `p_value` at level 0.01
- **THEN** its summary reports 2,000 tested, 20 expected by chance and a π̂0 near 1

#### Scenario: π̂0 changes no cut
- **WHEN** the same rows are filtered under either rule
- **THEN** the kept features are those the rule and the floor alone give, whatever π̂0 reads

### Requirement: Malformed filters are rejected before fitting

An unknown rule, a level outside (0, 1], a floor below the rank being fitted, adjustment rows that do not match the fitted rows, adjustment columns that leave no stage contrast estimable on the fitted rows, a block membership that does not cover every feature exactly once, or fewer than two stages on the fitted rows SHALL be rejected before any component is fitted, naming the offence.

#### Scenario: Level out of range
- **WHEN** a level of 0 or 1.5 is given
- **THEN** the filter is rejected naming the level, and nothing is fitted

#### Scenario: Stage confounded with the adjustment
- **WHEN** the adjustment columns span the stage indicators on the fitted rows
- **THEN** the filter is rejected naming the confounding, and nothing is fitted
