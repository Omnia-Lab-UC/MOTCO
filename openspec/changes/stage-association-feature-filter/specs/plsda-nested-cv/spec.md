# Spec Delta

## ADDED Requirements

### Requirement: Per-fit stage-association filtering in the nested CV

With a filter design (a rule, a level, optional adjustment rows aligned to the samples and optional block membership of the features), every fit of the double cross-validation (each inner fold's, each outer fold's and each per-repeat refit) SHALL filter the features on its own training rows, with those samples' adjustment rows, under one floor equal to the largest candidate rank. No held-out row SHALL enter a test that selects the features it is scored on. The candidate ranks, their order, the tie rules, the folds and the table's columns SHALL be those of the dense path. Each inner fold SHALL be fitted once, at the largest candidate rank, and every lower candidate rank SHALL be scored from that fit's leading components. The design SHALL be rejected before any fit together with a nuisance design or a sparsity design, when its adjustment rows do not match the samples, or when its block membership does not match the features. Without a filter design every output SHALL be byte-identical to the pre-change output.

#### Scenario: Held-out rows select nothing
- **WHEN** the feature values of one held-out fold are changed
- **THEN** the features kept by every fit that scores that fold are unchanged

#### Scenario: No optimism on features without a stage association
- **WHEN** features with no stage association are cross-validated with the `p_value` rule at 0.01
- **THEN** the mean held-out AUROC over the repeats is within 0.1 of 0.5, while filtering the same data once before an unfiltered cross-validation gives a mean above 0.8

#### Scenario: Every feature kept in every fit
- **WHEN** the level keeps every feature in every fit
- **THEN** the table and the models equal the dense run's

#### Scenario: One fit per inner fold
- **WHEN** the inner-loop fits of a filtered run with R repeats, K outer folds and V inner folds are counted
- **THEN** they number R × K × V

#### Scenario: Rejected with a nuisance or a sparsity design
- **WHEN** a filter design is given together with a nuisance design or a sparsity design
- **THEN** a `ValueError` naming both is raised before any fit

#### Scenario: Absent filter is byte-identical
- **WHEN** the double cross-validation runs without a filter design
- **THEN** its table and models equal those from before the option existed
