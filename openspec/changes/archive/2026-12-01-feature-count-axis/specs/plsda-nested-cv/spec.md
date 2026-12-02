# Spec Delta

## ADDED Requirements

### Requirement: One fit per inner fold serves every candidate rank

Without a sparsity design, the inner loop SHALL fit each inner fold once, at the largest candidate rank, and SHALL score every lower candidate rank from that fit's leading components. Each candidate's held-out predictions, and so its AUROC, SHALL be bit for bit those of a separate fit at that rank. The table, the selected ranks and the returned models SHALL be byte-identical to those produced before this change. With a sparsity design every candidate SHALL keep its own fit.

#### Scenario: Leading components reproduce a separate fit
- **WHEN** an inner fold is fitted at the largest candidate rank and separately at each lower candidate rank, with and without the estimator's own scaling
- **THEN** each lower rank's held-out predictions from the leading components equal the separate fit's predictions exactly

#### Scenario: Outputs are unchanged
- **WHEN** `plsda_doubleCV` runs on the pinned identity inputs, at the defaults and under `scale`, `nuisance`, `strata` and `min_components`
- **THEN** its table and models equal the pinned ones

#### Scenario: One fit per inner fold
- **WHEN** `plsda_doubleCV` runs without a sparsity design with R repeats, K outer folds, V inner folds and more than one candidate rank
- **THEN** the inner loop makes R × K × V fits, not one per candidate

#### Scenario: A sparsity design keeps one fit per candidate
- **WHEN** `plsda_doubleCV` runs with a sparsity design
- **THEN** every (rank, keep fraction) candidate is fitted on its own, and the table and models equal the pinned ones

#### Scenario: A rank the fold cannot fit still fails
- **WHEN** the largest candidate rank exceeds what an inner training fold can fit
- **THEN** the cross-validation raises, as it did when that candidate was fitted on its own

### Requirement: Inner-loop fits do not validate the predictors column by column

A fit of the inner loop, whose model is scored and discarded, SHALL receive its fold's predictors as the array the estimator would convert the fold's frame to, so that no per-column frame validation is repeated on every fit. The outer-fold scores and the per-repeat refits SHALL be fitted on the inputs they were fitted on before this change, and every output SHALL be byte-identical to the one produced before it.

#### Scenario: Inner-loop fits receive arrays
- **WHEN** `plsda_doubleCV` runs on a predictor frame, with or without a sparsity design
- **THEN** every inner-loop fit and its prediction receive arrays, with the values and memory layout of the frame's own conversion

#### Scenario: Returned models are fitted as before
- **WHEN** `plsda_doubleCV` returns on a predictor frame
- **THEN** each returned model equals the one returned before this change, fitted on the full-input array, so whether it records feature names is unchanged (it does not)
