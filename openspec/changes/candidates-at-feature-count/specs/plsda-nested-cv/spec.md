# Spec Delta

## ADDED Requirements

### Requirement: One fit per inner fold serves every candidate rank of the dense path

Without a sparsity design, the inner loop SHALL fit each inner fold once, at the largest candidate rank, and SHALL score every lower candidate rank from that fit's leading components. Each candidate's held-out predictions, and so its AUROC, SHALL be bit for bit those of a separate fit at that rank. The table, the selected ranks and the returned models SHALL be byte-identical to those of the route that fits every candidate on its own.

#### Scenario: Leading components reproduce a separate fit
- **WHEN** an inner fold is fitted at the largest candidate rank and separately at each lower candidate rank, with and without the estimator's own scaling
- **THEN** each lower rank's held-out predictions from the leading components equal the separate fit's predictions exactly

#### Scenario: Outputs are unchanged
- **WHEN** `plsda_doubleCV` runs on the pinned identity inputs, at the defaults and under `scale`, `nuisance`, `strata` and `min_components`
- **THEN** its table and models equal the pinned ones

#### Scenario: One fit per inner fold
- **WHEN** `plsda_doubleCV` runs without a sparsity design with R repeats, K outer folds, V inner folds and more than one candidate rank
- **THEN** the inner loop makes R × K × V fits, not one per candidate

#### Scenario: A rank the fold cannot fit still fails
- **WHEN** the largest candidate rank exceeds what an inner training fold can fit
- **THEN** the cross-validation raises, as it did when that candidate was fitted on its own

### Requirement: One fit per inner fold and keep fraction serves every candidate rank of the sparse path

With a sparsity design, the inner loop SHALL fit each inner fold once per keep fraction of the ladder, at the largest candidate rank, and SHALL score every lower candidate rank at that fraction from that fit's leading components. Each candidate's held-out predictions SHALL be bit for bit those of a separate fit at that rank and fraction. The table, the selected ranks and fractions and the returned models SHALL be byte-identical to those of the route that fits every candidate on its own.

#### Scenario: Sparse leading components reproduce a separate sparse fit
- **WHEN** an inner fold is fitted sparse at one keep fraction below the full budget at the largest candidate rank, and separately at each lower candidate rank at that fraction, in the `joint` and the `block` scope
- **THEN** each lower rank's held-out predictions from the leading components equal the separate sparse fit's predictions exactly

#### Scenario: One fit per inner fold and keep fraction
- **WHEN** `plsda_doubleCV` runs with a sparsity design whose ladder holds F keep fractions, with R repeats, K outer folds, V inner folds and more than one candidate rank
- **THEN** the inner loop makes R × K × V × F fits, not one per (rank, keep fraction) candidate

#### Scenario: Sparse outputs are unchanged
- **WHEN** `plsda_doubleCV` runs with a sparsity design in either scope, alone and with `nuisance` and `strata`, serially and with a parallel inner loop
- **THEN** its table, with the `keep_fraction` column, and its models equal those of the route that fits every (rank, keep fraction) candidate on its own

#### Scenario: A rank the fold cannot fit still fails under sparsity
- **WHEN** the largest candidate rank exceeds what an inner training fold can fit, with a sparsity design
- **THEN** the cross-validation raises, as it did when that candidate was fitted on its own

## REMOVED Requirements

### Requirement: One fit per inner fold serves every candidate rank
**Reason**: Its last sentence and its scenario "A sparsity design keeps one fit per candidate" required a separate fit for every (rank, keep fraction) candidate. The rule now holds on the sparse path too, so the requirement is restated as the two above, one per path.
**Migration**: None. Every output of `plsda_doubleCV` is byte-identical, with and without a sparsity design; only the number of inner-loop fits under a sparsity design changes.
