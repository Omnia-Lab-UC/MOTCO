# Spec Delta

## ADDED Requirements

### Requirement: Checkpoints with many columns are measured in their row space

A geometry checkpoint whose group-stage means have more than 1,000 columns SHALL be measured on the coordinates of those means in an orthonormal basis of their own row space. Its path lengths, `delta`, `angle` and `shape` SHALL equal the values measured on the full columns to floating-point precision, under either orientation estimator. A checkpoint with 1,000 columns or fewer SHALL be computed as before this change, byte-identical.

#### Scenario: Row-space and full-column measurements agree
- **WHEN** a checkpoint with 1,316 columns is measured, and its means are also measured on the full columns
- **THEN** every path length and every pairwise `delta`, `angle` and `shape` agree to a relative tolerance of 1e-9

#### Scenario: Narrow checkpoints are unchanged
- **WHEN** diagnostics are calculated for a dataset with 658 features or fewer
- **THEN** every checkpoint value is byte-identical to the one computed before this change

#### Scenario: No decomposition of a columns-by-columns matrix
- **WHEN** a checkpoint with 10,528 columns is measured
- **THEN** no matrix with more entries than its rows times its columns is formed or decomposed

#### Scenario: Unavailable statistics stay unavailable
- **WHEN** a wide checkpoint has fewer than three stages, or a group with zero path length
- **THEN** `shape` or `angle` is marked unavailable exactly as on a narrow checkpoint
