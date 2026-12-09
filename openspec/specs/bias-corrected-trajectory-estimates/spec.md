# bias-corrected-trajectory-estimates Specification

## Purpose

Measures two groups' stage trajectories in the full feature space with the noise of the sample geometry removed: the path lengths, their difference, the net-displacement angle and the shape distance are read from the Gram matrix of the LS-mean vectors minus its closed-form noise excess, each with an interval or a statement that it is not resolved. It measures and does not test.

## Requirements

### Requirement: The LS-mean Gram matrix and its noise excess are estimated from the full model

Given an outcome matrix, a full-rank model matrix and LS-mean rows, the estimator SHALL return the Gram matrix of the LS-mean vectors and an estimate of its expected excess over the population Gram. With one trace the excess SHALL be τ̂·L·(XᵀX)⁻¹·Lᵀ, with τ̂ the full model's residual sum of squares over n minus the model's rank. The corrected Gram SHALL be their difference.

#### Scenario: Definitions match direct computation
- **WHEN** the estimator runs on an outcome Y, model X and LS-mean rows L
- **THEN** the Gram equals (L·B̂)·(L·B̂)ᵀ, the trace equals the residual sum of squares over n − q, and the excess equals the trace times L·(XᵀX)⁻¹·Lᵀ, to a relative tolerance of 1e-10

#### Scenario: Noise-free data
- **WHEN** the outcome equals the model's fitted values exactly
- **THEN** the trace and the excess are zero to rounding, and the corrected Gram equals the Gram

#### Scenario: The corrected Gram is unbiased
- **WHEN** the corrected Gram is averaged over 2,000 datasets drawn at a fixed seed with known means and one covariance for every row
- **THEN** each of its entries is within 4 standard errors of the population Gram's, while the uncorrected Gram's diagonal is above it by more than 4

#### Scenario: Rank-deficient model
- **WHEN** the model matrix is not of full column rank
- **THEN** the estimator raises an error naming the rank and the column count, before any estimate

#### Scenario: The pre-check's numbers
- **WHEN** the estimator and the pre-check script's functions run on the same generated dataset, with and without group strata
- **THEN** their Gram matrices, excesses and traces agree to 1e-12

### Requirement: Trace strata give each stratum of the rows its own trace

With strata, one label per row, the estimator SHALL estimate one trace per stratum by solving E[RSS_s] = Σ_t (Σ_{i∈s, j∈t} P_ij²)·tr(Σ_t), with P the residual-maker, and SHALL build the excess as Σ_s tr(Σ_s)·W_s·W_sᵀ, with W = L·X⁺ restricted to the stratum's rows. The traces SHALL be returned in sorted label order.

#### Scenario: One stratum is the pooled trace
- **WHEN** every row carries the same label
- **THEN** the trace, the excess and the corrected Gram equal those of the estimator without strata, to a relative tolerance of 1e-12

#### Scenario: Unequal dispersion between groups
- **WHEN** the corrected Gram is averaged over 2,000 datasets in which the second group's noise SD is twice the first's, with the groups as strata
- **THEN** each entry is within 4 standard errors of the population Gram's, and the second group's trace is four times the first's within 4 standard errors

#### Scenario: Wrong number of labels
- **WHEN** the strata have a different length from the outcome's rows
- **THEN** the estimator raises an error naming both lengths

#### Scenario: A stratum without residual degrees of freedom
- **WHEN** a stratum's rows are fitted exactly by the model
- **THEN** the estimator raises an error naming the stratum, before any estimate

### Requirement: Trajectory statistics are read from a Gram matrix

From a Gram matrix of LS-mean vectors and a contrast listing each of two groups' rows in stage order, the estimator SHALL read each group's path length (the sum of the stage steps' lengths), their signed difference (first group minus second), `delta` (its absolute value), the cosine and the angle between the two net displacements, and the Procrustes distance of the two centred unit-size configurations.

#### Scenario: The uncorrected Gram gives the trajectory statistics
- **WHEN** the statistics are read from the uncorrected Gram of a dataset
- **THEN** `delta`, `angle` and `shape` equal those of `estimate_difference` on the same outcome, model, LS-mean rows and contrast under net displacement, to 1e-8 relative, 1e-4 degrees and 1e-6

#### Scenario: Rotations and translations of the features
- **WHEN** every row of the outcome is multiplied by one orthogonal matrix and shifted by one vector
- **THEN** every corrected and uncorrected statistic is unchanged to a relative tolerance of 1e-8

#### Scenario: More than two groups
- **WHEN** the contrast lists three groups
- **THEN** the estimator raises an error stating that it compares exactly two groups

### Requirement: A corrected matrix that is not a Gram matrix is read by stated rules

A corrected squared stage step below zero SHALL be read as zero. A corrected squared net displacement at or below zero SHALL leave the angle without a value. A corrected cosine beyond ±1 SHALL be clipped for the angle and returned unclipped beside it. A corrected configuration with a negative eigenvalue SHALL be projected onto the positive semi-definite cone, and one with no positive energy SHALL leave the shape without a value. The result SHALL count each of these readings.

#### Scenario: Negative squared step
- **WHEN** one corrected squared step is negative
- **THEN** it contributes zero to its group's path length, and the result counts one zeroed step

#### Scenario: Cosine above one
- **WHEN** the corrected cosine is 1.03
- **THEN** the angle reads 0°, the result gives the cosine as 1.03, and the clipped flag is set

#### Scenario: Non-positive net displacement
- **WHEN** one group's corrected squared net displacement is negative
- **THEN** the angle has no value

### Requirement: The delete-one jackknife is exact and stratified by cell

The estimator SHALL compute, for every sample, the corrected statistics of the data without that sample, with the model refitted and the traces re-estimated, and SHALL do so without refitting. Standard errors SHALL be the stratified jackknife's, Σ_c ((n_c − 1) / n_c)·Σ_{i∈c} (θ₍₋ᵢ₎ − θ̄_c)² over the group × stage cells c.

#### Scenario: Closed form against refits
- **WHEN** the delete-one corrected Gram matrices are compared with those obtained by deleting each row and running the estimator again, for a model with two covariates and under no strata, group strata and cell strata
- **THEN** they agree to a relative tolerance of 1e-10

#### Scenario: A cell too small
- **WHEN** a group × stage cell has two samples
- **THEN** the estimator raises an error naming the cell and the minimum of three, before any estimate

#### Scenario: A row of leverage one
- **WHEN** a row has leverage 1 in the model
- **THEN** the estimator raises an error stating that the row cannot be deleted

#### Scenario: Deterministic
- **WHEN** the estimator runs twice on the same inputs
- **THEN** every returned number is identical, and no random number is drawn

### Requirement: A statistic is reported only when its squared lengths are resolved

A corrected squared length SHALL be resolved when it is at least the resolution floor times its jackknife standard error. The angle SHALL be resolved when both groups' squared net displacements are. The path lengths, their signed difference, `delta` and `shape` SHALL be resolved when every squared stage step of both groups is. An unresolved statistic SHALL carry no corrected value and no interval, and the result SHALL give the reason.

#### Scenario: Unresolved net displacement
- **WHEN** one group's corrected squared net displacement is below the floor times its standard error
- **THEN** the angle is unresolved with the reason naming that group's net displacement, and it has no corrected value and no interval

#### Scenario: Unresolved step
- **WHEN** one stage step of one group is unresolved and both net displacements are resolved
- **THEN** the angle is reported with its interval, and the path lengths, their difference, `delta` and `shape` are unresolved with the reason naming the step

#### Scenario: Diagnostics are always given
- **WHEN** any statistic is unresolved
- **THEN** the result still gives every squared net displacement and squared step with its standard error and ratio, the floor, and the uncorrected statistics

#### Scenario: The floor is stated
- **WHEN** the estimator runs without a floor argument
- **THEN** it uses its documented default, and the result records the value

### Requirement: Resolved lengths, their difference and the shape carry a symmetric interval

For a resolved path length, signed path-length difference or `shape`, the estimator SHALL return the corrected estimate plus and minus the normal quantile of the requested level, 0.95 by default, times the jackknife standard error. The lower bound of a path length and of `shape` SHALL not be below zero. `delta` SHALL take the interval of the absolute value of the signed difference.

#### Scenario: Symmetric interval
- **WHEN** the signed difference is resolved with estimate 0.4 and standard error 0.5 at level 0.95
- **THEN** its interval is 0.4 ± 1.96·0.5, and `delta`'s interval runs from 0 to the larger absolute bound

#### Scenario: Shape near zero
- **WHEN** `shape` is resolved with estimate 0.02 and standard error 0.03
- **THEN** its interval runs from 0 to 0.02 + 1.96·0.03

#### Scenario: Level
- **WHEN** the level is 0.90
- **THEN** every interval uses the normal quantile 1.645

#### Scenario: Invalid level
- **WHEN** the level is not strictly between 0 and 1
- **THEN** the estimator raises an error before any estimate

### Requirement: The noise's effective degrees of freedom are estimated from the residual rows

The estimator SHALL estimate the effective degrees of freedom ν of the noise as the reciprocal of the trace of the squared unit-trace covariance, from the squared inner products of distinct residual rows, each row divided by the root of its stratum's trace, with the residual-maker's entries accounted for. ν̂ SHALL be kept between 1 and the residual degrees of freedom, and the result SHALL record it.

#### Scenario: Known spectrum
- **WHEN** ν̂ is averaged over 200 datasets drawn at a fixed seed whose row covariance has eigenvalues giving an effective rank of 8
- **THEN** the average is within 10 % of 8

#### Scenario: Isotropic noise
- **WHEN** 200 rows are drawn with an identity covariance on 50 features
- **THEN** ν̂ is within 15 % of 50

#### Scenario: More effective dimensions than residual degrees of freedom
- **WHEN** 80 rows are drawn with an identity covariance on 5,000 features
- **THEN** ν̂ equals the residual degrees of freedom

#### Scenario: Scale of the features
- **WHEN** the outcome is multiplied by a constant
- **THEN** ν̂ is unchanged to a relative tolerance of 1e-10

### Requirement: The angle's interval splits the cosine's error into a chi-square part and a normal part

For a resolved `angle` the estimator SHALL build the interval on the unclipped corrected cosine ĉ. With Δ the corrected minus the uncorrected cosine, u_lo and u_hi the chi-square quantiles of the level on ν̂ degrees of freedom over ν̂, and rest = max(SE² − 4·Δ²/ν̂, 0), the bounds SHALL be ĉ − √((Δ·(1 − u_lo))² + z²·rest) and ĉ + √((Δ·(u_hi − 1))² + z²·rest), mapped through the arccosine with the bounds clipped to ±1.

#### Scenario: Definition
- **WHEN** the corrected cosine is 0.70, the uncorrected one 0.64, the standard error 0.05 and ν̂ is 8, at level 0.95
- **THEN** the cosine's bounds equal the stated expressions with Δ = 0.06, u_lo = 0.272 and u_hi = 2.192, and the angle's interval is their arccosines in reverse order

#### Scenario: An angle of zero keeps an upper bound
- **WHEN** the corrected cosine is 1.01 and the uncorrected one 0.94
- **THEN** the angle reads 0°, its lower bound is 0° and its upper bound is above 0°

#### Scenario: Many degrees of freedom
- **WHEN** ν̂ is 5,000 and Δ is no larger than the standard error
- **THEN** the interval equals the symmetric interval ĉ ± z·SE to within 5 % of its width

#### Scenario: The correction did not raise the cosine
- **WHEN** Δ is at or below zero
- **THEN** the interval is the symmetric one, ĉ ± z·SE

### Requirement: The estimator measures and does not test

The estimator SHALL draw no permutation and return no p-value. Its result SHALL carry the uncorrected statistics, the corrected statistics with their resolution and intervals, the traces with their strata and sample counts, the level, the floor and the counts of zeroed, clipped and projected readings, and SHALL convert to a plain mapping of JSON-safe values.

#### Scenario: Result contents
- **WHEN** the estimator runs with group strata
- **THEN** the result's mapping holds two traces with their group labels and sample counts, each statistic's uncorrected value, corrected value, resolution and interval, and no key for a p-value

#### Scenario: JSON-safe
- **WHEN** the mapping of a result with an unresolved angle is serialized to JSON
- **THEN** serialization succeeds, and the unresolved values are null
