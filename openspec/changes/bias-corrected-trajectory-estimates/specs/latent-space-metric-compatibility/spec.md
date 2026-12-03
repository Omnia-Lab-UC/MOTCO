# Spec Delta

## ADDED Requirements

### Requirement: The bias-corrected full-space estimates and their reading are documented

The measurement-visibility documentation SHALL state what the bias-corrected estimates measure: the path lengths, their difference, the net-displacement `angle` and `shape` of the two groups' stage means in the full standardized feature space, with the noise that the sample geometry adds removed in expectation. It SHALL state how an interval and an unresolved statistic are read, that the estimates are not a test, and the validation's verdict with each trace's label.

#### Scenario: Reader asks what the full feature space adds
- **WHEN** the reader asks how a difference outside the fitted span can be measured
- **THEN** the documentation states that the span's statistics cannot hold it, that the uncorrected full-space statistics read noise as geometry, with the uncorrected and corrected angles at no rotation and at a planted one, and that the corrected estimates read a rotation outside the span as well as one inside it

#### Scenario: Reader asks whether an estimate is a finding
- **WHEN** the reader has a corrected `angle` with its interval and a non-rejecting trajectory test
- **THEN** the documentation states that the estimates draw no permutation and return no p-value, that an interval excluding zero is not a rejection at the test's size, and that detection outside the span stays with the split interaction test

#### Scenario: Reader has an unresolved statistic
- **WHEN** a statistic is reported as unresolved
- **THEN** the documentation states that a squared length it depends on is not distinguishable from zero at the sample's noise, that no corrected value is given because the root of such a length reads the noise, and whether a net displacement or a stage step was the one not resolved

#### Scenario: Reader chooses a trace
- **WHEN** the reader asks whether to use one trace, one per group or one per cell
- **THEN** the documentation gives what each assumes about the noise dispersion, the validation's label for each, and the families in which each held or failed

#### Scenario: Reader asks how far the validation carries
- **WHEN** the reader asks whether the intervals hold on a real cohort
- **THEN** the documentation states that real noise was read at the null only, on SEA-AD's astrocyte export and ADNI's metabolomics export, that neither is the intended data, and that a real export has no population means against which a non-zero estimate could be checked
