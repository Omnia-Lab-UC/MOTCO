# Spec Delta

## ADDED Requirements

### Requirement: What many null features do to the measurement is documented

The measurement-visibility documentation SHALL state what features that carry no stage and no group signal do to the production measurement: to the size of `delta`, `angle` and `shape`, to the share of the stage program inside the fitted span, to the selected rank, and to the power of the trajectory test and of the per-feature interaction test. It SHALL cite the feature-count validation's verdict, its rates by width and its map.

#### Scenario: Reader asks whether size holds at many features per sample
- **WHEN** the reader asks whether the trajectory test holds its size when the features far outnumber the samples
- **THEN** the documentation states the validation's size reading at each width, with the features per sample of each design and the rates of `delta`, `angle` and `shape`

#### Scenario: Reader asks what null features cost
- **WHEN** the reader asks how much power the trajectory test keeps as null features are added
- **THEN** the documentation gives, by design and plant family, the cells that lost or gained against 658 features at each width, with the rates, the span capture and the selected rank

#### Scenario: Reader asks which analysis leads at many features
- **WHEN** the reader asks whether the trajectory test still detects differences the per-feature test does not
- **THEN** the documentation states the verdict and the label of every signal cell at the widest width read, and the same at the narrower one

#### Scenario: Reader places a cohort
- **WHEN** the reader has a cohort's sample size, its feature count after filtering and its held-out stage AUROC
- **THEN** the documentation says which simulated design and width are nearest in features per sample and stage signal, and what was read there

#### Scenario: Reader asks how far the result carries
- **WHEN** the reader asks whether the result holds for a real cohort
- **THEN** the documentation states that the added features are independent copies of the reference with its covariance and no signal, that noise shared across copies and a weak signal spread over many features were not simulated, and that no real cohort was read
