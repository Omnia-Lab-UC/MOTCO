# Spec Delta

## ADDED Requirements

### Requirement: What the measurement candidates read at many null features is documented

The measurement-visibility documentation SHALL state what `sparse_block`, `weighted` and `predictive_orthonormal` read when features that carry no stage and no group signal are added: each candidate's size at each width, its map against the per-feature test, its power against production on the same units, and its fit. It SHALL cite the candidate feature-count validation's verdict and SHALL keep every candidate's earlier limits beside it.

#### Scenario: Reader asks whether a candidate holds size at many features per sample
- **WHEN** the reader asks whether a candidate's test holds its size when the features far outnumber the samples
- **THEN** the documentation states the candidate's size reading at each width, with the features per sample of each design and the rates of `delta`, `angle` and `shape`

#### Scenario: Reader asks whether a candidate restores the trajectory test's leads
- **WHEN** the reader asks whether any candidate detects, at many null features, differences the per-feature test does not
- **THEN** the documentation states the run's verdict, each candidate's verdict and the cells it leads at the widest width read, by plant family, beside production's

#### Scenario: Reader asks what a candidate's fit keeps
- **WHEN** the reader asks why a candidate gains or does not
- **THEN** the documentation gives, by design and width, each candidate's selected rank and share of the stage program inside its span beside production's, and for the sparse fit its selected keep fraction and how often it sat at the ladder's floor

#### Scenario: Reader places a cohort
- **WHEN** the reader has a cohort's sample size, its feature count after filtering and its held-out stage AUROC
- **THEN** the documentation says what was read for each candidate at the nearest simulated design and width, and that at the case studies' stage signal no fit recovers the stage program once null features are added

#### Scenario: Reader asks how far the result carries
- **WHEN** the reader asks whether a candidate can be used on a real cohort on this evidence
- **THEN** the documentation states that the added features are independent null copies, that no real cohort was read, that the candidates stay opt-in, and each candidate's recorded limits: the sparse fit's size excess on the SEA-AD plasmode and its specificity at a weak stage effect, and the predictive coordinates' failures at unbalanced designs, at ADNI's design and under stage-unequal noise
