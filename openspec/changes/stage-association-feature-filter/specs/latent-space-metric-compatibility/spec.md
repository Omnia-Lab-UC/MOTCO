# Spec Delta

## ADDED Requirements

### Requirement: What the stage-association filter reads at many null features is documented

The measurement-visibility documentation SHALL state what the stage-association filter reads when features that carry no stage and no group signal are added: each filter arm's size at each width and on the SEA-AD anchor, its map against the per-feature test, what filtering costs at the reference width, the preference against the sparse fit with the cells left out of it, and the fit. It SHALL cite the stage-filter validation's verdict and SHALL keep the filter's limits beside it.

#### Scenario: Reader asks whether a filter holds size
- **WHEN** the reader asks whether the trajectory test holds its size after the features are filtered by stage association
- **THEN** the documentation states each arm's size reading at each width, with the features per sample of each design and the rates of `delta`, `angle` and `shape`, and the arm's reading on the SEA-AD anchor

#### Scenario: Reader asks what filtering costs when the features are few
- **WHEN** the reader asks whether filtering removes differences the unfiltered analysis detects
- **THEN** the documentation states, per arm, whether production leads it on any signal cell at 658 features, and names those cells by plant family

#### Scenario: Reader asks which to use at many features per sample
- **WHEN** the reader has a cohort with many more features than samples
- **THEN** the documentation states the preference the validation read between the filter and the sparse fit, the arm it names, the cells left out because the sparse ladder sat at its floor, and that both stay opt-in

#### Scenario: Reader asks how far the result carries
- **WHEN** the reader asks whether the filter can be used on a real cohort on this evidence
- **THEN** the documentation states that the added features are independent null copies, that the one real-noise reading is SEA-AD's two blocks at 125 features per donor, and that no intended cohort's blocks were read

### Requirement: The documentation says which supervised filters the test permits

The documentation SHALL state which label-using filters leave the trajectory test valid and which do not: a filter on the stage association, adjusted for the group and the covariates and refitted in every fit of the cross-validation, reads only the terms the permutation null holds fixed; a filter that reads the group × stage interaction (the interaction itself, stage within group, or any effect) selects on the tested term and is not permitted unless the selection and the fit are repeated in every draw. It SHALL state that a stage filter applied once before the analysis leaves the test's size intact and inflates the held-out stage AUROC, the reading by which a cohort is placed, so that the filter belongs inside the fit.

#### Scenario: Reader asks whether filtering by stage biases the test
- **WHEN** the reader asks whether keeping stage-associated features biases `delta`, `angle` or `shape`
- **THEN** the documentation gives the argument from the permutation null and the validation's size readings

#### Scenario: Reader asks whether to filter by the interaction
- **WHEN** the reader asks whether to keep the features with a group × stage interaction
- **THEN** the documentation states that this selects on the tested term and is not permitted, and points to the per-feature interaction scan for that question

#### Scenario: Reader filtered upstream
- **WHEN** the reader filtered by stage association before calling the analysis
- **THEN** the documentation states that the recorded held-out AUROC is then optimistic and that the option refits the filter inside every fold instead
