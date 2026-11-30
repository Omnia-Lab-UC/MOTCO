# Spec Delta

## ADDED Requirements

### Requirement: The source of the excess under unequal group dispersion is documented

The measurement-visibility documentation SHALL state the dispersion diagnosis's verdict: whether the excess that within-group draws leave under unequal group dispersion is produced by fitting the stage space on the measured sample. It SHALL give, by family, the rates on a basis the measured samples did not fit beside the rates on their own fitted basis, and SHALL say what the verdict means for a permutation null that keeps the fitted basis fixed.

#### Scenario: Reader asks why draws within group do not restore `delta`
- **WHEN** the reader asks why a null that keeps each group's own dispersion still rejects
- **THEN** the documentation gives the verdict, the two bases' rates under within-group draws by family, and the second group's path-length excess in each basis

#### Scenario: Reader asks whether refitting inside the permutation holds size
- **WHEN** the reader asks whether a null that refits the stage space in every draw holds size under unequal dispersion
- **THEN** the documentation gives the recorded arm's label by family and states that it was recorded and not judged, that its power was not read, and that it is not a package option of the harness or of `motco analyze`

#### Scenario: Reader asks whether a cohort can use an independent basis
- **WHEN** the reader asks whether the judged arm is an analysis a cohort can run
- **THEN** the documentation states that the arm needs a second sample of the same population, that it was read to locate the excess and not as a remedy, and that a split-sample version was not read

#### Scenario: Reader asks how far the result carries
- **WHEN** the reader asks whether the result holds for a real cohort
- **THEN** the documentation states that it was read in simulation on null data with Gaussian noise, one scale applied to every feature of one group, three stages and no covariates, and that no real cohort's dispersion was read
