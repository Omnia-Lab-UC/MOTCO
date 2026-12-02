# Spec Delta

## ADDED Requirements

### Requirement: Fidelity is validated for a draw with no differential feature

The fidelity validation SHALL cover InterSIM run with no differential feature (`p.DMP` = 0) at a non-zero effect size, the model a null feature copy is drawn from. The numpy generator's draw with every differential indicator at zero SHALL be held to the statistic battery and criterion of the swept validation. The InterSIM side SHALL be a committed fixture of its own, and the swept fixture SHALL stay unchanged.

#### Scenario: The battery holds with no differential feature
- **WHEN** the validation is run for the cell with `p.DMP` = 0
- **THEN** for each omic and each compared statistic, the numpy generator's replicate mean at zero indicators falls within InterSIM's documented central interval

#### Scenario: The validation runs without R
- **WHEN** the validation runs in CI with no `Rscript` available
- **THEN** it compares the numpy generator against the committed fixture and passes without invoking R

#### Scenario: The fixture is reproducible with recorded provenance
- **WHEN** the fixture is regenerated
- **THEN** the committed R script reproduces it, and it records the InterSIM version, generation date, seed and parameters

#### Scenario: The swept fixture is unchanged
- **WHEN** this change is applied
- **THEN** the committed fixture of the `delta` × `p.DMP` grid is byte-identical to the one before it, and the swept validation passes unchanged
