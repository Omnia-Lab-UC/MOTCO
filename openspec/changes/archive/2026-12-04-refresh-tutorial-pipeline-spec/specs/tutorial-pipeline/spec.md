## MODIFIED Requirements

### Requirement: README quick-start section
`README.md` SHALL present `motco analyze` as the supported pipeline before any other command. It SHALL include a "Quick start" section with the four building-block commands on the pre-generated toy data, labelled as building blocks and not as the `motco analyze` measurement. It SHALL NOT claim a runtime R dependency, and SHALL give the InterSIM install instruction for regenerating the cached reference.

#### Scenario: Quick start commands are copy-pasteable
- **WHEN** a user follows the quick start commands in sequence from a clone
- **THEN** all four commands (`motco plsr`, `motco snf`, `motco de`, `motco simulate`) run without error using files in `examples/data/toy/`

#### Scenario: The supported pipeline is named first
- **WHEN** a reader opens `README.md`
- **THEN** the `motco analyze` example precedes the "Quick start" section, and the "Quick start" section states that it is not the `motco analyze` measurement

#### Scenario: No runtime R dependency is claimed
- **WHEN** the README describes `motco simulate`
- **THEN** it does not say that R or InterSIM is required to run it
