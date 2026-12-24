# Spec Delta

## ADDED Requirements

### Requirement: feature_filter module exposes public symbols
`motco.stats.feature_filter` SHALL export `StageFilteredPLSDA`, `FeatureFilterDesign`, `FEATURE_FILTER_RULES`, `stage_association_test` and `null_share`, and the flat `motco.stats` namespace SHALL return the same objects. The module SHALL import nothing from `motco.simulations`.

#### Scenario: Direct import from the feature_filter submodule
- **WHEN** a caller does `from motco.stats.feature_filter import StageFilteredPLSDA`
- **THEN** the import succeeds and the class is instantiable

#### Scenario: Flat namespace returns the same object
- **WHEN** a caller does `from motco.stats import StageFilteredPLSDA`
- **THEN** the import succeeds and returns the same object as the direct submodule import

#### Scenario: No dependency on the simulation package
- **WHEN** `motco.stats.feature_filter` is imported in a fresh interpreter
- **THEN** no `motco.simulations` module is loaded
