# Spec Delta

## ADDED Requirements

### Requirement: corrected module exposes public symbols
`motco.stats.corrected` SHALL export `ls_mean_gram`, `gram_statistics`, `estimate_corrected_difference` and their result types, and the flat `motco.stats` namespace SHALL return the same objects.

#### Scenario: Direct import from corrected submodule
- **WHEN** a caller does `from motco.stats.corrected import estimate_corrected_difference`
- **THEN** the import succeeds and the function is callable

#### Scenario: Flat namespace returns the same object
- **WHEN** a caller does `from motco.stats import estimate_corrected_difference`, `from motco.stats import ls_mean_gram` and `from motco.stats import gram_statistics`
- **THEN** each import succeeds and returns the same object as the direct submodule import

#### Scenario: The trajectory module is unchanged
- **WHEN** a caller imports `estimate_difference`, `pair_difference`, `estimate_betas` and `get_observed_vectors` from `motco.stats.trajectory`
- **THEN** the imports succeed as before, and none of those functions accepts a correction setting
