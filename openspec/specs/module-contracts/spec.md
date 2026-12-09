# module-contracts Specification

## Purpose
Defines the public import surface of the `motco.stats` subpackage: which symbols each of the `design`, `trajectory`, `permutation` and `interaction` modules exports, that the flat `motco.stats` namespace keeps returning the same objects, and that the retired `sd` module stays unimportable.

## Requirements

### Requirement: design module exposes public symbols
`motco.stats.design` SHALL export `center_matrix`, `get_model_matrix`, and `build_ls_means`.

#### Scenario: Direct import from design submodule
- **WHEN** a caller does `from motco.stats.design import get_model_matrix`
- **THEN** the import succeeds and the function is callable

#### Scenario: Flat namespace unchanged
- **WHEN** a caller does `from motco.stats import get_model_matrix`
- **THEN** the import succeeds and returns the same object as the direct submodule import

### Requirement: trajectory module exposes public symbols
`motco.stats.trajectory` SHALL export `pair_difference`, `estimate_difference`, `estimate_betas`, and `get_observed_vectors`.

#### Scenario: Direct import from trajectory submodule
- **WHEN** a caller does `from motco.stats.trajectory import estimate_difference`
- **THEN** the import succeeds and the function is callable

### Requirement: permutation module exposes public symbols
`motco.stats.permutation` SHALL export `RRPP` and `residual_correction_scale`.

#### Scenario: Direct import from permutation submodule
- **WHEN** a caller does `from motco.stats.permutation import RRPP`
- **THEN** the import succeeds and the function is callable

#### Scenario: Residual-correction helper is importable
- **WHEN** a caller does `from motco.stats.permutation import residual_correction_scale`
- **THEN** the import succeeds and the function returns one multiplier per sample for a reduced model and a correction

### Requirement: sd module no longer exists
`motco.stats.sd` SHALL NOT be importable after this change.

#### Scenario: Direct import from sd fails
- **WHEN** a caller does `import motco.stats.sd`
- **THEN** an `ImportError` or `ModuleNotFoundError` is raised

### Requirement: interaction module exposes public symbols
`motco.stats.interaction` SHALL export `interaction_split_test`, `interaction_feature_scan` and their result types, and the flat `motco.stats` namespace SHALL return the same functions.

#### Scenario: Direct import from interaction submodule
- **WHEN** a caller does `from motco.stats.interaction import interaction_split_test`
- **THEN** the import succeeds and the function is callable

#### Scenario: Flat namespace returns the same object
- **WHEN** a caller does `from motco.stats import interaction_split_test`
- **THEN** the import succeeds and returns the same object as the direct submodule import

#### Scenario: The feature scan is exported from both paths
- **WHEN** a caller does `from motco.stats.interaction import interaction_feature_scan` and `from motco.stats import interaction_feature_scan`
- **THEN** both imports succeed and return the same callable object

### Requirement: sparse_pls module exposes public symbols
`motco.stats.sparse_pls` SHALL export `SparsePLSDA`, `SparsityDesign`, `SPARSITY_SCOPES` and `DEFAULT_KEEP_FRACTIONS`, and the flat `motco.stats` namespace SHALL return the same objects.

#### Scenario: Direct import from the sparse_pls submodule
- **WHEN** a caller does `from motco.stats.sparse_pls import SparsePLSDA`
- **THEN** the import succeeds and the class is instantiable

#### Scenario: Flat namespace returns the same object
- **WHEN** a caller does `from motco.stats import SparsePLSDA`
- **THEN** the import succeeds and returns the same object as the direct submodule import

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
