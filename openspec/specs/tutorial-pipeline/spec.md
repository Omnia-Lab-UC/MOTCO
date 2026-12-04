# tutorial-pipeline Specification

## Purpose
Defines the user-facing onboarding path: an end-to-end example notebook and a README quick start that walk a new user through the complete MOTCO pipeline using the pre-generated toy dataset.

## Requirements

### Requirement: End-to-end notebook using toy data
`examples/motco_example.ipynb` SHALL be rewritten to demonstrate the complete MOTCO pipeline using the pre-generated toy dataset at `examples/data/toy/`. The notebook SHALL contain the following sections in order:

1. **Data generation** — shows the `motco simulate` command and notes the R + InterSIM dependency; loads the pre-generated data from `examples/data/toy/`.
2. **PLS-DA latent space** — demonstrates supervised dimension reduction: concatenates omics layers, runs `plsda_doubleCV` with `y = stage`, fits a final model, and produces a score matrix Y.
3. **SNF latent space** — demonstrates unsupervised integration as an alternative path to Y.
4. **Trajectory design** — loads pre-generated design files (`model_full.csv`, `model_reduced.csv`, `ls_means.csv`, `contrast.json`) from `examples/data/toy/`.
5. **Differential trajectory analysis** — runs `estimate_difference` and `RRPP` on Y from both integration paths; prints angle, delta, and p-values.
6. **Visualization** — uses `viz.py` (`plot_trajectory_from_data` or `plot_trajectories`) to render the group trajectories.

#### Scenario: Notebook runs to completion without errors
- **WHEN** the notebook is executed with `jupyter nbconvert --to notebook --execute`
- **THEN** all cells complete without exception and all output cells are populated

#### Scenario: PLS section uses stage as supervision signal
- **WHEN** the PLS section runs
- **THEN** the label passed to `plsda_doubleCV` is the `stage` column from `metadata.csv`, not the `group` column

#### Scenario: Both PLS and SNF paths produce a valid Y for de
- **WHEN** the notebook runs both integration sections
- **THEN** each produces a DataFrame with shape (n_samples, n_components) used as input to `estimate_difference`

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
