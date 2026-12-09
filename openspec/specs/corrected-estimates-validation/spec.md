# corrected-estimates-validation Specification

## Purpose

Reads the bias-corrected trajectory estimates and their intervals against known truths: on simulated data at equal and unequal dispersion, with covariates and with many null features, and on the null of two real exports. A predeclared decision states whether the estimates measure, whether their intervals cover, and under which noise trace a case study may report them.

## Requirements

### Requirement: Each unit reads every trace against the unit's truth

A unit SHALL be one dataset, standardized as the latent-space comparison standardizes `concat`, on which the package estimator runs once per trace (`pooled`, `group`, `cell`) with the unit's full model, LS-mean rows and contrast. Its truth SHALL be the statistics of the population stage means through the unit's own scalers. No permutation SHALL be drawn. A failure SHALL be recorded for the unit without aborting the shard.

#### Scenario: Record contents
- **WHEN** a unit runs
- **THEN** its record holds its seeds, the truth, and per trace the uncorrected and corrected statistics, their resolution, their intervals and the traces, and no feature value or sample-level value

#### Scenario: The uncorrected statistics are the harness's
- **WHEN** a unit's uncorrected `delta`, `angle` and `shape` are compared with the harness's statistics on the same features under net displacement
- **THEN** they agree within the pre-check's identity tolerances, and the unit fails otherwise

#### Scenario: Failed unit
- **WHEN** generation or the estimator fails for a unit
- **THEN** the unit is recorded as failed with the error, and the shard continues

### Requirement: The pre-check's units are rerun and must reproduce

The `simulation` profile SHALL rerun the pre-check's 4,400 units at their seeds through the package estimator and rebuild its cell table. The rebuilt table SHALL equal the committed `results/bias-corrected-trajectory-precheck-2026-12-03/cell_table.csv` byte for byte, with the committed file bound by sha256.

#### Scenario: Reproduction holds
- **WHEN** the reproduction block is merged
- **THEN** `reproduction.json` states that the rebuilt table equals the committed one, with both hashes

#### Scenario: The committed table changed
- **WHEN** the committed table's sha256 differs from the one in the settings
- **THEN** the driver exits naming the file, before any unit runs

### Requirement: The equal-dispersion family reads the comparison's designs on fresh units

The `equal` family SHALL run the latent-space comparison's three designs and fourteen cells at base seed 2044, which no committed run has used: 500 replicates per cell at `n200` and `seaad`, and 200 per cell at `seaad_weak`.

#### Scenario: Units
- **WHEN** the family is enumerated
- **THEN** it holds 16,800 units, and no unit's dataset seed equals a seed of the latent-space comparison or of the pre-check

#### Scenario: Designs are the parent's
- **WHEN** a design's generator parameters are compared with the latent-space comparison's committed settings
- **THEN** they are equal, and the parent's settings file is bound by sha256

### Requirement: Two families read unequal dispersion

The `group_dispersion` family SHALL run `n200` with the second group's noise SD scaled by 1.5 and by 2, at first-group shares of 0.5, 0.8 and 0.2, on the anchor, the magnitude cell and the in-span 45° rotation. The `stage_dispersion` family SHALL run `n200` and `seaad` under the candidate comparison's two strong stage patterns, on the anchor and the in-span 45° rotation. Both SHALL run 500 replicates per cell at base seed 2044.

#### Scenario: Group dispersion units
- **WHEN** the `group_dispersion` family is enumerated
- **THEN** it holds 9,000 units in six designs, each differing from `n200` only in `group_ratio` and `group_dispersion_scale`

#### Scenario: Stage dispersion units
- **WHEN** the `stage_dispersion` family is enumerated
- **THEN** it holds 4,000 units, and each design's `stage_dispersion_scale` is `last_narrow_strong` or `last_wide_strong` as the candidate comparison defines them

### Requirement: The covariate family reads the estimates with covariates in the model

The `covariates` family SHALL run the SEA-AD table with the covariate validation's construction, imported unchanged: its numeric and categorical covariates and their injection at its committed strengths. It SHALL run the anchor and the in-span 45° rotation at 500 replicates each. Each unit SHALL be read with the covariates in the model, which is judged, and without them, which is recorded.

#### Scenario: Truth under covariates
- **WHEN** a unit's truth is built
- **THEN** it is read from the population stage means through the unit's scalers, since the covariates' effect at the reference row is the same in every cell

#### Scenario: Both models are read
- **WHEN** a unit runs
- **THEN** its record holds the estimates with the covariate columns in the full model and the estimates without them, on the same features

### Requirement: The width family reads the estimates at 4 and 16 times the features

The `width` family SHALL run `n200` and `seaad` with `null_feature_copies` of 3 and 15, on the anchor and the 45° rotations at φ = 0 and φ = 90, at 500 replicates. A design SHALL keep its name and seeds at every width, so that a unit's reference features are those of the `equal` family's unit.

#### Scenario: Units
- **WHEN** the family is enumerated
- **THEN** it holds 6,000 units at 1,992 and 7,968 features on two blocks

#### Scenario: The datasets are nested
- **WHEN** the datasets of one design, cell and replicate are generated at widths 1, 4 and 16
- **THEN** their reference features are byte-identical

### Requirement: The real-noise profile reads the null on both exports

The `real_noise` profile SHALL read SEA-AD's astrocyte export and ADNI's metabolomics export in place under their parents' contracts, with the case studies' configurations and covariates and with group labels permuted within stage, so that every true difference is zero. It SHALL run 500 label draws on SEA-AD, and the ADNI anchor's units at 80, 200 and 500 participants and the full cohort, at their seeds.

#### Scenario: Units
- **WHEN** the profile is enumerated
- **THEN** it holds 500 SEA-AD units and 2,000 ADNI units, and each ADNI unit's participants and labels are those of the ADNI anchor's unit of the same design point and replicate

#### Scenario: The truth is the null
- **WHEN** a unit is read
- **THEN** its truth is a signed path-length difference of 0, an `angle` of 0° and a `shape` of 0

#### Scenario: A changed export is refused
- **WHEN** an export file's sha256 differs from the one its parent's committed settings bind
- **THEN** the driver exits naming the file, before any unit runs

#### Scenario: Nothing identifying is written
- **WHEN** the profile's records and tables are written
- **THEN** they hold seeds, counts and statistics only, and no donor identifier, label vector or donor-level value

### Requirement: Execution is resumable and bound to its settings

`run` SHALL write `settings.json` with its hash on first use and refuse to resume or merge under different settings, naming the differing keys. It SHALL shard its units, skip the units already recorded, and accept a replicate cap for a smoke. The decision rule's version SHALL be part of the settings and SHALL be amended only before any unit of the run exists.

#### Scenario: Resume
- **WHEN** `run` is started again in a directory holding recorded units
- **THEN** only the missing units run

#### Scenario: Different settings
- **WHEN** `run` or `merge` is started in a directory written under other settings
- **THEN** the driver exits naming the keys that differ

### Requirement: Merge writes the validation tables

`merge` SHALL write, per profile, the accounting of its units, a table with one row per family, design, cell, trace and statistic (units, resolved, truth, bias, spread, misses and median interval width), and the reproduction record. A unit recorded twice or missing SHALL be reported in the accounting.

#### Scenario: Tables
- **WHEN** a complete profile is merged
- **THEN** the estimate table, the accounting and, for `simulation`, `reproduction.json` are written, and the accounting reports no missing and no duplicate unit

### Requirement: Reproduction gates the decision

`decide` SHALL issue `reproduction_failed` and read nothing else when the pre-check's table did not reproduce or a profile is incomplete.

#### Scenario: Reproduction failed
- **WHEN** the rebuilt cell table differs from the committed one
- **THEN** the verdict is `reproduction_failed`, and no criterion is evaluated

### Requirement: Measurement is judged by the pre-check's rule on fresh units

On each of the eight 45° rotation cells of `n200` and `seaad` in the `equal` family, the `pooled` corrected `angle` SHALL measure when it is resolved in at least 95 % of the units, the median of its error is within 4.5°, and its absolute error is smaller than the uncorrected angle's on the same units by a one-sided Wilcoxon signed-rank test at 0.05 / 8. The verdict SHALL be `no_measurement` unless all eight cells measure.

#### Scenario: All cells measure
- **WHEN** every one of the eight cells passes the three conditions
- **THEN** the measurement criterion holds, and the decision goes on to coverage

#### Scenario: One cell does not measure
- **WHEN** one cell's median error is 5°
- **THEN** the verdict is `no_measurement`, and the decision records which cell and which condition

### Requirement: Coverage is judged per family and trace by the count-plus-ceiling rule

A resolved estimate SHALL miss when its interval excludes the truth. For each trace and each family it is judged in, the miss counts of the signed path-length difference, `angle` and `shape` SHALL be judged over the family's cells at a nominal 0.05 by the stage-span paper grade's `judge_rates`, imported unchanged. A reading with fewer than 100 resolved units SHALL be set aside and listed.

#### Scenario: A family holds
- **WHEN** a trace's miss counts in a family pass the count-plus-ceiling rule
- **THEN** the family holds for that trace

#### Scenario: Unresolved estimates claim nothing
- **WHEN** a statistic is unresolved in a unit
- **THEN** the unit counts neither as a miss nor as a resolved estimate for that statistic

#### Scenario: Too few resolved units
- **WHEN** a reading has 60 resolved units of 500
- **THEN** it is set aside, listed with its counts, and does not enter the family's rule

### Requirement: Each trace is judged in the families whose noise it models

Every trace SHALL be judged in `equal`, `covariates`, `width` and `real_noise`. `group` and `cell` SHALL also be judged in `group_dispersion`, and `cell` in `stage_dispersion`. A trace read in a family outside this list SHALL be tabulated there without entering its label.

#### Scenario: A trace outside its families
- **WHEN** the `pooled` trace is read in `group_dispersion`
- **THEN** its miss counts are tabulated and do not enter its label

#### Scenario: The cell trace is judged everywhere
- **WHEN** the `cell` trace's families are listed
- **THEN** they are `equal`, `covariates`, `width`, `real_noise`, `group_dispersion` and `stage_dispersion`

### Requirement: Usefulness is judged at the reference design

For each trace, the median width of the `angle` interval on each of `n200`'s four 45° rotation cells in the `equal` family SHALL be at most 1.5 times the width of an interval built from the real spread, 2·z times the standard deviation of the corrected angle's error over the cell's resolved units.

#### Scenario: Useful interval
- **WHEN** a trace's median width is 11° on a cell whose real-spread width is 10°
- **THEN** the cell passes for that trace

#### Scenario: Trivially wide interval
- **WHEN** a trace's median width is 20° on a cell whose real-spread width is 10°
- **THEN** the trace is labelled `uninformative`

### Requirement: Each trace receives one label

Each trace SHALL be labelled `validated` when coverage holds in every family it is judged in and usefulness holds, `simulation_only` when coverage fails in `real_noise` alone and usefulness holds, `uninformative` when coverage holds in every simulated family and usefulness fails, and `undercoverage` otherwise.

#### Scenario: Real noise alone fails
- **WHEN** a trace's coverage holds in every simulated family, fails in `real_noise`, and its usefulness holds
- **THEN** the trace is labelled `simulation_only`

#### Scenario: A simulated family fails
- **WHEN** the `pooled` trace's coverage fails in `width`
- **THEN** the trace is labelled `undercoverage`, whatever it reads on real noise

### Requirement: The decision issues one verdict with its consequence

The verdict SHALL be the first that applies of `reproduction_failed`, `no_measurement`, `estimates_validated` (a trace is `validated`), `simulation_only`, `uninformative` and `undercoverage`, the last three by the best label any trace reached. The decision file SHALL state the verdict's consequence.

#### Scenario: Validated
- **WHEN** the `cell` trace is `validated` and the other two are `undercoverage`
- **THEN** the verdict is `estimates_validated`, the decision names `cell` as the trace a case study may report, and the roadmap consequence closes open item 3

#### Scenario: Simulation only
- **WHEN** no trace is `validated` and one is `simulation_only`
- **THEN** the verdict is `simulation_only`, and the consequence states that intervals are not reported on real data and that the real-noise misses need their own diagnosis

#### Scenario: Rule version
- **WHEN** the decision file is written
- **THEN** it carries rule version 1, the settings hash, every criterion's readings and the families set aside

### Requirement: Descriptive tables never change the verdict

`decide` SHALL also write, outside the verdict: the share of resolved estimates by family, design and width; each trace's bias and interval width beside the other two on the same units; the uncorrected statistics' errors; the covariate family's readings without covariates; and the real-noise readings by export and design point.

#### Scenario: Descriptive only
- **WHEN** a descriptive table shows a trace with a narrower interval than the labelled one
- **THEN** the labels and the verdict are unchanged

### Requirement: The validation is reported in a dated report

The run SHALL leave committed aggregates under `results/corrected-estimates-<date>/` (settings, tables, reproduction, decision and provenance, no unit-level record of a real export) and a dated report under `docs/reports/` stating the verdict, each trace's label, each criterion's readings, the resolved shares and the limits of the real-noise reading.

#### Scenario: Report contents
- **WHEN** the report is read
- **THEN** it states the verdict and its consequence, the label of each trace, the families that held and failed, and that the real-noise families read the null only, on two exports that are convenience data
