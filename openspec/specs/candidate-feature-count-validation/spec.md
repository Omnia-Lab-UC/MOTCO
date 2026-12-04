# candidate-feature-count-validation Specification

## Purpose

Reads the measurement candidates (`sparse_block`, `weighted` and `predictive_orthonormal`) on the feature-count validation's widened designs, on the units production and the per-feature tests were read on. A predeclared decision states, per candidate, whether size holds at 4 and at 16 times the reference features and whether the candidate leads the per-feature test on any signal cell at the widest width.

## Requirements

### Requirement: Each unit is a feature-count validation unit with the candidates added

Every unit SHALL be a unit of the feature-count validation: its design name, cell, replicate, generator parameters, dataset seed and RRPP seed. The `baseline` arm SHALL be that validation's unit, evaluated as that validation evaluates it. Every candidate arm SHALL read the same dataset at the same RRPP seed, with net displacement and rank floor 2. A failure SHALL be recorded for its arm without aborting the shard.

#### Scenario: The baseline is the parent's unit
- **WHEN** the `baseline` arm of a unit runs
- **THEN** its record equals the feature-count validation driver's record for the same profile, width, design, cell and replicate, apart from timings

#### Scenario: Settings that are not the parent's are refused
- **WHEN** the settings rebuilt for a profile and width differ from the feature-count validation's committed settings for it
- **THEN** the driver refuses to build the profile-width and names the differing keys

#### Scenario: One line per unit and arm
- **WHEN** an arm selection runs after another on the same profile and width
- **THEN** its records are appended, each unit and arm is recorded once, and complete keys are skipped on resume

#### Scenario: Failed arm
- **WHEN** generation, fitting or evaluation fails for an arm of a unit
- **THEN** that arm is recorded as failed with the error, and the shard continues

### Requirement: The predictive arm is built on a refit at the unit's rank

The `predictive_orthonormal` arm SHALL measure on the predictive subspace of production refitted at the rank the unit's `baseline` recorded, with no second cross-validation, and SHALL be evaluated at the unit's RRPP seed. The refit's score statistics and p-values under the same draws SHALL equal the baseline's production ones; a unit where they differ SHALL be recorded as inconsistent, left out of the arm's rates and counted.

#### Scenario: No second cross-validation
- **WHEN** the `baseline` and `predictive_orthonormal` arms of a unit run
- **THEN** exactly one cross-validated fit is made, and the predictive arm records the baseline's rank

#### Scenario: The refit is the unit's fit
- **WHEN** the refit's `delta`, `angle` and `shape` and their p-values are compared with the baseline's production ones
- **THEN** they are equal, and the record says so

#### Scenario: Inconsistent unit
- **WHEN** the refit's statistics or p-values differ from the baseline's
- **THEN** the arm's record is marked inconsistent, it enters no rate, and the merge counts it by design and width

### Requirement: The own-fit arms are the candidate comparison's

The `weighted` and `sparse_block` arms SHALL each be one cross-validated fit and one evaluation, as the simulation-only candidate comparison runs them: production's parameters with only the integration settings changed, `equal_variance` block weighting for `weighted` and the `block` scope over the default keep-fraction ladder for `sparse_block`. Both SHALL be available on every design.

#### Scenario: Only the integration settings differ
- **WHEN** an own-fit arm's evaluation parameters are compared with the unit's production parameters
- **THEN** they differ only in the arm's integration settings

#### Scenario: The sparse arm records its selection
- **WHEN** a `sparse_block` arm completes
- **THEN** its record holds the selected rank, the selected keep fraction and the support by block

### Requirement: The designs, widths and seeds are the feature-count validation's

The run SHALL read the feature-count validation's three profiles at widths 1, 4 and 16, every design and cell that validation ran at each width, at 999 permutations with its replicate counts. Every arm SHALL be defined on every such unit. A design or cell left unrun for an arm SHALL be recorded in the decision with the reason.

#### Scenario: Units per arm
- **WHEN** the units are enumerated
- **THEN** there are 16,600 at width 1, 16,600 at width 4 and 12,600 at width 16 for each arm: 45,800

#### Scenario: A design left unrun for an arm
- **WHEN** an arm did not run a design at a width
- **THEN** its rows are marked `not_run`, the decision names the design, the width and the reason, and the arm's size family is formed over the designs it ran

#### Scenario: Seeds are the parent's
- **WHEN** the units of one design, cell and replicate are built at the three widths
- **THEN** their dataset seeds are equal, their RRPP seeds are equal, and both equal the feature-count validation's

### Requirement: The baseline must reproduce the feature-count validation at every width

For each profile and width, the baseline's rate table and paired table SHALL be built as the feature-count validation builds them and compared with that validation's committed tables. The comparison SHALL be exact on every row's available and rejected counts. A difference SHALL give the verdict `reproduction_failed`.

#### Scenario: Reproduction passes
- **WHEN** a profile-width's baseline units are merged
- **THEN** every row of its rate and paired tables equals the committed row, and the reproduction is recorded as passed

#### Scenario: Reproduction fails
- **WHEN** a row differs
- **THEN** the reproduction records the row with both counts, and the decision reads `reproduction_failed`

#### Scenario: A changed parent is refused
- **WHEN** a bound committed file of the feature-count validation has another sha256 than the settings recorded
- **THEN** `run`, `merge` and `decide` refuse, naming the file

### Requirement: Each candidate must reproduce the candidate comparison at width 1

At width 1, each candidate's counts of `delta`, `angle` and `shape` at p < 0.05 SHALL equal the simulation-only candidate comparison's committed rate table on every design and cell that comparison ran for the arm: `predictive_orthonormal` and `weighted` on `n80`, `n200`, `n500`, `n200_delta0.5` and `band_n320`, and `sparse_block` on `n200`, `n200_delta0.5` and `band_n320`. A difference SHALL give `reproduction_failed`.

#### Scenario: Rows compared
- **WHEN** the width-1 units of `core` and `band` are merged for every arm
- **THEN** 378 rows are compared for `predictive_orthonormal` and `weighted` together and 111 for `sparse_block`, and none is unresolved

#### Scenario: A candidate differs
- **WHEN** a candidate's available or rejected count differs from the committed one in a row
- **THEN** the reproduction records the row with both counts, and the decision reads `reproduction_failed`

#### Scenario: Wide widths wait for width 1
- **WHEN** a width-4 or width-16 profile is merged before both width-1 reproductions have passed
- **THEN** the merge refuses, unless it is asked to proceed unreproduced, which the accounting records

### Requirement: Size is judged per arm and width

For each candidate, `delta`, `angle` and `shape` at p < 0.05 on the anchor and the translation SHALL be judged by the count-plus-ceiling rule in the families `width_4` and `width_16`, over every design the arm ran at that width. `band_n80` SHALL enter an arm's families only when the arm's six width-1 readings of it hold as a family of their own. A reading with fewer than 450 available units SHALL be unavailable, and an unavailable reading SHALL fail its family.

#### Scenario: Family sizes
- **WHEN** an arm ran every design at a width and its `band_n80` reference holds
- **THEN** its family has 36 readings, 3 allowed above the bound and a ceiling of 41 rejections of 500

#### Scenario: A family over fewer designs
- **WHEN** an arm ran five of the six designs at a width, `band_n80` among them
- **THEN** its family has 30 readings, 3 allowed above the bound and a ceiling of 40 rejections of 500

#### Scenario: The reference fails
- **WHEN** an arm's width-1 readings of `band_n80` fail
- **THEN** the design leaves that arm's width families and its readings are reported apart

### Requirement: The map is read per arm against the admissible per-feature arms

At each width, each signal cell SHALL be labelled for each candidate from paired exact tests of the candidate's omnibus (smallest p ≤ 0.05 / 3) against each per-feature arm that holds size at that width, on the same units, with a margin of 0.10: `candidate_leads`, `baseline_leads` or `unresolved`. The level SHALL be 0.025 divided by 99 at width 16 and by 159 at widths 1 and 4, the signal cells times the three candidates.

#### Scenario: The rule is the parent's
- **WHEN** a candidate's labels are computed
- **THEN** they are the feature-count validation's labels for a table in which the candidate's omnibus stands in production's place, at the stated level

#### Scenario: Admissible arms
- **WHEN** the per-feature arms are judged on this run's controls
- **THEN** the map is read against those that hold size at that width, `fdr` and `total` being the candidates

#### Scenario: A difference below the margin
- **WHEN** a candidate's rate exceeds a per-feature arm's by less than 0.10
- **THEN** the cell is not `candidate_leads`, whatever the p-value

### Requirement: Each arm and the run receive a predeclared verdict

Each candidate SHALL receive, at width 16, the first that applies of `not_run`, `size_excess`, `restores_leads` (at least one cell `candidate_leads`), `baseline_leads` and `unresolved`. The run SHALL receive the first that applies of `reproduction_failed`, `candidate_restores` (an arm reads `restores_leads`), `baseline_leads`, `unresolved` and `size_excess` (every arm run at width 16 fails size). The rule SHALL carry a version and SHALL NOT be amended once a unit has run.

#### Scenario: Size comes first
- **WHEN** a candidate's `width_16` family fails and its map holds a `candidate_leads` cell
- **THEN** the arm reads `size_excess`, and its map is still recorded

#### Scenario: One arm restores
- **WHEN** one candidate holds size at width 16 and leads in one cell, and the others read `baseline_leads` or `size_excess`
- **THEN** the run reads `candidate_restores` and names the arm and the cell

#### Scenario: No arm holds size
- **WHEN** every candidate run at width 16 fails its `width_16` family
- **THEN** the run reads `size_excess`

#### Scenario: Every criterion is recorded
- **WHEN** the decision is written under any verdict
- **THEN** it holds every arm's size families, labels and verdict at widths 1, 4 and 16, and the verdict's consequence statement

### Requirement: Each candidate is compared with production and with its own narrower units

For each candidate and each signal cell at widths 4 and 16, the decision SHALL record the candidate against production on the same units, on the omnibus and on the cell's target statistic (`candidate_gains`, `candidate_loses` or `unresolved`, at 0.025 / 258 with the 0.10 margin), and the candidate against its own units at width 1 as the feature-count validation labels a width cost. Neither SHALL change a verdict.

#### Scenario: Pairing is within unit
- **WHEN** a candidate is compared with production in a cell
- **THEN** the pairs are the units of that design, cell and width, and a unit failed or inconsistent in either arm leaves the pair and is counted

#### Scenario: Recorded only
- **WHEN** a comparison's label is changed in a synthetic table
- **THEN** every arm's verdict and the run's verdict are unchanged

### Requirement: The fit is reported by design, width and arm

The merged tables SHALL give, for each design, width and arm, the selected rank's quantiles, the median held-out AUROC and the median share of the pooled stage program and of the population group difference inside the measured span. For `sparse_block` they SHALL also give the distribution of the selected keep fraction, the share of units at the smallest fraction of the ladder, and the support by block. The decision SHALL record the characterization grade of each arm per design and width.

#### Scenario: The ladder's floor
- **WHEN** the sparse arm's cell table is written
- **THEN** each design and width has the share of its units that selected the smallest keep fraction

#### Scenario: The grade does not decide
- **WHEN** an arm's grade changes in a synthetic table
- **THEN** no verdict changes

### Requirement: Execution is resumable, bound to its settings and tiered

The driver SHALL provide `run`, `merge` and `decide`, write one settings file per profile and width bound by hash, refuse a resume or merge under other settings by naming the keys, and resume complete unit-arm keys. Records SHALL hold seeds, statistics and counts only. The sparse arm's width-16 units of `n200`, `n200_delta0.5`, `n500` and `band_n320` MAY be left unrun when its readings of `n80` and `band_n80` at width 16 already fail its `width_16` family.

#### Scenario: Settings mismatch
- **WHEN** a directory written under other settings is resumed or merged
- **THEN** the driver exits naming the differing keys

#### Scenario: The stop
- **WHEN** the sparse arm's `width_16` readings in hand hold more exceedances than its family allows, or one above its ceiling, and its remaining width-16 units are not run
- **THEN** the arm reads `size_excess`, its map is recorded on the designs it ran, and the decision records that the stop was taken

### Requirement: The run leaves committed aggregates and a dated report

The run SHALL commit, under `results/candidate-feature-count-<date>/`, each profile-width's settings, tables, accounting and reproductions, the decision and its provenance, and SHALL leave per-unit records off the repository. A dated report SHALL state the verdict, each arm's size families and map at each width, the comparisons with production and with width 1, the fit by design, width and arm, the probe and the limits.

#### Scenario: Numbers are traceable
- **WHEN** the report quotes a rate, a count, a label or a fit descriptor
- **THEN** it can be read from a committed aggregate

#### Scenario: The decision regenerates
- **WHEN** `decide` is run on the committed aggregates, with no per-unit record present
- **THEN** it reproduces the committed decision byte for byte
