# feature-count-validation Specification

## Purpose
Reads the production trajectory test, and the per-feature interaction tests on the same units, as features that carry no stage and no group signal are added to committed simulated designs. A predeclared decision states whether size holds at 4 and at 16 times the reference features and which analysis leads at the widest width, and a map gives what each plant lost or gained against its own 658-feature dataset.

## Requirements

### Requirement: Each unit is the univariate baseline's unit on a widened dataset

Every unit SHALL be evaluated as the univariate baseline evaluates one: one dataset, one production stage-PLS fit with net displacement and rank floor 2, and every arm read at the unit's RRPP seed, with PCA at the production rank as the one recorded space. The dataset SHALL differ from its design's width-1 dataset only in `null_feature_copies`. A failure SHALL be recorded for the unit without aborting the shard.

#### Scenario: One cross-validation per unit
- **WHEN** a unit runs
- **THEN** exactly one cross-validated PLS fit is made, and the record of every arm the univariate baseline defines equals that driver's record for the same generator parameters, cell and seeds

#### Scenario: The width is the only change
- **WHEN** a design's generator parameters at width 4 or 16 are compared with its parameters at width 1
- **THEN** they differ only in `null_feature_copies`, 3 or 15, and the unit measures 2,632 or 10,528 features on three blocks

#### Scenario: Failed unit
- **WHEN** generation, fitting or an arm fails for a unit
- **THEN** the unit is recorded as failed with the error, and the shard continues

### Requirement: The widths of a design share its datasets and its permutations

A design SHALL keep its name at every width, so that a unit's dataset seed and RRPP seed are those of the same design, cell and replicate at width 1. The reference features of a unit's dataset SHALL therefore be its width-1 dataset, and the null copies at width 4 SHALL be the first three copies at width 16.

#### Scenario: Seeds do not depend on the width
- **WHEN** the units of one design, cell and replicate are built at widths 1, 4 and 16
- **THEN** their dataset seeds are equal and their RRPP seeds are equal, and for a committed design both equal the committed run's

#### Scenario: The datasets are nested
- **WHEN** the datasets of one design and replicate are generated at widths 1, 4 and 16
- **THEN** the reference features are byte-identical across the three, and the first three null copies are byte-identical at widths 4 and 16

### Requirement: The core profile reads the univariate baseline's stage-span designs

The `core` profile SHALL run the univariate baseline's four three-block designs, `n80`, `n200` and `n500` at stage effect 2.0 and `n200_delta0.5`, with that run's thirteen cells: the anchor and the translation at 500 replicates and eleven planted cells at 200, at 999 permutations. Every design SHALL run every cell at widths 1 and 4. At width 16, `n80`, `n200` and `n200_delta0.5` SHALL run every cell and `n500` its two controls only.

#### Scenario: Designs and units
- **WHEN** the profile enumerates its units
- **THEN** there are 12,800 units at width 1 and at width 4, 3,200 per design, and 10,600 at width 16

#### Scenario: Features per sample
- **WHEN** the designs are listed at width 16
- **THEN** `n80` holds 131.6 features per sample, the two designs at n = 200 hold 52.6 and `n500` holds 21.1

### Requirement: The band profile reads the case-study regime

The `band` profile SHALL run the stage-effect scaling run's `band_n320` (stage effect 0.05 at n = 320) with that run's eleven cells, the controls at 500 replicates and the nine planted cells at 200, at 999 permutations: every cell at widths 1 and 4, and the two controls only at width 16. Its generator parameters and cells SHALL be read from that run's committed settings.

#### Scenario: Designs and units
- **WHEN** the profile enumerates its units
- **THEN** there are 2,800 units at width 1 and at width 4, and 1,000 at width 16

#### Scenario: The stage effect is the committed one
- **WHEN** the design is built
- **THEN** its stage effect is the committed 0.05, and a changed settings file is refused by name

### Requirement: The small profile reads a null-only design with almost no stage signal

The `small` profile SHALL run `band_n80`, the band's stage effect at n = 80 with balanced groups, at widths 1, 4 and 16, with the anchor and the translation only, at 500 replicates and 999 permutations. Its name SHALL differ from every committed design's.

#### Scenario: Designs and units
- **WHEN** the profile enumerates its units
- **THEN** there are 1,000 units at each of the three widths, and no unit carries a group difference in trajectory

#### Scenario: Its width-1 reading is its own reference
- **WHEN** the design's controls at width 1 are judged
- **THEN** they form a family of six readings under the size rule, and the design enters the width families only if that family holds

### Requirement: Every committed design is rerun at width 1 and must reproduce

At width 1 the units of `core` and `band` SHALL be the committed runs' units, with their names, seeds and grade. For every design, cell and arm the available and rejected counts SHALL equal the committed rate tables exactly. The committed settings and tables of both parent runs SHALL be bound by sha256 and refused by name if changed.

#### Scenario: Reproduction holds
- **WHEN** every row of the five rerun designs matches the committed counts
- **THEN** the merge records the reproduction as passed with the number of rows compared

#### Scenario: Reproduction fails
- **WHEN** any row differs
- **THEN** the merge records the reproduction as failed and lists every differing row with both counts

#### Scenario: A changed parent is refused
- **WHEN** a bound parent file's sha256 differs from the settings'
- **THEN** `run`, `merge` and `decide` exit naming the file

### Requirement: Size is judged in one family per width

`delta`, `angle` and `shape`, each at p < 0.05, SHALL be judged on the control cells of every design under the count-plus-ceiling rule of the stage-span paper grade, in the families `width_4` and `width_16`. Each family SHALL hold the designs of `core` and `band`, and `band_n80` when its width-1 family holds. A reading with fewer than 450 available units SHALL be unavailable, and an unavailable reading SHALL fail its family.

#### Scenario: Family sizes
- **WHEN** `band_n80`'s width-1 family holds
- **THEN** each width family has 36 readings, of which 3 may exceed 34 rejections of 500 and none may exceed 41
- **AND** when it fails, each width family has 30 readings, of which 3 may exceed 34 and none 40, and `band_n80`'s readings are reported apart

#### Scenario: A family fails
- **WHEN** more readings of a family exceed the bound than a null run stays within, or one exceeds the family's ceiling
- **THEN** the family is recorded as failing with its failing readings

### Requirement: The map is the univariate baseline's, read at each width

At each width, every signal cell run at that width SHALL be labelled `production_leads`, `baseline_leads` or `unresolved` by the univariate baseline's rule: paired exact tests of the production omnibus against each per-feature arm that holds size at that width, at 0.025 divided by the number of signal cells, with a margin of 0.10. The per-feature arms `fdr` and `total` SHALL be admissible at a width when their controls hold under the size rule there.

#### Scenario: Signal cells per width
- **WHEN** the cells are counted
- **THEN** there are 53 signal cells at width 1 and at width 4, 44 of `core` and 9 of `band`, and 33 at width 16, those of `n80`, `n200` and `n200_delta0.5`

#### Scenario: An arm that fails size leaves the map
- **WHEN** `fdr` or `total` fails the size rule on a width's controls
- **THEN** no cell is labelled against it at that width, and the decision records the arm as inadmissible there

### Requirement: The verdict is predeclared and ordered

`decide` SHALL write a decision under rule version 1 whose verdict is the first that applies: `reproduction_failed`; `size_excess`, when a width family fails; `no_admissible_baseline`, when neither `fdr` nor `total` holds size at width 16; then, from the labels at width 16, `complementary` when each side leads in at least one cell, `production_leads` or `baseline_leads` when only one side does, and `unresolved` when neither does. Every criterion SHALL be recorded whatever the verdict.

#### Scenario: Each verdict is reachable
- **WHEN** the decision is applied to synthetic tables built for each case
- **THEN** it returns each of the seven verdicts, with the failing family, readings or rows named

#### Scenario: The narrower widths are recorded
- **WHEN** the verdict is read at width 16
- **THEN** the decision also records the labels at widths 1 and 4 and the verdict the same rule gives at each

#### Scenario: Size failing at one width only
- **WHEN** `width_16` fails and `width_4` holds
- **THEN** the verdict is `size_excess`, the decision names `width_16` as the narrowest failing width, and the width-4 labels are recorded

### Requirement: Costs and gains against width 1 are labelled within unit

For every signal cell run at width 4 or 16, the production omnibus, the cell's target statistic, `fdr` and `total` SHALL each be labelled `width_costs`, `width_gains` or `unresolved` against the same units at width 1, by paired exact tests on the units where the two widths disagree, at 0.025 divided by the number of pair-cells, with a margin of 0.10 on the paired difference in rate. The labels SHALL NOT change the verdict.

#### Scenario: Pair-cells
- **WHEN** the pair-cells are counted
- **THEN** there are 86, 53 at width 4 and 33 at width 16

#### Scenario: A cost needs the margin
- **WHEN** an arm's rate at width 16 is below its width-1 rate by less than 0.10
- **THEN** the pair-cell is `unresolved` for that arm whatever its exact p-value

#### Scenario: Pairs are units, not rates
- **WHEN** a pair-cell is tested
- **THEN** each pair is one design, cell and replicate read at the two widths, and a unit that failed at either width leaves the pair-cell and is counted

### Requirement: The fit and the recorded arms are reported by design and width

The decision SHALL record, by design and width and changing nothing: the selected rank's quantiles, the held-out stage AUROC, the share of the pooled stage program and of the population group difference inside the fitted span, the characterization grade under the univariate baseline's rule, each recorded arm's label under the size rule, every arm's rate per cell, and the `small` profile's rates.

#### Scenario: A recorded arm does not move the verdict
- **WHEN** the rates of `scan`, `span`, `complement` or `pca_matched` are changed in the merged tables
- **THEN** the verdict and the map are unchanged

#### Scenario: Capture by width
- **WHEN** the decision is written
- **THEN** each design has its median pooled-stage capture, median rank and median AUROC at widths 1, 4 and 16

### Requirement: Execution is resumable and bound to its settings

The driver SHALL provide `run`, `merge` and `decide`, bind each profile and width to a `settings.json` by hash, refuse a resume or merge under other settings naming the keys, resume complete units, and write records that hold seeds, statistics and counts only.

#### Scenario: Resume
- **WHEN** a shard is rerun after an interruption
- **THEN** complete units are skipped and the remaining ones run

#### Scenario: Settings mismatch
- **WHEN** a run or merge is attempted under settings that differ from the stored ones
- **THEN** it exits naming the differing keys

### Requirement: The run leaves committed aggregates and a dated report

The committed aggregates SHALL be the settings, the rate, paired and cell tables, the accounting, the reproduction, the decision and the provenance, per profile and width. A dated report SHALL state the verdict, each size family, the map at every width, the costs and gains, the fit by design and width, and the limits of the reading.

#### Scenario: Every reported number is in the aggregates
- **WHEN** the report quotes a rate, a count, a capture or a rank
- **THEN** the number can be read from a committed aggregate

#### Scenario: The limits are stated
- **WHEN** the report states the verdict
- **THEN** it states beside it that the added features are independent null copies of the reference, and that no real cohort was read
