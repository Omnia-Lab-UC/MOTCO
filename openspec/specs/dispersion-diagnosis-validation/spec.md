# dispersion-diagnosis-validation Specification

## Purpose
Reads where the excess that within-group permutation draws leave under unequal group dispersion comes from. The group-dispersion validation's own null units are measured again on a stage basis fitted to an independent sample of the same population, and a predeclared decision says whether the excess is produced by fitting the stage space on the measured sample.

## Requirements

### Requirement: Every unit is a committed null unit of the group-dispersion validation, evaluated as that validation evaluates it

Every unit SHALL be the zero-effect anchor of a design of the group-dispersion validation, under that design's name, generator parameters, seeds and grade (500 replicates, 999 permutations). It SHALL be evaluated as the group-dispersion validation evaluates one. A failure SHALL be recorded for the unit without aborting the shard.

#### Scenario: Same unit as the parent
- **WHEN** a unit runs
- **THEN** the record of every arm the group-dispersion validation defines equals that driver's record for the same design, cell and replicate

#### Scenario: Failed unit
- **WHEN** generation, fitting or a parent arm fails for a unit
- **THEN** the unit is recorded as failed with the error, and the shard continues

### Requirement: The designs cover equal dispersion, balanced unequal dispersion and unbalanced unequal dispersion

The run SHALL read sixteen designs of the group-dispersion validation: five at equal dispersion, seven with balanced groups at unequal dispersion, and four with unequal groups at unequal dispersion. The scale s is the second group's noise scale, and the share is the first group's.

#### Scenario: Designs and units
- **WHEN** the run enumerates its units
- **THEN** there are sixteen designs and 8,000 units

#### Scenario: Equal-dispersion designs
- **WHEN** the equal-dispersion designs are listed
- **THEN** they are n = 200 and δ = 2.0 at shares 0.5 and 0.8, and a share of 0.8 at n = 500 (δ = 2.0), at n = 200 with δ = 0.5 and at n = 320 with δ = 0.05

#### Scenario: Balanced designs at unequal dispersion
- **WHEN** the balanced designs at unequal dispersion are listed
- **THEN** they are n = 200 and δ = 2.0 at s = 1.25, 1.5 and 2, and s = 2 at n = 80 and n = 500 (δ = 2.0), at n = 200 with δ = 0.5 and at n = 320 with δ = 0.05

#### Scenario: Unbalanced designs at unequal dispersion
- **WHEN** the unbalanced designs at unequal dispersion are listed
- **THEN** they are n = 200 and δ = 2.0 at shares 0.8 and 0.2, each at s = 1.5 and 2

#### Scenario: No new design
- **WHEN** a design is built
- **THEN** its name, generator parameters, cell and both seeds equal those of the committed group-dispersion design of that name

### Requirement: Every design must reproduce its committed counts

For every design and every arm the group-dispersion validation defines, the available and rejected counts on the anchor SHALL equal that validation's committed tables exactly. Its committed settings and tables SHALL be bound by sha256 and refused by name if changed.

#### Scenario: Reproduction holds
- **WHEN** every compared row of every design matches the committed counts
- **THEN** the merge records the reproduction as passed with the number of rows compared

#### Scenario: Reproduction fails
- **WHEN** any row differs
- **THEN** the merge records the reproduction as failed and lists every differing row with both counts

#### Scenario: A changed parent is refused
- **WHEN** a bound parent file's sha256 differs from the settings'
- **THEN** `run`, `merge` and `decide` exit naming the file

### Requirement: The judged arm measures the unit's samples on a basis they did not fit

For every unit the driver SHALL fit the production stage space, at the unit's cross-validated rank and with no cross-validation, to an independent sample of the unit's population. It SHALL project the unit's own pooled-standardized features on that basis and read `delta`, `angle` and `shape` under draws restricted within group, at the unit's RRPP seed and with the harness's p-value rule.

#### Scenario: Same population, other noise
- **WHEN** the independent sample of a unit is built
- **THEN** its differential indicators, per-omic effects, cell sizes and dispersion scales equal the unit's
- **AND** its noise differs from the unit's dataset in every block

#### Scenario: The builder is the generator
- **WHEN** the independent sample's builder is handed the generator's own stream
- **THEN** it returns the unit's dataset exactly

#### Scenario: Only the basis changes
- **WHEN** the arm's path is run with the unit's own fitted basis in place of the independent one
- **THEN** its observed statistics equal the within-group arm's to numerical precision and its p-values equal them

#### Scenario: Failure of the arm
- **WHEN** the independent fit or its reading fails for a unit
- **THEN** the failure is recorded for this arm only, and the unit's other arms are kept

### Requirement: Two further arms are recorded on the same units

For every unit the driver SHALL also read `delta`, `angle` and `shape` (a) on the independent basis under unrestricted draws, and (b) with the unit's production statistics against a null in which every within-group draw permutes the reduced model's feature residuals and refits the stage space at the unit's rank. Both SHALL use the unit's RRPP seed. They SHALL be recorded and SHALL NOT bear on the verdict.

#### Scenario: One stratum is the unrestricted null
- **WHEN** the independent basis is read with every sample in one stratum
- **THEN** its p-values equal those of unrestricted draws at the same seed exactly

#### Scenario: The refit reproduces production on the unpermuted features
- **WHEN** the refit arm fits the unit's unpermuted features
- **THEN** its statistics equal the production arm's exactly
- **AND** a unit where they differ is marked inconsistent for that arm and leaves its rates

#### Scenario: The refit arm draws what the within-group arm draws
- **WHEN** the refit arm and the within-group arm run at a unit's RRPP seed
- **THEN** their permutation indices are equal draw by draw

#### Scenario: Without the refit the arm is the within-group arm
- **WHEN** each draw's features are projected on the unit's fixed basis instead of refitted
- **THEN** the null statistics equal the within-group arm's to numerical precision

### Requirement: Size of the judged arm is judged in three families

Size SHALL be judged on `delta`, `angle` and `shape` of the judged arm, each at p < 0.05, under the stage-span paper grade's count-plus-ceiling rule, in three families: `control`, the five designs at equal dispersion (m = 15); `balanced`, the seven balanced designs at unequal dispersion (m = 21); and `unbalanced`, the four designs with unequal groups at unequal dispersion (m = 12).

#### Scenario: Family membership
- **WHEN** the families are assembled
- **THEN** every design enters exactly one family with three readings

#### Scenario: A design short of units fails its family
- **WHEN** a design has fewer than 450 available units for a statistic of the judged arm
- **THEN** that reading is listed as unavailable and its family does not hold

### Requirement: The verdict follows a fixed order

The decision SHALL be `reproduction_failed` when any design differs from its committed counts; otherwise `reference_failed` when `control` fails; otherwise `excess_remains` when `balanced` fails; otherwise `unbalanced_excess_remains` when `unbalanced` fails; otherwise `in_sample_fit`. Every family SHALL be recorded whatever the verdict, with the rule version.

#### Scenario: The independent basis is no reference
- **WHEN** the reproduction passes and `control` fails
- **THEN** the verdict is `reference_failed`, and the decision states that nothing is read about the source of the excess

#### Scenario: The excess survives an independent basis
- **WHEN** the reproduction passes, `control` holds and `balanced` fails
- **THEN** the verdict is `excess_remains`

#### Scenario: The excess survives where the groups are unequal
- **WHEN** the reproduction passes, `control` and `balanced` hold and `unbalanced` fails
- **THEN** the verdict is `unbalanced_excess_remains`

#### Scenario: The excess is the in-sample fit's
- **WHEN** the reproduction passes and the three families hold
- **THEN** the verdict is `in_sample_fit`

### Requirement: The in-sample reading and the path lengths are reported beside the verdict

Beside the verdict the decision SHALL report the label, by the same rule and families, of the within-group arm on the unit's own fitted basis, from this run's records. For every design it SHALL report both bases' counts by statistic, each basis's path-length and dispersion readings, and the selected rank and held-out AUROC. None of these SHALL bear on the verdict.

#### Scenario: Both bases side by side
- **WHEN** the decision is written
- **THEN** each design lists the in-sample and the independent-basis counts of `delta`, `angle` and `shape` under within-group draws

#### Scenario: Path-length readings
- **WHEN** a design's readings are reported for a basis
- **THEN** they give the second group's path length over the first's minus one (its mean, its median and the share of units above zero), the ratio of the two groups' within-cell dispersion of the coordinates, and the mean path length

#### Scenario: Path lengths agree with the statistic
- **WHEN** a unit's two path lengths are recorded for a basis
- **THEN** the absolute value of their difference equals the unit's `delta` in that basis to numerical precision

### Requirement: Recorded arms are labelled and not judged

The omnibus, `scan`, `fdr`, `total`, `span`, `complement`, `pca_matched`, the independent basis under unrestricted draws and the refit arm SHALL each be given a size label per family under the same rule, with every arm's rate per design. They SHALL NOT bear on the verdict.

#### Scenario: Recorded arms are outside the decision
- **WHEN** the decision is computed with a recorded arm's rates changed
- **THEN** the verdict is unchanged

### Requirement: Runs are resumable and bound to their settings

The driver SHALL provide `run`, `merge` and `decide`. Settings SHALL be written with a hash, and a resume or a merge under different settings SHALL exit naming the differing keys. Units SHALL be sharded round-robin, complete units SHALL be skipped on resume, and records SHALL hold seeds, statistics and counts only.

#### Scenario: Resume skips complete units
- **WHEN** a shard is rerun after an interruption
- **THEN** units whose records are complete are not evaluated again

#### Scenario: Other settings are refused
- **WHEN** `run` or `merge` is invoked on a directory whose stored settings differ
- **THEN** it exits naming the differing keys

### Requirement: Findings are reported with provenance and limits

The run SHALL produce a dated report and committed aggregates: settings, rate and cell tables, the arms' accounting, the reproduction, the decision and provenance. Every number the report quotes SHALL be readable from a committed aggregate, and the report SHALL state its limits beside the verdict.

#### Scenario: Numbers trace to aggregates
- **WHEN** the report quotes a rate, a count, a path-length reading or a label
- **THEN** the value is in a committed CSV or JSON file under the run's results directory

#### Scenario: Limits are stated
- **WHEN** the report states the verdict
- **THEN** it states that the readings hold for simulated Gaussian noise with one scale on every feature of one group, three stages and no covariates, and that every unit is a null unit, so no arm's power was read
- **AND** it states that the independent basis needs a second sample of the population, which no cohort has, and that the decision rule was written after a pre-check that saw rejection rates
- **AND** it states what the verdict changes in the documentation and the roadmap
