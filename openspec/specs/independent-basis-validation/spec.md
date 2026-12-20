# independent-basis-validation Specification

## Purpose

Reads whether a stage basis the measured samples did not fit holds size where the stage effect is weak, and what takes `angle` above its size there. Fresh null units are measured on their own fitted basis and on a basis fitted to an independent sample of the same population, under Freedman–Lane draws and under draws about the population means, and a predeclared decision says whether the excess of the dispersion diagnosis belongs to the basis or to the permutation null.

## Requirements

### Requirement: Judged units are fresh null units, and the failing committed designs are rerun as a gate

The run SHALL read two kinds of null unit, each the zero-effect anchor on three blocks and three stages at 999 permutations. Gate units SHALL be the dispersion diagnosis's designs `band_n320_r0.8` and `band_n320_r0.5_s2`, under their names, generators, seeds and grade (500 replicates), evaluated as that diagnosis evaluates them. Fresh units SHALL be six designs under names no committed run uses, at 1,000 replicates each. No judged reading SHALL come from a gate unit.

#### Scenario: Fresh designs
- **WHEN** the fresh designs are listed
- **THEN** they are the band's generator (n = 320, δ = 0.05) at a share of 0.8 with equal dispersion, at a share of 0.5 with equal dispersion and at a share of 0.5 with the second group's noise scale at 2, and the band's generator at a share of 0.8 with equal dispersion and δ replaced by 0.1, 0.2 and 0.5

#### Scenario: No fresh seed is a committed seed
- **WHEN** a fresh unit's generator, RRPP and basis seeds are computed
- **THEN** none equals a seed of the dispersion diagnosis or of the group-dispersion validation

#### Scenario: Same unit as the parent on the gate
- **WHEN** a gate unit runs
- **THEN** the record of every arm the dispersion diagnosis defines equals that driver's record for the same design, cell and replicate

#### Scenario: Failed unit
- **WHEN** generation, fitting or the production evaluation fails for a unit
- **THEN** the unit is recorded as failed with the error, and the shard continues

### Requirement: The gate designs must reproduce their committed counts

For both gate designs and every arm the dispersion diagnosis defines, the available and rejected counts SHALL equal that diagnosis's committed tables exactly. Its committed settings and tables SHALL be bound by sha256 and refused by name if changed.

#### Scenario: Reproduction holds
- **WHEN** every compared row of both designs matches the committed counts
- **THEN** the merge records the reproduction as passed with the number of rows compared

#### Scenario: Reproduction fails
- **WHEN** any row differs
- **THEN** the merge records the reproduction as failed and lists every differing row with both counts

#### Scenario: A changed parent is refused
- **WHEN** a bound parent file's sha256 differs from the settings'
- **THEN** `run`, `merge` and `decide` exit naming the file

### Requirement: Every unit is measured on its own basis and on a basis it did not fit

For every unit the driver SHALL read `delta`, `angle` and `shape` on the unit's production scores and on the projection of its pooled-standardized features by a production fit of an independent sample of the unit's population. The independent sample SHALL be the dispersion diagnosis's, built by its builder at its basis seed, and SHALL be fitted at the unit's cross-validated rank with no cross-validation. The same independent sample SHALL also be fitted at ranks 2 and 19.

#### Scenario: The independent basis is the diagnosis's
- **WHEN** a gate unit's independent basis is built
- **THEN** its observed statistics equal the dispersion diagnosis's for that unit exactly

#### Scenario: Fixed ranks share the sample
- **WHEN** the independent sample is fitted at ranks 2 and 19
- **THEN** the sample is the one fitted at the cross-validated rank

#### Scenario: Failure of the independent basis
- **WHEN** an independent fit or its reading fails for a unit
- **THEN** the failure is recorded for that basis only, and the unit's other readings are kept

### Requirement: Each basis is read under draws that share one set of permutation indices

On each basis the observed statistics SHALL be compared with null statistics from 999 draws at the unit's RRPP seed, with the harness's p-value rule. The nulls SHALL be `fl_within`, `fl_unrestricted`, `population_means`, `population_null` and `exchange`. Every null that draws within group SHALL use the indices `RRPP(..., strata=<group>)` draws at that seed.

#### Scenario: What each null permutes
- **WHEN** a null's draw is built
- **THEN** `fl_within` and `fl_unrestricted` are the reduced model's fitted values plus its residuals, permuted within group and with no restriction
- **AND** `population_means` is the projected population cell means plus the reduced model's residuals permuted within group
- **AND** `population_null` is the projected population cell means plus the samples' deviations from them, permuted within group
- **AND** `exchange` is the rows of the coordinates permuted within stage

#### Scenario: Which basis carries which null
- **WHEN** a unit's readings are listed
- **THEN** the independent basis at the cross-validated rank carries all five nulls, the own basis `fl_within`, `fl_unrestricted` and `exchange`, and the independent basis at each fixed rank `fl_within` and `population_null`

#### Scenario: The Freedman–Lane draws are RRPP's
- **WHEN** `fl_within` and `fl_unrestricted` are read on a basis
- **THEN** their p-values equal those of `RRPP` with the group strata and with one stratum at the unit's seed exactly

#### Scenario: The own basis under unrestricted draws is production
- **WHEN** `fl_unrestricted` is read on the own basis
- **THEN** its statistics and p-values equal the unit's production record exactly

#### Scenario: The population means are the generator's
- **WHEN** the population cell means of a unit are projected
- **THEN** they are the dataset's population trajectories under the unit's own preprocessing
- **AND** in a test they agree with the cell means of a large independent sample within its sampling error

#### Scenario: With the fitted values in place of the population means the null is Freedman–Lane's
- **WHEN** `population_means` is run with the reduced model's fitted values in place of the population means
- **THEN** its null statistics equal `fl_within`'s to numerical precision

#### Scenario: The exchange keeps every stage's rows
- **WHEN** a draw of `exchange` is taken
- **THEN** every row's stage is unchanged and the stage means pooled over the groups equal the observed ones

### Requirement: The common trajectory is recorded in the data and in every null

For every unit and basis the driver SHALL record the squared length of the net displacement pooled over the two groups: in the observed LS means, in the projected population means and as the mean over the draws of each null. It SHALL record each group's path length and within-cell dispersion as the dispersion diagnosis does.

#### Scenario: Path lengths agree with the statistic
- **WHEN** a unit's two path lengths are recorded for a basis
- **THEN** the absolute value of their difference equals the unit's `delta` in that basis to numerical precision

### Requirement: Size is judged in two families on the fresh units

Size SHALL be judged on `delta`, `angle` and `shape` at p < 0.05 under the stage-span paper grade's count-plus-ceiling rule, on the independent basis at the cross-validated rank, in two families: `reference`, the `population_null` readings of the six fresh designs (m = 18); and `replication`, the `fl_within` readings of the three fresh designs at δ = 0.05 (m = 9). A reading with fewer than 900 available units of 1,000 SHALL be unavailable and fail its family.

#### Scenario: Family membership
- **WHEN** the families are assembled
- **THEN** `reference` holds three readings of each fresh design and `replication` three readings of each fresh design at δ = 0.05

#### Scenario: A design short of units fails its family
- **WHEN** a fresh design has fewer than 900 available units for a judged reading
- **THEN** that reading is listed as unavailable and its family does not hold

#### Scenario: Gate units are outside the families
- **WHEN** the decision is computed with a gate design's new readings changed
- **THEN** the verdict is unchanged

### Requirement: The verdict follows a fixed order

The decision SHALL be `reproduction_failed` when a gate design differs from its committed counts; otherwise `reference_invalid` when `reference` fails; otherwise `not_replicated` when `replication` holds; otherwise `estimated_null`. Both families SHALL be recorded whatever the verdict, with the rule version.

#### Scenario: The basis fails under the population null
- **WHEN** the reproduction passes and `reference` fails
- **THEN** the verdict is `reference_invalid`, and the decision states that nothing is read about the Freedman–Lane draws

#### Scenario: The excess does not recur
- **WHEN** the reproduction passes and both families hold
- **THEN** the verdict is `not_replicated`

#### Scenario: The excess is the null's
- **WHEN** the reproduction passes, `reference` holds and `replication` fails
- **THEN** the verdict is `estimated_null`

### Requirement: The other readings are labelled and not judged

Every null on every basis SHALL be given a size label under the same rule on the fresh designs at δ = 0.05 and on the three other fresh designs, and a rate per design. The decision SHALL report, per fresh design, the `fl_within` counts on the independent basis beside the `population_null` counts, the common-trajectory readings, the selected rank and the held-out AUROC, and for the gate designs every new null's counts. None of these SHALL bear on the verdict.

#### Scenario: Recorded readings are outside the decision
- **WHEN** the decision is computed with a recorded reading's rates changed
- **THEN** the verdict is unchanged

#### Scenario: The stage-effect ladder
- **WHEN** the decision is written
- **THEN** the four fresh designs at a share of 0.8 and equal dispersion list, by δ, the counts of `fl_within`, `population_means` and `population_null` on the independent basis and of `fl_unrestricted` and `exchange` on the own basis

### Requirement: Runs are resumable and bound to their settings

The driver SHALL provide `run`, `merge` and `decide`. Settings SHALL be written with a hash, and a resume or a merge under different settings SHALL exit naming the differing keys. Units SHALL be sharded round-robin, complete units SHALL be skipped on resume, and records SHALL hold seeds, statistics and counts only.

#### Scenario: Resume skips complete units
- **WHEN** a shard is rerun after an interruption
- **THEN** units whose records are complete are not evaluated again

#### Scenario: Other settings are refused
- **WHEN** `run` or `merge` is invoked on a directory whose stored settings differ
- **THEN** it exits naming the differing keys

### Requirement: Findings are reported with provenance and limits

The run SHALL produce a dated report and committed aggregates: settings, rate and cell tables, the readings' accounting, the reproduction, the decision and provenance. Every number the report quotes SHALL be readable from a committed aggregate, and the report SHALL state its limits beside the verdict.

#### Scenario: Numbers trace to aggregates
- **WHEN** the report quotes a rate, a count, a common-trajectory reading or a label
- **THEN** the value is in a committed CSV or JSON file under the run's results directory

#### Scenario: Limits are stated
- **WHEN** the report states the verdict
- **THEN** it states that the readings hold for simulated Gaussian noise at 658 features, three stages and no covariates, and that every unit is a null unit, so no null's power was read
- **AND** it states that the independent basis and the population means need what no cohort has, a second sample and the population itself, and that the decision rule was written after a pre-check that saw rejection rates
- **AND** it states what the verdict changes in the documentation and the roadmap
