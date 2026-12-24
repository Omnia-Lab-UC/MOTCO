# Spec Delta

## Purpose

Reads the stage-association filter on the feature-count validation's units, at 658, 2,632 and 10,528 features, and on the SEA-AD anchor's real noise. A predeclared decision states, per filter arm, whether size holds at each width and whether the arm leads the per-feature test at the widest, what filtering costs at the reference width, and which of the filter and the sparse fit the documentation names first for wide data.

## ADDED Requirements

### Requirement: Each simulated unit is a feature-count validation unit with the filter arms added

Every simulated unit SHALL be a unit of the feature-count validation: its design name, cell, replicate, generator parameters, dataset seed and RRPP seed. The `baseline` arm SHALL be that validation's unit, evaluated as that validation evaluates it. Every other arm SHALL read the same dataset at the same RRPP seed, with net displacement and rank floor 2. A failure SHALL be recorded for its arm without aborting the shard.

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

### Requirement: The filter arms are production with only the filter added

The judged arms SHALL be `filter_p0.05`, `filter_p0.01` and `filter_p0.001` (the `p_value` rule at those levels) and `filter_fdr` (the `fdr` rule at 0.05). Each SHALL be one cross-validated fit and one evaluation whose parameters differ from production's only in the filter setting, with the filter refitted in every fit of the cross-validation. Each record SHALL hold the selected rank, the held-out AUROC, per block the features tested, kept by the cut and kept after the floor, π̂0, whether the cut was relaxed, and how many kept features are reference features and how many are null copies.

#### Scenario: Only the filter setting differs
- **WHEN** a filter arm's evaluation parameters are compared with the unit's production parameters
- **THEN** they differ only in the filter setting

#### Scenario: The evaluation path is the candidate comparison's
- **WHEN** the driver evaluates a unit with block weighting in place of the filter
- **THEN** the statistics, p-values, rank and AUROC equal those the candidate feature-count validation's driver gives its `weighted` arm on that unit

#### Scenario: The record separates reference features from null copies
- **WHEN** a filter arm completes at width 16
- **THEN** its record gives, per block, the kept features among the 658 reference features and among the null copies

### Requirement: The reference arm filters on a second sample of the unit's population

The `independent_p0.01` arm SHALL apply the `p_value` rule at 0.01, with the judged arms' floor, to a second sample of the unit's population drawn at the unit's cell sizes on a seed of the run's own, null copies included, and SHALL analyse the unit as production does on the features that sample keeps, with no filter in any fit, at the unit's RRPP seed. It SHALL be recorded and SHALL enter no verdict.

#### Scenario: The second sample shares the population and not the noise
- **WHEN** the second sample of a unit is drawn
- **THEN** its population stage means and cell sizes equal the unit's, and its noise is drawn on a seed no other arm or run uses

#### Scenario: The unit's own values select nothing
- **WHEN** the unit's values are changed while its second sample is unchanged
- **THEN** the features the reference arm keeps are unchanged

#### Scenario: The reference arm changes no verdict
- **WHEN** the reference arm's records are removed or altered
- **THEN** every verdict of the decision is unchanged

### Requirement: The designs, widths and seeds are the feature-count validation's

The run SHALL read the feature-count validation's three profiles at widths 1, 4 and 16, every design and cell that validation ran at each width (16,600 units at widths 1 and 4, 12,600 at width 16), at 999 permutations with its replicate counts. Every arm SHALL be defined on every such unit. A design or cell left unrun for an arm SHALL be recorded in the decision with the reason.

#### Scenario: Unit counts
- **WHEN** the units of the three profiles are enumerated at each width
- **THEN** they number 12,800, 2,800 and 1,000 at widths 1 and 4, and 10,600, 1,000 and 1,000 at width 16, for `core`, `band` and `small`

#### Scenario: A design left unrun is named
- **WHEN** an arm has no merged units on a design at a width
- **THEN** the decision names the arm, the design, the width and the reason, and the design leaves that arm's readings only

### Requirement: The baseline must reproduce the feature-count validation at every width

Before any filter arm is read at a profile and width, the `baseline` arm's rate and paired tables SHALL equal the feature-count validation's committed tables for that profile and width on every row (gate G1). A failure SHALL give the run the verdict `reproduction_failed` and SHALL leave no arm read.

#### Scenario: Reproduction passes
- **WHEN** the baseline's merged tables equal the committed ones at a profile and width
- **THEN** the reproduction record says so and the filter arms of that profile and width are read

#### Scenario: Reproduction fails
- **WHEN** any row differs
- **THEN** the reproduction record lists every differing row with both counts, and the decision reads `reproduction_failed`

### Requirement: The real-noise anchor is the within-stage validation's, with the filter arms added

The anchor SHALL be the SEA-AD astrocyte anchor of the within-stage permutation validation at its 1,000 label draws: the export read in place through its contract with the files' hashes in the settings, the sex labels permuted within stage on that run's seeds, the case-study configuration and 999 permutations. Production's arm SHALL be that run's unrestricted production arm. Each judged filter arm SHALL be that configuration with the cross-validation on and the filter set. Records SHALL hold seeds and statistics only; no donor identifier and no label vector SHALL be written.

#### Scenario: The export is bound
- **WHEN** a file of the export differs from the hash in the settings
- **THEN** the driver refuses to run and names the file

#### Scenario: Only permuted labels are analysed
- **WHEN** an anchor unit runs
- **THEN** the labels it analyses are permuted within stage, and its record holds no donor identifier and no label

### Requirement: Production must reproduce the anchor's committed counts

Before any filter arm of the anchor is read, production's rejection counts for `delta`, `angle` and `shape` on both sets of 500 draws SHALL equal the within-stage validation's committed counts (gate G2). A failure SHALL leave every anchor reading `not_read` and SHALL be reported; it SHALL NOT change a simulated verdict.

#### Scenario: The anchor reproduces
- **WHEN** production's six counts equal the committed ones
- **THEN** the reproduction record says so and the filter arms' anchor readings are judged

#### Scenario: The anchor does not reproduce
- **WHEN** a count differs
- **THEN** every anchor reading is `not_read`, the differing counts are listed, and the simulated verdicts stand

### Requirement: Size is judged per arm and width, and on the anchor

For each judged arm and width, size SHALL be read on the control cells by the rule the candidate feature-count validation used: the rejection counts of `delta`, `angle` and `shape` at p < 0.05, in one family per arm and width (36 readings of 500 with every design: at most 3 above 34, none above 41), a reading with fewer than 450 available units failing its family. On the anchor, each arm's six readings (three statistics on two sets of 500 draws) SHALL be judged by the same rule (at most 1 above 34, none above 37) and labelled `anchor_holds` or `anchor_excess`. The anchor's label SHALL be a recorded limit: it SHALL NOT change an arm's or the run's verdict.

#### Scenario: A family holds
- **WHEN** an arm's 36 control readings at a width have two above 34 and none above 41
- **THEN** the arm's size holds at that width

#### Scenario: A ceiling fails the family
- **WHEN** one of an arm's readings is above the ceiling
- **THEN** the arm's size fails at that width, and its verdict there is `size_excess`

#### Scenario: The anchor is a limit
- **WHEN** an arm holds size at width 16 and reads `anchor_excess`
- **THEN** its width-16 verdict is unchanged, and the decision records the excess beside it

### Requirement: The map is read per arm against the admissible per-feature arms

For each judged arm and width, each signal cell SHALL be labelled `filter_leads`, `baseline_leads` or `unresolved` by the rule the candidate feature-count validation used: the arm's omnibus rejection (minimum p ≤ 0.05 / 3) paired within unit against each admissible per-feature arm, with a lead needing an exact paired p-value at or below 0.025 divided by the signal cells times the four judged arms (132 at width 16, 212 at widths 1 and 4) and a rate difference of at least 0.10. The divisor SHALL be fixed whatever arms were run.

#### Scenario: A small difference never leads
- **WHEN** an arm's rate exceeds the per-feature arms' by less than 0.10 on a cell
- **THEN** the cell is not `filter_leads`, whatever the p-value

#### Scenario: The level is fixed
- **WHEN** only two judged arms have been run
- **THEN** the level at width 16 is still 0.025 / 132

### Requirement: Each arm and the run receive a predeclared verdict

Each judged arm SHALL receive, at each width, one of `not_run`, `size_excess` (its size family fails), `restores_leads` (size holds and it leads at least one signal cell), `baseline_leads` (size holds, it leads none and the per-feature test leads at least one) or `unresolved`. The run's verdict SHALL be read at width 16 in this order: `reproduction_failed` (gate G1 fails), `filter_restores` (a judged arm reads `restores_leads`), `size_excess` (every judged arm run reads `size_excess`), `baseline_leads` (every size-holding judged arm reads `baseline_leads`), `unresolved`. The decision SHALL carry a rule version, SHALL be computed from the merged tables alone, and SHALL state for its verdict what follows from it.

#### Scenario: One arm restores
- **WHEN** `filter_fdr` holds size at width 16 and leads two signal cells while the other arms read `size_excess`
- **THEN** the run reads `filter_restores` and names `filter_fdr`

#### Scenario: Size fails with a led cell
- **WHEN** an arm leads a cell at width 16 and its size family fails there
- **THEN** the arm reads `size_excess`, and its map is still recorded

#### Scenario: The decision is reproducible from tables
- **WHEN** the decision is recomputed on a directory holding the merged tables and no records
- **THEN** it equals the committed decision byte for byte

### Requirement: The cost of filtering at the reference width is read per arm

At width 1, each judged arm's omnibus rejection SHALL be paired within unit against production's on every signal cell, at 0.025 / 212 with the 0.10 margin. An arm SHALL be labelled `costs` when production leads it on at least one cell and `no_cost` otherwise, with the cells where it leads production counted beside it. The label SHALL be recorded for every arm and SHALL NOT change a verdict.

#### Scenario: A cost is named
- **WHEN** production leads `filter_p0.001` on three signal cells at width 1
- **THEN** the arm is labelled `costs` and the three cells are listed with both rates

#### Scenario: No cost
- **WHEN** production leads an arm on no signal cell at width 1
- **THEN** the arm is labelled `no_cost`

### Requirement: The preference against the sparse fit is read on comparable cells

The decision SHALL compare the filter with `sparse_block` at width 16 on the comparable cells: the signal cells where the candidate feature-count validation's committed tables put fewer than half of `sparse_block`'s units at its ladder's smallest keep fraction. `sparse_block`'s labels SHALL be recomputed from that validation's committed paired counts at this run's level and margin. With the eligible arms being the judged arms that read `restores_leads` at width 16, the preference SHALL be:
- `not_compared` when there is no comparable cell;
- `filter_preferred` when an eligible arm leads at least one comparable cell and at least as many as `sparse_block`;
- `sparse_preferred` when `sparse_block` leads at least one comparable cell and more than every eligible arm;
- `no_preference` otherwise.

Under `filter_preferred` the decision SHALL name the eligible arm leading the most comparable cells, ties going to the higher mean omnibus rate over those cells and then to the arm order. The decision SHALL list the cells left out and each one's share at the ladder's floor.

#### Scenario: Parity goes to the filter
- **WHEN** an eligible arm and `sparse_block` each lead six comparable cells
- **THEN** the preference is `filter_preferred`

#### Scenario: Cells at the ladder's floor are left out
- **WHEN** `sparse_block` sat at its smallest keep fraction on 0.92 of a cell's units
- **THEN** the cell enters no count of the preference and is listed with that share

#### Scenario: The sparse labels use this run's level
- **WHEN** `sparse_block`'s labels are rebuilt from the committed paired counts
- **THEN** each is judged at 0.025 / 132 with the 0.10 margin, and the committed decision's own labels are recorded beside them

### Requirement: The fit and the comparisons that explain the verdict are recorded

The decision and the merged tables SHALL record, without changing any verdict: each judged arm against production per signal cell at widths 4 and 16, on the omnibus and the target statistic; `filter_p0.01` against `independent_p0.01` per cell at each width, on the control cells' three statistics and the signal cells' omnibus, with both arms' held-out AUROC; each arm against its own width-1 units; and by design, width and arm the rank quantiles, the AUROC, the share of the stage program inside the fitted span, the features kept per block among reference features and null copies, the share of units with a relaxed cut and π̂0.

#### Scenario: Recorded readings change no verdict
- **WHEN** any recorded reading is altered in a synthetic table
- **THEN** every verdict, cost label and preference is unchanged

#### Scenario: The nested AUROC is read against independent selection
- **WHEN** the fit table is written
- **THEN** it gives, by design and width, the held-out AUROC of `filter_p0.01` beside that of `independent_p0.01`

### Requirement: Execution is resumable, bound to its settings and tiered

Each profile-width and the anchor SHALL have a settings file bound by hash, holding the parent's settings, the arm definitions and the sha256 of every bound parent file; a resume or merge under other settings SHALL exit naming the differing keys, and a changed parent file SHALL be refused by name. Complete (unit, arm) keys SHALL be skipped on resume. The run SHALL proceed in tiers, each launched on the user's approval with a core-hour cap set from a local smoke's timing, and the decision rule SHALL be amended only before any unit of the run has been computed.

#### Scenario: A changed parent is refused
- **WHEN** a bound parent file's hash differs from the settings
- **THEN** the driver exits naming the file

#### Scenario: A tier waits for approval
- **WHEN** the smoke's projection for a tier has been written
- **THEN** no array of that tier is submitted until the user approves it with its cap

### Requirement: The run leaves committed aggregates and a dated report

The run SHALL commit aggregates only: per profile-width and for the anchor the settings, the baseline's and the arms' rate, paired and fit tables, the accounting and the reproductions; the decision; and the provenance. A dated report SHALL state the verdict, both gates, each arm's size at the three widths and on the anchor, its map and led cells by plant family, the cost at the reference width, the preference with the cells left out, the reference arm's readings, the fit, the limits and what follows. Every number the report quotes SHALL be readable from the committed aggregates.

#### Scenario: The report is backed by the aggregates
- **WHEN** a number in the report is looked up
- **THEN** it is found in a committed table or in the decision

#### Scenario: Limits are stated
- **WHEN** the report describes how far the result carries
- **THEN** it states that the added features are independent null copies, that the one real-noise reading is SEA-AD's two blocks at 125 features per donor, that no intended cohort's blocks were read, and that the filter stays opt-in
