# Spec Delta

## ADDED Requirements

### Requirement: Null feature copies are an opt-in generator setting

The generator SHALL accept `null_feature_copies`, a positive integer c that appends c null copies of the reference features to every omic block, under every trajectory mode and construction. A null copy SHALL carry no differential feature at any stage in either group. A value of 0 SHALL normalize to absent, and any other value that is not a positive integer SHALL be rejected with an error naming the setting.

#### Scenario: The blocks are widened by whole copies
- **WHEN** a dataset is generated with `null_feature_copies` 3
- **THEN** methylation, expression and proteomics hold 4 times their reference feature counts (1,468, 524 and 640 columns)
- **AND** each block's reference features come first, then the copies in order, and every column name is unique and names its copy

#### Scenario: A null copy has no stage or group signal
- **WHEN** a dataset is generated with null copies under any mode, construction and effect
- **THEN** the population mean of every null-copy feature is equal across all group × stage cells

#### Scenario: Invalid count is rejected
- **WHEN** `null_feature_copies` is negative, not an integer or not a number
- **THEN** the generator raises a validation error naming the setting

### Requirement: The reference features of a widened dataset are the unwidened dataset

Null copies SHALL consume no random number of the dataset's sampling stream. Each copy SHALL be drawn from its own stream, derived from the dataset seed and the copy's index. The reference features, the metadata, the indicators and the group transform of a widened dataset SHALL therefore equal those of the dataset generated without the setting, and a copy SHALL NOT depend on how many copies are requested.

#### Scenario: Reference features are byte-identical
- **WHEN** a dataset is generated with `null_feature_copies` 3 and another without the setting, at the same seed and parameters
- **THEN** the reference-feature columns of every block and the metadata are byte-identical in the two datasets

#### Scenario: Widths are nested
- **WHEN** datasets are generated with 3 and with 15 null copies at the same seed and parameters
- **THEN** the first 3 copies of the second dataset are byte-identical to the 3 copies of the first

#### Scenario: Holds under a surgery and under a stage-span plant
- **WHEN** a widened dataset is generated under a feature-set surgery with an effect, and another under `stage_span` with an effect and the planted scale
- **THEN** in each the reference-feature columns equal those of the same dataset without null copies

### Requirement: A null copy is the generator's own draw with no differential feature

Each null copy SHALL equal a sampling call of the generator on the reference with every differential indicator at zero, made with the group's effect sizes, cell sizes and noise scales, the first group before the second. The noise of a null copy SHALL follow the dataset's dispersion settings.

#### Scenario: A copy equals a direct sampling call
- **WHEN** one null copy of a widened dataset is compared with a direct sampling call at zero indicators on the copy's stream, with the dataset's cell sizes
- **THEN** the two are equal to floating-point precision in every block

#### Scenario: Dispersion settings reach the null copies
- **WHEN** a widened dataset is generated with a group dispersion scale s
- **THEN** the second group's samples of every null copy equal those of the same dataset without the scale, stretched by s about the copy's population means, methylation in M-values

### Requirement: The trajectory construction stays on the reference features

Indicators, surgeries and their pools, the stage-span plant, its pooled scales and the out-of-span direction SHALL be computed on the reference features only. Null copies SHALL carry no plant and SHALL NOT be counted among the features an out-of-span direction may use. The intended geometry recorded in truth SHALL be the one recorded without the setting.

#### Scenario: The plant is unchanged
- **WHEN** a stage-span dataset with an effect is generated with and without null copies at the same seed, under the null scale and under the planted scale
- **THEN** the plant on the reference features, the pooled scale and the intended geometry in truth are identical

#### Scenario: The out-of-span direction keeps its support
- **WHEN** a stage-span orientation with `span_alignment` 90 and `span_support` 20 is generated with and without null copies
- **THEN** the direction, its support size and its count of available features are identical, and no null-copy feature is in the support

#### Scenario: Surgery pools are unchanged
- **WHEN** a pool-limited surgery is generated with null copies
- **THEN** its nominal and realized sizes and its censoring flag equal those of the dataset without them

### Requirement: Null copies are recorded and invisible while absent

Truth SHALL record the number of null copies and each block's reference and total feature counts when the setting is present, its indicators SHALL cover every column with zeros on the null copies, and the population trajectories SHALL include the null copies. While the setting is absent, or 0, every dataset, truth record, cell identifier, signature and matched seed SHALL equal those produced before the setting existed. The setting is part of the design, so a zero-effect cell SHALL keep it.

#### Scenario: Absent setting is byte-identical
- **WHEN** a dataset is generated without `null_feature_copies`, or with it set to 0
- **THEN** its samples, truth, population trajectories, cell identifier and signature are byte-identical to those produced before this change at the same parameters and seed

#### Scenario: Truth and population cover every column
- **WHEN** a dataset is generated with `null_feature_copies` 3
- **THEN** truth records 3 copies and each block's reference and total feature counts
- **AND** each truth indicator matrix has one row per column of its block, zero on the null copies, and the population trajectories have one column per column of the block

#### Scenario: A set count changes the cell identity
- **WHEN** two cells differ only in `null_feature_copies`, absent in one and 3 in the other
- **THEN** their cell identifiers and signatures differ

#### Scenario: A zero-effect cell keeps the copies
- **WHEN** a null cell is derived from generator parameters that set null copies
- **THEN** the null cell's parameters carry the same count, and its dataset is widened
