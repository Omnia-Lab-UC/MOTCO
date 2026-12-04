# Simulations

The numpy semi-synthetic generator, the evaluation harness that runs a generated dataset through
MOTCO's measurement, and the grid and study orchestration behind the operating-characteristic studies.
Generation needs no R at runtime: the generator samples from the cached InterSIM reference committed at
`src/motco/simulations/data/intersim_reference.npz`. R and InterSIM are needed only to regenerate that
cache and the fidelity fixtures; the Python bridge to R is kept as the
[legacy InterSIM bridge](#legacy-intersim-bridge).

## Semi-synthetic trajectory generation

The semi-synthetic trajectory generator samples directly from the numpy-native
InterSIM reimplementation (no R at runtime) and returns a MOTCO-ready dataset with:

- aligned methylation, gene expression, and proteomics matrices
- sample metadata containing `sample_id`, `group`, and `stage`
- truth metadata recording trajectory mode, per-stage/group differential
  indicators, per-omic δ, and the generator seed

Group A is a random baseline trajectory; group B is a deterministic transform of
group A's per-stage differential indicators selected by `trajectory_mode`.

```python
from motco.simulations import (
    SemiSyntheticTrajectoryParams,
    generate_semisynthetic_trajectory,
)

dataset = generate_semisynthetic_trajectory(
    SemiSyntheticTrajectoryParams(
        seed=99,
        trajectory_mode="magnitude",
        n_samples=120,
        n_stages=3,
        group_effect_size=0.2,
        group_ratio=0.5,
    ),
)

sample_metadata = dataset.metadata
truth = dataset.truth
```

Supported trajectory modes (all governed by the unified `group_effect_size` knob,
where `0` is the null for every mode):

| Mode | Injected group-specific pattern |
|------|---------------------------------|
| `none` | Identical to baseline; useful for Type I error scenarios |
| `translation` | Constant observed-space location offset |
| `magnitude` | Scales δ (size); see the `magnitude_kind` table below |
| `orientation` | One global per-omic feature permutation (rotation) |
| `shape` | Permutes interior stages only (bend); requires at least three stages |

`magnitude_kind` selects how `magnitude` scales group B (the `motco simulate --magnitude-kind`
flag has the same default):

| `magnitude_kind` | Construction |
|------------------|--------------|
| `'joint'` (default) | Scales every omic's δ (methylation, expression, proteomics) by the same `1 + e`. Size-pure in the joint standardized space, not only within each block. This is the construction the Phase 5 magnitude re-measurement validated. |
| `'all'` | Scales the methylation δ alone at every stage. Size-pure within the methylation block but rotates the concatenated trajectory. |
| `'extremes'` | Scales only the endpoint stages' methylation indicators. |

`'extremes'` and the shape mode's `shape_kind='magnitude'` remain methylation-only scalings; the
joint default does not extend to them.

**Explicit group × stage sizes.** `group_stage_sizes` replaces proportional sizing
(`n_samples` × `stage_sample_prop` × `group_ratio`) with an exact table: one tuple of per-stage
counts per group, rows ordered as `group_labels` and columns as stages. Every group-stage cell gets
exactly the stated number of samples, and truth metadata records the realized table under
`truth["group_stage_sizes"]`. Use it when the imbalance varies by stage, as in a real cohort:

```python
SemiSyntheticTrajectoryParams(
    seed=1,
    n_stages=3,
    group_stage_sizes=((11, 10, 28), (9, 10, 12)),  # 80 samples, the SEA-AD MTG design
)
```

The table must have two rows of `n_stages` integers, each at least 1. Setting it together with a
non-default `n_samples`, `stage_sample_prop` or `group_ratio` is an error that names the
conflicting settings. When the table is absent (the default `None`), generation, truth metadata,
cell ids and parameter signatures are byte-identical to the generator before the field existed:
hash payloads omit the field while it is `None`.

**Group-specific dispersion.** `group_dispersion_scale` (a positive finite `s`) multiplies the
noise standard deviation of the second label in `group_labels`, in every block and at every stage,
so its noise covariance is `s²` times the reference covariance. The first group keeps the reference
noise, and no mean moves: the population trajectories and the differential indicators are those of
the dataset without the setting. Which group is wider relative to the other's size is set by
`group_ratio` (the first group's share): at `group_ratio=0.8` the scaled group is the smaller one,
at `0.2` the larger one.

```python
SemiSyntheticTrajectoryParams(
    seed=1,
    n_samples=200,
    group_ratio=0.8,
    group_dispersion_scale=2.0,  # group B: twice the noise SD, a fifth of the samples
)
```

The scale draws no random numbers (`generate_omics(..., noise_scale=)`). The dataset is the one
without it at the same seed, with group B's samples stretched about their exact cell means:
methylation in M-values before the inverse logit, expression and proteomics in their native units.
It composes with every trajectory mode and construction, and a zero-effect cell keeps it, because
it is part of the design and not of the group transform. Under `construction="stage_span"` the
null and planted pooled SDs take the within-cell variance as `(n_A + s²·n_B) / (n_A + n_B)` times
the reference variance at the realized group sizes, so the edit stays exact in the scale the data
have. Truth records `truth["group_dispersion"]` with the scale, the covariance multiplier `s²` and
the group. `1` normalizes to `None`, the default, under which generation, truth, cell ids,
parameter signatures, matched seeds and dumped study configs are byte-identical to the generator
before the field existed. Study configs accept `generator.group_dispersion_scale` in the baseline
and as an axis; `motco simulate` does not expose it.

**Stage-specific dispersion.** `stage_dispersion_scale` holds one positive finite multiplier per
stage, in stage order. It multiplies the noise standard deviation of every sample at that stage, in
both groups and every block, so a stage's noise covariance is the multiplier squared times the
reference covariance. No mean moves. With `group_dispersion_scale` also set, the two compose as a
product per cell: a group-B cell at stage `k` has `m_k · s` times the reference SD.

```python
SemiSyntheticTrajectoryParams(
    seed=1,
    group_stage_sizes=((11, 10, 28), (9, 10, 12)),
    stage_dispersion_scale=(1.058, 1.130, 0.896),  # the largest stage, the last, is the narrowest
)
```

Like the group scale it draws no random numbers (`generate_omics(..., noise_scale=)` with one scale
per cell): the dataset is the one without it at the same seed, with each cell stretched about its
exact mean by its multiplier. It composes with every trajectory mode and construction, and a
zero-effect cell keeps it. Under `construction="stage_span"` the null and planted pooled SDs take
the within-cell variance as `Σ_c n_c·m_c² / Σ_c n_c` times the reference variance over the realized
cells, with `m_c` each cell's combined multiplier (`dispersion_within_multiplier`), so the edit stays
exact in the scale the data have; with the group scale alone this is the group term above, computed
as before. Truth records `truth["stage_dispersion"]` with each stage's multiplier (`scale`) and its
square (`covariance_multiplier`). A list is held as a tuple of floats, and all ones normalizes to
`None`, the default, under which generation, truth, cell ids, parameter signatures, matched seeds
and dumped study configs are byte-identical to the generator before the field existed. A length
other than `n_stages`, or a value that is not a positive finite number, is rejected before any draw
with a message naming the setting. Study configs accept `generator.stage_dispersion_scale` in the
baseline and as an axis, and a wrong length fails when the config loads or, on an axis, at
enumeration; `motco simulate` does not expose it.

**Null feature copies.** `null_feature_copies` (a positive integer `c`) appends `c` null copies of
the reference features to every block, so the three blocks hold `658·(1 + c)` features: 1,468, 524
and 640 columns at `c = 3`. A null copy is the generator's own draw of the reference with no
differential feature at any stage in either group, one `generate_omics` call per group at zero
indicators with the group's effect sizes, cell sizes and noise scales. Its features have the
reference means and covariance and the same mean in every group × stage cell, independent of the
reference features and of every other copy.

```python
SemiSyntheticTrajectoryParams(
    seed=1,
    n_samples=80,
    null_feature_copies=15,  # 10,528 features: 658 reference, 9,870 with no signal
)
```

Copy `j` (`1 … c`) is drawn from `np.random.default_rng([seed, NULL_COPY_STREAM, j])` after the
dataset's own sampling, so the reference features, the metadata and the indicators are the dataset
without the setting byte for byte, and the copies at one count are the first copies at any larger
count. Each block holds its reference features first, then the copies in order, named
`<feature>.null<j>` (`null_copy_feature_name`). The dispersion settings reach the copies. The
trajectory construction stays on the reference features: the surgeries and their pools, the
stage-span plant with its pooled scales, and the out-of-span direction with its support are
computed as without the setting, and no copy is planted. Truth records
`truth["null_feature_copies"]` with the count and each block's reference and total feature counts;
its indicator matrices gain zero rows for the copies, and the population trajectories gain the
copies' base means. A zero-effect cell keeps the count. `0` normalizes to `None`, the default, under
which generation, truth, cell ids, parameter signatures, matched seeds and dumped study configs are
byte-identical to the generator before the field existed; a negative or non-integer count is
rejected naming the setting. Study configs accept `generator.null_feature_copies` in the baseline
and as an axis (`null` and `0` mean no copies; an invalid value fails at load); `motco simulate`
does not expose it. A null copy at a non-zero effect is checked against InterSIM at `p.DMP` = 0
(`simulations/FIDELITY.md`); independence between copies and from the reference features is assumed.

**Migration.** Before `default-joint-magnitude-construction` the default was `'all'`. Code that
relied on the default and wants the old construction must pass `magnitude_kind="all"` (or
`--magnitude-kind all`). The committed historical study configs under
`examples/trajectory_power_study/` already pin `"all"`, so their cells, signatures and datasets are
unchanged.

### Stage-span construction

The modes above are **feature-set surgeries** (the default, `construction=None`; `"surgery"`
normalizes to it). `construction="stage_span"` is an opt-in, measurement-defined alternative: it
edits group B's exact null population stage means inside the span of B's own stage configuration,
so the planted difference lies where the stage-supervised PLS measurement looks. Use it to ask how
sensitive the test is to a difference the measurement can see; the surgeries remain the
biologically grounded constructions.

```python
SemiSyntheticTrajectoryParams(
    seed=1,
    trajectory_mode="orientation",
    group_effect_size=0.5,          # a 45° rotation
    construction="stage_span",
    span_layers=("methylation", "expression"),  # must equal the measured blocks
)
```

The edit is made over `span_layers` (default: all three blocks) in analysed units (methylation in
M-values), each feature divided by its null population pooled SD: the within-cell variance (the
reference covariance diagonal) plus the between-cell variance of the null means at the realized
cell proportions. With `z_s` B's standardized stage means, centroid `c`, path length `L`, mean step
`L̄ = L / (S − 1)` and `u` the unit net displacement:

| Mode | Stage-span edit | Intended population geometry |
|------|-----------------|------------------------------|
| `magnitude` | `c + (1 + e)(z_s − c)` | path length ×(1 + e); `angle` = `shape` = 0 |
| `orientation` | rigid rotation about `c` by θ = 90°·e in the plane of `u` and the next principal direction `v` (e ≤ 2) | net-displacement `angle` = θ; `delta` = `shape` = 0 |
| `shape` | the stage the `shape` surgery perturbs moves e·L̄ off the chord between its neighbours, then the path is rescaled to `L` and recentred on `c` | `shape` > 0; `delta` = `angle` = 0 |
| `translation` | every stage moves e·L̄ along `u` | all three statistics 0 (the in-span negative control) |

The plant is mapped back to analysed units and added to group B's cell means before sampling
(`generate_omics(..., cell_shift_*=)`); blocks outside `span_layers` are untouched. The construction
draws no random numbers, so a stage-span dataset equals the `none` dataset at the same seed plus the
plant: group A and B's sampling noise are shared with the surgery datasets of the same seed family.
`orientation` and `shape` need a second in-span direction, so fewer than three stages, or a
configuration whose second singular value is at most `1e-8` times its first, is an error;
`span_layers` without `stage_span`, and unknown, duplicated or empty layers, are rejected.

Truth metadata records `construction`, `span_layers`, the effect parameters under `transform`
(`scale`, `rotation_degrees`, `shape_stage`/`displacement`/`rescale`, or `offset_length`) and a
`stage_span` block with the configuration's `path_length` and `mean_step`, the
`intended_geometry` (net-displacement `delta`, `angle`, `shape` and path lengths in the
null-standardized coordinates) and the `plant_norm` per stage. The population trajectories include
the plant. Stage-span cells draw from no feature pool, so they have no surgery headroom and no
realized-surgery summary. While both settings are unset every dataset, truth record, cell id and
signature is byte-identical to the generator before they existed.

**Alignment with the stage span.** `span_alignment` (φ, in degrees, 0–90) tilts the stage-span
`orientation`'s rotation plane out of the stage span. The rotation is made in the plane of `u` and
w_φ = cos φ·`v` + sin φ·`o`, where `o` is a unit direction on the span-layer features the null stage
program does not use: those whose standardized null stage means are constant across stages (within
`1e-10`), so `o` is orthogonal to every centred null stage mean without a projection.

```python
SemiSyntheticTrajectoryParams(
    seed=1,
    trajectory_mode="orientation",
    group_effect_size=0.5,          # a 45° rotation
    construction="stage_span",
    span_layers=("methylation", "expression"),
    span_alignment=90.0,            # the rotation plane leaves the stage span
    span_support=20,                # o on 20 unused features (absent: all of them)
)
```

- **Fixed geometry.** The intended population geometry is the same at every φ (net-displacement
  `angle` θ, `delta` = `shape` = 0). Only where the difference points changes, so differences in
  capture and power across φ are visibility, not effect size.
- **The two ends.** φ = 0 normalizes to `None`, the in-span rotation, byte-identical to a dataset
  without the setting. At φ = 90 with balanced cells, B − A minus its mean over stages is orthogonal
  to the centred pooled stage means (the rhombus): the controlled analogue of the relocation surgery.
- **Support.** `span_support` = k draws `o` on k unused features chosen uniformly; absent, `o` is
  dense over all of them. `o` is normalized either way, so dense and sparse cells plant the same
  energy.
- **Stream.** `o` is drawn from `np.random.default_rng([seed, SPAN_ALIGNMENT_STREAM])`, never the
  sampling stream, so the dataset is still the null dataset plus the plant, and `o` is the same for
  every effect and every φ > 0 at a seed and support.
- **Scope.** Both settings are accepted only under `stage_span` with `orientation` (or `none`). φ
  outside [0, 90], a support without φ > 0, a non-positive support and a k larger than the unused
  features are errors. Alignment applies to orientation only: at three stages a bend out of the plane
  makes a different triangle, so the intended `shape` would change with φ; magnitude and translation
  have no out-of-span version.

Truth records `span_alignment` and `span_support` (top level), `span_alignment` under `transform`, and
a `stage_span.out_of_span` block: the `span_layers`, the `support_size`, the number of
`available_features` and a `direction_id` (a hash of the drawn support and the stream seed). Both
settings are omitted from cell ids, signatures and dumped configs while unset.

**Planted scale (0.17.0).** By default the stage-span edit is defined in coordinates divided by the
**null** population pooled SD, which does not depend on the plant. The measurement's sample scaler
estimates the **planted** population's pooled SD, which does, so under the null scale a bend shortens
B's path where the scaler looks (−0.65 % to −1.06 % of A's path at e = 0.5 across the paper-grade
columns). `span_scale="planted"` removes that route. The edit is solved as a fixed point under the
planted pooled SD: `planted_pooled_scale` is the within-cell variance plus the between-cell variance of
A's null and B's planted cell means at the realized sizes.

```python
SemiSyntheticTrajectoryParams(
    seed=1,
    trajectory_mode="shape",
    group_effect_size=0.5,          # a half-step bend
    construction="stage_span",
    span_layers=("methylation", "expression"),
    span_scale="planted",           # exact under the planted pooled SD
)
```

- **Exactness.** At the fixed point B's planted-standardized configuration is the mode's edit of A's,
  so the bend, the rotation and the translation keep `delta`, and the off-target statistics, exactly
  in those coordinates.
- **Convergence.** The iteration starts at the null SD and stops when no feature's SD moves by more than
  `1e-12` (relative). After 200 updates it raises a `SemiSyntheticTrajectoryError` naming the mode,
  the effect and the last change, rather than returning an inexact plant.
  - It converged at every paper-grade column in at most 67 updates.
  - It failed for 12 of 1,000 four-stage orientation units (e = 0.25, 0.5). In those, the configuration
    with the net displacement removed has two nearly tied singular values, so the rotation plane swings
    with the scale and the iteration cycles.
- **Magnitude** needs no iteration: scaling about the centroid commutes with a per-feature scale, so
  the plant is the null-scale plant bit for bit.
- **Randomness.** The dataset is still the null dataset plus the plant.
- **Scope.** Accepted only under `stage_span` and not with `span_alignment`, whose out-of-span
  direction is drawn in null-standardized coordinates.

Truth gains `span_scale`, and the `stage_span` block reads `units: "planted_standardized"` with
`scale_iterations` and `scale_residual`; its geometry is in the planted coordinates. The setting is
omitted from cell ids, signatures and dumped configs while unset. The study key
`generator.span_scale` is refused as an axis: scales are compared as sibling profiles.

## Evaluation harness

The evaluation harness runs one `SemiSyntheticTrajectoryDataset` through MOTCO integration and trajectory testing. It is the per-replicate layer used before larger Type I error or power grids.

```python
from motco.simulations import (
    SimulationEvaluationParams,
    evaluate_semisynthetic_trajectory,
)

evaluation = evaluate_semisynthetic_trajectory(
    dataset,
    SimulationEvaluationParams(
        integration_method="concat",
        permutations=0,
    ),
)

observed_delta = evaluation.pair_statistics["delta"]
truth = evaluation.truth_metadata
```

Supported integration methods:

| Method | Behavior |
|--------|----------|
| `pls` | The production measurement space: one PLS-DA fitted to the stage label on the pooled, standardized, concatenated features, its rank chosen by double cross-validation; the trajectory outcome matrix is its scores |
| `concat` | Column-binds methylation, expression, and proteomics matrices after deterministic per-feature standardization by default |
| `snf` | Builds per-omic affinity matrices, fuses them with SNF, and uses spectral embedding as the trajectory outcome matrix |

**Diagnostic integration methods.** Three further spaces exist for comparing measurement designs. They
are labelled `integration_role="diagnostic"`, are never production, and reject attribution and the
`forced_components` override:

| Method | Space | Rank |
|--------|-------|------|
| `pca` | Label-free principal-component scores of the standardized `concat` matrix | required `integration_params["n_components"]` |
| `pls_within_group` | Stage-supervised PLS fitted within each group, the stacked bases orthonormalized into one | `components_per_group` (default `n_stages − 1`) per group |
| `pls_residual_pca` | The production `pls` scores, followed by principal-component scores of the stage-residualized features orthogonal to the PLS span | the CV rank plus `residual_components` (default `n_stages − 1`) |

`pls_residual_pca` fits the production `pls` space (CV rank, rank floor), then, in the model's input
coordinates X_in = (X − x_mean) / x_std, subtracts the pooled stage means, projects the residuals off
the span of the PLS rotations and appends X_in·W for their top `residual_components` right singular
vectors W. Its first columns are exactly the `pls` latent matrix, so the arm differs from production only
by the appended coordinates. The basis reads the features and stage labels, never the group labels, and
is fitted once, never inside RRPP. `residual_components` must lie in
[1, min(n_features − PLS rank, n_samples − n_stages)]. The metadata records `pls_rank`,
`residual_components` and `retained_dimensionality`, and realized geometry measures the matrix as the
`pls_residual_pca_latent` checkpoint. `pls_residual_pca_from_pls(dataset, pls, params)` builds the space
from an existing `pls` integration of the same dataset without refitting the PLS model, so a comparison
can share one fit between the production arm and this one.

**Block selection.** `integration_params["layers"]` names the omic blocks the evaluation measures,
for every integration method: e.g. `{"layers": ["methylation", "expression"]}`. All three blocks are
still generated; only the selected ones enter pooled preprocessing, integration, every
realized-geometry checkpoint (per-block scopes for the selected blocks only, joint scopes over them)
and orientation attribution. The selection is normalized to canonical order (methylation,
expression, proteomics) and must be non-empty, duplicate-free and known; integration metadata
records it as `integration_params.layers`. When the key is absent, all three blocks are measured and
the evaluation result is byte-identical to the harness before the key existed (no `layers` metadata
entry is added).

**Block weighting.** `integration_params["block_weighting"]` (`"equal_variance"` or `"mfa"`; 0.21.0)
multiplies every pooled-standardized block by one label-blind scalar fitted once on the pooled sample
with the scalers, so a block's weight in the joint measurement is declared rather than set by its
feature count (unweighted, methylation's 367 features outweigh expression's 131 by 2.8 to 1 in total
variance). `equal_variance` is 1/√p_b, constant features included, so every block of non-constant
features has unit total variance; `mfa` is √n/σ₁(Z_b), the inverse standard deviation of the
standardized block's leading principal component, so every block's dominant direction has unit
variance (an `mfa` block with no variance is an error naming it). The weights live on the scalers
(`BlockScaler.weight`, `fit_block_scalers(..., weighting=)`, `fit_omics_preprocessor(..., weighting=)`,
`FittedOmicsPreprocessor.block_weighting`), so observed rows and analytic population means are weighted
alike and every span-capture share and `population_latent` checkpoint is measured on the weighted
inputs. Every PLS fit of a weighted `pls` space (the cross-validation's and the final one) uses
`scale=False`, since `scale=True` would re-standardize each column and undo the weights; `delta` is then
in the weighted metric, while `angle`, `shape` and the p-values are comparable with an unweighted
evaluation. `concat`, `pca`, `pls_within_group` and `pls_residual_pca` measure the weighted blocks;
`snf` and the unstandardized `concat` never read the standardized blocks and refuse the setting before
any preprocessing, as does an unknown kind. A prebuilt preprocessor, latent integration or PLS fit with
another weighting is refused, naming both. The kind is recorded as `integration_params.block_weighting`
in the latent metadata only when set. Absent, every weight is 1 (multiplied exactly), and transforms,
records, cell ids and signatures are byte-identical to 0.20.0; as an integration parameter it is already
the study-config axis `evaluation.integration_params.block_weighting`. The setting is measured and stays
opt-in: the `weighted` arm of the production latent-space selection
([report](../reports/production-latent-space-2026-11-10.md)) read `no_gain` (size, protected power and
specificity hold; no gain at a weak stage signal or on the SEA-AD plasmode plant).

**Sparse stage-PLS.** `integration_params["sparsity"]` (0.22.0) fits the `pls` space with
[`SparsePLSDA`](pls.md#sparse-pls-da), whose components each load on a budget of features. The value is
`{"scope": "joint" | "block", "keep_fractions": [...]}`: `joint` counts one budget over all measured
features, `block` one per measured block (every block keeps its share whatever its size); the optional
ladder of keep fractions (distinct, in (0, 1], held fullest first) defaults to `1.0, 0.5, 0.2, 0.1, 0.05`,
and a fraction keeps `max(1, round(f · p))` features per group. The double CV selects the rank and the
fraction jointly (`plsda_doubleCV(..., sparsity=)`: ties to the smaller rank, then the fuller budget), the
block membership is the measured blocks in concatenation order (`layer_feature_counts`, never parsed
from column names), and the final model is fitted at the modal rank and the modal fraction (the fuller on
ties) with the path's `scale`. The latent metadata records `integration_params.sparsity` (scope and
ladder) and `integration_params.selected_keep_fraction`, and a top-level `sparsity` block adds, per
component, the support size per block. It composes with the rank floor, the latent adjustment
(residualized fit, raw projection), `latent_coordinates="orthonormal"` (the basis spans the sparse
rotations) and block weighting (`scale=False`). A forced rank skips the CV, so it needs a one-element
ladder (the model is fitted at it); a longer ladder is rejected before any preprocessing, naming both.
`pls_residual_pca` builds its residual axes on the sparse PLS fit; `pls_residual_pca_from_pls`,
`pls_orthonormal_from_pls`, span capture and attribution run unchanged on it, and a prebuilt latent or
PLS fit with another sparsity setting is refused. Any other integration method, and a malformed value
(not a mapping, an unknown key or scope, a fraction outside (0, 1], a repeated fraction, an empty
ladder), is rejected before any preprocessing, naming the offence. Absent, nothing changes: no metadata
entry is written, the production space is `PLSRegression` and records, cell ids and signatures are
byte-identical to 0.21.0; as an integration parameter it is already the study-config axis
`evaluation.integration_params.sparsity`. A ladder of `[1.0]` reproduces the production space exactly. The
setting is measured and stays opt-in: the `sparse_block` arm of the production latent-space selection
([report](../reports/production-latent-space-2026-11-10.md)) read `size_excess` (the SEA-AD plasmode
anchor's `delta` 0.11 at 100 replicates, production's rate on the same replicates) and gained no
Bonferroni-protected power at a weak stage signal or on the plasmode plant.

**Orientation estimator.** `orientation_estimator` selects how each group's orientation is measured
for the observed `angle`, every RRPP draw and every realized-geometry checkpoint `angle`. The default
is `"net_displacement"` (the unit vector from the first to the last stage mean), adopted after the
[net-displacement power comparison](../reports/net-displacement-power-2026-10-14.md); it is part of the
cell id and parameter signature and is recorded in `runtime_metadata["orientation_estimator"]`. Pass
`orientation_estimator="pc1"` to opt out to the principal-axis estimator: `"pc1"` normalizes to
`None`, which is left out of every hash payload and record, so a PC1 evaluation is byte-identical to
the harness before the selection existed. The 19 study configs committed before the default changed, and the historical diagnostics, pin
`"pc1"`; every later config names its estimator explicitly. Only `angle` depends on the selection. The stats primitives (`estimate_difference`, `RRPP`)
keep `"pc1"` as their default.

**Rank floor.** `min_components` is the smallest rank the stage-supervised double CV may select for
`pls` integration: the candidates are `min_components … max_components − 1`, so every outer-fold
selection, the modal rank and the pooled fit are at or above it. The default is `2`, so `angle` and
`shape` are measured in a space of at least two dimensions (at rank 1 two orientations are parallel or
antiparallel by construction and `angle`'s null is a two-point distribution). The default is hashed
into the cell id and parameter signature and recorded in `runtime_metadata["min_components"]` and in
the latent metadata's `integration_params.min_components`. Pass `min_components=1` for the unfloored
rule: `1` normalizes to `None`, which is left out of every hash payload and record, so a floor-1
evaluation is byte-identical to the harness before the floor existed. Those 19 historical study configs
pin `"min_components": 1` beside `"pc1"`, as do the historical diagnostics. `max_components` is
clamped to `[min_components + 1, min(n_features, n_samples)]`; a sample that cannot satisfy the floor
raises an error naming the floor and the counts. The diagnostic `forced_components` override keeps its
own range (`[2, max]`) and ignores the floor; `pca` and `pls_within_group` have fixed ranks by
construction. In a study config `evaluation.min_components` is a field and a design axis: `null`
names the evaluator's default and `1` the unfloored rule, as distinct values. The floor guarantees two
dimensions, not a second axis with signal; it was validated by `scripts/rank_floor_check.py` (the 2026-10-23 run
returned `adopt_floor` at both calibrated strengths, [report](../reports/rank-floor-2026-10-23.md)).

**Latent coordinates.** `latent_coordinates` names the coordinate system the `pls` latent space is
measured in. Absent (the default) it is the PLS scores X_in·R, R = `x_rotations_`, which are a sheared
image of the fitted span (see [measurement visibility](../measurement-visibility.md)). Pass
`latent_coordinates="orthonormal"` to measure X_in·Q instead, X_in = (X − x_mean) / x_std the final
model's input coordinates and Q = qr(R), the basis span capture already uses. Q equals the PLS weights
up to column signs, and `delta`, `angle` and `shape` are invariant to any orthogonal map of the latent
coordinates, so every orthonormal basis of the span gives the same statistics and p-values. Only the
coordinates change: the fitted model, the cross-validation and the selected or forced rank are those of
the scores, and the span-capture shares are identical. The latent matrix, the `pls_latent` checkpoint,
the configuration spectrum, every RRPP draw and the `population_latent` checkpoint are measured in the
new coordinates. The setting is recorded as `integration_params.latent_coordinates` in the latent
metadata and in `runtime_metadata["latent_coordinates"]`. It is rejected before any preprocessing or
fit with any integration method other than `pls` and with attribution (attribution's PLS-captured
reconstruction is defined only in score coordinates), and an unknown value is rejected naming the
allowed values. `"scores"` normalizes to `None`, which is left out of every hash payload and record, so
an evaluation without the setting is byte-identical to the harness before it existed
(`tests/data/orthonormal_coordinates_prechange_fixture.json`). `pls_orthonormal_from_pls(dataset, pls,
params)` builds the orthonormal integration from an existing score-coordinate `pls` integration of the
same dataset without refitting, equal to the fit from scratch, so one fit can be measured in both
coordinate systems; it refuses an integration that is not `pls`, has no fitted artifacts or is already
orthonormal, and `evaluate_semisynthetic_trajectory(..., latent=)` refuses a prebuilt integration whose
coordinates differ from its parameters. The setting is opt-in, and
`scripts/orthonormal_coordinates_check.py` validated it on 2026-11-09. That run returned `power_loss`:
size holds and the shear's off-target leak goes, but target power is lost at small, unequal and
four-stage designs ([report](../reports/orthonormal-coordinates-2026-11-09.md)). The production
measurement and `motco analyze` therefore use the scores, and the setting stays a diagnostic.

**Predictive-subspace coordinates.** The CV rank A does two jobs: it regularizes the stage fit, and it is
the number of dimensions the statistics are measured in. Three further values of `latent_coordinates`
keep the fit and measure in fewer dimensions. The stage labels are one-hot, so the final model's Y
loadings Q (K × A) have rank K − 1 whatever A is, and the fitted stage indicators T·Qᵀ move only along
the row space of Q. With V an orthonormal basis of that row space (numerical rank at 1e-10 of the
largest singular value; `predictive_directions(model)`), the predictive subspace is span(V) in score
space and span(R·V) in the model's input space, of dimension r = min(A, K − 1):

| Value | Latent matrix | Columns |
| --- | --- | --- |
| `"predictive"` | T·V, the scores projected on the subspace | r (`pred_<i>`) |
| `"predictive_orthonormal"` | X_in·qr(R·V), the input coordinates on an orthonormal basis of it | r (`pred_<i>`) |
| `"predictive_fitted"` | T·Qᵀ, the fitted stage indicators in the model's centred, scaled response units | K of rank r (`fitted_<i>`) |

- **One fit, one subspace.** The fitted model, the cross-validation and the selected or forced rank are
  those of the scores; the step is a column map of the final fit, so it follows a forced rank, block
  weighting, sparsity and the latent adjustment (where T is the raw features projected on the basis).
  The three values share the basis qr(R·V), so their span-capture shares are equal, and at most the
  scores'. The fitted stage indicators recomputed from the subspace equal the model's.
- **Equal to the scores at A ≤ K − 1.** V is then square and orthogonal, so `"predictive"` gives the
  scores' statistics and p-values.
- **What is measured there.** The latent matrix, the `pls_latent` checkpoint, the configuration spectrum,
  every RRPP draw and the `population_latent` checkpoint (through `LinearLatentMap.from_pls_predictive`).
  The latent metadata gains `integration_params.latent_coordinates` and `measured_dimension` (r), its
  `shape` and `n_features` describe the measured matrix, and `runtime_metadata["latent_coordinates"]`
  names the value. A fit whose Y loadings have rank below r is an error naming the rank.
- **Rejections**, all before any preprocessing or fit: any integration method other than `pls`,
  attribution, and fewer than three stages (the subspace would have one dimension, where `angle` is 0°
  or 180° by construction), each naming the value.
- **Absent, nothing changes.** `None` is hash-omitted, so every committed cell id, signature and record
  is unchanged (`tests/test_predictive_coordinates.py`).
- **Prebuilt fit.** `pls_coordinates_from_pls(dataset, pls, params)` builds the integration of any
  value other than the scores from an existing score-coordinate `pls` integration of the same dataset
  without refitting, equal to the fit from scratch, so one fit can be measured four ways;
  `pls_orthonormal_from_pls` is its orthonormal case. Both refuse an integration that is not `pls`, has
  no fitted artifacts or is not in score coordinates.
- **Status.** Measured and not adopted. `scripts/predictive_subspace_check.py`, the paired pilot of the
  three values against production, read **`keep_production`** on 2026-11-12
  ([report](../reports/predictive-subspace-2026-11-12.md)). In simulation they hold size, lose no protected
  power and gain strongly. On the SEA-AD plasmode's real noise all three exceed size (`delta` 0.13, `shape`
  0.08, against production's 0.042 and 0.026). Production and `motco analyze` measure in the scores, and the
  values stay diagnostics.

Set `permutations=0` for observed statistics only. When `permutations > 0`, the harness runs RRPP and computes upper-tail empirical p-values with plus-one correction:

```text
p = (1 + count(null >= observed)) / (1 + n_permutations)
```

**Permutation strata.** `permutation_strata="stage"` restricts every RRPP draw to exchange the reduced
model's residuals among samples of the same stage. `stage_strata(metadata, stage_col, stage_levels)`
gives each sample's position in the design's stage order, which the harness passes to
`RRPP(..., strata=)`. The integration, the rank, the coordinates and the observed statistics are
unchanged, so the setting applies with every method, every coordinate system and a prebuilt `latent=`;
only the p-values and the null summary move. `runtime_metadata["permutation_strata"]` names it when set.
`None` (the unrestricted draws) is hash-omitted, so every committed cell id, signature and record is
unchanged (`tests/test_permutation_strata.py`). The within-stage permutation pilot read
**`specificity_excess`** (2026-11-16): the null holds size but adds off-target `delta` and `shape` on in-span
rotations, so it stays opt-in; see [Within-stage permutation](analysis.md#within-stage-permutation).

The result includes observed `delta`, `angle`, and `shape` matrices, scalar two-group pair statistics, optional p-values, latent matrix metadata, generator truth metadata, runtime metadata, group/stage levels, and the trajectory contrast. Shape pair statistics and p-values are reported as unavailable for datasets with fewer than three stages.

### Realized-geometry decomposition

Generated semi-synthetic datasets also expose exact group-stage population means in integration units: methylation M-values and native expression/proteomics units. Evaluation uses one pooled fitted preprocessing artifact for both diagnostics and PLS, then reports:

| Checkpoint | Scopes | Interpretation |
|---|---|---|
| `population_native` | each omic | Exact construction and biological-cascade geometry without sampling noise |
| `population_standardized` | each omic and joint | Exact means under the replicate's pooled fitted feature scaling |
| `observed_standardized` | each omic and joint | Geometry actually presented to integration, including finite sampling |
| `pls_latent` | joint | Geometry retained in the fitted production PLS representation |
| `population_latent` | joint | Exact population means seen through the replicate's fitted linear map (only with `span_capture`) |

Every applicable scope records both group path lengths, pairwise `delta`, `angle`, and `shape`, and explicit availability flags. Joint native-space geometry is intentionally omitted because the unstandardized omic blocks use incompatible units. Raw distances across feature and latent checkpoints are not scale-equivalent; use the decomposition to locate changes in behavior rather than subtracting distances across spaces.

**Span capture.** `SimulationEvaluationParams(span_capture=True)` (opt-in; `False` normalizes to the
hash-omitted `None`) asks an evaluation in a linear space how much of the population trajectories its
fitted basis sees. It reuses the evaluation's own fitted map and preprocessor — nothing is refitted, so
the latent matrix, rank, statistics and p-values are identical with and without it — and adds the
`population_latent` checkpoint above plus a `span_capture` block. Every linear integration carries its
fitted map (`LatentIntegrationResult.linear_map`, a `LinearLatentMap`: the input centre and scale, an
orthonormal basis of the kept directions in those coordinates, and the map to latent coordinates), and
the block is computed in its input coordinates against that basis:

| Method | Input coordinates | Basis |
|---|---|---|
| `pls` | (x − x_mean) / x_std of the fitted model | QR of the rotations (as in 0.15.0, so PLS records are unchanged; the same basis in either `latent_coordinates`) |
| `pca` | x − column mean | the retained principal axes |
| `pls_residual_pca` | the PLS model's | QR of the rotations, then the residual axes |
| `concat` (standardized) | x | the identity: every share is 1 and `rank` = `n_features` |

The block's fields:

| Field | Meaning |
|---|---|
| `group_difference` | Share of Σ_s‖d_s‖² inside the span, d_s the population B − A difference at stage s minus its mean over stages; `null` when the difference is the same at every stage (the anchor, a translation), which none of the three statistics can see |
| `pooled_stage` | Share of the centred average stage means inside the span |
| `rank`, `n_features`, `random_share` | The fitted rank, the measured feature count and `rank / n_features`, the expected share of a random direction |

The shares are energy (squared-norm) shares. For a single direction the plasmode check's
`latent_capture.py` reported the norm share ‖Qᵀd‖/‖d‖, the square root of this one. `snf`,
`pls_within_group` and the unstandardized `concat` carry no map, and they and datasets without population
trajectories record neither the checkpoint nor the block.

**Stage-span guard.** A dataset generated with `construction="stage_span"` may only be measured on its
span layers: the harness raises, before any preprocessing or fit, when `integration_params["layers"]`
names other blocks, and the error names both block sets.

See the [Phase 2 findings](../reports/realized-generator-geometry-2026-08-05.md) for the revised orientation and shape construction contracts and the matched-seed characterization command.

## Grid orchestration

The grid orchestration layer enumerates parameter cells, runs local replicates through the evaluation harness, persists one JSONL row per replicate, resumes completed work, and summarizes rejection rates for Type I error or power studies.

```python
from pathlib import Path

from motco.simulations import (
    SemiSyntheticTrajectoryParams,
    SimulationEvaluationParams,
    SimulationRunConfig,
    enumerate_type_i_grid,
    run_simulation_grid,
    summarize_rejection_rates,
)

grid = enumerate_type_i_grid(
    baseline_generator_params=SemiSyntheticTrajectoryParams(seed=2, n_samples=60),
    evaluation_params=SimulationEvaluationParams(integration_method="concat", permutations=99),
    axes={
        "generator.n_samples": [60, 120],
        "generator.group_ratio": [0.5, 0.7],
    },
    n_replicates=3,
    base_seed=2026,
)

records = run_simulation_grid(
    grid,
    config=SimulationRunConfig(output_path=Path("simulation-results.jsonl")),
)
summaries = summarize_rejection_rates(records, alpha=0.05)
```

Each `SimulationCell` stores a stable `cell_id`, phase, `SemiSyntheticTrajectoryParams`, `SimulationEvaluationParams`, replicate count, base seed, and metadata such as the varied axis. Axis names use explicit namespaces: `generator.<field>` or `evaluation.<field>`.

Initial persistence is JSON Lines. Each row records cell and replicate IDs, deterministic seeds, a parameter signature, status, p-values, pair statistics, realized-geometry diagnostics, truth metadata, runtime metadata, cell metadata, and optional error details. The diagnostic schema version participates in the parameter signature. With `resume=True`, completed rows with matching parameter signatures are skipped. A matching cell/replicate with a different parameter signature raises unless `overwrite=True`; legacy rows remain readable but have no realized-geometry payload.

`summarize_rejection_rates` groups completed replicate rows by cell and statistic, then reports available replicate count, rejection count, rejection rate, Monte Carlo standard error, and unavailable replicate count. Missing statistics, such as shape p-values for two-stage datasets, remain unavailable rather than being counted as non-significant.

## Legacy InterSIM bridge

`run_intersim` calls the R InterSIM package and returns its matrices. Nothing in MOTCO's generation,
harness or studies uses it. The cached reference is exported by
`src/motco/simulations/export_reference.R`, and the fidelity fixtures are regenerated as described in
`src/motco/simulations/FIDELITY.md`.

### R dependency

The bridge is optional and requires `Rscript` plus the R `InterSIM` package:

```r
install.packages(
  "InterSIM",
  repos = c("https://cran.r-universe.dev", "https://cloud.r-project.org")
)
```

Check availability before running a simulation:

```python
from motco.simulations import check_intersim_available

availability = check_intersim_available()
if not availability.available:
    print(availability.message)
```

### Example

```python
from motco.simulations import InterSIMParams, run_intersim

result = run_intersim(
    InterSIMParams(
        seed=1203,
        n_sample=100,
        cluster_sample_prop=(0.3, 0.3, 0.4),
        delta_methyl=1.0,
        delta_expr=1.0,
        delta_protein=1.0,
        p_dmp=0.1,
    )
)

methylation = result.methylation
expression = result.expression
proteomics = result.proteomics
clusters = result.clusters
```

## API

::: motco.simulations.InterSIMParams

::: motco.simulations.InterSIMResult

::: motco.simulations.InterSIMAvailability

::: motco.simulations.SemiSyntheticTrajectoryParams

::: motco.simulations.SemiSyntheticTrajectoryDataset

::: motco.simulations.SimulationEvaluationParams

::: motco.simulations.SimulationEvaluationResult

::: motco.simulations.SimulationTrajectoryDesign

::: motco.simulations.LatentIntegrationResult

::: motco.simulations.SimulationCell

::: motco.simulations.SimulationGrid

::: motco.simulations.SimulationReplicateResult

::: motco.simulations.SimulationRunConfig

::: motco.simulations.SimulationSummaryResult

::: motco.simulations.check_intersim_available

::: motco.simulations.run_intersim

::: motco.simulations.generate_semisynthetic_trajectory

::: motco.simulations.integrate_semisynthetic_dataset

::: motco.simulations.build_simulation_trajectory_design

::: motco.simulations.evaluate_semisynthetic_trajectory

::: motco.simulations.enumerate_type_i_grid

::: motco.simulations.enumerate_power_grid

::: motco.simulations.run_simulation_replicate

::: motco.simulations.run_simulation_grid

::: motco.simulations.read_replicate_results

::: motco.simulations.append_replicate_results

::: motco.simulations.summarize_rejection_rates

## Phase 4 diagnostics and study gate

Phase 4 adds two optional, additive layers on top of the existing harness: a
bounded orientation-attribution diagnostic computed from the *same* fitted PLS
estimator that produced the trajectory scores, and a predeclared gate that turns
the study's operating characteristics into an explicit `proceed` / `hold` /
`indeterminate` decision for the paper-grade study.

Both are off by default. `SimulationEvaluationParams.attribution` is a disabled
`AttributionDiagnosticSettings`, and a study configuration without an
`attribution` or `matched_seeds` block behaves exactly as before. Enabling
attribution requires `integration_method="pls"`; `concat` and `snf` produce no
fitted estimator to condition on and are rejected with a descriptive error.

Every gate threshold lives in the study configuration's `acceptance.gate` block,
never in the summary or report code. See
`examples/trajectory_power_study/README.md` for the config fields, the matched-
seed and shared-anchor semantics, the gate rules, and the full output inventory.

::: motco.simulations.AttributionDiagnosticSettings

::: motco.simulations.attribution_diagnostics.compute_attribution_diagnostics

::: motco.simulations.attribution_diagnostics.derive_truth_driver_features

::: motco.simulations.study.AttributionSelector

::: motco.simulations.study.MatchedSeedPolicy

::: motco.simulations.study.Phase4GateConfig

::: motco.simulations.study.GateRule

::: motco.simulations.study.enumerate_study

::: motco.simulations.study.summarize_realized_geometry

## Angle-pivotality diagnostic

::: motco.simulations.pivotality.association_table

::: motco.simulations.pivotality.rejection_split_table

::: motco.simulations.pivotality.standardized_counterfactual_table

::: motco.simulations.pivotality.replicate_z

::: motco.simulations.pivotality.write_pivotality_tables

::: motco.simulations.study.summarize_pls_selection

::: motco.simulations.study.summarize_attribution

::: motco.simulations.study.localize_off_diagonal

::: motco.simulations.study.type_i_inflation_bound

::: motco.simulations.study.evaluate_phase4_gate

::: motco.simulations.study.Phase4GateDecision

::: motco.simulations.study.build_phase4_frames

::: motco.simulations.study.write_phase4_report

::: motco.simulations.study.render_phase4_figures
