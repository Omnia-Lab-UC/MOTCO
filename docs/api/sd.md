# Trajectory Analysis

Group trajectory differences: magnitude, orientation, and shape.

## Assumptions about the measurement space

The trajectory statistics use Euclidean geometry in the supplied outcome
matrix. Their interpretation therefore depends on how that matrix was built.

| Representation | What the statistics directly describe | Interpretation |
|---|---|---|
| Standardized concatenation | The complete standardized feature space | A transparent baseline, but feature weighting depends on standardization and block dimensionality |
| PCA or PLS scores | A linear projection of the feature space | Path length and direction can be related to the original features through the fitted loadings; omitted components still make the projection lossy |
| SNF spectral coordinates | A nonlinear embedding of a fused affinity graph | Euclidean length, angle, and Procrustes shape describe the embedding and are not guaranteed to preserve feature-space geometry |

`delta` and `angle` are most directly aligned with linear measurement spaces.
When using SNF, validate the intended geometric interpretation by simulation
and see [Interpreting trajectory geometry in SNF space](snf.md#interpreting-trajectory-geometry-in-snf-space).
Graph-native diffusion, connectivity, or transition-profile statistics would
be a separate methodology and are not implemented by the current trajectory
API.

## Interpreting shape

`shape` is a strict geometric-morphometric residual configuration statistic.
For each group trajectory, MOTCO centers the stage configuration and scales it
to unit centroid size. Pairwise shape distance is then the residual norm after
aligning one trajectory to the other over the **full orthogonal group** — the
alignment is unconstrained in determinant, so reflections are aligned away
rather than retained.

Under this contract, translation, positive uniform scale, and any orthogonal
transformation — proper rotation or reflection — do not produce nonzero `shape`
distance beyond numerical tolerance. Genuine configuration changes, such as
moving an interior stage so relative stage-to-stage distances change after size
normalization, remain positive.

The reflection policy is uniform: it does not depend on whether the stage
configuration spans the ambient space, so the statistic means the same thing at
every measurement checkpoint. A genuine mirror difference is an orientation
difference and is reported by `angle`.

## Interpreting orientation and identifying feature drivers

**Which orientation.** `estimate_difference` and `RRPP` measure each group's
orientation by `orientation_estimator`: `"pc1"` (their default), the first
principal axis of the group's centred stage means, or `"net_displacement"`, the
unit vector from the first to the last stage mean. `motco analyze` and the
simulation harness default to net displacement, so pass
`orientation_estimator="net_displacement"` to the primitives to measure what
they measure. Only `angle` depends on the choice.

**What an orientation difference means.** In a shared linear PLS space it means
that the groups progress through different relative combinations of the
molecular patterns retained by PLS. Different stage-associated feature sets are
one possible cause, but not the only one: the same features can change in
different proportions or signs, or one group can recruit an additional
correlated feature module.

**Which features drive it.** For each group's standardized feature-space
transition `d_g` between two stages, the contrast of the normalized transitions

```text
q = d_B / ||d_B|| − d_A / ||d_A||
```

isolates direction from magnitude: large positive or negative `q[j]` identify
features that contribute relatively more to one group's direction.
[Orientation Driver Attribution](attribution.md) computes it on the shared fitted
PLS model, for adjacent transitions and for the path as a whole, with its
PLS-reconstructed counterpart, bootstrap stability and module or pathway
summaries. Pooled VIP scores do not answer this question: they identify features
important to the pooled stage model, not features whose normalized stage
association differs between groups.

## Design matrix

::: motco.stats.design.get_model_matrix

::: motco.stats.design.build_ls_means

::: motco.stats.design.center_matrix

## Estimation

::: motco.stats.trajectory.estimate_betas

::: motco.stats.trajectory.get_observed_vectors

::: motco.stats.trajectory.estimate_difference

::: motco.stats.trajectory.pair_difference

## Permutation test

::: motco.stats.permutation.RRPP

::: motco.stats.permutation.residual_correction_scale

::: motco.stats.permutation.strata_groups

## Interaction test inside and outside a span

`delta`, `angle` and `shape` see a group difference only through its component
inside the latent span they are measured in. `interaction_split_test` asks
whether the groups differ by stage at all, and where, without a latent space:
it splits the group × stage interaction energy of the outcome exactly into the
part inside a given orthonormal basis (`span`) and the part in its orthogonal
complement (`complement`), beside the `total`. Each part is tested by a trace
pseudo-F under Freedman–Lane permutation of the reduced model's residuals,
with `RRPP`'s serial draws at the same seed and its residual corrections.

The basis must stay fixed across permutations and be built without the group
labels (for the production measurement, `qr(x_rotations_)` of the
stage-supervised PLS model in its input coordinates). The pseudo-F is the
statistic because its ratio cancels the residual scale the reduced model's
degrees of freedom remove; the interaction-SS p-value is a diagnostic. See
[Measurement visibility](../measurement-visibility.md) for how the parts are read.

::: motco.stats.interaction.interaction_split_test

::: motco.stats.interaction.InteractionSplitResult

::: motco.stats.interaction.InteractionSplitPart

## Per-feature interaction scan

The split test's `complement` sums interaction energy over every coordinate
outside the span, so a difference confined to a few features is lost in the
noise of the rest. `interaction_feature_scan` tests the same group × stage
interaction one feature at a time: each outcome column gets the one-column F
`(SS_int / df_int) / (RSS / df_res)`, and the features are combined by their
maximum. A sum pays for every noise dimension; a maximum pays only for the
search, so the scan targets differences on few features and the split test's
complement differences spread over many.

With permutations, the reduced model's residuals are permuted by Freedman–Lane
with `RRPP`'s serial draws at the same seed and its residual corrections (a
constant multiplier such as `df` cancels in every F). The global p-value is the
permutation p-value of the largest F, and each feature gets a Westfall–Young
step-down max-T adjusted p-value, which controls the familywise error rate over
the scanned features; the top feature's adjusted p-value is the global one.
Features with zero full-model residual variance (constant ones included) are
degenerate: they get no F or p-value and never enter a maximum. A draw costs
one `rank(F) × n` by `n × p` product, so 999 draws over 10,000 features take
seconds. A hit is a feature whose covariate-adjusted group difference changes
across stages; it does not say the feature drives a latent trajectory
difference. See [Measurement visibility](../measurement-visibility.md).

### By block

One maximum over every feature lets the block that most often gives the
largest null F set every block's bar: a block with many features, or with a
heavier-tailed null F, takes most of the familywise error. With `blocks=` (one
label per column) the scan shares the familywise error equally between the
blocks (`combination="block_bonferroni"`):

- **Within each block** the same step-down runs on the block's features alone,
  on the same draws and the same per-draw F, giving each feature its
  within-block value p⁽ᵏ⁾ and each block its own global p-value p_k (its top
  feature's p⁽ᵏ⁾).
- **Across blocks** each of the K blocks holding a non-degenerate feature is
  tested at α/K: a feature's adjusted p-value is `min(1, K · p⁽ᵏ⁾)` and the global
  p-value `min(1, K · min_k p_k)`, the smallest adjusted p-value. The union bound
  keeps the familywise error over all features at α whatever the dependence
  between blocks.
- **The result** adds `n_blocks_tested` (K), one `InteractionScanBlock` per label
  in order of first appearance (`name`, `columns`, `n_degenerate`, `max_f`,
  `max_column`, and with permutations `p_value` = p_k and `null_max_f`, every
  draw's block maximum) and `null_block_max_f` (draws × K). `max_f`,
  `max_column`, `null_max_f` and `null_max_column` stay the joint ones, and
  `hits()` reads the by-block adjusted p-values. A block whose columns are all
  degenerate has no maximum or p-value and does not count in K.
- **Identity.** One label on every column gives the joint scan's p-values and
  hits exactly; without labels the scan, its result and its serialization are
  unchanged.

A label list whose length is not the number of outcome columns is rejected
before any draw, naming both lengths. A hit at α/K needs at most
⌊(α/K)(1 + B)⌋ − 1 exceeding draws (24 of 999 at K = 2), so the split needs
B ≫ K/α, not the B ≫ p/α a per-feature minP would.

::: motco.stats.interaction.interaction_feature_scan

::: motco.stats.interaction.InteractionScanResult

::: motco.stats.interaction.InteractionScanBlock
