"""Semi-synthetic trajectory datasets from the numpy generator.

Trajectory differences between two groups are defined as **feature-set surgery
on the methylation differential indicators only** — gene-expression and protein
differential indicators are always *re-derived* from the (group-specific)
methylation indicators through the cached CpG→gene→protein incidence maps. This
honours the biological cascade (methylation drives expression drives protein)
and keeps the datasets realistic rather than tailored to MOTCO: we manipulate
only the original methylation features and never the latent space.

Group A inherits a random baseline trajectory whose per-stage methylation
indicators are drawn along a declared *continuity axis*
(``baseline_continuity``, ρ ∈ [0, 1)): each CpG's differential status follows a
stationary first-order Markov chain across stages, so the per-stage Bernoulli
(``p_dmp``) marginal is preserved at every ρ while the cross-stage correlation
is ρ^|t−s|. ρ = 0 is the independent, deliberately *not* forced continuous
endpoint — the isotropic stress test, byte-identical to the pre-axis generator —
and larger ρ makes stage means *trend*: pairwise distances grow with stage
separation, giving the configuration a dominant PC1 (a direction to differ in)
instead of a near-regular simplex with a near-zero eigengap. Group B is a
deterministic transform of A's **methylation** indicators. The plants are named
by what they change in the features (``docs/glossary.md``, Plants); the mode
names below are the code identifiers:

- ``none``        -- identical indicators (null).
- ``translation`` -- constant offset: A's stage-changing sites unchanged, plus an extra set ``U``
  of methylation sites (disjoint from the stage-changing sites) differential at
  *every* B stage and at none of A's. A constant group offset → moves only the
  (untested) group main effect, not size/orientation/shape.
- ``magnitude``   -- stage-effect scaling. ``magnitude_kind='joint'`` (the
  default) keeps the indicators and scales **every** omic's δ by the same
  ``1 + e`` → B's native-space trajectory is exactly ``1 + e`` times A's in
  every block, a size change that is pure in the joint standardized space as
  well as within each block. ``magnitude_kind='all'`` keeps the indicators and
  scales the global methylation δ alone (``δ_methyl_B = (1 + e)·δ_methyl``) →
  uniformly enlarges every methylation step but changes the direction of the
  concatenated trajectory; it was the default before the Phase 5 magnitude re-measurement
  and is pinned explicitly by the historical study configs.
  ``magnitude_kind='extremes'`` leaves δ and scales A's methylation indicators
  at the first and last stages only → a size change localized to the
  endpoints. ``extremes`` (like ``shape_kind='magnitude'`` below) remains a
  methylation-only scaling; the joint default does not extend to it.
- ``orientation`` -- feature relocation: relocate a fraction ``e`` of the stage-changing sites to
  different CpGs, the **same relocation at every stage** → the per-stage pattern
  runs along different feature axes.
- ``shape``       -- single-stage relocation or scaling: perturb a **single
  interior stage** (≥3 stages): relocate a
  fraction ``e`` of that stage's sites (``shape_kind='relocate'``) or scale that
  stage's methylation effect (``shape_kind='magnitude'``).

``group_effect_size`` (``e``) is the unified knob (``e = 0`` is null for every
mode). Cross-talk between statistics (e.g. magnitude moving ``shape`` via the
methylation ``rev.logit`` nonlinearity) is *expected and reported*, not
engineered away — how well MOTCO separates the modes is an open question the
study characterizes. Generation runs entirely on the numpy generator and cached
reference data — no R at runtime.

**Pool-limited surgeries and censoring.** ``orientation``, ``translation``, and
``shape`` with ``shape_kind='relocate'`` each draw their surgery from a finite
destination/candidate pool, so a large ``e`` can request more sites than the
pool holds. ``surgery_censoring`` makes that explicit: ``"error"`` (the default)
raises rather than realize a partial surgery, ``"clamp"`` realizes as much as
the pool allows. The pools depend on the per-replicate baseline draw, so whether
the limit binds is a property of the dataset, not of the config alone — which is
why the default fails loudly and truth metadata always records the nominal size,
the realized size, and a ``censored`` flag. Silent clamping made distinct
requested effects produce identical datasets and was reported as independent
evidence; see ``docs/reports/geometry-audit-2026-09-01.md`` finding F2.

**Stage-span construction (opt-in).** ``construction='stage_span'`` replaces
the surgeries above with a measurement-defined sensitivity construction. It
leaves both groups' indicators and effects at the baseline and instead edits
group B's exact null population stage means inside the span of B's own stage
configuration. The edit is made over ``span_layers`` (default: all three
blocks) in analysed units (methylation M-values), each feature divided by its
null population pooled SD — the within-cell variance (the reference covariance
diagonal) plus the between-cell variance of the null means at the realized cell
proportions, the population analogue of the pooled sample scaler. With ``z_s``
B's standardized stage means, centroid ``c``, path length ``L``, mean step
``L̄ = L / (S − 1)`` and ``u`` the unit net displacement:

- ``magnitude``   -- stage-effect scaling, ``c + (1 + e)(z_s − c)``: size ×(1 + e),
  as the joint surgery.
- ``orientation`` -- feature reweighting within the stage program: a rigid
  rotation of the configuration about ``c`` by ``θ = 90°·e`` (``e ≤ 2``)
  in the plane of ``u`` and ``v``, the leading principal direction of the
  configuration once its ``u`` components are removed: net-displacement
  ``angle`` = θ, ``delta`` = ``shape`` = 0.
- ``shape``       -- single-stage shift: the stage the ``shape`` surgery perturbs moves ``e·L̄`` off
  the chord between its neighbours (inside the span), then the configuration is
  rescaled to path length ``L`` and recentred on ``c``: ``delta`` = ``angle`` = 0.
- ``translation`` -- constant offset: every stage moves ``e·L̄`` along ``u``, an offset
  along the progression, the hardest in-span negative control.

The plant is mapped back to analysed units and added to group B's cell means
before sampling (``generate_omics(..., cell_shift_*=)``); blocks outside
``span_layers`` are untouched. The construction draws no random numbers, so a
stage-span dataset is the ``none`` dataset at the same seed plus the plant. It
is circular by design — it plants where the stage-supervised measurement looks
— and answers how sensitive the test is to a difference it can see, not how
visible the biologically grounded surgeries are. ``orientation`` and ``shape``
need a second in-span direction: fewer than three stages, or a configuration
whose second singular value is at most ``1e-8`` times its first, is an error.
Truth records the construction, the span layers, the effect parameters, the
intended population geometry in the null-standardized coordinates and the
plant's norm per stage; the population trajectories include the plant.
``construction='surgery'`` normalizes to ``None``, the default, so every
surgery dataset, cell id and signature is unchanged.

**Alignment with the stage span (opt-in).** ``span_alignment`` (φ, degrees in
``[0, 90]``) moves the feature reweighting onto stage-constant features, turning
the plane of the stage-span ``orientation`` edit from
``(u, v)`` to ``(u, w_φ)``, ``w_φ = cos φ·v + sin φ·o``, where ``o`` is a unit
direction on the span-layer features whose standardized null stage means are
constant across stages (the features the null stage program does not use), so
``o`` is orthogonal to the stage span without a projection. The intended
geometry is the same at every φ (``angle`` θ, ``delta`` = ``shape`` = 0); only
where the difference points changes. φ = 0 normalizes to ``None``, the reweighting
within the stage program; at φ = 90 with balanced cells B − A minus its stage mean is
orthogonal to the centred pooled stage means (the rhombus), the controlled
analogue of the relocation surgery. ``span_support`` = ``k`` restricts ``o`` to
``k`` such features chosen uniformly (absent: all of them); ``o`` is normalized
either way, so the plant's energy does not depend on its support. ``o`` comes
from ``np.random.default_rng([seed, SPAN_ALIGNMENT_STREAM])``, never the
sampling stream, so the dataset is still the null dataset plus the plant and
``o`` is shared by every effect and φ > 0 at a seed and support. Both settings
apply to ``orientation`` (and the null ``none``) under ``stage_span`` only; at
three stages a single-stage shift out of the plane would change the intended ``shape``, and
magnitude and translation have no out-of-span version. Truth records the
alignment, the support and a ``stage_span.out_of_span`` block (support size,
available features, span layers, a direction identifier).

**Planted scale (opt-in).** The null pooled SD does not depend on the plant,
but the measurement's sample scaler estimates the *planted* population's pooled
SD, which does: under the null scale the single-stage shift and the feature reweighting change B's path
length where the scaler looks. ``span_scale='planted'`` makes the edit exact
there. From the null SD, each update standardizes the null configuration by the
current SD, edits it, maps the plant back to analysed units and takes the
pooled SD of A's null and B's planted cell means (``planted_pooled_scale``: the
within-cell variance plus the between-cell variance of all ``2 · S`` cell means
at the realized sizes); it stops once no feature's SD moves by more than
``1e-12`` (relative) and fails, naming the mode, the effect and the last
change, after 200 updates. At the fixed point B's planted-standardized
configuration is the mode's edit of A's, so ``delta`` (orientation, shape,
translation), ``angle`` (shape, translation) and ``shape`` (orientation,
translation) are preserved exactly in those coordinates. ``magnitude`` needs no
iteration (scaling about the centroid commutes with a per-feature scale) and
keeps the null-scale plant bit for bit. The dataset is still the null dataset
plus the plant. Truth gains ``span_scale``, and the ``stage_span`` block reads
``units: "planted_standardized"`` with ``scale_iterations`` and
``scale_residual``; its geometry is computed in the planted coordinates. The
setting applies under ``stage_span`` only and not with ``span_alignment``
(whose out-of-span direction is drawn in null-standardized coordinates);
absent, every dataset, truth record, cell id and signature is unchanged.

**Group dispersion (opt-in).** ``group_dispersion_scale`` (a positive finite
``s``) multiplies the noise standard deviation of the second label in
``group_labels``, in every block and at every stage; the first group keeps the
reference noise. The scale acts on noise and the modes on means, so it composes
with every mode and construction, and the population trajectories and
indicators do not move. It draws no random numbers
(``generate_omics(..., noise_scale=)``): the dataset is the one without the
setting at the same seed with group B's samples stretched about their exact
cell means, methylation in M-values before the inverse logit. Under
``stage_span`` the null and planted pooled SDs take each feature's within-cell
variance as ``(n_A + s²·n_B) / (n_A + n_B)`` times the reference variance at
the realized group sizes, so the edit stays exact in the scale the data have.
Truth gains a ``group_dispersion`` block (the scale, the covariance multiplier
``s²`` and the group). The scale is part of the design, not of the group
transform, so a zero-effect cell keeps it. ``1`` normalizes to ``None``, the
default; absent, every dataset, truth record, cell id and signature is
unchanged.

**Stage dispersion (opt-in).** ``stage_dispersion_scale`` (one positive finite
multiplier per stage, in stage order) multiplies the noise standard deviation
of every sample at that stage, in both groups and every block; it composes with
``group_dispersion_scale`` as a product per cell, so a group-B cell at stage
``k`` has ``m_k · s`` times the reference SD. Like the group scale it acts on
noise only and draws no random numbers (``generate_omics(..., noise_scale=)``
with one scale per cell): the dataset is the one without the setting at the
same seed with each cell stretched about its exact mean by its multiplier,
methylation in M-values before the inverse logit, and the population
trajectories and indicators do not move. Under ``stage_span`` the null and
planted pooled SDs take each feature's within-cell variance as
``Σ_c n_c·m_c² / Σ_c n_c`` times the reference variance over the realized
cells (``dispersion_within_multiplier``), so the edit stays exact in the scale
the data have; with a group scale alone this is the group term above. Truth
gains a ``stage_dispersion`` block (each stage's multiplier and its square). A
zero-effect cell keeps the setting. All ones normalizes to ``None``, the
default; absent, every dataset, truth record, cell id and signature is
unchanged.

**Null feature copies (opt-in).** ``null_feature_copies`` (a positive integer
``c``) appends ``c`` null copies of the reference features to every block, so
the three blocks hold ``658·(1 + c)`` features. A null copy is the generator's
own draw of the reference with no differential feature at any stage in either
group: for each group one :func:`generate_omics` call with every indicator at
zero and the group's effect sizes, cell sizes and noise scales (so the
dispersion settings reach the copies), the first group first. Its features have
the reference means and covariance, the same mean in every group × stage cell,
and no dependence on the reference features or on another copy. Copy ``j``
(``1 … c``) is drawn from ``np.random.default_rng([seed, NULL_COPY_STREAM,
j])`` after the dataset's own sampling, so the reference features, the
metadata, the indicators and the group transform are the dataset without the
setting byte for byte, and the copies at one count are the first copies at any
larger count. Each block holds its reference features first, then the copies in
order, named ``<feature>.null<j>``. The trajectory construction stays on the
reference features: indicators, surgeries and their pools, the stage-span plant
with its pooled scales and the out-of-span direction are computed as without
the setting, and no copy is planted. Truth gains a ``null_feature_copies``
block (the count and each block's reference and total feature counts), its
indicator matrices gain zero rows for the copies, and the population
trajectories gain the copies' base means in every cell. The count is part of
the design, so a zero-effect cell keeps it. ``0`` normalizes to ``None``, the
default; absent, no line of the copies' path runs and every dataset, truth
record, cell id and signature is unchanged.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from typing import Any, Callable, Literal, Mapping, Sequence

import numpy as np
import pandas as pd

from motco.simulations.generator import (
    GeneratedOmics,
    derive_coupled_indicators,
    generate_omics,
    markov_indicators,
    omic_population_means,
)
from motco.simulations.reference import IntersimReference, load_reference
from motco.stats.trajectory import estimate_difference

OmicsLayer = Literal["methylation", "expression", "proteomics"]
TrajectoryMode = Literal["none", "translation", "magnitude", "orientation", "shape"]
ShapeKind = Literal["relocate", "magnitude"]
MagnitudeKind = Literal["all", "extremes", "joint"]
SurgeryCensoring = Literal["error", "clamp"]
Construction = Literal["surgery", "stage_span"]
SpanScale = Literal["planted"]

_OMICS_LAYERS: tuple[OmicsLayer, ...] = ("methylation", "expression", "proteomics")
_MODES = frozenset({"none", "translation", "magnitude", "orientation", "shape"})
_SHAPE_KINDS = frozenset({"relocate", "magnitude"})
_MAGNITUDE_KINDS = frozenset({"all", "extremes", "joint"})
_SURGERY_CENSORINGS = frozenset({"error", "clamp"})
_CONSTRUCTIONS = frozenset({"surgery", "stage_span"})
_SPAN_SCALES = frozenset({"planted"})

#: Largest stage-span orientation effect: ``e = 2`` rotates the configuration by 180°.
STAGE_SPAN_MAX_ORIENTATION_EFFECT = 2.0

#: A stage-span configuration whose second singular value is at most this
#: fraction of its first has no second in-span direction.
STAGE_SPAN_RANK_TOLERANCE = 1e-8

#: A pooled population SD below this keeps unit scale, as the sample scaler does.
_SCALE_TOLERANCE = 1e-10

#: The planted-scale fixed point stops once no feature's pooled SD changes by
#: more than this relative amount in one update.
PLANTED_SCALE_TOLERANCE = 1e-12

#: Updates the planted-scale fixed point may take before it is an error.
PLANTED_SCALE_MAX_ITERATIONS = 200


class SemiSyntheticTrajectoryError(ValueError):
    """Raised when semi-synthetic trajectory generation parameters are invalid."""


@dataclass(frozen=True)
class SemiSyntheticTrajectoryParams:
    """Parameters for semi-synthetic trajectory generation.

    ``group_ratio`` is the proportion assigned to the first label in
    ``group_labels`` within every stage. ``group_effect_size`` is the unified
    effect knob described in the module docstring (``0`` is null for all modes).
    ``p_dmp`` is the per-stage probability that a methylation feature is
    differential (InterSIM's ``p.DMP``); expression/protein indicators are
    derived from it via the cross-omic maps. ``baseline_continuity`` (ρ) is the
    baseline stage-program continuity described in the module docstring: 0 draws
    each stage's program independently, higher values make a CpG's differential
    status persist across adjacent stages with correlation ρ while holding every
    stage's marginal at ``p_dmp``. ``delta_*`` are the per-omic
    mean-shift sizes (InterSIM's ``delta.*``). ``shape_kind`` selects the
    single-interior-stage perturbation used by ``shape``. ``magnitude_kind``
    selects whether ``magnitude`` scales every omic's effect size together
    (``joint``, the default), group B's methylation effect alone at *all*
    stages (``all``, a uniform methylation δ scale), or the methylation effect
    only at the *extreme* stages (``extremes``, first and last) leaving interior
    stages at the baseline effect.
    ``group_stage_sizes`` is the explicit alternative to ``n_samples`` /
    ``stage_sample_prop`` / ``group_ratio``: one tuple of per-stage counts per
    group, rows ordered as ``group_labels`` and columns as stages, realized
    exactly. It may not be combined with a non-default proportional setting.
    ``None`` (the default) keeps proportional sizing, byte-identical to the
    generator before the table existed.
    ``surgery_censoring`` is the policy for pool-limited surgeries described in
    the module docstring: ``"error"`` (default) refuses to realize a partial
    surgery, ``"clamp"`` realizes the largest surgery the pool allows. Use
    ``"clamp"`` only to reproduce a historical run or for exploratory work where
    a partial surgery is acceptable — under it the requested effect no longer
    labels the realized construction.
    ``construction`` selects how the effect modes are realized: ``None`` (the
    default; ``"surgery"`` normalizes to it) is the feature-set surgery,
    ``"stage_span"`` the opt-in stage-span construction described in the module
    docstring. ``span_layers`` names the blocks the stage span is computed over
    (``None`` = all three, canonical order) and is accepted only under
    ``stage_span``. Both are omitted from cell ids and signatures while
    ``None``.
    ``span_alignment`` (φ, degrees in ``[0, 90]``) tilts the stage-span
    orientation's rotation plane out of the stage span, and ``span_support``
    (a positive integer ``k``, or ``None`` for every eligible feature) sets the
    support of the out-of-span direction; see the module docstring. φ = 0
    normalizes to ``None``. Both are accepted only under ``stage_span`` with
    ``orientation`` or ``none`` and are omitted from cell ids and signatures
    while ``None``.
    ``span_scale`` selects the scale the stage-span edit is exact in: ``None``
    (the default) the null population pooled SD, ``"planted"`` the planted
    population's pooled SD, solved as a fixed point; see the module docstring.
    It is accepted only under ``stage_span``, not with ``span_alignment``, and
    is omitted from cell ids and signatures while ``None``.
    ``group_dispersion_scale`` (a positive finite ``s``) multiplies the noise
    standard deviation of the second group in ``group_labels`` in every block
    and at every stage, about unchanged means (covariance ``s²`` times the
    reference); see the module docstring. ``1`` normalizes to ``None``, the
    default, which is omitted from cell ids and signatures.
    ``stage_dispersion_scale`` (one positive finite multiplier per stage)
    multiplies the noise standard deviation of every sample at each stage, in
    both groups and every block, about unchanged means, times the group scale
    where that is set; see the module docstring. A sequence is held as a tuple
    of floats; all ones normalizes to ``None``, the default, which is omitted
    from cell ids and signatures.
    ``null_feature_copies`` (a positive integer ``c``) appends ``c`` null
    copies of the reference features to every block, each drawn on its own
    stream with no differential feature; see the module docstring. ``0``
    normalizes to ``None``, the default, which is omitted from cell ids and
    signatures.
    """

    seed: int
    trajectory_mode: TrajectoryMode = "none"
    n_samples: int = 600
    n_stages: int = 3
    group_effect_size: float = 0.0
    group_ratio: float = 0.5
    group_labels: tuple[str, str] = ("A", "B")
    p_dmp: float = 0.2
    baseline_continuity: float = 0.0
    delta_methyl: float = 2.0
    delta_expr: float = 2.0
    delta_protein: float = 2.0
    shape_kind: ShapeKind = "relocate"
    magnitude_kind: MagnitudeKind = "joint"
    surgery_censoring: SurgeryCensoring = "error"
    stage_sample_prop: tuple[float, ...] | None = None
    group_stage_sizes: tuple[tuple[int, ...], tuple[int, ...]] | None = None
    construction: Construction | None = None
    span_layers: tuple[OmicsLayer, ...] | None = None
    span_alignment: float | None = None
    span_support: int | None = None
    span_scale: SpanScale | None = None
    group_dispersion_scale: float | None = None
    stage_dispersion_scale: tuple[float, ...] | None = None
    null_feature_copies: int | None = None

    def __post_init__(self) -> None:
        if self.construction == "surgery":
            object.__setattr__(self, "construction", None)
        copies = self.null_feature_copies
        if isinstance(copies, int | np.integer) and not isinstance(copies, bool):
            # No copies is the reference width: the hash-omitted spelling.
            object.__setattr__(self, "null_feature_copies", None if copies == 0 else int(copies))
        alignment = self.span_alignment
        if isinstance(alignment, int | float | np.integer | np.floating) and not isinstance(alignment, bool):
            if alignment == 0:
                # Zero alignment is the reweighting within the stage program: the hash-omitted spelling.
                object.__setattr__(self, "span_alignment", None)
        dispersion = self.group_dispersion_scale
        if isinstance(dispersion, int | float | np.integer | np.floating) and not isinstance(dispersion, bool):
            if dispersion == 1:
                # A unit scale is equal dispersion: the hash-omitted spelling.
                object.__setattr__(self, "group_dispersion_scale", None)
        stage_dispersion = self.stage_dispersion_scale
        if isinstance(stage_dispersion, Sequence | np.ndarray) and not isinstance(stage_dispersion, str | bytes):
            values: tuple[Any, ...] | None = tuple(stage_dispersion)
            if values and all(_is_real_number(value) for value in values):
                # Floats, so equal multipliers hash equally; all ones is equal
                # dispersion, the hash-omitted spelling. Anything else is held
                # as a tuple for the validator to name.
                values = tuple(float(value) for value in values)
                if all(value == 1 for value in values):
                    values = None
            object.__setattr__(self, "stage_dispersion_scale", values)
        layers = self.span_layers
        if layers is not None and not isinstance(layers, str | bytes) and isinstance(layers, Sequence):
            names = tuple(str(layer) for layer in layers)
            if set(names) <= set(_OMICS_LAYERS) and len(set(names)) == len(names):
                # Canonical order, so equal span sets hash equally.
                names = tuple(layer for layer in _OMICS_LAYERS if layer in names)
            object.__setattr__(self, "span_layers", names)


#: Proportional sizing fields that conflict with an explicit ``group_stage_sizes``.
_PROPORTIONAL_SIZING_FIELDS: tuple[str, ...] = ("n_samples", "stage_sample_prop", "group_ratio")


@dataclass(frozen=True)
class PopulationTrajectories:
    """Exact group-stage means in integration units, keyed by omic layer.

    Each frame uses a ``(group, stage)`` MultiIndex and canonical feature
    columns. Methylation values are M-values rather than stored B values.
    """

    layers: dict[OmicsLayer, pd.DataFrame]


@dataclass(frozen=True)
class SemiSyntheticTrajectoryDataset:
    """MOTCO-ready semi-synthetic trajectory dataset."""

    methylation: pd.DataFrame
    expression: pd.DataFrame
    proteomics: pd.DataFrame
    metadata: pd.DataFrame
    truth: dict[str, Any] = field(default_factory=dict)
    population_trajectories: PopulationTrajectories | None = None


@dataclass(frozen=True)
class _GroupIndicators:
    methyl: np.ndarray
    expr: np.ndarray
    protein: np.ndarray


def generate_semisynthetic_trajectory(
    params: SemiSyntheticTrajectoryParams,
    *,
    reference: IntersimReference | None = None,
) -> SemiSyntheticTrajectoryDataset:
    """Generate a semi-synthetic trajectory dataset using the numpy generator."""

    _validate_params(params)
    ref = reference if reference is not None else load_reference()
    rng = np.random.default_rng(params.seed)

    if params.group_stage_sizes is not None:
        group_a_sizes, group_b_sizes = (list(row) for row in params.group_stage_sizes)
    else:
        stage_sizes = _stage_sizes(params)
        group_a_sizes, group_b_sizes = _group_stage_sizes(stage_sizes, params)

    methyl_a = _baseline_methyl(rng, ref, params)
    deltas_a = (params.delta_methyl, params.delta_expr, params.delta_protein)
    transform_meta: dict[str, Any]
    if params.construction == "stage_span":
        # Draws nothing: B keeps A's indicators and effects, so the stream is the
        # ``none`` stream and B's plant is added to its cell means below.
        methyl_b, deltas_b, transform_meta = methyl_a.copy(), deltas_a, {}
    else:
        methyl_b, deltas_b, transform_meta = _transform_group_b(rng, ref, params, methyl_a)

    indicators_a = _derive_group(methyl_a, ref)
    indicators_b = _derive_group(methyl_b, ref)

    plant: _StageSpanPlant | None = None
    if params.construction == "stage_span":
        plant = _stage_span_plant(ref, params, indicators_a, deltas_a, group_a_sizes, group_b_sizes)
        transform_meta = plant.transform
    shifts_b = plant.shifts if plant is not None else None

    noise_a, noise_b = _group_noise_scales(params)
    gen_a = _generate_group(rng, ref, indicators_a, deltas_a, group_a_sizes, noise_scale=noise_a)
    gen_b = _generate_group(rng, ref, indicators_b, deltas_b, group_b_sizes, shifts=shifts_b, noise_scale=noise_b)
    population_trajectories = _build_population_trajectories(
        ref, params, indicators_a, indicators_b, deltas_a, deltas_b, shifts_b=shifts_b
    )

    methylation, expression, proteomics, metadata = _assemble(
        ref, params, gen_a, gen_b, group_a_sizes, group_b_sizes
    )
    truth = _build_truth(params, indicators_a, indicators_b, deltas_a, deltas_b, transform_meta)
    if params.group_stage_sizes is not None:
        truth["group_stage_sizes"] = {
            params.group_labels[0]: list(group_a_sizes),
            params.group_labels[1]: list(group_b_sizes),
        }
    if params.group_dispersion_scale is not None:
        dispersion = float(params.group_dispersion_scale)
        truth["group_dispersion"] = {
            "scale": dispersion,
            "covariance_multiplier": dispersion**2,
            "group": params.group_labels[1],
        }
    if params.stage_dispersion_scale is not None:
        stage_scales = [float(value) for value in params.stage_dispersion_scale]
        truth["stage_dispersion"] = {
            "scale": stage_scales,
            "covariance_multiplier": [value**2 for value in stage_scales],
        }
    if plant is not None:
        truth.update(plant.truth)
    if params.null_feature_copies is not None:
        # After every draw of the dataset's own stream: each copy has its own.
        blocks, population_trajectories = _append_null_copies(
            ref,
            params,
            {"methylation": methylation, "expression": expression, "proteomics": proteomics},
            population_trajectories,
            truth,
            deltas=(deltas_a, deltas_b),
            sizes=(group_a_sizes, group_b_sizes),
            noise=(noise_a, noise_b),
        )
        methylation, expression, proteomics = blocks["methylation"], blocks["expression"], blocks["proteomics"]

    return SemiSyntheticTrajectoryDataset(
        methylation=methylation,
        expression=expression,
        proteomics=proteomics,
        metadata=metadata,
        truth=truth,
        population_trajectories=population_trajectories,
    )


# --------------------------------------------------------------------------- #
# Validation
# --------------------------------------------------------------------------- #


def _validate_params(params: SemiSyntheticTrajectoryParams) -> None:
    if params.trajectory_mode not in _MODES:
        raise SemiSyntheticTrajectoryError(f"Unknown trajectory_mode: {params.trajectory_mode}")
    if params.shape_kind not in _SHAPE_KINDS:
        raise SemiSyntheticTrajectoryError(f"Unknown shape_kind: {params.shape_kind}")
    if params.magnitude_kind not in _MAGNITUDE_KINDS:
        raise SemiSyntheticTrajectoryError(f"Unknown magnitude_kind: {params.magnitude_kind}")
    if params.surgery_censoring not in _SURGERY_CENSORINGS:
        raise SemiSyntheticTrajectoryError(
            f"Unknown surgery_censoring: {params.surgery_censoring}; "
            f"expected one of {sorted(_SURGERY_CENSORINGS)}."
        )
    if len(params.group_labels) != 2 or params.group_labels[0] == params.group_labels[1]:
        raise SemiSyntheticTrajectoryError("group_labels must contain two distinct labels.")
    if not (0 < params.group_ratio < 1):
        raise SemiSyntheticTrajectoryError("group_ratio must be between 0 and 1.")
    if params.group_effect_size < 0:
        raise SemiSyntheticTrajectoryError("group_effect_size must be non-negative.")
    if not (0 <= params.p_dmp <= 1):
        raise SemiSyntheticTrajectoryError("p_dmp must be between 0 and 1.")
    if not (0 <= params.baseline_continuity < 1):
        raise SemiSyntheticTrajectoryError(
            "baseline_continuity must be in [0, 1); "
            f"got {params.baseline_continuity}. (1 is a degenerate constant "
            "stage program and is excluded.)"
        )
    if params.n_stages < 2:
        raise SemiSyntheticTrajectoryError("n_stages must be at least 2.")
    validate_construction(params)
    if params.trajectory_mode == "shape" and params.n_stages < 3:
        raise SemiSyntheticTrajectoryError("trajectory_mode='shape' requires at least three stages.")
    for name in ("delta_methyl", "delta_expr", "delta_protein"):
        if getattr(params, name) < 0:
            raise SemiSyntheticTrajectoryError(f"{name} must be non-negative.")
    if params.stage_sample_prop is not None:
        if len(params.stage_sample_prop) != params.n_stages:
            raise SemiSyntheticTrajectoryError("stage_sample_prop must have one entry per stage.")
        if abs(sum(params.stage_sample_prop) - 1.0) > 1e-6:
            raise SemiSyntheticTrajectoryError("stage_sample_prop must sum to 1.")
    if params.group_stage_sizes is not None:
        _validate_group_stage_sizes(params)
    _validate_group_dispersion(params)
    validate_stage_dispersion(params)
    validate_null_feature_copies(params)


def validate_null_feature_copies(params: SemiSyntheticTrajectoryParams) -> None:
    """Reject a ``null_feature_copies`` that is not a positive integer."""

    copies = params.null_feature_copies
    if copies is None:
        return
    if isinstance(copies, bool) or not isinstance(copies, int | np.integer) or int(copies) < 1:
        raise SemiSyntheticTrajectoryError(
            f"null_feature_copies must be a positive integer (0 or None for no copies); got {copies!r}."
        )


def validate_stage_dispersion(params: SemiSyntheticTrajectoryParams) -> None:
    """Reject a ``stage_dispersion_scale`` that is not one positive finite multiplier per stage."""

    scales = params.stage_dispersion_scale
    if scales is None:
        return
    if not isinstance(scales, Sequence | np.ndarray) or isinstance(scales, str | bytes):
        raise SemiSyntheticTrajectoryError(
            f"stage_dispersion_scale must be a sequence of one positive finite multiplier per stage; got {scales!r}."
        )
    if len(scales) != params.n_stages:
        raise SemiSyntheticTrajectoryError(
            f"stage_dispersion_scale must have one multiplier per stage (n_stages={params.n_stages}); "
            f"got {len(scales)}: {scales!r}."
        )
    if not all(_is_real_number(value) and np.isfinite(float(value)) and float(value) > 0 for value in scales):
        raise SemiSyntheticTrajectoryError(
            f"stage_dispersion_scale must hold positive finite numbers; got {scales!r}."
        )


def _is_real_number(value: Any) -> bool:
    return not isinstance(value, bool) and isinstance(value, int | float | np.integer | np.floating)


def _validate_group_dispersion(params: SemiSyntheticTrajectoryParams) -> None:
    """Reject a ``group_dispersion_scale`` that is not a positive finite number."""

    scale = params.group_dispersion_scale
    if scale is None:
        return
    if isinstance(scale, bool) or not isinstance(scale, int | float | np.integer | np.floating):
        raise SemiSyntheticTrajectoryError(
            f"group_dispersion_scale must be a positive finite number; got {scale!r}."
        )
    if not np.isfinite(float(scale)) or float(scale) <= 0:
        raise SemiSyntheticTrajectoryError(
            f"group_dispersion_scale must be a positive finite number; got {scale!r}."
        )


def validate_construction(params: SemiSyntheticTrajectoryParams) -> None:
    """Reject an unknown construction, misplaced or malformed span layers, or an infeasible stage-span edit."""

    construction = params.construction
    if construction is not None and construction not in _CONSTRUCTIONS:
        raise SemiSyntheticTrajectoryError(
            f"Unknown construction: {construction!r}; expected one of {sorted(_CONSTRUCTIONS)}."
        )
    _validate_alignment(params)
    _validate_span_scale(params)
    if construction != "stage_span":
        if params.span_layers is not None:
            raise SemiSyntheticTrajectoryError(
                f"span_layers {_display_layers(params.span_layers)} is set but construction is not "
                "'stage_span'; span_layers names the blocks of the stage-span construction only."
            )
        return
    resolve_span_layers(params)
    mode = params.trajectory_mode
    if mode in ("orientation", "shape") and params.n_stages < 3:
        raise SemiSyntheticTrajectoryError(
            f"construction='stage_span' with trajectory_mode={mode!r} needs at least three stages: "
            f"the stage span of a {params.n_stages}-stage configuration has no second direction."
        )
    if mode == "orientation" and params.group_effect_size > STAGE_SPAN_MAX_ORIENTATION_EFFECT:
        raise SemiSyntheticTrajectoryError(
            f"construction='stage_span' orientation rotates by 90°·e, so group_effect_size must be at most "
            f"{STAGE_SPAN_MAX_ORIENTATION_EFFECT:g} (180°); got {params.group_effect_size}."
        )


def _validate_alignment(params: SemiSyntheticTrajectoryParams) -> None:
    """Reject a malformed or misplaced ``span_alignment`` / ``span_support``."""

    alignment, support = params.span_alignment, params.span_support
    if alignment is None and support is None:
        return
    if alignment is not None:
        if isinstance(alignment, bool) or not isinstance(alignment, int | float | np.integer | np.floating):
            raise SemiSyntheticTrajectoryError(
                f"span_alignment must be an angle in degrees in [0, 90]; got {alignment!r}."
            )
        if not (0.0 <= float(alignment) <= 90.0):
            raise SemiSyntheticTrajectoryError(
                f"span_alignment must be an angle in degrees in [0, 90]; got {alignment!r}."
            )
    if support is not None:
        if isinstance(support, bool) or not isinstance(support, int | np.integer) or int(support) < 1:
            raise SemiSyntheticTrajectoryError(f"span_support must be a positive integer; got {support!r}.")
        if alignment is None:
            raise SemiSyntheticTrajectoryError(
                f"span_support={support} is set but span_alignment is absent or 0; the support belongs to "
                "the out-of-span direction of an alignment above 0."
            )
    setting = "span_alignment" if alignment is not None else "span_support"
    if params.construction != "stage_span":
        raise SemiSyntheticTrajectoryError(
            f"{setting} is set but construction is not 'stage_span'; the alignment tilts the stage-span "
            "orientation only."
        )
    if params.trajectory_mode not in ("orientation", "none"):
        raise SemiSyntheticTrajectoryError(
            f"{setting} is set with trajectory_mode={params.trajectory_mode!r}; the alignment applies to "
            "'orientation' (and the null 'none') only."
        )


def _validate_span_scale(params: SemiSyntheticTrajectoryParams) -> None:
    """Reject an unknown or misplaced ``span_scale``."""

    scale = params.span_scale
    if scale is None:
        return
    if not isinstance(scale, str) or scale not in _SPAN_SCALES:
        raise SemiSyntheticTrajectoryError(
            f"Unknown span_scale: {scale!r}; expected null or one of {sorted(_SPAN_SCALES)}."
        )
    if params.construction != "stage_span":
        raise SemiSyntheticTrajectoryError(
            f"span_scale={scale!r} is set but construction is not 'stage_span'; the scale belongs to the "
            "stage-span edit only."
        )
    if params.span_alignment is not None:
        raise SemiSyntheticTrajectoryError(
            f"span_scale={scale!r} and span_alignment are not supported together: the out-of-span direction "
            "is drawn in null-standardized coordinates."
        )


def resolve_span_layers(params: SemiSyntheticTrajectoryParams) -> tuple[OmicsLayer, ...]:
    """The blocks a stage-span construction is computed over, in canonical order.

    ``None`` means all three blocks. A declared set must be non-empty, known
    and duplicate-free; anything else is an error naming the value.
    """

    raw = params.span_layers
    if raw is None:
        return _OMICS_LAYERS
    if isinstance(raw, str | bytes) or not isinstance(raw, Sequence):
        raise SemiSyntheticTrajectoryError(
            f"span_layers must be a list of layer names from {list(_OMICS_LAYERS)}; got {raw!r}."
        )
    names = [str(layer) for layer in raw]
    if not names:
        raise SemiSyntheticTrajectoryError(
            f"span_layers must not be empty; allowed layers: {list(_OMICS_LAYERS)}."
        )
    unknown = sorted(set(names) - set(_OMICS_LAYERS))
    if unknown:
        raise SemiSyntheticTrajectoryError(
            f"span_layers names unknown layer(s) {unknown}; allowed layers: {list(_OMICS_LAYERS)}."
        )
    if len(set(names)) != len(names):
        raise SemiSyntheticTrajectoryError(f"span_layers repeats a layer: {names}.")
    return tuple(layer for layer in _OMICS_LAYERS if layer in names)


def _display_layers(layers: Any) -> Any:
    return list(layers) if isinstance(layers, tuple | list) else layers


def _validate_group_stage_sizes(params: SemiSyntheticTrajectoryParams) -> None:
    defaults = SemiSyntheticTrajectoryParams(seed=params.seed)
    conflicts = [
        name for name in _PROPORTIONAL_SIZING_FIELDS if getattr(params, name) != getattr(defaults, name)
    ]
    if conflicts:
        raise SemiSyntheticTrajectoryError(
            "group_stage_sizes fixes every group-stage cell size and cannot be combined with "
            f"non-default proportional sizing: {', '.join(conflicts)}."
        )
    table = params.group_stage_sizes
    assert table is not None
    if len(table) != 2:
        raise SemiSyntheticTrajectoryError(
            f"group_stage_sizes must have exactly two rows (one per group label); got {len(table)}."
        )
    for label, row in zip(params.group_labels, table, strict=True):
        if len(row) != params.n_stages:
            raise SemiSyntheticTrajectoryError(
                f"group_stage_sizes row for group {label!r} must have one entry per stage "
                f"(n_stages={params.n_stages}); got {len(row)}."
            )
        if any(isinstance(n, bool) or not isinstance(n, int | np.integer) or n < 1 for n in row):
            raise SemiSyntheticTrajectoryError(
                f"group_stage_sizes cells must be integers >= 1; group {label!r} has {list(row)}."
            )


# --------------------------------------------------------------------------- #
# Sizing
# --------------------------------------------------------------------------- #


def _stage_sizes(params: SemiSyntheticTrajectoryParams) -> list[int]:
    k = params.n_stages
    prop = params.stage_sample_prop or tuple([1.0 / k] * k)
    sizes = [int(round(params.n_samples * prop[i])) for i in range(k - 1)]
    sizes.append(params.n_samples - sum(sizes))
    if any(n < 2 for n in sizes):
        raise SemiSyntheticTrajectoryError(
            "Each stage needs at least 2 samples (one per group); increase n_samples."
        )
    return sizes


def _group_stage_sizes(
    stage_sizes: list[int], params: SemiSyntheticTrajectoryParams
) -> tuple[list[int], list[int]]:
    a_sizes, b_sizes = [], []
    for n in stage_sizes:
        a = int(round(n * params.group_ratio))
        a = min(max(a, 1), n - 1)
        a_sizes.append(a)
        b_sizes.append(n - a)
    return a_sizes, b_sizes


# --------------------------------------------------------------------------- #
# Methylation baseline and the group-B transform (methylation only)
# --------------------------------------------------------------------------- #


def _baseline_methyl(
    rng: np.random.Generator,
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
) -> np.ndarray:
    """Group A's per-stage methylation differential indicators (binary).

    Drawn as a stationary Markov chain along the stage axis with persistence
    ``params.baseline_continuity``; at the default 0 this is exactly the
    independent per-stage draw (see :func:`~motco.simulations.generator.markov_indicators`).
    """

    return markov_indicators(
        rng, ref.n_cpg, params.n_stages, params.p_dmp, params.baseline_continuity
    )


def _derive_group(methyl: np.ndarray, ref: IntersimReference) -> _GroupIndicators:
    """Derive expression and protein indicators from methylation via the cascade."""

    expr, protein = derive_coupled_indicators((methyl > 0).astype(float), ref)
    return _GroupIndicators(methyl=methyl, expr=expr, protein=protein)


def _transform_group_b(
    rng: np.random.Generator,
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
    methyl_a: np.ndarray,
) -> tuple[np.ndarray, tuple[float, float, float], dict[str, Any]]:
    """Return group B's methylation indicators, per-omic deltas, and truth notes."""

    deltas_a = (params.delta_methyl, params.delta_expr, params.delta_protein)
    e = params.group_effect_size
    mode = params.trajectory_mode

    if mode == "none" or e == 0:
        return methyl_a.copy(), deltas_a, {}

    if mode == "translation":
        return _translation_methyl(rng, ref, params, methyl_a)

    if mode == "magnitude":
        return _magnitude_methyl(methyl_a, e, params)

    if mode == "orientation":
        return _orientation_methyl(rng, methyl_a, e, params)

    if mode == "shape":
        return _shape_methyl(rng, methyl_a, e, params)

    raise SemiSyntheticTrajectoryError(f"Unknown trajectory_mode: {mode}")


def _translation_methyl(
    rng: np.random.Generator,
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
    methyl_a: np.ndarray,
) -> tuple[np.ndarray, tuple[float, float, float], dict[str, Any]]:
    """Add an extra constant set U of DMPs on an independent gene program.

    For a clean location-only control, U's CpGs must regulate genes that the
    stage trajectory does *not* touch — otherwise the CpG→gene OR-derivation
    would let U saturate (flatten) stage-varying genes in group B, deforming the
    derived trajectory. So U is drawn from stage-inactive CpGs whose mapped gene
    is also absent from the stage program.
    """

    methyl_b = methyl_a.copy()
    stage_active = methyl_a.sum(1) > 0
    used_genes = ref.incidence_cpg_gene[stage_active].sum(0) > 0  # genes in the stage program
    cpg_gene = ref.incidence_cpg_gene.argmax(1)  # each CpG's mapped gene
    fresh = (~stage_active) & (~used_genes[cpg_gene])  # stage-inactive CpGs on fresh genes
    candidates = np.where(fresh)[0]
    requested = params.p_dmp * ref.n_cpg
    nominal = int(round(params.group_effect_size * requested))
    n_extra = _resolve_surgery_size(
        policy=params.surgery_censoring,
        surgery="translation",
        nominal=nominal,
        pool=len(candidates),
        saturating_effect=len(candidates) / requested if requested else 0.0,
    )
    if n_extra >= 1:
        u = rng.choice(candidates, size=n_extra, replace=False)
        methyl_b[u, :] = 1.0  # differential at every B stage, none of A's
    deltas = (params.delta_methyl, params.delta_expr, params.delta_protein)
    return (
        methyl_b,
        deltas,
        {
            "translation_set_size": int(n_extra),
            "translation_nominal": nominal,
            "censored": bool(n_extra < nominal),
        },
    )


def _magnitude_methyl(
    methyl_a: np.ndarray,
    e: float,
    params: SemiSyntheticTrajectoryParams,
) -> tuple[np.ndarray, tuple[float, float, float], dict[str, Any]]:
    """Scale group B's effect size: methylation δ, endpoint indicators, or every δ.

    ``magnitude_kind='all'`` scales the global methylation δ, uniformly
    enlarging every methylation step (the original behavior). ``'extremes'``
    instead leaves δ unchanged and scales A's methylation *indicators* at the
    first and last stages only — a localized size change at the endpoints that
    leaves interior vertices at the baseline effect, probing whether confining
    the scale reduces the shape co-movement seen with the all-stage variant.
    ``'joint'`` (default) scales every omic's δ by the same ``1 + e``: ``'all'`` is
    size-pure within each omic block but changes the direction of the *concatenated* trajectory
    (one block grew while the others did not), whereas ``'joint'`` is size-pure
    in the joint standardized space as well. None of the branches consumes
    randomness, so the RNG stream is identical across kinds.
    """

    if params.magnitude_kind == "joint":
        scale = 1.0 + e
        scaled = (
            float(scale * params.delta_methyl),
            float(scale * params.delta_expr),
            float(scale * params.delta_protein),
        )
        return (
            methyl_a.copy(),
            scaled,
            {
                "magnitude_kind": "joint",
                "delta_methyl_scale": scale,
                "delta_expr_scale": scale,
                "delta_protein_scale": scale,
            },
        )

    if params.magnitude_kind == "extremes":
        methyl_b = methyl_a.astype(float).copy()
        endpoints = (0, params.n_stages - 1)
        for stage in endpoints:
            methyl_b[:, stage] = methyl_a[:, stage] * (1.0 + e)
        deltas = (params.delta_methyl, params.delta_expr, params.delta_protein)
        return methyl_b, deltas, {"magnitude_kind": "extremes", "magnitude_scale": 1.0 + e}

    scaled = (float((1.0 + e) * params.delta_methyl), params.delta_expr, params.delta_protein)
    return methyl_a.copy(), scaled, {"magnitude_kind": "all", "delta_methyl_scale": 1.0 + e}


def _resolve_surgery_size(
    *,
    policy: SurgeryCensoring,
    surgery: str,
    nominal: int,
    pool: int,
    saturating_effect: float,
) -> int:
    """Resolve a requested surgery size against its pool under the censoring policy.

    Reads pool sizes only and consumes no randomness, so the RNG call sequence
    under ``"clamp"`` is identical to the pre-policy generator's at every seed.
    """

    if nominal <= pool:
        return nominal
    if policy == "clamp":
        return pool
    raise SemiSyntheticTrajectoryError(
        f"trajectory_mode={surgery!r} requested a surgery of {nominal} site(s) but only {pool} "
        f"are available in the destination pool, so the requested effect cannot be realized in "
        f"full: this draw saturates at group_effect_size={saturating_effect:.4f}. Lower "
        "group_effect_size (or p_dmp), or set surgery_censoring='clamp' to accept a partial "
        "surgery whose realized size no longer matches the requested effect."
    )


def _relocate_rows(
    rng: np.random.Generator,
    src_pool: np.ndarray,
    dst_pool: np.ndarray,
    fraction: float,
    *,
    policy: SurgeryCensoring,
    surgery: str,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Pick ``fraction`` of ``src_pool`` and an equal number from ``dst_pool``.

    Returns the source rows, the destination rows, and the *nominal* (requested)
    size; the realized size is ``src.size``.
    """

    nominal = int(round(min(max(fraction, 0.0), 1.0) * len(src_pool)))
    k = _resolve_surgery_size(
        policy=policy,
        surgery=surgery,
        nominal=nominal,
        pool=len(dst_pool),
        saturating_effect=len(dst_pool) / len(src_pool) if len(src_pool) else 0.0,
    )
    if k < 1:
        return np.empty(0, dtype=int), np.empty(0, dtype=int), nominal
    src = rng.choice(src_pool, size=k, replace=False)
    dst = rng.choice(dst_pool, size=k, replace=False)
    return src, dst, nominal


def _orientation_methyl(
    rng: np.random.Generator,
    methyl_a: np.ndarray,
    e: float,
    params: SemiSyntheticTrajectoryParams,
) -> tuple[np.ndarray, tuple[float, float, float], dict[str, Any]]:
    """Relocate a fraction of stage-changing sites, the same relocation at every stage."""

    active = np.where(methyl_a.sum(1) > 0)[0]
    inactive = np.where(methyl_a.sum(1) == 0)[0]
    src, dst, nominal = _relocate_rows(
        rng, active, inactive, e, policy=params.surgery_censoring, surgery="orientation"
    )
    methyl_b = methyl_a.copy()
    if src.size:
        methyl_b[dst, :] = methyl_a[src, :]  # move whole rows → same relocation per stage
        methyl_b[src, :] = 0.0
    deltas = (params.delta_methyl, params.delta_expr, params.delta_protein)
    return (
        methyl_b,
        deltas,
        {
            "orientation_relocated": int(src.size),
            "orientation_nominal": nominal,
            "censored": bool(src.size < nominal),
        },
    )


def _shape_methyl(
    rng: np.random.Generator,
    methyl_a: np.ndarray,
    e: float,
    params: SemiSyntheticTrajectoryParams,
) -> tuple[np.ndarray, tuple[float, float, float], dict[str, Any]]:
    """Perturb a single interior stage: relocate its sites or scale its effect."""

    methyl_b = methyl_a.astype(float).copy()
    interior = list(range(1, params.n_stages - 1))
    stage = interior[len(interior) // 2]  # the single interior stage to perturb
    meta: dict[str, Any] = {"shape_stage": stage, "shape_kind": params.shape_kind}

    if params.shape_kind == "magnitude":
        methyl_b[:, stage] = methyl_a[:, stage] * (1.0 + e)
        meta["shape_scale"] = 1.0 + e
    else:  # relocate this stage's sites to globally-inactive CpGs → bends the vertex
        active_here = np.where(methyl_a[:, stage] > 0)[0]
        global_inactive = np.where(methyl_a.sum(1) == 0)[0]
        src, dst, nominal = _relocate_rows(
            rng, active_here, global_inactive, e, policy=params.surgery_censoring, surgery="shape"
        )
        if src.size:
            methyl_b[dst, stage] = methyl_a[src, stage]
            methyl_b[src, stage] = 0.0
        meta["shape_relocated"] = int(src.size)
        meta["shape_nominal"] = nominal
        meta["censored"] = bool(src.size < nominal)
    deltas = (params.delta_methyl, params.delta_expr, params.delta_protein)
    return methyl_b, deltas, meta


# --------------------------------------------------------------------------- #
# Generation + assembly
# --------------------------------------------------------------------------- #


def _generate_group(
    rng: np.random.Generator,
    ref: IntersimReference,
    indicators: _GroupIndicators,
    deltas: tuple[float, float, float],
    cell_sizes: list[int],
    *,
    shifts: Mapping[OmicsLayer, np.ndarray] | None = None,
    noise_scale: float | Sequence[float] | None = None,
) -> GeneratedOmics:
    return generate_omics(
        cell_sizes=cell_sizes,
        indicators_methyl=indicators.methyl,
        indicators_expr=indicators.expr,
        indicators_protein=indicators.protein,
        delta_methyl=deltas[0],
        delta_expr=deltas[1],
        delta_protein=deltas[2],
        rng=rng,
        reference=ref,
        noise_scale=noise_scale,
        **_cell_shift_kwargs(shifts),
    )


def _group_noise_scales(
    params: SemiSyntheticTrajectoryParams,
) -> tuple[tuple[float, ...] | None, float | tuple[float, ...] | None]:
    """Each group's ``noise_scale``: per stage under a stage scale, else B's group scale alone.

    Without a stage scale the calls are those of 0.26.0 (A unscaled, B at the
    group scale or unscaled). With one, A's cells carry the stage multipliers
    and B's the stage multipliers times the group scale where it is set.
    """

    stage = params.stage_dispersion_scale
    group = params.group_dispersion_scale
    if stage is None:
        return None, group
    scales_a = tuple(float(value) for value in stage)
    if group is None:
        return scales_a, scales_a
    return scales_a, tuple(value * float(group) for value in scales_a)


def _cell_shift_kwargs(shifts: Mapping[OmicsLayer, np.ndarray] | None) -> dict[str, np.ndarray | None]:
    shifts = shifts or {}
    return {
        "cell_shift_methyl": shifts.get("methylation"),
        "cell_shift_expr": shifts.get("expression"),
        "cell_shift_protein": shifts.get("proteomics"),
    }


def _assemble(
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
    gen_a: GeneratedOmics,
    gen_b: GeneratedOmics,
    a_sizes: list[int],
    b_sizes: list[int],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    label_a, label_b = params.group_labels
    groups = [label_a] * sum(a_sizes) + [label_b] * sum(b_sizes)
    stages = np.concatenate([gen_a.cell_ids, gen_b.cell_ids]).astype(int)
    sample_ids = [f"sample{i}" for i in range(len(groups))]

    metadata = pd.DataFrame(
        {
            "sample_id": sample_ids,
            "group": groups,
            "stage": stages,
            "cluster": stages,
        },
        index=sample_ids,
    )

    methylation = pd.DataFrame(
        np.vstack([gen_a.methylation, gen_b.methylation]),
        index=sample_ids,
        columns=ref.cpg_names,
    )
    expression = pd.DataFrame(
        np.vstack([gen_a.expression, gen_b.expression]),
        index=sample_ids,
        columns=ref.gene_names,
    )
    proteomics = pd.DataFrame(
        np.vstack([gen_a.proteomics, gen_b.proteomics]),
        index=sample_ids,
        columns=ref.protein_names,
    )
    return methylation, expression, proteomics, metadata


def _build_truth(
    params: SemiSyntheticTrajectoryParams,
    indicators_a: _GroupIndicators,
    indicators_b: _GroupIndicators,
    deltas_a: tuple[float, float, float],
    deltas_b: tuple[float, float, float],
    transform_meta: dict[str, Any],
) -> dict[str, Any]:
    def counts(ind: _GroupIndicators) -> dict[str, list[int]]:
        return {
            "methylation": (ind.methyl != 0).sum(0).astype(int).tolist(),
            "expression": (ind.expr != 0).sum(0).astype(int).tolist(),
            "proteomics": (ind.protein != 0).sum(0).astype(int).tolist(),
        }

    label_a, label_b = params.group_labels
    return {
        "trajectory_mode": params.trajectory_mode,
        "group_effect_size": params.group_effect_size,
        "group_labels": [label_a, label_b],
        "group_ratio": params.group_ratio,
        "n_stages": params.n_stages,
        "p_dmp": params.p_dmp,
        "baseline_continuity": params.baseline_continuity,
        "shape_kind": params.shape_kind,
        "magnitude_kind": params.magnitude_kind,
        "surgery_censoring": params.surgery_censoring,
        "seed": params.seed,
        "stage_assumption": "clusters-as-stages",
        "deltas": {label_a: list(deltas_a), label_b: list(deltas_b)},
        "indicator_counts": {label_a: counts(indicators_a), label_b: counts(indicators_b)},
        "indicators": {
            label_a: {
                "methylation": indicators_a.methyl,
                "expression": indicators_a.expr,
                "proteomics": indicators_a.protein,
            },
            label_b: {
                "methylation": indicators_b.methyl,
                "expression": indicators_b.expr,
                "proteomics": indicators_b.protein,
            },
        },
        "transform": transform_meta,
    }


def _build_population_trajectories(
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
    indicators_a: _GroupIndicators,
    indicators_b: _GroupIndicators,
    deltas_a: tuple[float, float, float],
    deltas_b: tuple[float, float, float],
    *,
    shifts_b: Mapping[OmicsLayer, np.ndarray] | None = None,
) -> PopulationTrajectories:
    """Build exact population trajectories using the generator's mean contract.

    ``shifts_b`` is group B's stage-span plant, if any, so its population means
    are the ones its samples were drawn from.
    """

    def means(
        indicators: _GroupIndicators,
        deltas: tuple[float, float, float],
        shifts: Mapping[OmicsLayer, np.ndarray] | None = None,
    ) -> dict[str, np.ndarray]:
        return omic_population_means(
            indicators_methyl=indicators.methyl,
            indicators_expr=indicators.expr,
            indicators_protein=indicators.protein,
            delta_methyl=deltas[0],
            delta_expr=deltas[1],
            delta_protein=deltas[2],
            reference=ref,
            **_cell_shift_kwargs(shifts),
        )

    by_group = {
        params.group_labels[0]: means(indicators_a, deltas_a),
        params.group_labels[1]: means(indicators_b, deltas_b, shifts_b),
    }
    feature_names = {
        "methylation": ref.cpg_names,
        "expression": ref.gene_names,
        "proteomics": ref.protein_names,
    }
    index = pd.MultiIndex.from_product(
        [params.group_labels, [str(stage) for stage in range(params.n_stages)]],
        names=["group", "stage"],
    )
    layers: dict[OmicsLayer, pd.DataFrame] = {}
    for layer in _OMICS_LAYERS:
        values = np.vstack([by_group[group][layer] for group in params.group_labels])
        layers[layer] = pd.DataFrame(values, index=index, columns=feature_names[layer])
    return PopulationTrajectories(layers=layers)


# --------------------------------------------------------------------------- #
# Null feature copies
# --------------------------------------------------------------------------- #

#: Stream of the null feature copies: copy ``j`` (``1 … c``) is drawn from
#: ``np.random.default_rng([seed, NULL_COPY_STREAM, j])``, never the sampling
#: stream, so a copy depends on neither the dataset's draws nor the count.
NULL_COPY_STREAM = 0xFC0F


def null_copy_feature_name(feature: str, copy: int) -> str:
    """The column name of ``feature`` in null copy ``copy`` (``1 … c``)."""

    return f"{feature}.null{copy}"


def _reference_feature_names(ref: IntersimReference) -> dict[OmicsLayer, list[str]]:
    return {
        "methylation": list(ref.cpg_names),
        "expression": list(ref.gene_names),
        "proteomics": list(ref.protein_names),
    }


def _zero_indicators(ref: IntersimReference, n_stages: int) -> _GroupIndicators:
    return _GroupIndicators(
        methyl=np.zeros((ref.n_cpg, n_stages)),
        expr=np.zeros((ref.n_gene, n_stages)),
        protein=np.zeros((ref.n_protein, n_stages)),
    )


def _append_null_copies(
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
    blocks: Mapping[OmicsLayer, pd.DataFrame],
    population: PopulationTrajectories,
    truth: dict[str, Any],
    *,
    deltas: tuple[tuple[float, float, float], tuple[float, float, float]],
    sizes: tuple[list[int], list[int]],
    noise: tuple[float | tuple[float, ...] | None, float | tuple[float, ...] | None],
) -> tuple[dict[OmicsLayer, pd.DataFrame], PopulationTrajectories]:
    """Append ``params.null_feature_copies`` null copies to every block, truth and population.

    Each copy is one :func:`generate_omics` call per group at zero indicators
    with the group's effect sizes, cell sizes and noise scales, the first group
    first, on the copy's own stream. Its rows follow the reference rows (the
    same cells in the same order). Truth's indicator matrices gain zero rows,
    and the population trajectories gain each copy's base means (with zero
    indicators the cell means of a group are its base means at every stage).
    """

    copies = int(params.null_feature_copies or 0)
    names = _reference_feature_names(ref)
    zeros = _zero_indicators(ref, params.n_stages)
    drawn: dict[OmicsLayer, list[np.ndarray]] = {layer: [] for layer in _OMICS_LAYERS}
    for copy in range(1, copies + 1):
        rng = np.random.default_rng([params.seed, NULL_COPY_STREAM, copy])
        gen_a = _generate_group(rng, ref, zeros, deltas[0], sizes[0], noise_scale=noise[0])
        gen_b = _generate_group(rng, ref, zeros, deltas[1], sizes[1], noise_scale=noise[1])
        drawn["methylation"].append(np.vstack([gen_a.methylation, gen_b.methylation]))
        drawn["expression"].append(np.vstack([gen_a.expression, gen_b.expression]))
        drawn["proteomics"].append(np.vstack([gen_a.proteomics, gen_b.proteomics]))

    widened: dict[OmicsLayer, pd.DataFrame] = {}
    for layer in _OMICS_LAYERS:
        frame = blocks[layer]
        columns = list(frame.columns) + [
            null_copy_feature_name(feature, copy) for copy in range(1, copies + 1) for feature in names[layer]
        ]
        index = pd.Index(columns)
        if not index.is_unique:
            duplicated = sorted(set(index[index.duplicated()].astype(str)))
            raise SemiSyntheticTrajectoryError(
                f"null_feature_copies={copies} gives duplicate {layer} column names: {duplicated[:5]}."
            )
        widened[layer] = pd.DataFrame(
            np.hstack([frame.to_numpy(), *drawn[layer]]), index=frame.index, columns=columns
        )

    base = {
        label: omic_population_means(
            indicators_methyl=zeros.methyl,
            indicators_expr=zeros.expr,
            indicators_protein=zeros.protein,
            delta_methyl=group_deltas[0],
            delta_expr=group_deltas[1],
            delta_protein=group_deltas[2],
            reference=ref,
        )
        for label, group_deltas in zip(params.group_labels, deltas, strict=True)
    }
    population_layers: dict[OmicsLayer, pd.DataFrame] = {}
    for layer in _OMICS_LAYERS:
        frame = population.layers[layer]
        copy_means = np.vstack([base[label][layer] for label in params.group_labels])
        population_layers[layer] = pd.DataFrame(
            np.hstack([frame.to_numpy(), *([copy_means] * copies)]),
            index=frame.index,
            columns=widened[layer].columns,
        )

    for label in params.group_labels:
        indicators = truth["indicators"][label]
        for layer in _OMICS_LAYERS:
            matrix = indicators[layer]
            indicators[layer] = np.vstack([matrix, np.zeros((matrix.shape[0] * copies, matrix.shape[1]))])
    truth["null_feature_copies"] = {
        "copies": copies,
        "features": {
            layer: {"reference": len(names[layer]), "total": len(names[layer]) * (1 + copies)}
            for layer in _OMICS_LAYERS
        },
    }
    return widened, PopulationTrajectories(layers=population_layers)


# --------------------------------------------------------------------------- #
# Stage-span construction
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class _StageSpanPlant:
    """Group B's stage-span plant in analysed units, with its truth notes.

    ``shifts`` maps each span layer to a ``(n_features, n_stages)`` mean shift
    (methylation in M-values) and is empty for a null plant, so a null cell
    samples exactly as ``none`` does.
    """

    shifts: dict[OmicsLayer, np.ndarray]
    transform: dict[str, Any]
    truth: dict[str, Any]


def null_pooled_scale(
    null_means: Mapping[str, np.ndarray],
    stage_weights: Sequence[float] | np.ndarray,
    *,
    layers: Sequence[str],
    reference: IntersimReference,
    within_multiplier: float | None = None,
) -> np.ndarray:
    """Null population pooled SD per feature, concatenated over ``layers``.

    ``null_means[layer]`` holds the null stage means (``(n_stages, n_features)``,
    analysed units), shared by both groups, and ``stage_weights`` each stage's
    share of all samples. The variance is the within-cell variance (the
    reference covariance diagonal) plus the between-cell variance of the null
    means at those weights — the population analogue of the pooled sample
    scaler (``ddof = 0``). A feature whose SD is (numerically) zero keeps unit
    scale, as the sample scaler does. ``within_multiplier`` multiplies the
    within-cell term (a group dispersion scale ``s`` gives
    ``(n_A + s²·n_B) / (n_A + n_B)``, per-cell multipliers ``m_c`` give
    ``Σ_c n_c·m_c² / Σ_c n_c``); absent, the term is the reference variance, as
    before the option existed.
    """

    weights = np.asarray(stage_weights, dtype=float)
    weights = weights / weights.sum()
    within = _within_cell_variance(reference, within_multiplier)
    scales = []
    for layer in layers:
        means = np.asarray(null_means[layer], dtype=float)
        pooled_mean = weights @ means
        between = weights @ (means - pooled_mean) ** 2
        scale = np.sqrt(within[layer] + between)
        scale[scale < _SCALE_TOLERANCE] = 1.0
        scales.append(scale)
    return np.concatenate(scales)


def planted_pooled_scale(
    means_a: Mapping[str, np.ndarray],
    means_b: Mapping[str, np.ndarray],
    sizes_a: Sequence[float] | np.ndarray,
    sizes_b: Sequence[float] | np.ndarray,
    *,
    layers: Sequence[str],
    reference: IntersimReference,
    within_multiplier: float | None = None,
) -> np.ndarray:
    """Population pooled SD per feature of two groups' cells, concatenated over ``layers``.

    ``means_a[layer]`` and ``means_b[layer]`` hold each group's population
    stage means (``(n_stages, n_features)``, analysed units) and ``sizes_a`` /
    ``sizes_b`` its realized cell sizes. The variance is the within-cell
    variance (the reference covariance diagonal) plus the between-cell variance
    of all ``2 · n_stages`` cell means at those sizes (``ddof = 0``): the
    population analogue of the pooled sample scaler on the planted data. With
    B's means equal to A's it is :func:`null_pooled_scale`. A feature whose SD
    is (numerically) zero keeps unit scale. ``within_multiplier`` multiplies
    the within-cell term, as in :func:`null_pooled_scale`.
    """

    weights = np.concatenate([np.asarray(sizes_a, dtype=float), np.asarray(sizes_b, dtype=float)])
    weights = weights / weights.sum()
    within = _within_cell_variance(reference, within_multiplier)
    scales = []
    for layer in layers:
        means = np.vstack([np.asarray(means_a[layer], dtype=float), np.asarray(means_b[layer], dtype=float)])
        pooled_mean = weights @ means
        between = weights @ (means - pooled_mean) ** 2
        scale = np.sqrt(within[layer] + between)
        scale[scale < _SCALE_TOLERANCE] = 1.0
        scales.append(scale)
    return np.concatenate(scales)


def _within_cell_variance(
    reference: IntersimReference, multiplier: float | None = None
) -> dict[str, np.ndarray]:
    within = {
        "methylation": np.diag(reference.cov_M),
        "expression": np.diag(reference.cov_expr),
        "proteomics": np.diag(reference.cov_protein),
    }
    if multiplier is None:
        return within
    return {layer: variance * float(multiplier) for layer, variance in within.items()}


def group_dispersion_within_multiplier(
    scale: float | None, sizes_a: Sequence[int], sizes_b: Sequence[int]
) -> float | None:
    """The pooled within-cell variance over the reference variance under a group dispersion scale.

    With group B's noise SD ``s`` times the reference, the within-cell term of
    the pooled variance at the realized sizes is ``(n_A + s²·n_B) / (n_A + n_B)``
    times the reference variance. ``None`` (no scale) returns ``None``, the
    absent multiplier.
    """

    if scale is None:
        return None
    n_a = float(np.sum(np.asarray(sizes_a, dtype=float)))
    n_b = float(np.sum(np.asarray(sizes_b, dtype=float)))
    return (n_a + float(scale) ** 2 * n_b) / (n_a + n_b)


def cell_dispersion_within_multiplier(
    scales_a: Sequence[float],
    scales_b: Sequence[float],
    sizes_a: Sequence[int],
    sizes_b: Sequence[int],
) -> float:
    """The pooled within-cell variance over the reference variance, one SD multiplier per cell.

    Each cell's noise variance is its multiplier ``m_c`` squared times the
    reference, so the within-cell term of the pooled variance at the realized
    sizes is ``Σ_c n_c·m_c² / Σ_c n_c`` times the reference variance, over both
    groups' cells (``scales_a`` and ``sizes_a`` per stage of the first group,
    ``scales_b`` and ``sizes_b`` of the second).
    """

    sizes = np.concatenate([np.asarray(sizes_a, dtype=float), np.asarray(sizes_b, dtype=float)])
    scales = np.concatenate([np.asarray(scales_a, dtype=float), np.asarray(scales_b, dtype=float)])
    if sizes.shape != scales.shape:
        raise SemiSyntheticTrajectoryError(
            f"one dispersion multiplier per cell is required; got {scales.size} for {sizes.size} cells."
        )
    return float(sizes @ scales**2 / sizes.sum())


def dispersion_within_multiplier(
    params: SemiSyntheticTrajectoryParams, sizes_a: Sequence[int], sizes_b: Sequence[int]
) -> float | None:
    """The within-cell multiplier of the pooled scales under the dispersion settings.

    ``None`` without either setting, the absent multiplier. With a group scale
    alone it is :func:`group_dispersion_within_multiplier`, computed as before
    the stage scale existed; with a stage scale it is
    :func:`cell_dispersion_within_multiplier` over each cell's combined
    multiplier (the stage's, times the group's in the second group).
    """

    if params.stage_dispersion_scale is None:
        return group_dispersion_within_multiplier(params.group_dispersion_scale, sizes_a, sizes_b)
    scales_a, scales_b = _group_noise_scales(params)
    assert scales_a is not None and isinstance(scales_b, tuple)
    return cell_dispersion_within_multiplier(scales_a, scales_b, sizes_a, sizes_b)


def _stage_span_plant(
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
    indicators: _GroupIndicators,
    deltas: tuple[float, float, float],
    a_sizes: Sequence[int],
    b_sizes: Sequence[int],
) -> _StageSpanPlant:
    """Edit B's standardized null stage means and map the edit back to analysed units."""

    layers = resolve_span_layers(params)
    null_means = omic_population_means(
        indicators_methyl=indicators.methyl,
        indicators_expr=indicators.expr,
        indicators_protein=indicators.protein,
        delta_methyl=deltas[0],
        delta_expr=deltas[1],
        delta_protein=deltas[2],
        reference=ref,
    )
    stage_weights = np.asarray(a_sizes, dtype=float) + np.asarray(b_sizes, dtype=float)
    within_multiplier = dispersion_within_multiplier(params, a_sizes, b_sizes)
    scale = null_pooled_scale(
        null_means, stage_weights, layers=layers, reference=ref, within_multiplier=within_multiplier
    )
    configuration = np.hstack([null_means[layer] for layer in layers])
    center = stage_weights @ configuration / stage_weights.sum()
    z = (configuration - center) / scale

    direction: OutOfSpanDirection | None = None
    if params.span_alignment is not None:
        direction = out_of_span_direction(z, seed=params.seed, support=params.span_support)

    null = params.trajectory_mode == "none" or params.group_effect_size == 0

    def solve(standardized: np.ndarray) -> tuple[np.ndarray, dict[str, Any]]:
        if null:
            return standardized, {}
        return edit_stage_configuration(
            standardized,
            params.trajectory_mode,
            float(params.group_effect_size),
            alignment_degrees=params.span_alignment,
            out_of_span=direction.vector if direction is not None else None,
        )

    edited, effect = solve(z)
    plant = edited - z
    plant_units = plant * scale

    fixed_point: _PlantedScale | None = None
    if params.span_scale == "planted":
        fixed_point = _planted_scale_fixed_point(
            configuration,
            center,
            scale,
            null_means,
            a_sizes,
            b_sizes,
            layers,
            ref,
            params,
            solve,
            within_multiplier=within_multiplier,
        )
        effect, plant_units, scale = fixed_point.effect, fixed_point.plant_units, fixed_point.scale
        # Truth in the planted coordinates of what is planted: the planted SD is
        # exactly ``scale``, and B is A plus the plant there.
        z = (configuration - center) / scale
        plant = plant_units / scale
        edited = z + plant

    shifts: dict[OmicsLayer, np.ndarray] = {}
    if not null:
        offset = 0
        for layer in layers:
            width = null_means[layer].shape[1]
            shifts[layer] = plant_units[:, offset : offset + width].T.copy()
            offset += width

    label_a, label_b = params.group_labels
    geometry = _intended_geometry(z, edited, (label_a, label_b))
    transform = {} if null else {"construction": "stage_span", **effect}
    truth: dict[str, Any] = {
        "construction": "stage_span",
        "span_layers": list(layers),
        "stage_span": {
            "units": "null_standardized" if fixed_point is None else "planted_standardized",
            "path_length": _path_length(z),
            "mean_step": _path_length(z) / (z.shape[0] - 1),
            "intended_geometry": geometry,
            "plant_norm": [float(norm) for norm in np.linalg.norm(plant, axis=1)],
        },
    }
    if fixed_point is not None:
        truth["span_scale"] = "planted"
        truth["stage_span"]["scale_iterations"] = fixed_point.iterations
        truth["stage_span"]["scale_residual"] = fixed_point.residual
    if direction is not None and params.span_alignment is not None:
        truth["span_alignment"] = float(params.span_alignment)
        truth["span_support"] = None if params.span_support is None else int(params.span_support)
        truth["stage_span"]["out_of_span"] = {
            "span_layers": list(layers),
            "support_size": direction.support_size,
            "available_features": direction.available_features,
            "direction_id": direction.direction_id,
        }
    return _StageSpanPlant(shifts=shifts, transform=transform, truth=truth)


@dataclass(frozen=True)
class _PlantedScale:
    """The planted-scale fixed point: the plant in analysed units and its exact planted SD."""

    scale: np.ndarray
    plant_units: np.ndarray
    effect: dict[str, Any]
    iterations: int
    residual: float


def _planted_scale_fixed_point(
    configuration: np.ndarray,
    center: np.ndarray,
    initial_scale: np.ndarray,
    null_means: Mapping[str, np.ndarray],
    a_sizes: Sequence[int],
    b_sizes: Sequence[int],
    layers: Sequence[str],
    ref: IntersimReference,
    params: SemiSyntheticTrajectoryParams,
    solve: Callable[[np.ndarray], tuple[np.ndarray, dict[str, Any]]],
    *,
    within_multiplier: float | None = None,
) -> _PlantedScale:
    """Solve the stage-span edit under the planted population pooled SD.

    From the null SD, each update standardizes the null configuration by the
    current SD, edits it, maps the plant back to analysed units and takes the
    pooled SD of A's null and B's planted cell means. It stops once no feature's
    SD moves by more than :data:`PLANTED_SCALE_TOLERANCE` (relative) and returns
    that last SD, the exact planted SD of the returned plant. ``magnitude`` keeps
    its first plant: scaling about the centroid commutes with a per-feature
    scale, so the plant in analysed units is the null-scale plant, bit for bit.
    ``within_multiplier`` is the dispersion settings' within-cell multiplier
    (:func:`dispersion_within_multiplier`), passed to :func:`planted_pooled_scale`.
    """

    bounds = np.cumsum([0, *(null_means[layer].shape[1] for layer in layers)])
    scale = initial_scale
    first_units: np.ndarray | None = None
    residual = float("inf")
    for iteration in range(1, PLANTED_SCALE_MAX_ITERATIONS + 1):
        standardized = (configuration - center) / scale
        edited, effect = solve(standardized)
        plant_units = (edited - standardized) * scale
        if params.trajectory_mode == "magnitude":
            if first_units is None:
                first_units = plant_units
            plant_units = first_units
        means_b = {
            layer: null_means[layer] + plant_units[:, bounds[index] : bounds[index + 1]]
            for index, layer in enumerate(layers)
        }
        updated = planted_pooled_scale(
            null_means, means_b, a_sizes, b_sizes, layers=layers, reference=ref, within_multiplier=within_multiplier
        )
        residual = float(np.max(np.abs(updated / scale - 1.0)))
        scale = updated
        if residual <= PLANTED_SCALE_TOLERANCE:
            return _PlantedScale(
                scale=scale, plant_units=plant_units, effect=effect, iterations=iteration, residual=residual
            )
    raise SemiSyntheticTrajectoryError(
        f"construction='stage_span' span_scale='planted': the planted pooled SD did not converge for "
        f"trajectory_mode={params.trajectory_mode!r} at group_effect_size={params.group_effect_size}; the last "
        f"update still moved it by {residual:.3g} (relative) after {PLANTED_SCALE_MAX_ITERATIONS} iterations."
    )


#: Second entropy word of the out-of-span direction's stream,
#: ``np.random.default_rng([seed, SPAN_ALIGNMENT_STREAM])``, kept apart from
#: the sampling stream ``default_rng(seed)``.
SPAN_ALIGNMENT_STREAM = 0xA116

#: A span-layer feature whose standardized null stage means differ from their
#: mean over stages by at most this much is unused by the null stage program.
OUT_OF_SPAN_TOLERANCE = 1e-10


@dataclass(frozen=True)
class OutOfSpanDirection:
    """A unit direction on span-layer features the null stage program does not use.

    ``vector`` has one entry per span-layer feature (the columns of the
    standardized configuration); ``support_size`` counts its nonzero entries,
    ``available_features`` the unused features it was drawn from, and
    ``direction_id`` hashes the drawn support and the stream seed, so it is
    shared by every effect and alignment at one seed and support.
    """

    vector: np.ndarray
    support_size: int
    available_features: int
    direction_id: str


def out_of_span_direction(
    z: np.ndarray,
    *,
    seed: int,
    support: int | None = None,
) -> OutOfSpanDirection:
    """The out-of-span direction ``o`` of a stage configuration ``z`` (stages × features).

    The candidates are the features whose standardized null stage means are
    constant across stages (within :data:`OUT_OF_SPAN_TOLERANCE`), so ``o`` is
    orthogonal to every centred stage mean without a projection. ``support`` =
    ``k`` first picks ``k`` candidates uniformly; absent, every candidate is
    used. The entries are standard normal on the support, then normalized. The
    draws come from ``default_rng([seed, SPAN_ALIGNMENT_STREAM])`` and never
    touch the sampling stream.
    """

    z = np.asarray(z, dtype=float)
    centered = z - z.mean(axis=0)
    unused = np.flatnonzero(np.max(np.abs(centered), axis=0) <= OUT_OF_SPAN_TOLERANCE)
    available = int(unused.size)
    rng = np.random.default_rng([int(seed), SPAN_ALIGNMENT_STREAM])
    if support is None:
        if available == 0:
            raise SemiSyntheticTrajectoryError(
                "span_alignment needs at least one span-layer feature whose null stage means do not vary; "
                f"none of the {z.shape[1]} features qualifies."
            )
        chosen = unused
    else:
        if int(support) > available:
            raise SemiSyntheticTrajectoryError(
                f"span_support={int(support)} exceeds the {available} span-layer features whose null stage "
                "means do not vary."
            )
        chosen = np.sort(rng.choice(unused, size=int(support), replace=False))
    vector = np.zeros(z.shape[1])
    vector[chosen] = rng.standard_normal(chosen.size)
    vector /= np.linalg.norm(vector)
    payload = json.dumps(
        {"seed": int(seed), "stream": SPAN_ALIGNMENT_STREAM, "support": [int(index) for index in chosen]},
        separators=(",", ":"),
    ).encode()
    return OutOfSpanDirection(
        vector=vector,
        support_size=int(chosen.size),
        available_features=available,
        direction_id=hashlib.sha256(payload).hexdigest()[:12],
    )


def edit_stage_configuration(
    z: np.ndarray,
    mode: str,
    effect: float,
    *,
    alignment_degrees: float | None = None,
    out_of_span: np.ndarray | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Apply one stage-span edit to a stage configuration ``z`` (stages × features).

    Returns the edited configuration and the effect parameters, in the units of
    ``z``. See the module docstring for the four edits; ``orientation`` and
    ``shape`` raise when the configuration has no second in-span direction.
    ``alignment_degrees`` (φ) with ``out_of_span`` (a unit direction ``o``
    orthogonal to the stage span) tilts the orientation's rotation plane from
    ``(u, v)`` to ``(u, cos φ·v + sin φ·o)``; absent, the plane is ``(u, v)``.
    """

    if alignment_degrees is not None and out_of_span is None:
        raise SemiSyntheticTrajectoryError("alignment_degrees needs the out-of-span direction out_of_span.")

    z = np.asarray(z, dtype=float)
    n_stages = z.shape[0]
    centroid = z.mean(axis=0)
    centered = z - centroid
    path_length = _path_length(z)
    mean_step = path_length / (n_stages - 1)

    if mode == "magnitude":
        scale = 1.0 + effect
        return centroid + scale * centered, {"scale": scale}

    net = z[-1] - z[0]
    net_norm = float(np.linalg.norm(net))
    if net_norm <= STAGE_SPAN_RANK_TOLERANCE * max(path_length, np.finfo(float).tiny):
        raise SemiSyntheticTrajectoryError(
            f"construction='stage_span' {mode} needs a net displacement, but the stage configuration "
            "returns to its first stage."
        )
    u = net / net_norm

    if mode == "translation":
        offset = effect * mean_step
        return z + offset * u, {"offset_length": offset}

    if mode not in ("orientation", "shape"):
        raise SemiSyntheticTrajectoryError(f"Unknown stage-span trajectory_mode: {mode}")
    if n_stages < 3:
        raise SemiSyntheticTrajectoryError(
            f"construction='stage_span' {mode} needs at least three stages: the stage span of a "
            f"{n_stages}-stage configuration has no second direction."
        )
    singular = np.linalg.svd(centered, compute_uv=False)
    if singular.size < 2 or singular[1] <= STAGE_SPAN_RANK_TOLERANCE * singular[0]:
        raise SemiSyntheticTrajectoryError(
            f"construction='stage_span' {mode}: the stage span has no second direction (second singular "
            f"value {float(singular[1]) if singular.size > 1 else 0.0:.3g} against a first of "
            f"{float(singular[0]):.3g})."
        )

    if mode == "orientation":
        v = _leading_direction(centered - np.outer(centered @ u, u))
        alignment: dict[str, Any] = {}
        if alignment_degrees is not None:
            phi = np.deg2rad(float(alignment_degrees))
            v = np.cos(phi) * v + np.sin(phi) * np.asarray(out_of_span, dtype=float)
            alignment = {"span_alignment": float(alignment_degrees)}
        theta = np.deg2rad(90.0 * effect)
        along_u = centered @ u
        along_v = centered @ v
        rotated = (
            centered
            + (np.cos(theta) - 1.0) * (np.outer(along_u, u) + np.outer(along_v, v))
            + np.sin(theta) * (np.outer(along_u, v) - np.outer(along_v, u))
        )
        return centroid + rotated, {"rotation_degrees": float(90.0 * effect), **alignment}

    interior = list(range(1, n_stages - 1))
    stage = interior[len(interior) // 2]  # the stage the shape surgery perturbs
    chord = z[stage + 1] - z[stage - 1]
    chord_norm = float(np.linalg.norm(chord))
    off_chord = z[stage] - z[stage - 1]
    if chord_norm > 0:
        chord_unit = chord / chord_norm
        off_chord = off_chord - (off_chord @ chord_unit) * chord_unit
    else:
        chord_unit = np.zeros_like(chord)
    if float(np.linalg.norm(off_chord)) > STAGE_SPAN_RANK_TOLERANCE * mean_step:
        direction = off_chord / np.linalg.norm(off_chord)
    else:
        # The stage sits on its chord: bend along the configuration's leading
        # in-span direction perpendicular to the chord.
        direction = _leading_direction(centered - np.outer(centered @ chord_unit, chord_unit))
    displacement = effect * mean_step
    bent = z.copy()
    bent[stage] = bent[stage] + displacement * direction
    rescale = path_length / _path_length(bent)
    edited = centroid + rescale * (bent - bent.mean(axis=0))
    return edited, {"shape_stage": stage, "displacement": float(displacement), "rescale": float(rescale)}


def _leading_direction(matrix: np.ndarray) -> np.ndarray:
    """Unit leading right singular vector, signed so its largest stage score is positive."""

    left, singular, right = np.linalg.svd(matrix, full_matrices=False)
    if singular.size == 0 or singular[0] <= 0:
        raise SemiSyntheticTrajectoryError("construction='stage_span': the stage span has no second direction.")
    direction = right[0]
    scores = left[:, 0]
    if scores[int(np.argmax(np.abs(scores)))] < 0:
        direction = -direction
    return direction


def _path_length(configuration: np.ndarray) -> float:
    return float(np.linalg.norm(np.diff(configuration, axis=0), axis=1).sum())


def _intended_geometry(z: np.ndarray, edited: np.ndarray, labels: tuple[str, str]) -> dict[str, Any]:
    """Population ``delta`` / net-displacement ``angle`` / ``shape`` of B's edit against A."""

    n_stages = z.shape[0]
    ordered = np.vstack([z, edited])
    identity = np.eye(2 * n_stages)
    contrast = [list(range(n_stages)), list(range(n_stages, 2 * n_stages))]
    deltas, angles, shapes = estimate_difference(
        ordered, identity, identity, contrast, orientation_estimator="net_displacement"
    )
    angle = float(angles[0, 1])
    return {
        "orientation_estimator": "net_displacement",
        "path_lengths": {labels[0]: _path_length(z), labels[1]: _path_length(edited)},
        "delta": float(deltas[0, 1]),
        "angle": angle if np.isfinite(angle) else None,
        "shape": float(shapes[0, 1]) if n_stages >= 3 else None,
    }


# --------------------------------------------------------------------------- #
# Convenience helpers consumed downstream
# --------------------------------------------------------------------------- #


#: Trajectory modes whose surgery size is limited by a destination/candidate pool.
POOL_LIMITED_MODES: frozenset[str] = frozenset({"orientation", "translation", "shape"})

#: Guard band, in standard deviations of the destination pool, applied by
#: :func:`expected_surgery_headroom`. The pools are random per replicate, so a
#: config that fits only *in expectation* would still fail loudly at runtime on
#: unlucky draws; three SDs is conservative and cheap.
HEADROOM_GUARD_SIGMAS: float = 3.0


def expected_stage_active_fraction(p_dmp: float, n_stages: int, continuity: float = 0.0) -> float:
    """Probability that a CpG is differential in at least one stage.

    Under the baseline's stationary Markov chain the CpG stays non-differential
    across every stage with probability ``(1 − p)·(1 − p·(1 − ρ))^(n − 1)``
    (start non-differential, then take ``n − 1`` non-entering transitions), so
    the stage-active union is its complement. At ρ = 0 this is the independence
    union ``1 − (1 − p)^n``.
    """

    if n_stages <= 0:
        return 0.0
    stay_inactive = 1.0 - p_dmp * (1.0 - continuity)
    return 1.0 - (1.0 - p_dmp) * stay_inactive ** (n_stages - 1)


@dataclass(frozen=True)
class SurgeryHeadroom:
    """Expected pool headroom for one cell's pool-limited surgery.

    All sizes are *expectations* over the baseline indicator draw, in CpG counts.
    ``available`` is the expected pool less the guard band, and
    ``saturating_effect`` is the ``group_effect_size`` at which the requested
    surgery would exactly consume it. ``fits`` is the enumeration-time verdict.
    """

    trajectory_mode: str
    group_effect_size: float
    nominal: float
    pool: float
    guard_band: float
    available: float
    saturating_effect: float
    fits: bool


def expected_surgery_headroom(
    params: SemiSyntheticTrajectoryParams,
    *,
    reference: IntersimReference | None = None,
) -> SurgeryHeadroom | None:
    """Expected destination-pool headroom for ``params``'s pool-limited surgery.

    Returns ``None`` for modes that perform no pool-limited surgery (``none``,
    ``magnitude``, and ``shape`` with ``shape_kind='magnitude'``), for a
    zero effect, where the transform short-circuits to group A's baseline, and
    for the stage-span construction, which draws from no feature pool.

    Orientation and shape use the expected stage-active fraction under the
    baseline's Markov continuity ρ,
    ``a = 1 − (1 − p_dmp)·(1 − p_dmp·(1 − ρ))^(n_stages − 1)`` — the complement
    of never visiting the differential state in ``n_stages`` steps — which
    reduces to the independence union ``1 − (1 − p_dmp)^n_stages`` at ρ = 0.
    Higher continuity makes stage programs overlap, shrinking the active union
    and *growing* the destination pool, so headroom improves along the axis.
    Translation's candidate pool depends on the CpG→gene incidence — a CpG
    qualifies only if it is stage-inactive *and* every CpG mapped to its gene is
    too — so it is computed from the cached reference maps rather than
    approximated.
    """

    _validate_params(params)
    mode = params.trajectory_mode
    effect = float(params.group_effect_size)
    if params.construction == "stage_span" or mode not in POOL_LIMITED_MODES or effect == 0.0:
        return None
    if mode == "shape" and params.shape_kind != "relocate":
        return None

    ref = reference if reference is not None else load_reference()
    n = float(ref.n_cpg)
    active_fraction = expected_stage_active_fraction(
        params.p_dmp, params.n_stages, params.baseline_continuity
    )

    if mode == "translation":
        pool = _expected_translation_pool(ref, active_fraction)
        source = params.p_dmp * n
    else:
        pool = (1.0 - active_fraction) * n
        # orientation draws from every stage-active CpG; shape from one stage's.
        source = active_fraction * n if mode == "orientation" else params.p_dmp * n

    band = HEADROOM_GUARD_SIGMAS * _pool_sd(pool, n)
    available = max(pool - band, 0.0)
    nominal = effect * source
    saturating = available / source if source > 0 else 0.0
    return SurgeryHeadroom(
        trajectory_mode=mode,
        group_effect_size=effect,
        nominal=nominal,
        pool=pool,
        guard_band=band,
        available=available,
        saturating_effect=saturating,
        fits=nominal <= available,
    )


def _pool_sd(pool: float, n_cpg: float) -> float:
    """Binomial SD of a pool of expected size ``pool`` drawn over ``n_cpg`` CpGs."""

    if n_cpg <= 0:
        return 0.0
    p = min(max(pool / n_cpg, 0.0), 1.0)
    return float(np.sqrt(n_cpg * p * (1.0 - p)))


def _expected_translation_pool(ref: IntersimReference, active_fraction: float) -> float:
    """Expected size of translation's fresh-CpG candidate pool.

    A CpG qualifies when it is stage-inactive *and* its mapped gene carries no
    stage-active CpG — i.e. when every CpG incident to that gene is inactive.
    Stage-activity is independent across CpGs, so the probability for CpG ``i``
    is ``(1 − a)`` raised to the size of that CpG's gene neighbourhood
    (including ``i`` itself, which the generator's ``argmax`` mapping may leave
    outside the incidence column for a CpG mapped to no gene).

    The *mean* this returns is exact. Note that the candidate indicators are
    positively correlated through shared genes, so the binomial guard band
    :func:`expected_surgery_headroom` puts around it is a slight under-estimate
    of this pool's spread — a translation cell sitting exactly on the headroom
    boundary can still censor on an unlucky draw, which the runtime policy then
    reports.
    """

    incidence = ref.incidence_cpg_gene
    mapped_gene = incidence.argmax(1)
    gene_sizes = incidence.sum(0)
    rows = np.arange(incidence.shape[0])
    # +1 wherever the CpG is not itself incident to the gene argmax selected.
    neighbourhood = gene_sizes[mapped_gene] + (1.0 - incidence[rows, mapped_gene])
    return float(np.sum((1.0 - active_fraction) ** neighbourhood))


def affected_omics_layers() -> tuple[OmicsLayer, ...]:
    """Canonical omic-layer order."""

    return _OMICS_LAYERS


def list_constructions() -> Sequence[Construction]:
    """All supported constructions (``surgery`` is the default)."""

    return ("surgery", "stage_span")


def list_trajectory_modes() -> Sequence[TrajectoryMode]:
    """All supported trajectory modes."""

    return ("none", "translation", "magnitude", "orientation", "shape")
