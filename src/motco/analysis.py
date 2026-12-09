"""Real-data trajectory analysis: the validated MOTCO measurement on your own data.

:func:`analyze_trajectories` runs the production pipeline the simulation harness
characterizes — pooled per-feature standardization, a stage-supervised PLS-DA
latent space whose rank is chosen by double cross-validation, ``delta`` /
``angle`` / ``shape`` between two groups in that space, and RRPP p-values — on
caller-supplied omic blocks and sample metadata. It calls the same cores as
:func:`motco.simulations.evaluate_semisynthetic_trajectory` (block scaling in
:mod:`motco.simulations.preprocessing`, :func:`~motco.simulations.evaluation.fit_pls_latent_space`,
the trajectory design and the record helpers), so the measurement exists once.

Two inputs are load-bearing and therefore explicit:

- **Stage order.** Net displacement runs from the first to the last declared
  stage, and ``shape`` and the spectrum follow that order. It is never inferred
  by sorting labels.
- **Units.** Each block declares its unit transform (``identity`` or
  ``beta_to_mvalue``). MOTCO does not normalize counts, filter features or
  impute values; blocks are analysed in the units supplied.

Declared covariates enter the trajectory model. By default the latent space is
built without them; ``TrajectoryAnalysisParams.covariate_latent_adjustment``
(``"stage"`` or ``"group_stage"``) instead fits the basis on features
residualized on the covariates conditional on that design, and measures the
raw features in it.

Attribution (``TrajectoryAnalysisParams.attribution``) explains the measured
orientation on the fitted estimator. With declared covariates it attributes
from covariate-adjusted cell means, the feature-space counterpart of the
latent LS-means; it is not available with latent adjustment.

``TrajectoryAnalysisParams.residual_correction`` (``"df"`` or ``"leverage"``)
rescales the reduced model's residuals before RRPP permutes them, so the null
keeps the residual variance the reduced model's degrees of freedom remove. It
moves only the p-values and the null summary.

``TrajectoryAnalysisParams.span_split_test`` additionally tests the group ×
stage interaction of the standardized features inside the fitted PLS span and
in its orthogonal complement (:func:`motco.stats.interaction.interaction_split_test`),
recorded in a ``span_split`` block; every other output is unchanged.

``TrajectoryAnalysisParams.block_weighting`` (``"equal_variance"`` or
``"mfa"``) multiplies every standardized block by one label-blind scalar
before the latent space is fitted, so a block's weight in the joint
measurement is declared rather than set by its feature count; the space is
fitted in the weighted metric, ``delta`` is measured in it, and a
``block_weighting`` record block names the kind and the weights. It is
unvalidated until the production latent-space selection reads it.

``TrajectoryAnalysisParams.sparsity`` (a :class:`SparsitySettings`: scope
``"joint"`` or ``"block"`` and a ladder of keep fractions) fits the latent
space with sparse stage-PLS-DA (:class:`motco.stats.sparse_pls.SparsePLSDA`),
whose components each load on a budget of features, cross-validated over the
rank and the ladder jointly; a ``sparsity`` record block names the scope, the
ladder, the selected fraction and the support per component and block. It is
unvalidated until the production latent-space selection reads it.

``TrajectoryAnalysisParams.interaction_scan`` additionally tests the group ×
stage interaction of every standardized feature on its own, combined by the
maximum F with step-down max-T adjusted p-values
(:func:`motco.stats.interaction.interaction_feature_scan`). It is recorded in
an ``interaction_scan`` block and tabulated per feature with the
covariate-adjusted group difference at each stage; every other output is
unchanged. ``TrajectoryAnalysisParams.interaction_scan_by_block`` splits the
scan's familywise error equally between the declared blocks (Bonferroni over
within-block step-downs), so a large or heavy-tailed block no longer sets
every block's bar; only the scan's p-values and hits move.

``TrajectoryAnalysisParams.corrected_estimates`` additionally measures the two
trajectories in the full standardized feature space with the noise of the
sample geometry removed
(:func:`motco.stats.corrected.estimate_corrected_difference`), under one noise
trace, one per group or one per group × stage cell. The estimates and their
intervals are recorded in a ``corrected_estimates`` block; they draw no
permutation and carry no p-value, and every other output is unchanged.

:func:`write_analysis_outputs` writes the result as plain JSON/CSV (record,
latent scores, PLS loadings, latent stage means and, when requested, the
attribution tables and the scan table) — the fitted estimator is never pickled.
"""

from __future__ import annotations

import json
import platform
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from time import perf_counter
from typing import Any, Literal, Mapping, Sequence

import numpy as np
import pandas as pd

from motco.simulations.attribution_diagnostics import (
    AttributionDiagnosticError,
    TruthDrivers,
    run_attribution_diagnostics,
    unavailable_record,
)
from motco.simulations.diagnostics import PREDICTIVE_COORDINATES, LinearLatentMap
from motco.simulations.evaluation import (
    EVALUATION_ORIENTATION_ESTIMATORS,
    PERMUTATION_STRATA,
    AttributionDiagnosticSettings,
    LatentAdjustmentSummary,
    PLSIntegrationArtifacts,
    SimulationEvaluationError,
    SimulationTrajectoryDesign,
    _config_spectrum_block,
    _empirical_p_value,
    _extract_null_distributions,
    _extract_pair_statistics,
    _joint_original_scales,
    _summarize_null_distributions,
    _summarize_permutation_eigengaps,
    build_simulation_trajectory_design,
    fit_pls_latent_space,
    stage_strata,
)
from motco.simulations.preprocessing import (
    BLOCK_WEIGHTINGS,
    UNIT_TRANSFORMS,
    BlockScaler,
    concatenate_blocks,
    fit_block_scalers,
    transform_blocks,
)
from motco.stats.attribution import OrientationAttributionResult, write_attribution_outputs
from motco.stats.corrected import MIN_CELL_SIZE, estimate_corrected_difference
from motco.stats.design import (
    CONDITIONING_KINDS,
    CovariateDesign,
    build_conditioning_matrix,
    build_covariate_matrix,
)
from motco.stats.interaction import INTERACTION_SCAN_ALPHA, interaction_feature_scan, interaction_split_test
from motco.stats.permutation import RESIDUAL_CORRECTIONS, RRPP, residual_correction_scale
from motco.stats.pls import NuisanceDesign
from motco.stats.sparse_pls import DEFAULT_KEEP_FRACTIONS, SPARSITY_SCOPES, SparsityDesign
from motco.stats.trajectory import estimate_betas, estimate_difference

UnitTransform = Literal["identity", "beta_to_mvalue"]
MissingCovariatePolicy = Literal["error", "complete_case"]

#: Allowed missing-covariate policies.
MISSING_COVARIATE_POLICIES: tuple[str, ...] = ("error", "complete_case")

#: Version of the JSON-safe analysis record contract.
ANALYSIS_SCHEMA_VERSION = 1

#: Noise traces the bias-corrected estimates can be read under: one for every sample, one per group, or one
#: per group × stage cell.
CORRECTED_ESTIMATE_TRACES: tuple[str, ...] = ("pooled", "group", "cell")

#: Units each declared transform yields, as recorded per block.
_TRANSFORM_UNITS: dict[str, str] = {"identity": "as_supplied", "beta_to_mvalue": "mvalue"}

_NO_TRUTH_REASON = "real data carry no generator truth"

# Internal design column names on the recoded working frame.
_GROUP = "group"
_STAGE = "stage"


class TrajectoryAnalysisError(ValueError):
    """Raised when real-data analysis inputs or parameters are invalid."""


@dataclass(frozen=True)
class OmicsBlock:
    """One named omic block: a samples × features table and its unit transform."""

    name: str
    values: pd.DataFrame
    transform: UnitTransform = "identity"


@dataclass(frozen=True)
class TrajectoryDataset:
    """Aligned omic blocks plus sample metadata, validated on construction.

    Every block's rows must equal ``metadata[sample_col]`` in order. The group
    column must hold exactly two labels; ``stage_order`` must list every
    observed stage label exactly once (labels are compared as strings), and
    every group × stage cell must be observed.

    ``covariate_cols`` names metadata columns that enter the trajectory model
    additively, in declared order. A covariate is categorical when listed in
    ``categorical_covariates`` or when its dtype is not numeric (booleans are
    categorical); otherwise numeric. ``missing_covariates`` decides what a
    missing covariate value does: ``"error"`` rejects it, ``"complete_case"``
    drops the sample from the metadata and every block before anything else is
    validated or fitted (``dropped_sample_ids`` lists them). Covariates are
    never imputed.
    """

    blocks: Sequence[OmicsBlock]
    metadata: pd.DataFrame
    sample_col: str
    group_col: str
    stage_col: str
    stage_order: Sequence[str]
    group_order: Sequence[str] | None = None
    covariate_cols: Sequence[str] = ()
    categorical_covariates: Sequence[str] = ()
    missing_covariates: MissingCovariatePolicy = "error"
    _dropped_sample_ids: tuple[str, ...] = field(default=(), init=False, repr=False, compare=False)
    _covariate_design: CovariateDesign | None = field(default=None, init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "blocks", tuple(self.blocks))
        object.__setattr__(self, "stage_order", tuple(str(stage) for stage in self.stage_order))
        if self.group_order is not None:
            object.__setattr__(self, "group_order", tuple(str(group) for group in self.group_order))
        object.__setattr__(self, "covariate_cols", tuple(self.covariate_cols))
        object.__setattr__(self, "categorical_covariates", tuple(self.categorical_covariates))
        self._validate_metadata()
        self._validate_covariate_declarations()
        cells_before = self._observed_cells()
        self._apply_missing_covariate_policy()
        self._validate_blocks(self.sample_ids)
        self._build_covariate_design()
        self._validate_design(cells_before)

    @property
    def sample_ids(self) -> list[str]:
        return self.metadata[self.sample_col].astype(str).tolist()

    @property
    def groups(self) -> tuple[str, ...]:
        """Group labels in analysis order (declared, else sorted as strings)."""

        if self.group_order is not None:
            return tuple(self.group_order)
        return tuple(sorted(set(self.metadata[self.group_col].astype(str))))

    @property
    def stages(self) -> tuple[str, ...]:
        return tuple(self.stage_order)

    @property
    def dropped_sample_ids(self) -> tuple[str, ...]:
        """Samples removed by complete-case deletion (empty under ``"error"``)."""

        return self._dropped_sample_ids

    @property
    def covariate_design(self) -> CovariateDesign | None:
        """The covariate design columns on the retained samples, or ``None`` without covariates."""

        return self._covariate_design

    def _observed_cells(self) -> set[tuple[str, str]]:
        return set(zip(self.metadata[self.group_col].astype(str), self.metadata[self.stage_col].astype(str)))

    def _validate_covariate_declarations(self) -> None:
        if self.missing_covariates not in MISSING_COVARIATE_POLICIES:
            raise TrajectoryAnalysisError(
                f"Unknown missing_covariates policy {self.missing_covariates!r}; allowed: "
                f"{list(MISSING_COVARIATE_POLICIES)}."
            )
        covariates = list(self.covariate_cols)
        repeated = sorted({name for name in covariates if covariates.count(name) > 1})
        if repeated:
            raise TrajectoryAnalysisError(f"Covariates must be declared once; repeated: {repeated}.")
        reserved = [name for name in covariates if name in {self.sample_col, self.group_col, self.stage_col}]
        if reserved:
            raise TrajectoryAnalysisError(
                f"Covariates must differ from the sample, group and stage columns; got {reserved}."
            )
        absent = [name for name in covariates if name not in self.metadata.columns]
        if absent:
            raise TrajectoryAnalysisError(f"metadata is missing covariate column(s): {absent}.")
        undeclared = [name for name in self.categorical_covariates if name not in covariates]
        if undeclared:
            raise TrajectoryAnalysisError(
                f"categorical_covariates must also be declared in covariate_cols; not declared: {undeclared}."
            )

    def _apply_missing_covariate_policy(self) -> None:
        if not self.covariate_cols:
            return
        missing = self.metadata[list(self.covariate_cols)].isna()
        if not missing.to_numpy().any():
            return
        sample_ids = self.metadata[self.sample_col].astype(str)
        if self.missing_covariates == "error":
            column = next(name for name in self.covariate_cols if missing[name].any())
            affected = sample_ids[missing[column].to_numpy()].tolist()
            raise TrajectoryAnalysisError(
                f"Covariate {column!r} has missing values for {len(affected)} sample(s): {affected[:10]}. "
                "Pass missing_covariates='complete_case' to drop them; covariates are never imputed."
            )
        drop = missing.any(axis=1).to_numpy()
        keep = ~drop
        object.__setattr__(self, "_dropped_sample_ids", tuple(sample_ids[drop].tolist()))
        object.__setattr__(self, "metadata", self.metadata.loc[keep].reset_index(drop=True))
        retained = []
        for block in self.blocks:
            values = block.values
            if isinstance(values, pd.DataFrame) and values.shape[0] == keep.size:
                values = values.loc[keep]
            retained.append(OmicsBlock(block.name, values, block.transform))
        object.__setattr__(self, "blocks", tuple(retained))

    def _build_covariate_design(self) -> None:
        if not self.covariate_cols:
            return
        try:
            design = build_covariate_matrix(self.metadata, self.covariate_cols, self.categorical_covariates)
        except ValueError as exc:
            raise TrajectoryAnalysisError(str(exc)) from exc
        object.__setattr__(self, "_covariate_design", design)

    def _validate_metadata(self) -> None:
        if not isinstance(self.metadata, pd.DataFrame):
            raise TrajectoryAnalysisError("metadata must be a pandas DataFrame.")
        columns = {"sample_col": self.sample_col, "group_col": self.group_col, "stage_col": self.stage_col}
        missing = [f"{role}={name!r}" for role, name in columns.items() if name not in self.metadata.columns]
        if missing:
            raise TrajectoryAnalysisError(f"metadata is missing column(s): {', '.join(missing)}.")
        if len({self.sample_col, self.group_col, self.stage_col}) != 3:
            raise TrajectoryAnalysisError("sample_col, group_col and stage_col must name three different columns.")
        if self.metadata.shape[0] == 0:
            raise TrajectoryAnalysisError("metadata must contain at least one sample.")
        for name in columns.values():
            if self.metadata[name].isna().any():
                raise TrajectoryAnalysisError(f"metadata column {name!r} contains missing values.")
        sample_ids = self.sample_ids
        duplicated = sorted({sid for sid in sample_ids if sample_ids.count(sid) > 1})
        if duplicated:
            raise TrajectoryAnalysisError(f"metadata sample ids are not unique: {duplicated[:10]}.")

    def _validate_blocks(self, sample_ids: list[str]) -> None:
        if not self.blocks:
            raise TrajectoryAnalysisError("At least one omic block is required.")
        names = [block.name for block in self.blocks]
        repeated = sorted({name for name in names if names.count(name) > 1})
        if repeated:
            raise TrajectoryAnalysisError(f"Block names must be unique; repeated: {repeated}.")
        for block in self.blocks:
            if not isinstance(block.name, str) or not block.name:
                raise TrajectoryAnalysisError(f"Block names must be non-empty strings, got {block.name!r}.")
            if block.transform not in UNIT_TRANSFORMS:
                raise TrajectoryAnalysisError(
                    f"Block {block.name!r} declares unknown transform {block.transform!r}; "
                    f"allowed: {list(UNIT_TRANSFORMS)}."
                )
            values = block.values
            if not isinstance(values, pd.DataFrame):
                raise TrajectoryAnalysisError(f"Block {block.name!r} must be a pandas DataFrame.")
            if values.shape[0] != len(sample_ids):
                raise TrajectoryAnalysisError(
                    f"Block {block.name!r} has {values.shape[0]} rows but metadata has {len(sample_ids)} samples."
                )
            if values.index.astype(str).tolist() != sample_ids:
                raise TrajectoryAnalysisError(
                    f"Block {block.name!r} rows are not aligned to metadata column {self.sample_col!r} "
                    "(same sample ids in the same order are required)."
                )
            if values.shape[1] == 0:
                raise TrajectoryAnalysisError(f"Block {block.name!r} must contain at least one feature.")
            features = values.columns.astype(str).tolist()
            if len(set(features)) != len(features):
                raise TrajectoryAnalysisError(f"Block {block.name!r} has duplicate feature names.")
            try:
                matrix = values.to_numpy(dtype=float)
            except (TypeError, ValueError) as exc:
                raise TrajectoryAnalysisError(f"Block {block.name!r} holds non-numeric values.") from exc
            if not np.all(np.isfinite(matrix)):
                raise TrajectoryAnalysisError(
                    f"Block {block.name!r} contains missing or infinite values; complete matrices are "
                    "required and no imputation is performed."
                )
            if block.transform == "beta_to_mvalue" and not np.all((matrix > 0.0) & (matrix < 1.0)):
                raise TrajectoryAnalysisError(
                    f"Block {block.name!r} declares beta_to_mvalue but holds values outside the open "
                    "interval (0, 1)."
                )

    def _validate_design(self, cells_before: set[tuple[str, str]]) -> None:
        emptied = sorted(cells_before - self._observed_cells())
        if emptied:
            raise TrajectoryAnalysisError(
                f"Complete-case deletion of {len(self._dropped_sample_ids)} sample(s) with missing covariates "
                f"emptied group/stage combination(s): {emptied}."
            )
        observed_stages = sorted(set(self.metadata[self.stage_col].astype(str)))
        declared = list(self.stage_order)
        if len(set(declared)) != len(declared) or set(declared) != set(observed_stages):
            raise TrajectoryAnalysisError(
                f"stage_order must list every observed stage label exactly once; declared {declared}, "
                f"observed {observed_stages}."
            )
        if len(declared) < 2:
            raise TrajectoryAnalysisError(f"At least two stages are required; observed {observed_stages}.")
        observed_groups = sorted(set(self.metadata[self.group_col].astype(str)))
        if len(observed_groups) != 2:
            raise TrajectoryAnalysisError(
                f"Exactly two groups are required in {self.group_col!r}; found {len(observed_groups)}: "
                f"{observed_groups}."
            )
        if self.group_order is not None:
            group_order = list(self.group_order)
            if len(set(group_order)) != len(group_order) or set(group_order) != set(observed_groups):
                raise TrajectoryAnalysisError(
                    f"group_order must list both observed groups exactly once; declared {group_order}, "
                    f"observed {observed_groups}."
                )
        present = self._observed_cells()
        missing = [(group, stage) for group in self.groups for stage in declared if (group, stage) not in present]
        if missing:
            raise TrajectoryAnalysisError(f"metadata has no sample for group/stage combination(s): {missing}.")


@dataclass(frozen=True)
class SparsitySettings:
    """Sparse stage-PLS-DA for the latent space: a budget scope and a ladder of keep fractions.

    ``scope`` is ``"joint"`` (one budget over all features) or ``"block"``
    (one budget per declared block, so every block keeps its share whatever
    its size). ``keep_fractions`` (default 1.0, 0.5, 0.2, 0.1, 0.05) are
    fractions of the scope's feature count, distinct and in (0, 1]; they are
    held fullest first. The cross-validation selects the rank and the
    fraction jointly; on an exact tie it keeps the fuller budget, so it leaves
    the ordinary fit only on strictly better held-out AUROC.
    """

    scope: str
    keep_fractions: tuple[float, ...] = DEFAULT_KEEP_FRACTIONS

    def __post_init__(self) -> None:
        if self.scope not in SPARSITY_SCOPES:
            raise TrajectoryAnalysisError(
                f"Unknown sparsity scope {self.scope!r}; allowed: {list(SPARSITY_SCOPES)}."
            )
        try:
            # The ladder is validated alone; the block sizes come from the declared blocks.
            ladder = SparsityDesign("joint", self.keep_fractions).keep_fractions
        except ValueError as exc:
            raise TrajectoryAnalysisError(f"sparsity: {exc}") from exc
        object.__setattr__(self, "keep_fractions", ladder)

    def integration_param(self) -> dict[str, Any]:
        """The core's ``integration_params["sparsity"]`` value."""

        return {"scope": self.scope, "keep_fractions": list(self.keep_fractions)}


@dataclass(frozen=True)
class TrajectoryAnalysisParams:
    """Measurement settings; the defaults are the simulation harness's.

    ``forced_components`` fixes the latent rank (dimensionality sensitivity) and
    skips cross-validation; ``None`` selects it by double CV. ``seed`` seeds
    RRPP exactly as the harness does.

    ``covariate_latent_adjustment`` (``None``, ``"stage"`` or
    ``"group_stage"``) opts into covariate-aware latent construction: the
    basis is fitted on features residualized on the declared covariates,
    conditional on the stage or the group × stage indicators. It requires
    declared covariates and is omitted from :meth:`to_dict` while ``None``.

    ``min_components`` is the rank floor of the cross-validated latent space
    (default 2, so ``angle`` and ``shape`` are measured in at least two
    dimensions). ``1`` restores the unfloored 0.9.0 rule and normalizes to
    ``None``, which is omitted from :meth:`to_dict` and from the record's
    ``latent`` block, so a floor-1 analysis reproduces every 0.9.0 artifact.
    A floor below 1 is rejected before any fitting. The floor guarantees two
    dimensions, not a second axis with signal.

    ``residual_correction`` (``None``, ``"df"`` or ``"leverage"``) rescales the
    reduced model's residuals before RRPP permutes them (see
    :func:`motco.stats.permutation.RRPP`): ``"df"`` by κ = √(n / (n − r)),
    ``"leverage"`` by 1 / √(1 − h_ii). The observed statistics, latent space and
    stage means are unchanged; only the null moves. An unknown value is
    rejected before any fitting, and the setting is omitted from
    :meth:`to_dict` while ``None``.

    ``span_split_test`` (default ``False``) runs the split interaction test
    (:func:`motco.stats.interaction.interaction_split_test`) on the
    standardized features in the fitted PLS model's input coordinates, against
    ``qr(x_rotations_)``, with the trajectory models (covariates included), the
    seed, the permutations and the residual correction. It is omitted from
    :meth:`to_dict` while false and is not available with latent adjustment.

    ``interaction_scan`` (default ``False``) runs the per-feature interaction
    scan (:func:`motco.stats.interaction.interaction_feature_scan`) on the
    standardized features with the trajectory models (covariates included),
    the seed, the permutations and the residual correction. It uses neither
    the latent basis nor the bootstrap, so it is available with latent
    adjustment and with attribution, and it is omitted from :meth:`to_dict`
    while false. It reads the unweighted standardized features, so a block
    weighting leaves it unchanged.

    ``interaction_scan_by_block`` (default ``False``) runs that scan with the
    declared blocks as its block labels (``combination="block_bonferroni"``):
    the step-down runs within each block on the same draws, and with K blocks
    holding a non-degenerate feature each is tested at α/K, so every block has
    the same chance of a false hit whatever its size or noise. The F, the
    group differences and every non-scan output are unchanged; the global
    p-value, the adjusted p-values and the hits are the by-block ones. It
    requires ``interaction_scan`` (rejected before any fitting otherwise) and
    is omitted from :meth:`to_dict` while false.

    ``block_weighting`` (``None``, ``"equal_variance"`` or ``"mfa"``)
    multiplies every standardized block by one label-blind scalar fitted on
    the pooled sample — 1/√p_b (unit total variance per block) or the inverse
    standard deviation of the block's leading principal component — and fits
    the PLS space without per-feature rescaling, so the weights set the
    metric. ``delta`` is in that metric; ``angle``, ``shape`` and the p-values
    are comparable with an unweighted analysis. Attribution's original-unit
    mapping divides by the weights. An unknown kind is rejected before any
    fitting, and the setting is omitted from :meth:`to_dict` while ``None``.
    Opt-in: measured against the unweighted default and not adopted (see the
    measurement-visibility page).

    ``sparsity`` (``None`` or a :class:`SparsitySettings`) fits the latent
    space with sparse stage-PLS-DA: every component loads on the selected
    fraction of the features (``joint``) or of each declared block
    (``block``), the rank and the fraction are cross-validated jointly, and
    the final model is a :class:`motco.stats.sparse_pls.SparsePLSDA`.
    Attribution, the split test and the interaction scan run unchanged on it,
    and it composes with latent adjustment and block weighting; with
    ``forced_components`` the ladder must hold one fraction. A malformed
    setting is rejected before any fitting, and the setting is omitted from
    :meth:`to_dict` while ``None``. Opt-in: measured against the dense
    default and not adopted (see the measurement-visibility page).

    ``latent_coordinates`` (``None``, ``"predictive"``,
    ``"predictive_orthonormal"`` or ``"predictive_fitted"``) measures the
    trajectories on the fitted model's predictive subspace, the row space of
    its Y loadings (``min(rank, n_stages − 1)`` dimensions), as the simulation
    harness defines it: the scores projected on it, the input coordinates on
    an orthonormal basis of it, or the fitted stage indicators. The fit, the
    cross-validation and the rank are unchanged; the statistics, the
    permutation draws, the latent scores and the stage means are in the
    measured coordinates, and the loadings are the fitted model's. It needs
    three stages and is rejected with attribution and with the split
    interaction test, all before any fitting; it is omitted from
    :meth:`to_dict` while ``None``. It has no CLI flag: it is a pilot
    measurement until the predictive-subspace validation reads it.

    ``permutation_strata`` (``None`` or ``"stage"``) restricts every RRPP draw
    of the trajectory test to exchange the reduced model's residuals among
    samples of the same stage (the strata are the stages in declared order;
    see :func:`motco.stats.permutation.RRPP`), with the covariate-adjusted
    models and the residual correction. The latent fit, the rank, the
    observed statistics, the latent scores and the stage means are unchanged;
    only the null moves. It assumes the residuals are exchangeable within each
    stage rather than across all samples. It is rejected with the split
    interaction test and with the interaction scan, whose nulls are drawn
    unrestricted, and with an unknown value, all before any fitting; it is
    omitted from :meth:`to_dict` while ``None``. The within-stage permutation
    pilot (2026-11-16) read ``specificity_excess``: it holds size, including
    where stage dispersion is unequal, but adds off-target ``delta`` and
    ``shape`` rejections on feature reweightings within the stage program, so it stays an opt-in null that
    a case study does not report as its test.

    ``corrected_estimates`` (``None``, ``"pooled"``, ``"group"`` or ``"cell"``)
    adds the bias-corrected trajectory estimates in the full feature space
    (:func:`motco.stats.corrected.estimate_corrected_difference`): the path
    lengths, their difference, the net-displacement ``angle`` and ``shape`` of
    the joint standardized features (block-weighted when a weighting is set),
    read from the Gram matrix of the LS means minus its noise excess, with the
    full trajectory model and its covariates. The value names the noise trace:
    one for every sample, one per group, or one per group × stage cell. Each
    estimate carries an interval or is reported as unresolved; nothing is
    permuted and no p-value is given, so the estimates measure and do not
    test. It reads the features before the latent fit, so it combines with
    every other option and leaves every other output unchanged. It is rejected
    with ``orientation_estimator="pc1"`` (the corrected angle is the
    net-displacement angle), with an unknown value, and with a group × stage
    cell of fewer than three samples, all before any fitting; it is omitted
    from :meth:`to_dict` while ``None``. The validation of 2026-12-09 read
    ``undercoverage``: the corrected values measure, and the ``angle``'s
    interval misses a planted feature reweighting too often at some designs,
    so the block is a measurement without an interval claim.
    """

    permutations: int = 0
    seed: int | None = None
    n_jobs: int = 1
    orientation_estimator: str = "net_displacement"
    forced_components: int | None = None
    cv1_splits: int = 3
    cv2_splits: int = 4
    n_repeats: int = 5
    max_components: int = 20
    random_state: int = 1203
    attribution: AttributionDiagnosticSettings = field(default_factory=AttributionDiagnosticSettings)
    progress: bool = False
    covariate_latent_adjustment: str | None = None
    min_components: int | None = 2
    residual_correction: str | None = None
    span_split_test: bool = False
    interaction_scan: bool = False
    block_weighting: str | None = None
    sparsity: SparsitySettings | None = None
    interaction_scan_by_block: bool = False
    latent_coordinates: str | None = None
    permutation_strata: str | None = None
    corrected_estimates: str | None = None

    def __post_init__(self) -> None:
        trace = self.corrected_estimates
        if trace is not None:
            if trace not in CORRECTED_ESTIMATE_TRACES:
                raise TrajectoryAnalysisError(
                    f"Unknown corrected_estimates {trace!r}; allowed: {list(CORRECTED_ESTIMATE_TRACES)} or None."
                )
            if self.orientation_estimator == "pc1":
                raise TrajectoryAnalysisError(
                    f"corrected_estimates={trace!r} cannot be combined with orientation_estimator='pc1': the "
                    "corrected angle is the net-displacement angle. Use orientation_estimator='net_displacement' "
                    "or drop corrected_estimates."
                )
        strata = self.permutation_strata
        if strata is not None:
            if strata not in PERMUTATION_STRATA:
                raise TrajectoryAnalysisError(
                    f"Unknown permutation_strata {strata!r}; allowed: {list(PERMUTATION_STRATA)} or None."
                )
            if self.span_split_test:
                raise TrajectoryAnalysisError(
                    f"permutation_strata={strata!r} cannot be combined with the split interaction test "
                    "(span_split_test): its null is drawn unrestricted. Drop one of the two settings."
                )
            if self.interaction_scan:
                raise TrajectoryAnalysisError(
                    f"permutation_strata={strata!r} cannot be combined with the interaction scan "
                    "(interaction_scan): its null is drawn unrestricted. Drop one of the two settings."
                )
        coordinates = self.latent_coordinates
        if coordinates is not None:
            if coordinates not in PREDICTIVE_COORDINATES:
                raise TrajectoryAnalysisError(
                    f"Unknown latent_coordinates {coordinates!r}; allowed: {list(PREDICTIVE_COORDINATES)} or None."
                )
            if self.attribution.enabled:
                raise TrajectoryAnalysisError(
                    f"latent_coordinates={coordinates!r} cannot be combined with attribution: attribution is "
                    "defined on the fitted span's scores. Disable attribution or drop latent_coordinates."
                )
            if self.span_split_test:
                raise TrajectoryAnalysisError(
                    f"latent_coordinates={coordinates!r} cannot be combined with the split interaction test "
                    "(span_split_test): its span part is the fitted span. Drop one of the two settings."
                )
        floor = self.min_components
        if floor is not None:
            if isinstance(floor, bool) or not isinstance(floor, (int, np.integer)) or floor < 1:
                raise TrajectoryAnalysisError(f"min_components must be an integer of at least 1, got {floor!r}.")
            # 1 is the unfloored 0.9.0 rule: held as ``None`` so the record stays byte-identical.
            object.__setattr__(self, "min_components", None if int(floor) == 1 else int(floor))
        if self.covariate_latent_adjustment is not None and self.covariate_latent_adjustment not in CONDITIONING_KINDS:
            raise TrajectoryAnalysisError(
                f"Unknown covariate_latent_adjustment {self.covariate_latent_adjustment!r}; allowed: "
                f"{list(CONDITIONING_KINDS)} or None."
            )
        if self.residual_correction is not None and self.residual_correction not in RESIDUAL_CORRECTIONS:
            raise TrajectoryAnalysisError(
                f"Unknown residual_correction {self.residual_correction!r}; allowed: "
                f"{list(RESIDUAL_CORRECTIONS)} or None."
            )
        if self.interaction_scan_by_block and not self.interaction_scan:
            raise TrajectoryAnalysisError(
                "interaction_scan_by_block requires interaction_scan: the by-block combination is a way of "
                "running the per-feature scan. Set interaction_scan=True or drop interaction_scan_by_block."
            )
        if self.block_weighting is not None and self.block_weighting not in BLOCK_WEIGHTINGS:
            raise TrajectoryAnalysisError(
                f"Unknown block_weighting {self.block_weighting!r}; allowed: {list(BLOCK_WEIGHTINGS)} or None."
            )
        if self.sparsity is not None:
            if not isinstance(self.sparsity, SparsitySettings):
                raise TrajectoryAnalysisError(
                    f"sparsity must be a SparsitySettings or None, got {type(self.sparsity).__name__}."
                )
            if self.forced_components is not None and len(self.sparsity.keep_fractions) > 1:
                raise TrajectoryAnalysisError(
                    f"forced_components={self.forced_components} skips cross-validation, so the sparsity "
                    f"ladder {list(self.sparsity.keep_fractions)} cannot be selected over; give a single "
                    "keep fraction."
                )
        if self.orientation_estimator not in EVALUATION_ORIENTATION_ESTIMATORS:
            raise TrajectoryAnalysisError(
                f"Unknown orientation_estimator {self.orientation_estimator!r}; allowed: "
                f"{list(EVALUATION_ORIENTATION_ESTIMATORS)}."
            )
        if self.permutations < 0:
            raise TrajectoryAnalysisError("permutations must be greater than or equal to 0.")
        if self.n_jobs == 0:
            raise TrajectoryAnalysisError("n_jobs must be -1 or a non-zero integer.")
        settings = self.attribution
        if settings.enabled:
            if settings.bootstrap_replicates < 0:
                raise TrajectoryAnalysisError("attribution.bootstrap_replicates must be greater than or equal to 0.")
            if settings.top_k < 1:
                raise TrajectoryAnalysisError("attribution.top_k must be at least 1.")

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        if self.covariate_latent_adjustment is None:
            # Absent means the 0.8.0 analysis: its resolved parameters stay byte-identical.
            data.pop("covariate_latent_adjustment")
        if self.min_components is None:
            # Floor 1 means the 0.9.0 rank rule: its resolved parameters stay byte-identical.
            data.pop("min_components")
        if self.residual_correction is None:
            # Absent means the 0.12.0 null: its resolved parameters stay byte-identical.
            data.pop("residual_correction")
        if not self.span_split_test:
            # Absent means the 0.17.0 analysis: its resolved parameters stay byte-identical.
            data.pop("span_split_test")
        if not self.interaction_scan:
            # Absent means the 0.19.0 analysis: its resolved parameters stay byte-identical.
            data.pop("interaction_scan")
        if self.block_weighting is None:
            # Absent means unweighted blocks (0.20.0): its resolved parameters stay byte-identical.
            data.pop("block_weighting")
        if self.sparsity is None:
            # Absent means ordinary PLS-DA (0.21.0): its resolved parameters stay byte-identical.
            data.pop("sparsity")
        if not self.interaction_scan_by_block:
            # Absent means the joint scan (0.22.0): its resolved parameters stay byte-identical.
            data.pop("interaction_scan_by_block")
        if self.latent_coordinates is None:
            # Absent means the score measurement (0.23.0): its resolved parameters stay byte-identical.
            data.pop("latent_coordinates")
        if self.permutation_strata is None:
            # Absent means the unrestricted null (0.24.0): its resolved parameters stay byte-identical.
            data.pop("permutation_strata")
        if self.corrected_estimates is None:
            # Absent means no full-space estimates (0.29.0): its resolved parameters stay byte-identical.
            data.pop("corrected_estimates")
        return data

    @property
    def resolved_min_components(self) -> int:
        """The rank floor the cross-validation runs with (1 when omitted)."""

        return self.min_components or 1


@dataclass(frozen=True)
class TrajectoryAnalysisResult:
    """The analysis record plus the fitted representation.

    ``record`` is JSON-safe. ``latent_scores`` are the per-sample PLS scores,
    ``pls_loadings`` the joint-feature rotations (``block``/``feature`` columns
    first), ``stage_means`` the fitted latent LS-mean vector per group × stage
    in declared stage order, and ``attribution`` the full attribution result
    when it was requested.

    ``latent_artifacts`` is the frozen measurement itself — the fitted PLS
    estimator, the standardized joint feature matrix the latent scores are its
    projection of, and the per-feature original scales — for callers that
    attribute or probe on exactly the analysed coordinates. It is held **in
    memory only**: it is never part of ``record``, :meth:`to_json` or
    :func:`write_analysis_outputs`, and the estimator is never serialized.

    ``interaction_scan`` is the per-feature scan table when the scan ran, one
    row per joint feature in the joint order: ``block``, ``feature``,
    ``ss_interaction``, ``rss``, ``f``, ``p_value_adjusted`` (with
    permutations), ``degenerate`` and ``difference[<stage>]`` per declared
    stage (the second group minus the first, from the full model's LS means at
    the covariate reference row, in standardized units).
    """

    record: dict[str, Any]
    latent_scores: pd.DataFrame
    pls_loadings: pd.DataFrame
    stage_means: pd.DataFrame
    attribution: OrientationAttributionResult | None = None
    latent_artifacts: PLSIntegrationArtifacts | None = field(default=None, repr=False, compare=False)
    interaction_scan: pd.DataFrame | None = field(default=None, repr=False, compare=False)

    def to_json(self, **kwargs: Any) -> str:
        return json.dumps(self.record, **kwargs)


def analyze_trajectories(
    dataset: TrajectoryDataset,
    params: TrajectoryAnalysisParams | None = None,
) -> TrajectoryAnalysisResult:
    """Measure two groups' trajectories across ordered stages on real data.

    Standardizes every block with pooled per-feature scalers (after its unit
    transform), concatenates the blocks in declared order as
    ``f"{block}__{feature}"``, builds the stage-supervised PLS-DA latent space
    (double-CV rank, or ``params.forced_components``), estimates ``delta``,
    ``angle`` (net displacement by default) and ``shape`` between the groups
    in that space and, when ``params.permutations > 0``, their RRPP p-values.
    Records the selected rank, null summary, stage-mean spectrum, cell sizes,
    block units and software versions beside the statistics. Optionally runs
    frozen-model orientation attribution on the fitted estimator.

    Declared covariates (``dataset.covariate_cols``) are appended additively to
    the full (group × stage) and reduced (group + stage) trajectory models, so
    RRPP permutes residuals of the reduced model with covariates. Every LS-mean
    is evaluated at the pooled covariate mean; ``delta``, ``angle`` and
    ``shape`` do not depend on that reference. The latent space is fitted
    without the covariates unless ``params.covariate_latent_adjustment`` is
    set: then the pooled-standardized features are residualized on the
    covariates conditional on the stage (``"stage"``) or group × stage
    (``"group_stage"``) indicators before the basis is fitted (per training set
    inside the cross-validation, at the pooled scale), the raw features are
    projected onto that basis, and the trajectory model, LS-means and RRPP are
    unchanged.

    With covariates, attribution uses the covariate-adjusted cell means at the
    record's covariate reference row (the same design columns), so its means
    project through the fitted estimator to the latent stage means, and its
    bootstrap refits the covariate coefficients in every resample. Attribution
    is not available with latent adjustment; the request is rejected before
    fitting.

    ``params.residual_correction`` rescales the reduced model's residuals
    (covariates included) before RRPP permutes them; the record's
    ``measurement`` block then states the correction it applied.

    ``params.span_split_test`` adds a ``span_split`` block after
    ``measurement``: the group × stage interaction of the standardized
    features, split into the fitted PLS span and its orthogonal complement and
    tested with RRPP's serial draws at the analysis's seed. It is rejected with
    latent adjustment before fitting.

    ``params.interaction_scan`` adds an ``interaction_scan`` block after
    ``measurement`` and any ``span_split`` block, and the per-feature table
    ``TrajectoryAnalysisResult.interaction_scan``: each standardized feature's
    interaction F with the covariate-adjusted models, combined by the maximum
    with step-down max-T adjusted p-values under RRPP's serial draws at the
    analysis's seed. It reads the features and models only, so latent
    adjustment and attribution leave it unchanged. With
    ``params.interaction_scan_by_block`` the declared blocks share the scan's
    familywise error equally, and the block also names the combination, the
    number of blocks tested and each block's maximum and own p-value.

    ``params.latent_coordinates`` measures on the fitted model's predictive
    subspace: ``latent_scores`` and ``stage_means`` are in the measured
    coordinates, ``pls_loadings`` stays the fitted model's, and the record's
    ``measurement`` block gains ``latent_coordinates`` (the value and the
    measured dimension).

    ``params.corrected_estimates`` adds a ``corrected_estimates`` block after
    ``measurement`` and any ``span_split`` and ``interaction_scan`` block: the
    bias-corrected path lengths, their difference, ``angle`` and ``shape`` of
    the joint features the latent space is fitted on, with the full trajectory
    model, under the named noise trace. It needs no permutation and carries no
    p-value.
    """

    params = params or TrajectoryAnalysisParams()
    if params.corrected_estimates is not None:
        _require_corrected_estimate_cells(dataset, params.corrected_estimates)
    if params.latent_coordinates is not None and len(dataset.stage_order) < 3:
        raise TrajectoryAnalysisError(
            f"latent_coordinates={params.latent_coordinates!r} needs at least three stages: its subspace has "
            f"n_stages − 1 dimensions, and this dataset has {len(dataset.stage_order)} stage(s) "
            f"{list(dataset.stage_order)}."
        )
    covariates = dataset.covariate_design
    if params.covariate_latent_adjustment is not None and covariates is None:
        raise TrajectoryAnalysisError(
            f"Latent adjustment ({params.covariate_latent_adjustment!r}) requires declared covariates; "
            "declare covariate_cols on the dataset or drop the setting."
        )
    if params.covariate_latent_adjustment is not None and params.attribution.enabled:
        raise TrajectoryAnalysisError(
            "Attribution is not available with latent adjustment: that basis is fitted on "
            "covariate-residualized features, and attribution on it is not defined. Disable attribution or "
            "drop the latent adjustment."
        )
    if params.covariate_latent_adjustment is not None and params.span_split_test:
        raise TrajectoryAnalysisError(
            f"The split interaction test (span_split_test) is not available with latent adjustment "
            f"(covariate_latent_adjustment={params.covariate_latent_adjustment!r}): it is defined on the "
            "covariate-blind basis. Drop one of the two settings."
        )
    start = perf_counter()
    # The residualization design is checked before the trajectory models, so its rank error comes first.
    nuisance = _latent_nuisance(_working_frame(dataset), covariates, params.covariate_latent_adjustment)
    inputs = _trajectory_inputs(dataset, params)
    blocks, order, transforms, scalers = inputs.blocks, inputs.order, inputs.transforms, inputs.scalers
    X = inputs.features
    working = inputs.working
    design = inputs.design
    group_levels, stage_levels = inputs.group_levels, inputs.stage_levels
    model_full, model_reduced, ls_means = inputs.model_full, inputs.model_reduced, inputs.ls_means
    # Read before the latent fit: the estimates use the features and the full model only.
    corrected_record = (
        _corrected_estimates_record(dataset, inputs, params) if params.corrected_estimates is not None else None
    )

    integration_params: dict[str, Any] = {
        "cv1_splits": params.cv1_splits,
        "cv2_splits": params.cv2_splits,
        "n_repeats": params.n_repeats,
        "max_components": params.max_components,
        "random_state": params.random_state,
        "n_jobs": params.n_jobs,
    }
    if params.forced_components is not None:
        integration_params["forced_components"] = params.forced_components
    if params.block_weighting is not None:
        integration_params["block_weighting"] = params.block_weighting
    if params.sparsity is not None:
        integration_params["sparsity"] = params.sparsity.integration_param()
    sample_ids = dataset.sample_ids
    try:
        latent = fit_pls_latent_space(
            X,
            working[_STAGE],
            integration_params,
            stage_col=dataset.stage_col,
            sample_ids=sample_ids,
            layer_feature_counts={name: int(frame.shape[1]) for name, frame in blocks.items()},
            layers_metadata={},
            original_scales=_joint_original_scales(scalers, order, X.columns),
            methylation_units=_methylation_units(transforms),
            nuisance=nuisance,
            min_components=params.resolved_min_components,
            **({} if params.latent_coordinates is None else {"coordinates": params.latent_coordinates}),
        )
    except SimulationEvaluationError as exc:
        raise TrajectoryAnalysisError(str(exc)) from exc

    observed_deltas, observed_angles, observed_shapes, observed_spectra = estimate_difference(
        Y=latent.matrix,
        model_matrix=model_full,
        LS_means=ls_means,
        contrast=design.contrast,
        return_spectra=True,
        orientation_estimator=params.orientation_estimator,
    )
    config_spectrum = _config_spectrum_block(observed_spectra, group_levels)
    shape_available = len(stage_levels) >= 3
    pair_statistics = _extract_pair_statistics(
        observed_deltas, observed_angles, observed_shapes, shape_available=shape_available
    )

    p_values: dict[str, float] = {}
    null_summary: dict[str, dict[str, float]] = {}
    correction_record: dict[str, Any] | None = None
    strata_record: dict[str, Any] | None = None
    if params.permutations > 0:
        if params.residual_correction is not None:
            try:
                correction_record = _residual_correction_record(model_reduced, params.residual_correction)
            except ValueError as exc:
                raise TrajectoryAnalysisError(str(exc)) from exc
        strata = None
        if params.permutation_strata is not None:
            strata = stage_strata(working, _STAGE, design.stage_levels)
            strata_record = {
                "value": params.permutation_strata,
                "sizes": [int(np.sum(strata == position)) for position in range(len(stage_levels))],
            }
        dist_delta, dist_angle, dist_shape, dist_eigengap = RRPP(
            latent.matrix,
            model_full,
            model_reduced,
            ls_means,
            design.contrast,
            permutations=params.permutations,
            n_jobs=params.n_jobs,
            progress=params.progress,
            seed=params.seed,
            return_eigengaps=True,
            orientation_estimator=params.orientation_estimator,
            residual_correction=params.residual_correction,
            strata=strata,
        )
        null_values = _extract_null_distributions(
            dist_delta, dist_angle, dist_shape, shape_available=shape_available
        )
        p_values = {
            statistic: _empirical_p_value(null_values[statistic], observed)
            for statistic, observed in pair_statistics.items()
            if statistic in null_values and np.isfinite(observed)
        }
        null_summary = _summarize_null_distributions(null_values)
        config_spectrum["permutation_pooled_eigengap"] = _summarize_permutation_eigengaps(dist_eigengap)

    latent_scores = latent.matrix.copy()
    latent_scores.index.name = dataset.sample_col
    artifacts = latent.artifacts
    assert artifacts is not None  # the PLS core always returns its fitted artifacts
    span_split_record = (
        _span_split_record(artifacts, model_full, model_reduced, params) if params.span_split_test else None
    )
    scan_record, scan_table = (
        _interaction_scan_outputs(_scan_inputs(inputs), params) if params.interaction_scan else (None, None)
    )
    # The loadings are the fitted model's, one column per fitted component, whatever the measured coordinates.
    fitted_components = [f"pls_{i}" for i in range(np.asarray(artifacts.model.x_rotations_).shape[1])]
    pls_loadings = _loadings_frame(artifacts.model, X.columns, fitted_components)
    betas = np.asarray(estimate_betas(model_full, latent.matrix.to_numpy(dtype=float)), dtype=float)
    stage_means = _stage_means_frame(
        ls_means,
        betas,
        group_levels,
        stage_levels,
        list(latent.matrix.columns),
    )

    attribution_record, attribution_result = _run_attribution(dataset, params, latent, X, transforms, covariates)
    cell_sizes = {
        group: {
            stage: int(
                (
                    (dataset.metadata[dataset.group_col].astype(str) == group)
                    & (dataset.metadata[dataset.stage_col].astype(str) == stage)
                ).sum()
            )
            for stage in stage_levels
        }
        for group in group_levels
    }
    record: dict[str, Any] = {
        "schema_version": ANALYSIS_SCHEMA_VERSION,
        "statistics": pair_statistics,
        "p_values": p_values,
        "null_summary": null_summary,
        "config_spectrum": config_spectrum,
        "latent": latent.metadata,
        **({"sparsity": latent.metadata["sparsity"]} if "sparsity" in latent.metadata else {}),
        "design": {
            "group_col": dataset.group_col,
            "stage_col": dataset.stage_col,
            "sample_col": dataset.sample_col,
            "group_levels": group_levels,
            "stage_levels": stage_levels,
            "cell_sizes": cell_sizes,
            "contrast": design.contrast,
            "n_samples": len(sample_ids),
        },
        **(
            {"covariates": _covariate_record(dataset, covariates, betas, list(latent.matrix.columns))}
            if covariates is not None
            else {}
        ),
        **(
            {"latent_adjustment": _latent_adjustment_record(dataset, artifacts.latent_adjustment)}
            if artifacts.latent_adjustment is not None
            else {}
        ),
        "blocks": [
            {
                "name": block.name,
                "n_features": int(block.values.shape[1]),
                "transform": block.transform,
                "units": _TRANSFORM_UNITS[block.transform],
            }
            for block in dataset.blocks
        ],
        **(
            {"block_weighting": _block_weighting_record(params.block_weighting, dataset, scalers)}
            if params.block_weighting is not None
            else {}
        ),
        "measurement": {
            "orientation_estimator": params.orientation_estimator,
            "selected_lv": latent.metadata["selected_lv"],
            "component_selection": latent.metadata["component_selection"],
            **(
                {
                    "latent_coordinates": {
                        "value": params.latent_coordinates,
                        "measured_dimension": latent.metadata["measured_dimension"],
                    }
                }
                if params.latent_coordinates is not None
                else {}
            ),
            "permutations": params.permutations,
            "seed": params.seed,
            "n_jobs": params.n_jobs,
            **({"residual_correction": correction_record} if correction_record is not None else {}),
            **({"permutation_strata": strata_record} if strata_record is not None else {}),
            "shape_available": shape_available,
            "runtime_seconds": perf_counter() - start,
        },
        **({"span_split": span_split_record} if span_split_record is not None else {}),
        **({"interaction_scan": scan_record} if scan_record is not None else {}),
        **({"corrected_estimates": corrected_record} if corrected_record is not None else {}),
        "params": params.to_dict(),
        "software": _software_versions(),
        "attribution": attribution_record,
    }
    return TrajectoryAnalysisResult(
        record=_json_safe(record),
        latent_scores=latent_scores,
        pls_loadings=pls_loadings,
        stage_means=stage_means,
        attribution=attribution_result,
        latent_artifacts=artifacts,
        interaction_scan=scan_table,
    )


def write_analysis_outputs(
    result: TrajectoryAnalysisResult,
    out_dir: str | Path,
    *,
    overwrite: bool = False,
) -> dict[str, Path]:
    """Write the analysis artifact to ``out_dir`` and return the written paths.

    Writes ``result.json``, ``latent_scores.csv``, ``pls_loadings.csv``,
    ``stage_means.csv``, when attribution ran, its tables under
    ``attribution/`` and, when the interaction scan ran,
    ``interaction_scan.csv``. Refuses to touch a directory that already holds
    ``result.json`` unless ``overwrite`` is set.
    """

    directory = Path(out_dir)
    result_path = directory / "result.json"
    if result_path.exists() and not overwrite:
        raise FileExistsError(f"{result_path} already exists; pass overwrite=True to replace the analysis.")
    directory.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    result_path.write_text(json.dumps(result.record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    paths["result"] = result_path
    paths["latent_scores"] = directory / "latent_scores.csv"
    result.latent_scores.to_csv(paths["latent_scores"])
    paths["pls_loadings"] = directory / "pls_loadings.csv"
    result.pls_loadings.to_csv(paths["pls_loadings"], index=False)
    paths["stage_means"] = directory / "stage_means.csv"
    result.stage_means.to_csv(paths["stage_means"], index=False)
    if result.attribution is not None:
        for name, path in write_attribution_outputs(result.attribution, directory / "attribution").items():
            paths[f"attribution/{name}"] = path
    if result.interaction_scan is not None:
        paths["interaction_scan"] = directory / "interaction_scan.csv"
        result.interaction_scan.to_csv(paths["interaction_scan"], index=False)
    return paths


def _run_attribution(
    dataset: TrajectoryDataset,
    params: TrajectoryAnalysisParams,
    latent: Any,
    X: pd.DataFrame,
    transforms: Mapping[str, str],
    covariates: CovariateDesign | None,
) -> tuple[dict[str, Any], OrientationAttributionResult | None]:
    """Frozen-model attribution; with covariates, from adjusted means at the covariate reference row.

    The covariate rows are the analysed samples in metadata order (after any
    complete-case deletion), the rows the features have.
    """

    settings = params.attribution
    if not settings.enabled:
        return unavailable_record("attribution was not requested"), None
    artifacts = latent.artifacts
    metadata = pd.DataFrame(
        {
            dataset.group_col: dataset.metadata[dataset.group_col].astype(str).to_numpy(),
            dataset.stage_col: dataset.metadata[dataset.stage_col].astype(str).to_numpy(),
        }
    )
    truth = TruthDrivers(
        feature_names=tuple(str(column) for column in X.columns),
        global_mask=np.zeros(X.shape[1], dtype=bool),
        per_transition={},
        available=False,
        definition=f"unavailable: {_NO_TRUTH_REASON}",
    )
    try:
        return run_attribution_diagnostics(
            model=artifacts.model,
            features=artifacts.features,
            original_scales=artifacts.original_scales,
            settings=settings,
            group_col=dataset.group_col,
            stage_col=dataset.stage_col,
            selected_components=latent.metadata.get("selected_lv"),
            feature_order_signature=latent.metadata.get("feature_order_signature"),
            methylation_units=artifacts.methylation_units,
            metadata=metadata,
            groups=list(dataset.groups),
            stages=list(dataset.stages),
            truth=truth,
            original_basis={name: _TRANSFORM_UNITS[kind] for name, kind in transforms.items()},
            covariates=(
                None
                if covariates is None
                else pd.DataFrame(covariates.matrix, columns=list(covariates.column_names))
            ),
            covariate_reference=(
                None if covariates is None else dict(zip(covariates.column_names, covariates.reference_row))
            ),
        )
    except AttributionDiagnosticError as exc:
        raise TrajectoryAnalysisError(str(exc)) from exc


def _working_frame(dataset: TrajectoryDataset) -> pd.DataFrame:
    """Group and stage recoded to ordinal strings in declared order, the design's working frame."""

    group_codes = {label: str(index) for index, label in enumerate(dataset.groups)}
    stage_codes = {label: str(index) for index, label in enumerate(dataset.stages)}
    return pd.DataFrame(
        {
            _GROUP: dataset.metadata[dataset.group_col].astype(str).map(group_codes).to_numpy(),
            _STAGE: dataset.metadata[dataset.stage_col].astype(str).map(stage_codes).to_numpy(),
        }
    )


@dataclass(frozen=True)
class _TrajectoryInputs:
    """Everything the analysis builds before the latent fit.

    ``features`` are the pooled-standardized joint features the latent space is
    fitted on (block-weighted when a weighting is set); the models and LS-mean
    rows carry the declared covariates.
    """

    blocks: dict[str, pd.DataFrame]
    order: list[str]
    transforms: dict[str, str]
    scalers: dict[str, BlockScaler]
    features: pd.DataFrame
    working: pd.DataFrame
    design: SimulationTrajectoryDesign
    group_levels: list[str]
    stage_levels: list[str]
    model_full: np.ndarray
    model_reduced: np.ndarray
    ls_means: np.ndarray


@dataclass(frozen=True)
class _ScanInputs:
    """The per-feature interaction scan's inputs: unweighted standardized features and the trajectory models."""

    features: pd.DataFrame
    model_full: np.ndarray
    model_reduced: np.ndarray
    ls_means: np.ndarray
    contrast: list[list[int]]
    stage_levels: list[str]


def _trajectory_inputs(dataset: TrajectoryDataset, params: TrajectoryAnalysisParams) -> _TrajectoryInputs:
    """Standardize and join the blocks and build the covariate-adjusted trajectory models, without the latent fit."""

    blocks = {block.name: block.values for block in dataset.blocks}
    order = [block.name for block in dataset.blocks]
    transforms: dict[str, str] = {block.name: block.transform for block in dataset.blocks}
    scalers = fit_block_scalers(blocks, transforms, weighting=params.block_weighting)
    X = concatenate_blocks(transform_blocks(blocks, scalers, transforms), order).reset_index(drop=True)

    groups = list(dataset.groups)
    stages = list(dataset.stages)
    working = _working_frame(dataset)
    try:
        design = build_simulation_trajectory_design(working, group_col=_GROUP, stage_col=_STAGE)
    except SimulationEvaluationError as exc:
        raise TrajectoryAnalysisError(str(exc)) from exc
    group_levels = [groups[int(code)] for code in design.group_levels]
    stage_levels = [stages[int(code)] for code in design.stage_levels]
    if stage_levels != stages or group_levels != groups:
        raise TrajectoryAnalysisError(
            f"Internal level mapping mismatch: design levels {group_levels}/{stage_levels}, "
            f"declared {groups}/{stages}."
        )
    model_full, model_reduced, ls_means = _covariate_adjusted_design(
        design.model_full, design.model_reduced, design.ls_means, dataset.covariate_design
    )
    return _TrajectoryInputs(
        blocks=blocks,
        order=order,
        transforms=transforms,
        scalers=scalers,
        features=X,
        working=working,
        design=design,
        group_levels=group_levels,
        stage_levels=stage_levels,
        model_full=model_full,
        model_reduced=model_reduced,
        ls_means=ls_means,
    )


def _scan_inputs(inputs: _TrajectoryInputs) -> _ScanInputs:
    return _ScanInputs(
        features=_unweighted_features(inputs.features, inputs.blocks, inputs.scalers, inputs.transforms, inputs.order),
        model_full=inputs.model_full,
        model_reduced=inputs.model_reduced,
        ls_means=inputs.ls_means,
        contrast=inputs.design.contrast,
        stage_levels=inputs.stage_levels,
    )


def _interaction_scan_inputs(dataset: TrajectoryDataset, params: TrajectoryAnalysisParams) -> _ScanInputs:
    """The scan's inputs as :func:`analyze_trajectories` builds them, without fitting a latent space.

    The unweighted pooled-standardized joint features (``block__feature``
    columns), the covariate-adjusted full and reduced models, the LS-mean rows,
    the contrast and the declared stage levels: a scan on them equals the
    analysis's own scan at the same parameters.
    """

    return _scan_inputs(_trajectory_inputs(dataset, params))


def _span_split_inputs(artifacts: PLSIntegrationArtifacts) -> tuple[np.ndarray, np.ndarray]:
    """The standardized features in the PLS model's input coordinates and ``qr(x_rotations_)``."""

    linear_map = LinearLatentMap.from_pls(artifacts.model)
    return linear_map.inputs(artifacts.features.to_numpy(dtype=float)), linear_map.basis


def _span_split_record(
    artifacts: PLSIntegrationArtifacts,
    model_full: np.ndarray,
    model_reduced: np.ndarray,
    params: TrajectoryAnalysisParams,
) -> dict[str, Any]:
    """The split interaction test on the analysed features, as the record's ``span_split`` block.

    The correction is applied only to a null that is drawn, as in RRPP; the
    split test's draws are RRPP's only on its serial path (one job).
    """

    features, basis = _span_split_inputs(artifacts)
    correction = params.residual_correction if params.permutations > 0 else None
    try:
        result = interaction_split_test(
            features,
            model_full,
            model_reduced,
            basis,
            permutations=params.permutations,
            seed=params.seed,
            residual_correction=correction,
        )
    except ValueError as exc:
        raise TrajectoryAnalysisError(f"Split interaction test: {exc}") from exc
    payload = result.to_dict()
    payload["draws_match_rrpp"] = params.n_jobs in (None, 1)
    return payload


def _require_corrected_estimate_cells(dataset: TrajectoryDataset, trace: str) -> None:
    """Refuse the corrected estimates on a design whose jackknife cannot delete a sample of every cell."""

    groups = dataset.metadata[dataset.group_col].astype(str)
    stages = dataset.metadata[dataset.stage_col].astype(str)
    for group in dataset.groups:
        for stage in dataset.stages:
            size = int(((groups == group) & (stages == stage)).sum())
            if size < MIN_CELL_SIZE:
                raise TrajectoryAnalysisError(
                    f"corrected_estimates={trace!r} needs at least {MIN_CELL_SIZE} samples in every group × stage "
                    f"cell for its delete-one jackknife; cell ({group!r}, {stage!r}) has {size}."
                )


def _corrected_estimate_strata(dataset: TrajectoryDataset, trace: str) -> np.ndarray | None:
    """One label per sample for the noise traces: none, the group, or the group × stage cell."""

    if trace == "pooled":
        return None
    groups = dataset.metadata[dataset.group_col].astype(str).to_numpy()
    if trace == "group":
        return groups
    stages = dataset.metadata[dataset.stage_col].astype(str).to_numpy()
    labels = np.asarray([f"{group} × {stage}" for group, stage in zip(groups, stages)], dtype=object)
    if len(set(labels.tolist())) != len(set(zip(groups.tolist(), stages.tolist()))):
        raise TrajectoryAnalysisError(
            "corrected_estimates='cell' cannot label the group × stage cells: two cells share the label "
            "'<group> × <stage>'. Rename a group or a stage so that the labels differ."
        )
    return labels


def _corrected_estimates_record(
    dataset: TrajectoryDataset, inputs: _TrajectoryInputs, params: TrajectoryAnalysisParams
) -> dict[str, Any]:
    """The bias-corrected full-space estimates on the analysed features, as the ``corrected_estimates`` block.

    The features are the ones the latent space is fitted on (block-weighted
    when a weighting is set), with the full trajectory model and LS-mean rows,
    covariates included. The block is the estimator's own mapping after the
    trace setting, the metric and the groups in the contrast's order.
    """

    trace = params.corrected_estimates
    assert trace is not None
    try:
        estimate = estimate_corrected_difference(
            inputs.features.to_numpy(dtype=float),
            inputs.model_full,
            inputs.ls_means,
            inputs.design.contrast,
            strata=_corrected_estimate_strata(dataset, trace),
        )
    except ValueError as exc:
        raise TrajectoryAnalysisError(f"Corrected estimates: {exc}") from exc
    metric = (
        "standardized"
        if params.block_weighting is None
        else f"standardized, block-weighted ({params.block_weighting})"
    )
    return {"trace": trace, "metric": metric, "group_levels": inputs.group_levels, **estimate.to_dict()}


def _unweighted_features(
    X: pd.DataFrame,
    blocks: Mapping[str, pd.DataFrame],
    scalers: Mapping[str, BlockScaler],
    transforms: Mapping[str, str],
    order: list[str],
) -> pd.DataFrame:
    """The pooled-standardized joint features without the block weights (``X`` itself when unweighted)."""

    if all(scaler.weight == 1.0 for scaler in scalers.values()):
        return X
    unit = {name: replace(scaler, weight=1.0) for name, scaler in scalers.items()}
    return concatenate_blocks(transform_blocks(blocks, unit, transforms), order).reset_index(drop=True)


def _block_weighting_record(
    weighting: str, dataset: TrajectoryDataset, scalers: Mapping[str, BlockScaler]
) -> dict[str, Any]:
    """The ``block_weighting`` record block: the kind and every block's fitted weight and feature count."""

    return {
        "kind": weighting,
        "blocks": [
            {
                "name": block.name,
                "weight": float(scalers[block.name].weight),
                "n_features": int(block.values.shape[1]),
            }
            for block in dataset.blocks
        ],
    }


def _interaction_scan_outputs(
    inputs: _ScanInputs, params: TrajectoryAnalysisParams
) -> tuple[dict[str, Any], pd.DataFrame]:
    """The per-feature interaction scan on the standardized features: the record block and the table.

    The correction is applied only to a null that is drawn, as in RRPP; the
    scan's draws are RRPP's only on its serial path (one job). The per-stage
    differences are (LS row of the second group − LS row of the first) · β
    with β the full model's coefficients on ``X``, the rows that give the
    latent stage means. With ``params.interaction_scan_by_block`` the blocks
    of the joint feature names are the scan's block labels.
    """

    X = inputs.features
    model_full, model_reduced = inputs.model_full, inputs.model_reduced
    contrast, stage_levels = inputs.contrast, inputs.stage_levels
    blocks, features = _split_feature_names(X.columns)
    correction = params.residual_correction if params.permutations > 0 else None
    try:
        scan = interaction_feature_scan(
            X.to_numpy(dtype=float),
            model_full,
            model_reduced,
            permutations=params.permutations,
            seed=params.seed,
            residual_correction=correction,
            blocks=blocks if params.interaction_scan_by_block else None,
        )
    except ValueError as exc:
        raise TrajectoryAnalysisError(f"Interaction scan: {exc}") from exc
    block_names = list(dict.fromkeys(blocks))
    block_of = np.asarray(blocks, dtype=object)
    betas = np.asarray(estimate_betas(model_full, X.to_numpy(dtype=float)), dtype=float)
    rows = np.asarray(inputs.ls_means, dtype=float)
    differences = {
        f"difference[{stage}]": (rows[contrast[1][index]] - rows[contrast[0][index]]) @ betas
        for index, stage in enumerate(stage_levels)
    }
    columns: dict[str, Any] = {
        "block": blocks,
        "feature": features,
        "ss_interaction": scan.ss_interaction,
        "rss": scan.rss,
        "f": scan.f,
    }
    if scan.p_value_adjusted is not None:
        columns["p_value_adjusted"] = scan.p_value_adjusted
    columns["degenerate"] = scan.degenerate
    table = pd.DataFrame({**columns, **differences})

    per_block: dict[str, dict[str, Any]] = {
        name: {
            "n_features": int(np.count_nonzero(block_of == name)),
            "n_degenerate": int(np.count_nonzero(scan.degenerate[block_of == name])),
        }
        for name in block_names
    }
    record: dict[str, Any] = {
        "n_features": scan.n_features,
        "n_degenerate": scan.n_degenerate,
        "df_interaction": scan.df_interaction,
        "df_residual": scan.df_residual,
        "max_f": scan.max_f,
        "max_feature": features[scan.max_column],
        "max_block": blocks[scan.max_column],
    }
    if scan.blocks is not None:
        record["combination"] = scan.combination
        record["n_blocks_tested"] = scan.n_blocks_tested
        for entry in scan.blocks:
            per_block[entry.name]["max_f"] = entry.max_f
            per_block[entry.name]["max_feature"] = None if entry.max_column is None else features[entry.max_column]
    if scan.p_value_adjusted is not None:
        assert scan.null_max_column is not None
        hits = scan.hits(INTERACTION_SCAN_ALPHA)
        null_blocks = block_of[scan.null_max_column]
        for name in block_names:
            per_block[name]["hits"] = int(np.count_nonzero(block_of[hits] == name))
            per_block[name]["null_max_share"] = float(np.mean(null_blocks == name))
        for entry in scan.blocks or ():
            # The block's own global p-value, before the factor K.
            per_block[entry.name]["p_value"] = entry.p_value
        record["p_value_global"] = scan.p_value_global
        record["hit_alpha"] = INTERACTION_SCAN_ALPHA
        record["hits"] = [
            {
                "block": blocks[column],
                "feature": features[column],
                "f": float(scan.f[column]),
                "p_value_adjusted": float(scan.p_value_adjusted[column]),
            }
            for column in hits
        ]
    record["blocks"] = per_block
    record["permutations"] = params.permutations
    record["seed"] = params.seed
    record["residual_correction"] = correction
    if scan.p_value_adjusted is not None:
        record["draws_match_rrpp"] = params.n_jobs in (None, 1)
    return record, table


def _split_feature_names(columns: pd.Index) -> tuple[list[str], list[str]]:
    """Block and original feature name of each joint ``block__feature`` column."""

    split = [str(column).split("__", 1) for column in columns]
    return [parts[0] for parts in split], [parts[1] for parts in split]


def _covariate_adjusted_design(
    model_full: np.ndarray,
    model_reduced: np.ndarray,
    ls_means: np.ndarray,
    covariates: CovariateDesign | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Append the covariate columns to both models and the reference row to every LS-mean row.

    The covariate columns go last, so the group, stage and interaction
    positions (and therefore the contrast) are unchanged. Without covariates
    the matrices are returned as they are.
    """

    if covariates is None:
        return model_full, model_reduced, ls_means
    full = np.hstack([np.asarray(model_full, dtype=float), covariates.matrix])
    rank = int(np.linalg.matrix_rank(full))
    if rank < full.shape[1]:
        raise TrajectoryAnalysisError(
            f"The trajectory model with covariates {list(covariates.columns)} is not of full rank "
            f"(rank {rank} of {full.shape[1]} columns); a covariate is collinear with the group × stage "
            "design or with another covariate."
        )
    reduced = np.hstack([np.asarray(model_reduced, dtype=float), covariates.matrix])
    reference = np.tile(covariates.reference_row, (np.asarray(ls_means).shape[0], 1))
    return full, reduced, np.hstack([np.asarray(ls_means, dtype=float), reference])


def _residual_correction_record(model_reduced: Any, correction: str) -> dict[str, Any]:
    """What the residual correction applied: kind, n, reduced rank, and κ or the leverage range."""

    reduced = np.asarray(model_reduced, dtype=float)
    scale = residual_correction_scale(reduced, correction)
    record: dict[str, Any] = {
        "kind": correction,
        "n": int(reduced.shape[0]),
        "reduced_rank": int(np.linalg.matrix_rank(reduced)),
    }
    if correction == "df":
        record["kappa"] = float(scale[0])
    else:
        leverage = 1.0 - scale**-2.0
        record.update(
            leverage_min=float(leverage.min()),
            leverage_max=float(leverage.max()),
            scale_min=float(scale.min()),
            scale_max=float(scale.max()),
        )
    return record


def _latent_nuisance(
    working: pd.DataFrame,
    covariates: CovariateDesign | None,
    kind: str | None,
) -> NuisanceDesign | None:
    """The residualization design for latent adjustment, or ``None`` when it is off.

    The conditioning indicators are built on the recoded working frame, so their
    names use the ordinal codes (``stage[1]``) that map back through the
    declared orders. The full-sample design must have full column rank.
    """

    if kind is None or covariates is None:
        return None
    conditioning = build_conditioning_matrix(working, _GROUP, _STAGE, kind)
    nuisance = NuisanceDesign(
        conditioning.matrix, covariates.matrix, conditioning.column_names, covariates.column_names, kind
    )
    full = nuisance.matrix()
    rank = int(np.linalg.matrix_rank(full))
    if rank < full.shape[1]:
        raise TrajectoryAnalysisError(
            f"The latent-adjustment residualization design with covariates {list(covariates.columns)} under "
            f"{kind!r} conditioning is not of full rank (rank {rank} of {full.shape[1]} columns: intercept, "
            f"{', '.join(nuisance.column_names)}); a covariate is collinear with the conditioning design or "
            "with another covariate."
        )
    return nuisance


def _latent_adjustment_record(dataset: TrajectoryDataset, summary: LatentAdjustmentSummary) -> dict[str, Any]:
    return {
        "conditioning": summary.conditioning,
        "covariates": list(dataset.covariate_cols),
        "design_columns": list(summary.design_columns),
        "n_samples": summary.n_samples,
        "residual_df": summary.residual_df,
        "cv_min_training_df": summary.cv_min_training_df,
        "feature_scale": summary.feature_scale,
        "feature_r2": dict(summary.feature_r2),
    }


def _covariate_record(
    dataset: TrajectoryDataset,
    covariates: CovariateDesign,
    betas: np.ndarray,
    components: list[str],
) -> dict[str, Any]:
    q = len(covariates.column_names)
    coefficients = betas[betas.shape[0] - q :, :]
    return {
        "columns": list(covariates.columns),
        "kinds": dict(covariates.kinds),
        "levels": {name: list(levels) for name, levels in covariates.levels.items()},
        "reference_levels": dict(covariates.reference_levels),
        "design_columns": list(covariates.column_names),
        "reference_row": dict(zip(covariates.column_names, covariates.reference_row)),
        "lsmean_reference": "pooled_mean",
        "missing_policy": dataset.missing_covariates,
        "n_dropped": len(dataset.dropped_sample_ids),
        "dropped_sample_ids": list(dataset.dropped_sample_ids),
        "coefficients": {
            name: dict(zip(components, coefficients[index])) for index, name in enumerate(covariates.column_names)
        },
    }


def _methylation_units(transforms: Mapping[str, str]) -> str:
    return "mvalue" if "beta_to_mvalue" in transforms.values() else "not_applicable"


def _loadings_frame(model: Any, columns: pd.Index, components: list[str]) -> pd.DataFrame:
    rotations = np.asarray(model.x_rotations_, dtype=float)
    blocks, features = _split_feature_names(columns)
    frame = pd.DataFrame(rotations, columns=components)
    frame.insert(0, "feature", features)
    frame.insert(0, "block", blocks)
    return frame


def _stage_means_frame(
    ls_means: np.ndarray,
    betas: np.ndarray,
    group_levels: list[str],
    stage_levels: list[str],
    components: list[str],
) -> pd.DataFrame:
    means = np.asarray(ls_means, dtype=float) @ betas
    frame = pd.DataFrame(means, columns=components)
    frame.insert(0, "stage", [stage for _ in group_levels for stage in stage_levels])
    frame.insert(0, "group", [group for group in group_levels for _ in stage_levels])
    return frame


def _software_versions() -> dict[str, str]:
    import scipy
    import sklearn

    from motco import __version__

    return {
        "motco": __version__,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sklearn": sklearn.__version__,
        "pandas": pd.__version__,
        "python": platform.python_version(),
    }


def _json_safe(value: Any) -> Any:
    """Convert numpy scalars/arrays and tuples; non-finite floats become ``None``."""

    if isinstance(value, Mapping):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return _json_safe(value.tolist())
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        numeric = float(value)
        return numeric if np.isfinite(numeric) else None
    return value


__all__ = [
    "ANALYSIS_SCHEMA_VERSION",
    "MISSING_COVARIATE_POLICIES",
    "OmicsBlock",
    "SparsitySettings",
    "TrajectoryAnalysisError",
    "TrajectoryAnalysisParams",
    "TrajectoryAnalysisResult",
    "TrajectoryDataset",
    "analyze_trajectories",
    "write_analysis_outputs",
]
