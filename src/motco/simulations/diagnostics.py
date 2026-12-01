"""Realized trajectory-geometry decomposition for semi-synthetic studies."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Callable, Mapping

import numpy as np
import pandas as pd

from motco.simulations.preprocessing import (
    FittedOmicsPreprocessor,
    concatenate_blocks,
)
from motco.simulations.semisynthetic import OmicsLayer, SemiSyntheticTrajectoryDataset
from motco.stats.trajectory import estimate_difference, get_observed_vectors

DIAGNOSTIC_SCHEMA_VERSION = 1
_PATH_TOLERANCE = 1e-15

#: Checkpoint of the population means seen through the replicate's fitted linear map.
POPULATION_LATENT_CHECKPOINT = "population_latent"

#: A population group difference whose stage-varying part is at most this
#: fraction of the configuration's scale is constant across stages (the anchor,
#: a translation): its span-capture share is undefined and reported as null.
_CONSTANT_DIFFERENCE_TOLERANCE = 1e-9

#: Coordinate systems on the predictive subspace of a fitted PLS model (the row
#: space of its response loadings): the scores projected on an orthonormal basis
#: of that row space, the model's input coordinates on an orthonormal basis of
#: the same subspace in input space, and the fitted response indicators.
PREDICTIVE_COORDINATES: tuple[str, ...] = ("predictive", "predictive_orthonormal", "predictive_fitted")

#: Singular values of the response loadings at or below this fraction of the
#: largest are zero when the predictive subspace's rank is read.
PREDICTIVE_RANK_TOLERANCE = 1e-10

#: Group-stage means with more columns than this are measured on their
#: coordinates in an orthonormal basis of their own row space (at most
#: groups × stages dimensions), so that ``shape`` never aligns configurations
#: through a columns × columns matrix. At this many columns or fewer the means
#: are measured as given. The generator's widest block-joint checkpoint
#: without null feature copies has 658 columns, and the narrowest three-block
#: checkpoint with one copy 1,316.
ROW_SPACE_MIN_COLUMNS = 1000


def predictive_directions(model: Any, *, tolerance: float = PREDICTIVE_RANK_TOLERANCE) -> np.ndarray:
    """An orthonormal basis ``V`` (A × r) of the row space of a fitted PLS model's ``y_loadings_``.

    ``y_loadings_`` (``Q``) is K × A. Its rows span the directions of the
    A-dimensional score space along which the fitted responses ``T·Qᵀ`` move;
    ``r`` is its numerical rank (singular values above ``tolerance`` times the
    largest). For one-hot stage labels the centred response has rank K − 1, so
    ``r`` is ``min(A, K − 1)`` on a non-degenerate fit, and
    ``T·V·Vᵀ·Qᵀ = T·Qᵀ``: the part of a score row orthogonal to ``span(V)``
    does not move the fitted responses.
    """

    loadings = np.asarray(model.y_loadings_, dtype=float)
    _, singular_values, right = np.linalg.svd(loadings, full_matrices=False)
    if singular_values.size == 0 or not singular_values[0] > 0:
        return np.zeros((loadings.shape[1], 0))
    rank = int(np.sum(singular_values > tolerance * singular_values[0]))
    return right[:rank].T.copy()


@dataclass(frozen=True)
class GeometryDiagnostic:
    """JSON-safe scalar geometry for one checkpoint and scope."""

    path_lengths: dict[str, float]
    delta: float
    angle: float | None
    shape: float | None
    availability: dict[str, bool]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, eq=False)
class LinearLatentMap:
    """The fitted linear map behind one latent space, from standardized joint rows.

    ``center`` and ``scale`` take standardized joint rows ``x`` to the space's
    input coordinates ``(x − center) / scale``; ``basis`` has orthonormal
    columns spanning, in those coordinates, the directions the space keeps;
    ``transform`` maps standardized joint rows to the latent coordinates the
    statistics are measured in. Ephemeral, like the PLS artifacts: never
    serialized.
    """

    method: str
    center: np.ndarray
    scale: np.ndarray
    basis: np.ndarray
    transform: Callable[[np.ndarray], np.ndarray] = field(repr=False)

    @classmethod
    def from_pls(cls, model: Any) -> "LinearLatentMap":
        """The map of a fitted PLS model: its input scaling, ``qr(x_rotations_)`` and ``model.transform``."""

        basis, _ = np.linalg.qr(np.asarray(model.x_rotations_, dtype=float))
        return cls(
            method="pls",
            center=np.asarray(model._x_mean),
            scale=np.asarray(model._x_std),
            basis=basis,
            transform=model.transform,
        )

    @classmethod
    def from_pls_orthonormal(cls, model: Any) -> "LinearLatentMap":
        """The map of a fitted PLS model in orthonormal span coordinates.

        Same input scaling and basis as :meth:`from_pls`, but ``transform`` is
        ``inputs(rows)·basis`` instead of the model's (sheared) scores, so the
        latent coordinates keep the lengths and angles of the input space
        within the span.
        """

        scores = cls.from_pls(model)
        center, scale, basis = scores.center, scores.scale, scores.basis
        return cls(
            method="pls",
            center=center,
            scale=scale,
            basis=basis,
            transform=lambda rows: ((np.asarray(rows, dtype=float) - center) / scale) @ basis,
        )

    @classmethod
    def from_pls_predictive(
        cls, model: Any, coordinates: str, directions: np.ndarray | None = None
    ) -> "LinearLatentMap":
        """The map of a fitted PLS model on its predictive subspace, in one of :data:`PREDICTIVE_COORDINATES`.

        With ``R = x_rotations_``, ``Q = y_loadings_`` and ``V`` the model's
        :func:`predictive_directions` (or ``directions``), the subspace is
        ``span(R·V)`` in the model's input coordinates and ``basis`` is
        ``qr(R·V)``, the same for the three coordinate systems, so their
        span-capture shares are equal. ``transform`` measures in the named
        system: ``"predictive"`` is the scores times ``V``,
        ``"predictive_orthonormal"`` the inputs times ``basis``, and
        ``"predictive_fitted"`` the scores times ``Qᵀ`` (the fitted responses in
        the model's centred and scaled response units).
        """

        if coordinates not in PREDICTIVE_COORDINATES:
            raise ValueError(
                f"Unknown predictive coordinates {coordinates!r}; allowed: {list(PREDICTIVE_COORDINATES)}."
            )
        V = predictive_directions(model) if directions is None else np.asarray(directions, dtype=float)
        basis, _ = np.linalg.qr(np.asarray(model.x_rotations_, dtype=float) @ V)
        center = np.asarray(model._x_mean)
        scale = np.asarray(model._x_std)
        if coordinates == "predictive_orthonormal":
            right = basis

            def transform(rows: np.ndarray) -> np.ndarray:
                return ((np.asarray(rows, dtype=float) - center) / scale) @ right

        else:
            right = V if coordinates == "predictive" else np.asarray(model.y_loadings_, dtype=float).T

            def transform(rows: np.ndarray) -> np.ndarray:
                return np.asarray(model.transform(np.asarray(rows, dtype=float)), dtype=float) @ right

        return cls(method="pls", center=center, scale=scale, basis=basis, transform=transform)

    def inputs(self, rows: np.ndarray) -> np.ndarray:
        """Standardized joint rows in the map's input coordinates."""

        return (np.asarray(rows, dtype=float) - self.center) / self.scale


@dataclass(frozen=True)
class SpanCapture:
    """Shares of the population trajectories inside a fitted linear space's span.

    Measured in the fitted map's input coordinates with an orthonormal basis
    of the directions it keeps. ``group_difference`` is the share of
    ``Σ_s ‖d_s‖²`` in the span, ``d_s`` the population B − A difference at
    stage ``s`` minus its mean over stages (``None`` when the difference is the
    same at every stage); ``pooled_stage`` the share of the centred average
    stage means. ``random_share`` = ``rank / n_features`` is the expected share
    of a random direction.
    """

    group_difference: float | None
    pooled_stage: float | None
    rank: int
    n_features: int
    random_share: float

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class RealizedGeometryDiagnostics:
    """Nested checkpoint decomposition with construction attribution.

    ``span_capture`` is present only when it was requested for an evaluation
    in a linear space; without it the record is unchanged.
    """

    schema_version: int
    requested: dict[str, Any]
    checkpoints: dict[str, dict[str, GeometryDiagnostic]]
    span_capture: SpanCapture | None = None

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "schema_version": self.schema_version,
            "requested": self.requested,
            "checkpoints": {
                checkpoint: {scope: diagnostic.to_dict() for scope, diagnostic in scopes.items()}
                for checkpoint, scopes in self.checkpoints.items()
            },
        }
        if self.span_capture is not None:
            payload["span_capture"] = self.span_capture.to_dict()
        return payload


def calculate_realized_geometry(
    dataset: SemiSyntheticTrajectoryDataset,
    *,
    preprocessor: FittedOmicsPreprocessor,
    observed_blocks: Mapping[OmicsLayer, pd.DataFrame],
    latent_matrix: pd.DataFrame | None = None,
    group_col: str = "group",
    stage_col: str = "stage",
    latent_checkpoint: str = "pls_latent",
    orientation_estimator: str = "pc1",
    latent_model: Any | None = None,
    latent_map: LinearLatentMap | None = None,
) -> RealizedGeometryDiagnostics:
    """Calculate all applicable geometry checkpoints for one replicate.

    Only the layers the preprocessor was fitted on are measured: per-block
    scopes cover those layers, and every joint scope concatenates them alone.
    ``latent_matrix``, when given, is measured under the checkpoint named
    ``latent_checkpoint``. Every checkpoint ``angle`` uses
    ``orientation_estimator``, so the checkpoints measure the tested estimand.

    ``latent_map`` is the replicate's fitted :class:`LinearLatentMap`, passed
    only when span capture is requested (``latent_model``, a fitted PLS model,
    is shorthand for its :meth:`LinearLatentMap.from_pls`). With population
    trajectories it adds the ``population_latent`` checkpoint (the population
    means through the fitted preprocessor and the map's ``transform``) and the
    :class:`SpanCapture` shares. Nothing is refitted.
    """

    def measure(means: pd.DataFrame | np.ndarray) -> GeometryDiagnostic:
        return geometry_from_means(means, group_levels, stage_levels, orientation_estimator=orientation_estimator)

    if latent_model is not None:
        if latent_map is not None:
            raise ValueError("Pass latent_map or latent_model, not both.")
        latent_map = LinearLatentMap.from_pls(latent_model)
    layers = preprocessor.layers

    group_levels = sorted(pd.unique(dataset.metadata[group_col].astype(str)).tolist())
    stage_levels = sorted(pd.unique(dataset.metadata[stage_col].astype(str)).tolist())
    checkpoints: dict[str, dict[str, GeometryDiagnostic]] = {}

    population = dataset.population_trajectories
    if population is not None:
        checkpoints["population_native"] = {
            layer: measure(population.layers[layer])
            for layer in layers
        }
        standardized_population = preprocessor.transform_population(population)
        checkpoints["population_standardized"] = {
            layer: measure(standardized_population[layer])
            for layer in layers
        }
        checkpoints["population_standardized"]["joint"] = measure(concatenate_blocks(standardized_population))

    observed_scopes: dict[str, GeometryDiagnostic] = {}
    for layer in layers:
        means = get_observed_vectors(
            dataset.metadata,
            observed_blocks[layer],
            group_col=group_col,
            level_col=stage_col,
        )
        observed_scopes[layer] = measure(means)
    observed_joint = concatenate_blocks({layer: observed_blocks[layer] for layer in layers})
    joint_means = get_observed_vectors(
        dataset.metadata,
        observed_joint,
        group_col=group_col,
        level_col=stage_col,
    )
    observed_scopes["joint"] = measure(joint_means)
    checkpoints["observed_standardized"] = observed_scopes

    if latent_matrix is not None:
        latent_means = get_observed_vectors(
            dataset.metadata,
            latent_matrix,
            group_col=group_col,
            level_col=stage_col,
        )
        checkpoints[latent_checkpoint] = {"joint": measure(latent_means)}

    span_capture: SpanCapture | None = None
    if latent_map is not None and population is not None:
        population_joint = concatenate_blocks(preprocessor.transform_population(population))
        ordered = np.vstack(
            [
                np.asarray(population_joint.loc[(group, stage)], dtype=float)
                for group in group_levels
                for stage in stage_levels
            ]
        )
        scores = np.asarray(latent_map.transform(ordered), dtype=float)
        checkpoints[POPULATION_LATENT_CHECKPOINT] = {"joint": measure(scores)}
        span_capture = measure_span_capture(latent_map, ordered, n_groups=len(group_levels))

    requested = {
        "trajectory_mode": dataset.truth.get("trajectory_mode"),
        "group_effect_size": dataset.truth.get("group_effect_size"),
        "transform": dataset.truth.get("transform", {}),
    }
    return RealizedGeometryDiagnostics(
        schema_version=DIAGNOSTIC_SCHEMA_VERSION,
        requested=requested,
        checkpoints=checkpoints,
        span_capture=span_capture,
    )


def measure_span_capture(latent_map: Any, means: np.ndarray, *, n_groups: int = 2) -> SpanCapture:
    """Shares of population group-stage means inside a fitted linear space's span.

    ``latent_map`` is a :class:`LinearLatentMap` or a fitted PLS model (read
    through :meth:`LinearLatentMap.from_pls`). ``means`` holds the group-stage
    means in the map's feature order, group major and stage minor (the first
    two groups are compared, B − A). They are mapped to the input coordinates,
    ``(x − center) / scale``, and measured against the map's orthonormal
    basis; for PLS that is ``(x − x_mean) / x_std`` and ``qr(x_rotations_)``.
    For a single direction ``d`` the share equals the square of the plasmode
    ``latent_capture.py`` norm share ``‖Qᵀd‖ / ‖d‖``.
    """

    if not isinstance(latent_map, LinearLatentMap):
        latent_map = LinearLatentMap.from_pls(latent_map)
    basis = latent_map.basis
    inputs = latent_map.inputs(means)
    n_features = int(basis.shape[0])
    rank = int(basis.shape[1])
    n_stages = inputs.shape[0] // n_groups
    group_a = inputs[:n_stages]
    group_b = inputs[n_stages : 2 * n_stages]
    difference = group_b - group_a
    varying = difference - difference.mean(axis=0)
    pooled = (group_a + group_b) / 2.0
    pooled = pooled - pooled.mean(axis=0)
    scale = max(float(np.linalg.norm(difference)), float(np.linalg.norm(pooled)), np.finfo(float).tiny)
    constant = float(np.linalg.norm(varying)) <= _CONSTANT_DIFFERENCE_TOLERANCE * scale
    return SpanCapture(
        group_difference=None if constant else span_share(varying, basis),
        pooled_stage=span_share(pooled, basis) if float(np.linalg.norm(pooled)) > 0 else None,
        rank=rank,
        n_features=n_features,
        random_share=rank / n_features,
    )


def span_share(vectors: np.ndarray, basis: np.ndarray) -> float:
    """Share of ``Σ ‖v‖²`` over the rows of ``vectors`` inside ``span(basis)``.

    ``basis`` has orthonormal columns. The result is clipped to ``[0, 1]``
    against rounding.
    """

    rows = np.atleast_2d(np.asarray(vectors, dtype=float))
    total = float(np.sum(rows**2))
    inside = float(np.sum((rows @ basis) ** 2))
    return float(min(max(inside / total, 0.0), 1.0))


def geometry_from_means(
    means: pd.DataFrame | np.ndarray,
    group_levels: list[str],
    stage_levels: list[str],
    *,
    orientation_estimator: str = "pc1",
) -> GeometryDiagnostic:
    """Measure production trajectory estimands from ordered group-stage means.

    ``angle`` is unavailable when a group's path has zero length, or when the
    selected orientation estimator leaves it undefined (a zero net
    displacement under ``"net_displacement"``).

    Means with more than :data:`ROW_SPACE_MIN_COLUMNS` columns are replaced by
    their coordinates in an orthonormal basis of their row space (``Rᵀ`` of
    the reduced QR of the transposed means), at most groups × stages columns,
    before anything is measured. The map is an isometry on the span of the
    means, so every distance, displacement direction, principal axis and
    Procrustes residual the statistics use is the full-column one: path
    lengths, ``delta``, ``angle`` and ``shape`` agree with the full-column
    values to rounding, and no columns × columns matrix is formed. At
    :data:`ROW_SPACE_MIN_COLUMNS` columns or fewer the means are measured as
    given, byte-identical to the computation before the threshold existed.
    """

    if isinstance(means, pd.DataFrame) and isinstance(means.index, pd.MultiIndex):
        ordered = np.vstack(
            [np.asarray(means.loc[(group, stage)], dtype=float) for group in group_levels for stage in stage_levels]
        )
    else:
        ordered = np.asarray(means, dtype=float)
    n_groups = len(group_levels)
    n_stages = len(stage_levels)
    expected_rows = n_groups * n_stages
    if ordered.shape[0] != expected_rows:
        raise ValueError(f"Expected {expected_rows} group-stage means, got {ordered.shape[0]}.")
    if ordered.shape[1] > ROW_SPACE_MIN_COLUMNS:
        ordered = row_space_coordinates(ordered)

    contrast = [list(range(group * n_stages, (group + 1) * n_stages)) for group in range(n_groups)]
    identity = np.eye(expected_rows)
    deltas, angles, shapes = estimate_difference(
        ordered, identity, identity, contrast, orientation_estimator=orientation_estimator
    )
    path_lengths = {
        group: _path_length(ordered[index * n_stages : (index + 1) * n_stages])
        for index, group in enumerate(group_levels)
    }
    angle_available = all(length > _PATH_TOLERANCE for length in path_lengths.values()) and bool(
        np.isfinite(angles[0, 1])
    )
    shape_available = n_stages >= 3
    return GeometryDiagnostic(
        path_lengths=path_lengths,
        delta=float(deltas[0, 1]),
        angle=float(angles[0, 1]) if angle_available else None,
        shape=float(shapes[0, 1]) if shape_available else None,
        availability={"delta": True, "angle": angle_available, "shape": shape_available},
    )


def row_space_coordinates(rows: np.ndarray) -> np.ndarray:
    """Coordinates of ``rows`` (m × p) in an orthonormal basis of a space holding their row space.

    The reduced QR of ``rowsᵀ`` gives ``rowsᵀ = Q·R`` with ``Q`` (p × m)
    orthonormal, so ``rows = Rᵀ·Qᵀ`` and ``Rᵀ`` (m × m) holds every row's
    coordinates: distances, inner products and orthogonal alignments among the
    rows are those of the full columns. Only the p × m input is decomposed.

    Rows equal in the input keep equal coordinates (the QR alone would leave
    them apart by rounding), so a zero stage step, a zero net displacement or a
    constant trajectory stays exactly zero and meets the statistics'
    degeneracy tolerances as it does on the full columns.
    """

    matrix = np.asarray(rows, dtype=float)
    _, upper = np.linalg.qr(matrix.T, mode="reduced")
    coordinates = np.ascontiguousarray(upper.T)
    for later in range(1, matrix.shape[0]):
        for earlier in range(later):
            if np.array_equal(matrix[later], matrix[earlier]):
                coordinates[later] = coordinates[earlier]
                break
    return coordinates


def flatten_geometry_diagnostics(diagnostics: Mapping[str, Any]) -> dict[str, float | int | str | None]:
    """Flatten scalar diagnostics for tabular Phase 2 summaries."""

    flattened: dict[str, float | int | str | None] = {
        "diagnostic_schema_version": diagnostics.get("schema_version"),
    }
    requested = diagnostics.get("requested", {})
    flattened["trajectory_mode"] = requested.get("trajectory_mode")
    flattened["group_effect_size"] = requested.get("group_effect_size")
    for checkpoint, scopes in diagnostics.get("checkpoints", {}).items():
        for scope, values in scopes.items():
            prefix = f"{checkpoint}.{scope}"
            for group, length in values.get("path_lengths", {}).items():
                flattened[f"{prefix}.path_length.{group}"] = length
            for statistic in ("delta", "angle", "shape"):
                flattened[f"{prefix}.{statistic}"] = values.get(statistic)
    return flattened


def _path_length(trajectory: np.ndarray) -> float:
    if trajectory.shape[0] < 2:
        return 0.0
    return float(np.linalg.norm(np.diff(trajectory, axis=0), axis=1).sum())
