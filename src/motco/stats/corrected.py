"""Bias-corrected trajectory estimates in the full feature space.

The trajectory statistics of two groups (path length, the angle between the net
displacements, shape) are functions of the Gram matrix of their LS-mean vectors
``M̂ = L·B̂``. In a space of many features that matrix carries the noise of
every dimension, and the statistics read it as geometry. With independent rows
and ``W = L·X⁺`` (so that ``M̂ = W·Y``),

    E[M̂·M̂ᵀ] = M·Mᵀ + Σ_s tr(Σ_s)·W_s·W_sᵀ

over the strata ``s`` of the rows that share a covariance ``Σ_s``, and the full
model's residuals estimate the traces without bias: they solve

    E[RSS_s] = Σ_t (Σ_{i∈s, j∈t} P_ij²)·tr(Σ_t),

with ``P`` the residual-maker. With one stratum this is ``RSS / (n − q)`` and
the excess is ``tr(Σ)·L·(XᵀX)⁻¹·Lᵀ``. :func:`ls_mean_gram` returns the Gram
matrix and that excess, :func:`gram_statistics` reads the statistics from a
Gram matrix, and :func:`estimate_corrected_difference` returns the uncorrected
and the corrected statistics, the corrected ones with an interval or a
statement that they are not resolved.

**Standard errors** come from a delete-one jackknife within the group × stage
cells. Deleting sample ``i`` (residual row ``ê_i``, leverage ``h_i``, column
``w_i`` of ``W``) has a closed form for any full-rank model,

    M̂₍₋ᵢ₎ = M̂ − w_i·ê_iᵀ / (1 − h_i),
    P₍₋ᵢ₎[j, k] = P_jk − P_ji·P_ik / P_ii,
    W₍₋ᵢ₎[:, j] = w_j − w_i·P_ij / P_ii,

so every delete-one corrected Gram follows from ``M̂·Êᵀ``, the ``n × n``
residual Gram and the residual-maker: one pass over the features, then
``O(n²)`` memory and at most ``O(n³)`` arithmetic, whatever the feature count
(18 MB at 1,500 samples; a cohort of 20,000 would need 3.2 GB). Nothing is
drawn, so the estimates need no seed.

**Resolution.** The root of an unbiased squared length is not unbiased, and
where the squared length is not above its noise the root measures the noise. A
corrected squared length is *resolved* when it is at least ``resolution_floor``
times its jackknife standard error. ``angle`` needs both groups' squared net
displacements resolved; the path lengths, their difference, ``delta`` and
``shape`` need every squared stage step of both groups. An unresolved statistic
has no corrected value and no interval.

**Intervals.** The path lengths, their signed difference and ``shape`` take the
estimate ± z·SE. The ``angle`` takes a split interval on its cosine: the part
of the cosine's error that the correction itself accounts for is read as a
chi-square on the noise's effective degrees of freedom (:func:`angle_interval`,
:func:`noise_effective_df`), the rest of the jackknife variance as normal.

The estimates measure and do not test: no permutation is drawn and no p-value
is returned. A permutation null carries the same noise excess as the observed
statistic, so the correction is about what is measured, not about what is
rejected.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Hashable, Sequence, Union

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

#: Default confidence level of the intervals.
DEFAULT_LEVEL = 0.95

#: Default multiple of its jackknife standard error that a corrected squared length must reach to be resolved.
DEFAULT_RESOLUTION_FLOOR = 2.0

#: Smallest group × stage cell the delete-one jackknife accepts.
MIN_CELL_SIZE = 3

# Residual degrees of freedom at or below which a stratum's trace cannot be estimated.
_RESIDUAL_DF_TOLERANCE = 1e-8

# Value of 1 − leverage at or below which a row cannot be deleted.
_LEVERAGE_TOLERANCE = 1e-10

# Largest gap between a model row and an LS-mean row, on the columns that differ between the LS-mean rows,
# for the row to belong to that LS mean's cell.
_CELL_MATCH_TOLERANCE = 1e-9

# Condition number above which a trace system is treated as singular.
_SINGULAR_CONDITION = 1e12

# A trace at or below this fraction of the mean squared row norm is read as no noise.
_NO_NOISE_FRACTION = 1e-12

Matrix = Union[pd.DataFrame, np.ndarray]


# ── Result types ─────────────────────────────────────────────────────────────


@dataclass(frozen=True, eq=False)
class LSMeanGram:
    """The Gram matrix of the LS-mean vectors and the estimate of its expected noise excess.

    ``traces`` holds one covariance trace per stratum, in the sorted order of
    ``strata`` (``None`` when the rows share one trace), and ``stratum_sizes``
    the rows behind each.
    """

    gram: np.ndarray
    noise: np.ndarray
    traces: tuple[float, ...]
    strata: tuple[str, ...] | None
    stratum_sizes: tuple[int, ...]

    @property
    def corrected(self) -> np.ndarray:
        """The Gram matrix minus its noise excess. It need not be positive semi-definite."""

        return self.gram - self.noise


@dataclass(frozen=True)
class GramStatistics:
    """Trajectory statistics of two groups read from a Gram matrix of their LS-mean vectors.

    ``squared_steps`` and ``squared_net`` are as the matrix gives them, so a
    corrected matrix can make them negative. ``zeroed_steps`` counts the
    squared steps below zero, each read as zero in its group's path length.
    ``cosine`` is unclipped and ``None``, with ``angle``, when a squared net
    displacement is not positive; ``cosine_clipped`` says that it lay beyond
    ±1. ``shape`` is ``None`` when a configuration has no positive energy, and
    ``shape_projected`` says that a configuration had a negative eigenvalue.
    """

    path_lengths: tuple[float, float]
    signed_difference: float
    delta: float
    squared_steps: tuple[tuple[float, ...], tuple[float, ...]]
    squared_net: tuple[float, float]
    cosine: float | None
    angle: float | None
    shape: float | None
    zeroed_steps: int
    cosine_clipped: bool
    shape_projected: bool


@dataclass(frozen=True)
class SquaredLength:
    """A corrected squared length with its jackknife standard error.

    ``ratio`` is the value over its standard error (``None`` for a standard
    error of zero), and ``resolved`` says that the value is positive and at
    least the resolution floor times its standard error.
    """

    corrected: float
    standard_error: float
    ratio: float | None
    resolved: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "corrected": _json_float(self.corrected),
            "standard_error": _json_float(self.standard_error),
            "ratio": _json_float(self.ratio),
            "resolved": self.resolved,
        }


@dataclass(frozen=True)
class CorrectedStatistic:
    """One statistic: its uncorrected value, and the corrected one with its interval when it is resolved.

    An unresolved statistic has ``corrected``, ``standard_error`` and
    ``interval`` at ``None`` and gives the ``reason``.
    """

    uncorrected: float | None
    corrected: float | None
    resolved: bool
    reason: str | None
    standard_error: float | None
    interval: tuple[float, float] | None

    def to_dict(self) -> dict[str, Any]:
        return {
            "uncorrected": _json_float(self.uncorrected),
            "corrected": _json_float(self.corrected),
            "resolved": self.resolved,
            "reason": self.reason,
            "standard_error": _json_float(self.standard_error),
            "interval": None if self.interval is None else [_json_float(bound) for bound in self.interval],
        }


@dataclass(frozen=True)
class GroupLengths:
    """One group's lengths: its path length, squared net displacement and squared stage steps.

    ``net_noise`` is the noise excess the correction removed from the squared
    net displacement.
    """

    path_length: CorrectedStatistic
    squared_net: SquaredLength
    net_noise: float
    squared_steps: tuple[SquaredLength, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "path_length": self.path_length.to_dict(),
            "squared_net_displacement": {**self.squared_net.to_dict(), "noise": _json_float(self.net_noise)},
            "squared_steps": [step.to_dict() for step in self.squared_steps],
        }


@dataclass(frozen=True)
class CorrectedDifference:
    """The uncorrected and the bias-corrected trajectory statistics of two groups.

    ``groups`` follows the contrast's order. ``signed_difference`` is the first
    group's path length minus the second's and ``delta`` its absolute value.
    The ``angle``'s interval is built on its cosine: ``cosine_uncorrected`` and
    ``cosine_corrected`` (unclipped) with ``cosine_standard_error`` are given
    beside it, the last two ``None`` while the angle is unresolved, and its own
    ``standard_error`` is ``None``. ``zeroed_steps``, ``cosine_clipped`` and
    ``shape_projected`` describe the corrected matrix as read
    (:class:`GramStatistics`), whatever is resolved. No field holds a p-value.
    """

    n_samples: int
    n_features: int
    level: float
    resolution_floor: float
    strata: tuple[str, ...] | None
    traces: tuple[float, ...]
    stratum_sizes: tuple[int, ...]
    noise_effective_df: float
    groups: tuple[GroupLengths, GroupLengths]
    signed_difference: CorrectedStatistic
    delta: CorrectedStatistic
    angle: CorrectedStatistic
    shape: CorrectedStatistic
    cosine_uncorrected: float | None
    cosine_corrected: float | None
    cosine_standard_error: float | None
    zeroed_steps: int
    cosine_clipped: bool
    shape_projected: bool

    def to_dict(self) -> dict[str, Any]:
        """A plain mapping of JSON-safe values; unresolved and undefined values are ``None``."""

        labels: Sequence[str | None] = [None] if self.strata is None else self.strata
        return {
            "n_samples": self.n_samples,
            "n_features": self.n_features,
            "level": self.level,
            "resolution_floor": self.resolution_floor,
            "traces": [
                {"stratum": label, "n_samples": size, "trace": _json_float(trace)}
                for label, size, trace in zip(labels, self.stratum_sizes, self.traces)
            ],
            "noise_effective_df": _json_float(self.noise_effective_df),
            "groups": [group.to_dict() for group in self.groups],
            "signed_difference": self.signed_difference.to_dict(),
            "delta": self.delta.to_dict(),
            "angle": {
                **self.angle.to_dict(),
                "cosine": {
                    "uncorrected": _json_float(self.cosine_uncorrected),
                    "corrected": _json_float(self.cosine_corrected),
                    "standard_error": _json_float(self.cosine_standard_error),
                },
            },
            "shape": self.shape.to_dict(),
            "zeroed_steps": self.zeroed_steps,
            "cosine_clipped": self.cosine_clipped,
            "shape_projected": self.shape_projected,
        }


# ── The Gram matrix and its noise excess ─────────────────────────────────────


@dataclass(frozen=True, eq=False)
class _Fit:
    """The full model's fit and the pieces the Gram, its excess and the jackknife are built from."""

    outcome: np.ndarray
    model: np.ndarray
    rows: np.ndarray
    residuals: np.ndarray
    row_ss: np.ndarray
    weights: np.ndarray
    means: np.ndarray
    residual_maker: np.ndarray
    labels: tuple[str, ...] | None
    members: tuple[np.ndarray, ...]
    system: np.ndarray
    stratum_ss: np.ndarray
    traces: np.ndarray
    gram: np.ndarray
    noise: np.ndarray


def _matrix(name: str, value: Any) -> np.ndarray:
    array = np.asarray(value, dtype=float)
    if array.ndim != 2:
        raise ValueError(f"{name} must be two-dimensional; got {array.ndim} dimension(s).")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} contains NaN or Inf values.")
    return array


def _row_labels(
    name: str, labels: Sequence[Hashable] | np.ndarray, n: int
) -> tuple[tuple[str, ...], tuple[np.ndarray, ...]]:
    """The sorted distinct labels and the rows of each."""

    names = np.asarray([str(label) for label in labels])
    if names.shape[0] != n:
        raise ValueError(f"{name} has {names.shape[0]} labels for {n} rows.")
    levels = tuple(sorted(set(names.tolist())))
    return levels, tuple(np.flatnonzero(names == level) for level in levels)


def _fit(Y: Matrix, model_matrix: Matrix, LS_means: Matrix, strata: Sequence[Hashable] | np.ndarray | None) -> _Fit:
    y = _matrix("Y", Y)
    x = _matrix("model_matrix", model_matrix)
    rows = _matrix("LS_means", LS_means)
    n, q = x.shape
    if y.shape[0] != n:
        raise ValueError(f"Y has {y.shape[0]} rows but model_matrix has {n} rows; the number of rows must match.")
    if rows.shape[1] != q:
        raise ValueError(
            f"LS_means has {rows.shape[1]} columns but model_matrix has {q} columns; the number of columns must match."
        )
    rank = int(np.linalg.matrix_rank(x))
    if rank < q:
        raise ValueError(f"model_matrix has rank {rank} for {q} columns; the model must have full column rank.")
    labels: tuple[str, ...] | None
    if strata is None:
        labels = None
        members: tuple[np.ndarray, ...] = (np.arange(n),)
    else:
        labels, members = _row_labels("strata", strata, n)

    basis, _ = np.linalg.qr(x)
    residual_maker = np.eye(n) - basis @ basis.T
    residual_df = np.diag(residual_maker)
    for index, rows_of in enumerate(members):
        if float(residual_df[rows_of].sum()) <= _RESIDUAL_DF_TOLERANCE:
            named = "The model" if labels is None else f"Stratum {labels[index]!r}"
            raise ValueError(
                f"{named} leaves no residual degrees of freedom, so its noise trace cannot be estimated."
            )
    squared = residual_maker**2
    system = np.array([[squared[np.ix_(a, b)].sum() for b in members] for a in members])
    if np.linalg.cond(system) > _SINGULAR_CONDITION:
        raise ValueError(
            "The trace system is singular: the strata's residual sums of squares do not determine one trace each."
        )

    residuals = y - basis @ (basis.T @ y)
    row_ss = np.einsum("ij,ij->i", residuals, residuals)
    weights = rows @ np.linalg.pinv(x)  # LS means × n: the LS means are weights @ Y
    means = weights @ y
    stratum_ss = np.array([row_ss[a].sum() for a in members])
    traces = np.linalg.solve(system, stratum_ss)
    noise = np.zeros((rows.shape[0], rows.shape[0]))
    for trace, a in zip(traces, members):
        noise += float(trace) * (weights[:, a] @ weights[:, a].T)
    return _Fit(
        outcome=y,
        model=x,
        rows=rows,
        residuals=residuals,
        row_ss=row_ss,
        weights=weights,
        means=means,
        residual_maker=residual_maker,
        labels=labels,
        members=members,
        system=system,
        stratum_ss=stratum_ss,
        traces=traces,
        gram=means @ means.T,
        noise=noise,
    )


def ls_mean_gram(
    Y: Matrix,
    model_matrix: Matrix,
    LS_means: Matrix,
    *,
    strata: Sequence[Hashable] | np.ndarray | None = None,
) -> LSMeanGram:
    """The Gram matrix ``M̂·M̂ᵀ`` of the LS-mean vectors ``M̂ = L·B̂`` and its expected excess over ``M·Mᵀ``.

    Parameters
    ----------
    Y: Union[pd.DataFrame, np.ndarray]
        Outcome matrix, ``n × p``.
    model_matrix: Union[pd.DataFrame, np.ndarray]
        Model matrix of the full model, with intercept and of full column rank.
    LS_means: Union[pd.DataFrame, np.ndarray]
        LS-mean rows, one per cell, in the model's columns.
    strata: Optional[Sequence[Hashable]]
        One label per row. Every stratum gets its own covariance trace, returned in sorted label
        order; ``None`` gives every row one trace, ``RSS / (n − q)``.

    Returns
    -------
    LSMeanGram

    Raises
    ------
    ValueError
        Before any estimate, for non-finite or non-matrix inputs, rows or columns that disagree, a
        rank-deficient model, a wrong number of labels, a stratum the model fits exactly, or a
        singular trace system.
    """

    fit = _fit(Y, model_matrix, LS_means, strata)
    return _ls_mean_gram(fit)


def _ls_mean_gram(fit: _Fit) -> LSMeanGram:
    return LSMeanGram(
        gram=fit.gram,
        noise=fit.noise,
        traces=tuple(float(trace) for trace in fit.traces),
        strata=fit.labels,
        stratum_sizes=tuple(int(rows.size) for rows in fit.members),
    )


# ── Statistics from a Gram matrix ────────────────────────────────────────────


def _contrast_groups(contrast: Sequence[Sequence[int]], size: int) -> tuple[list[int], list[int]]:
    if len(contrast) != 2:
        raise ValueError(f"The corrected estimates compare exactly two groups; the contrast lists {len(contrast)}.")
    groups = [[int(index) for index in group] for group in contrast]
    for position, group in enumerate(groups):
        for index in group:
            if not 0 <= index < size:
                raise ValueError(
                    f"contrast[{position}] contains index {index}, but there are only {size} LS-mean rows."
                )
    if len(groups[0]) != len(groups[1]) or len(groups[0]) < 2:
        raise ValueError(
            "Each group of the contrast must list the same number of stages, at least two; "
            f"got {len(groups[0])} and {len(groups[1])}."
        )
    return groups[0], groups[1]


def _squared_distance(gram: np.ndarray, a: int, b: int) -> float:
    return float(gram[a, a] + gram[b, b] - 2.0 * gram[a, b])


def _shape_from_gram(gram: np.ndarray, groups: Sequence[Sequence[int]]) -> tuple[float | None, bool]:
    """Procrustes distance of the two centred unit-size configurations, from their own Gram matrices."""

    projected = False
    parts = []
    for rows in groups:
        k = len(rows)
        centering = np.eye(k) - 1.0 / k
        block = centering @ gram[np.ix_(rows, rows)] @ centering
        values, vectors = np.linalg.eigh((block + block.T) / 2.0)
        if values.min() < -1e-9 * max(float(np.abs(values).max()), 1e-300):
            projected = True
        values = np.clip(values, 0.0, None)
        total = float(values.sum())
        if total <= 0.0:
            return None, projected
        # A factor F with F·Fᵀ the unit-trace configuration Gram: the configuration up to an isometry.
        parts.append(vectors * np.sqrt(values / total))
    factor_a, factor_b = parts
    # The alignment's gain is the nuclear norm of the stage-paired cross product, whose singular values are
    # those of F_bᵀ·F_a (taken directly: a root of the eigenvalues would turn a zero's rounding into 1e-9).
    overlap = float(np.linalg.svd(factor_b.T @ factor_a, compute_uv=False).sum())
    return math.sqrt(max(0.0, 2.0 - 2.0 * overlap)), projected


def _gram_statistics(gram: np.ndarray, groups: tuple[list[int], list[int]]) -> GramStatistics:
    size = gram.shape[0]
    centering = np.eye(size) - 1.0 / size
    g = centering @ gram @ centering
    lengths: list[float] = []
    steps: list[tuple[float, ...]] = []
    zeroed = 0
    for rows in groups:
        total = 0.0
        own: list[float] = []
        for a, b in zip(rows[:-1], rows[1:]):
            squared = _squared_distance(g, a, b)
            own.append(squared)
            if squared < 0.0:
                zeroed += 1
                squared = 0.0
            total += math.sqrt(squared)
        lengths.append(total)
        steps.append(tuple(own))
    first, second = groups
    squared_net = [_squared_distance(g, rows[0], rows[-1]) for rows in groups]
    cross = float(
        g[first[-1], second[-1]] - g[first[-1], second[0]] - g[first[0], second[-1]] + g[first[0], second[0]]
    )
    angle: float | None = None
    cosine: float | None = None
    clipped = False
    if min(squared_net) > 0.0:
        cosine = cross / math.sqrt(squared_net[0] * squared_net[1])
        clipped = abs(cosine) > 1.0
        angle = math.degrees(math.acos(min(1.0, max(-1.0, cosine))))
    shape, projected = _shape_from_gram(g, groups)
    return GramStatistics(
        path_lengths=(lengths[0], lengths[1]),
        signed_difference=lengths[0] - lengths[1],
        delta=abs(lengths[0] - lengths[1]),
        squared_steps=(steps[0], steps[1]),
        squared_net=(squared_net[0], squared_net[1]),
        cosine=cosine,
        angle=angle,
        shape=shape,
        zeroed_steps=zeroed,
        cosine_clipped=clipped,
        shape_projected=projected,
    )


def gram_statistics(gram: Matrix, contrast: Sequence[Sequence[int]]) -> GramStatistics:
    """Path lengths, ``delta``, the net-displacement ``angle`` and ``shape`` of two groups from a Gram matrix.

    The statistics use only differences between rows, so the matrix is
    double-centred first. A path length is the sum of the roots of the squared
    stage steps, ``angle`` the arccosine of the cosine between the two net
    displacements (last stage minus first), and ``shape`` the Procrustes
    distance of the two centred unit-size configurations. On the Gram matrix of
    LS-mean vectors these are :func:`motco.stats.trajectory.estimate_difference`'s
    statistics under ``orientation_estimator="net_displacement"``.

    A matrix that is not a Gram matrix, as a corrected one need not be, is read
    by fixed rules, each recorded in the result: a squared step below zero is
    read as zero, a squared net displacement at or below zero leaves the angle
    without a value, a cosine beyond ±1 is clipped for the angle, a
    configuration with a negative eigenvalue is projected onto the positive
    semi-definite cone, and one without positive energy leaves the shape
    without a value.

    Parameters
    ----------
    gram: Union[pd.DataFrame, np.ndarray]
        Square matrix of inner products between the LS-mean vectors.
    contrast: Sequence[Sequence[int]]
        The rows of each of the two groups, in stage order.

    Returns
    -------
    GramStatistics

    Raises
    ------
    ValueError
        For a matrix that is not square or not finite, a contrast that does not list exactly two
        groups, an index outside the matrix, or groups with different or fewer than two stages.
    """

    matrix = _matrix("gram", gram)
    if matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"gram must be square; got {matrix.shape[0]} × {matrix.shape[1]}.")
    return _gram_statistics(matrix, _contrast_groups(contrast, matrix.shape[0]))


# ── The delete-one jackknife ─────────────────────────────────────────────────


def _jackknife_cells(
    fit: _Fit, cells: Sequence[Hashable] | np.ndarray | None
) -> tuple[tuple[str, ...], tuple[np.ndarray, ...]]:
    """The group × stage cells the jackknife is stratified by: their descriptions and their rows.

    Given no labels, a row belongs to the LS mean whose row it equals on the
    columns that differ between the LS-mean rows, which is its cell for a
    dummy-coded design with covariates held at one reference row.
    """

    n = fit.model.shape[0]
    if cells is not None:
        levels, members = _row_labels("cells", cells, n)
        described = tuple(f"cell {level!r}" for level in levels)
    else:
        count = fit.rows.shape[0]
        varying = np.flatnonzero(np.ptp(fit.rows, axis=0) > _CELL_MATCH_TOLERANCE)
        gaps = np.abs(fit.model[:, None, varying] - fit.rows[None, :, varying]).max(axis=2, initial=0.0)
        matches = gaps <= _CELL_MATCH_TOLERANCE
        per_row = matches.sum(axis=1)
        if np.any(per_row != 1):
            row = int(np.flatnonzero(per_row != 1)[0])
            raise ValueError(
                f"Row {row} of model_matrix equals {int(per_row[row])} LS-mean rows on the columns that differ "
                "between them, so its group × stage cell cannot be read from the model; pass `cells`."
            )
        assigned = matches.argmax(axis=1)
        members = tuple(np.flatnonzero(assigned == index) for index in range(count))
        described = tuple(f"cell of LS-mean row {index}" for index in range(count))
    for name, rows_of in zip(described, members):
        if rows_of.size < MIN_CELL_SIZE:
            raise ValueError(
                f"The {name} has {rows_of.size} sample(s); the delete-one jackknife needs at least "
                f"{MIN_CELL_SIZE} in every group × stage cell."
            )
    return described, members


def _check_deletable(fit: _Fit) -> None:
    remaining = np.diag(fit.residual_maker)
    if np.any(remaining <= _LEVERAGE_TOLERANCE):
        row = int(np.flatnonzero(remaining <= _LEVERAGE_TOLERANCE)[0])
        raise ValueError(
            f"Row {row} has leverage 1 in the model: the model fits it exactly, so it cannot be deleted "
            "for the jackknife."
        )


def _delete_one_corrected(fit: _Fit, residual_gram: np.ndarray) -> np.ndarray:
    """Every delete-one corrected Gram, ``n × m × m``, without refitting."""

    w = fit.weights
    p = fit.residual_maker
    n = p.shape[0]
    keep = np.diag(p).copy()  # 1 − leverage
    row_ss = np.diag(residual_gram)
    wt = w.T
    outer = wt[:, :, None] * wt[:, None, :]
    # M̂₍₋ᵢ₎ = M̂ − w_i·ê_iᵀ / (1 − h_i), so its Gram needs M̂·ê_i and ‖ê_i‖².
    cross = (fit.means @ fit.residuals.T).T[:, :, None] * wt[:, None, :]
    gram = (
        fit.gram[None]
        - (cross + cross.transpose(0, 2, 1)) / keep[:, None, None]
        + outer * (row_ss / keep**2)[:, None, None]
    )

    if len(fit.members) == 1:
        # One stratum: RSS₍₋ᵢ₎ = RSS − ‖ê_i‖² / (1 − h_i) on one fewer degree of freedom, and
        # L·(X₍₋ᵢ₎ᵀX₍₋ᵢ₎)⁻¹·Lᵀ = W·Wᵀ + w_i·w_iᵀ / (1 − h_i).
        traces = (fit.stratum_ss[0] - row_ss / keep) / (fit.system[0, 0] - 1.0)
        noise = traces[:, None, None] * ((w @ w.T)[None] + outer / keep[:, None, None])
        return gram - noise

    indicator = np.zeros((n, len(fit.members)))
    for index, rows_of in enumerate(fit.members):
        indicator[rows_of, index] = 1.0
    own = (p**2) @ indicator  # [i, s] = Σ_{j∈s} P_ij²
    # Σ_{j∈a, k∈b} P_ij·P_jk·P_ki, the cross term of the downdated residual-maker's squares.
    triple = np.empty((n, len(fit.members), len(fit.members)))
    for index, rows_of in enumerate(fit.members):
        triple[:, index, :] = ((p[:, rows_of] @ p[rows_of, :]) * p) @ indicator
    system = (
        fit.system[None]
        - 2.0 * triple / keep[:, None, None]
        + own[:, :, None] * own[:, None, :] / (keep**2)[:, None, None]
    )
    stratum_df = np.array([np.diag(p)[rows_of].sum() for rows_of in fit.members])
    remaining_df = stratum_df[None, :] - own / keep[:, None]
    if np.any(remaining_df <= _RESIDUAL_DF_TOLERANCE):
        row, stratum = (int(index) for index in np.argwhere(remaining_df <= _RESIDUAL_DF_TOLERANCE)[0])
        labels = fit.labels if fit.labels is not None else ("",)
        raise ValueError(
            f"Deleting row {row} leaves stratum {labels[stratum]!r} without residual degrees of freedom, "
            "so its noise trace has no jackknife value."
        )
    # ‖ê_j₍₋ᵢ₎‖² = R_jj − 2·P_ji·R_ji / P_ii + P_ji²·R_ii / P_ii², summed over each stratum.
    stratum_ss = (
        fit.stratum_ss[None, :]
        - 2.0 * ((p * residual_gram) @ indicator) / keep[:, None]
        + row_ss[:, None] * own / (keep**2)[:, None]
    )
    traces = np.linalg.solve(system, stratum_ss[:, :, None])[:, :, 0]
    noise = np.zeros_like(gram)
    for index, rows_of in enumerate(fit.members):
        # W₍₋ᵢ₎[:, j] = w_j − w_i·P_ij / P_ii, so the stratum's W·Wᵀ is downdated by w_i and Σ_{j∈s} w_j·P_ij.
        partial = ((w[:, rows_of] @ p[rows_of, :]).T)[:, :, None] * wt[:, None, :]
        term = (
            (w[:, rows_of] @ w[:, rows_of].T)[None]
            - (partial + partial.transpose(0, 2, 1)) / keep[:, None, None]
            + outer * (own[:, index] / keep**2)[:, None, None]
        )
        noise += traces[:, index, None, None] * term
    return gram - noise


def delete_one_corrected_grams(
    Y: Matrix,
    model_matrix: Matrix,
    LS_means: Matrix,
    *,
    strata: Sequence[Hashable] | np.ndarray | None = None,
) -> np.ndarray:
    """The corrected Gram matrix of the data without each sample in turn, ``n × m × m``, in closed form.

    Entry ``i`` equals :func:`ls_mean_gram`'s corrected matrix on the outcome,
    model and strata without row ``i``: the model is refitted and every trace
    re-estimated, without a refit. The arguments are :func:`ls_mean_gram`'s.

    Raises
    ------
    ValueError
        For :func:`ls_mean_gram`'s errors, a row of leverage 1, or a deletion that leaves a
        stratum without residual degrees of freedom.
    """

    fit = _fit(Y, model_matrix, LS_means, strata)
    _check_deletable(fit)
    return _delete_one_corrected(fit, fit.residuals @ fit.residuals.T)


def jackknife_standard_error(values: Sequence[float] | np.ndarray, cells: Sequence[Hashable] | np.ndarray) -> float:
    """The stratified delete-one jackknife standard error of a statistic.

    ``values[i]`` is the statistic without sample ``i`` and ``cells[i]`` that
    sample's cell. The variance is ``Σ_c ((n_c − 1) / n_c)·Σ_{i∈c} (θ₍₋ᵢ₎ − θ̄_c)²``
    over the cells ``c``, with ``θ̄_c`` the cell's mean delete-one value.
    """

    array = np.asarray(values, dtype=float)
    _, members = _row_labels("cells", cells, array.shape[0])
    return _jackknife_se(array, members)


def _jackknife_se(values: np.ndarray, members: Sequence[np.ndarray]) -> float:
    total = 0.0
    for rows_of in members:
        own = values[rows_of]
        total += (own.size - 1) / own.size * float(((own - own.mean()) ** 2).sum())
    return math.sqrt(total) if math.isfinite(total) else math.nan


# ── The noise's effective degrees of freedom ─────────────────────────────────


def _effective_df(fit: _Fit, residual_gram: np.ndarray) -> float:
    n, q = fit.model.shape
    residual_df = float(n - q)
    floor = _NO_NOISE_FRACTION * float(np.einsum("ij,ij->", fit.outcome, fit.outcome)) / n
    if np.any(fit.traces <= floor):
        return residual_df
    scale = np.empty(n)
    for trace, rows_of in zip(fit.traces, fit.members):
        scale[rows_of] = math.sqrt(float(trace))
    scaled = residual_gram / np.outer(scale, scale)
    p = fit.residual_maker
    keep = np.diag(p)
    off_residual = float((scaled**2).sum() - (np.diag(scaled) ** 2).sum())
    off_maker = float((p**2).sum() - (keep**2).sum())
    weight = float(keep.sum() ** 2 - (keep**2).sum()) + off_maker
    if weight <= 0.0:
        return residual_df
    squared_trace = (off_residual - off_maker) / weight
    if squared_trace <= 0.0:
        return residual_df
    return float(min(max(1.0 / squared_trace, 1.0), residual_df))


def noise_effective_df(
    Y: Matrix,
    model_matrix: Matrix,
    *,
    strata: Sequence[Hashable] | np.ndarray | None = None,
) -> float:
    """The effective degrees of freedom ν of the noise, ``1 / tr(Σ₀²)`` for the unit-trace covariance ``Σ₀``.

    Estimated from the full model's residual rows. With each row divided by the
    root of its stratum's trace and ``R`` their ``n × n`` Gram matrix,
    ``E[R_ij²] = P_ij² + (P_ii·P_jj + P_ij²)·tr(Σ₀²)`` for ``i ≠ j``, with ``P``
    the residual-maker, so ``tr(Σ₀²)`` is read from the squared inner products
    of distinct rows. Distinct rows are independent, so those products need no
    normality; the strata are taken to share one covariance shape, each scaled
    by its trace. The estimate is kept between 1 and the residual degrees of
    freedom ``n − q``, which it also takes when a trace is not positive.

    Parameters
    ----------
    Y: Union[pd.DataFrame, np.ndarray]
        Outcome matrix, ``n × p``.
    model_matrix: Union[pd.DataFrame, np.ndarray]
        Model matrix of the full model, of full column rank.
    strata: Optional[Sequence[Hashable]]
        One label per row, as in :func:`ls_mean_gram`.
    """

    x = _matrix("model_matrix", model_matrix)
    fit = _fit(Y, x, np.ones((1, x.shape[1])), strata)
    return _effective_df(fit, fit.residuals @ fit.residuals.T)


# ── Intervals ────────────────────────────────────────────────────────────────


def _checked_level(level: float) -> float:
    value = float(level)
    if not 0.0 < value < 1.0:
        raise ValueError(f"level must be strictly between 0 and 1; got {level!r}.")
    return value


def _normal_quantile(level: float) -> float:
    return float(norm.ppf(0.5 + level / 2.0))


def symmetric_interval(
    estimate: float,
    standard_error: float,
    *,
    level: float = DEFAULT_LEVEL,
    at_least_zero: bool = False,
    absolute: bool = False,
) -> tuple[float, float]:
    """The estimate plus and minus the normal quantile of the level times its standard error.

    ``at_least_zero`` keeps the lower bound from going below zero, as for a
    path length and for ``shape``. ``absolute`` returns the interval of the
    absolute value instead, as ``delta`` takes it from the signed path-length
    difference: from zero when the interval holds it, to the larger absolute
    bound.
    """

    z = _normal_quantile(_checked_level(level))
    lower, upper = estimate - z * standard_error, estimate + z * standard_error
    if absolute:
        return _absolute_interval(lower, upper)
    if at_least_zero:
        lower = max(lower, 0.0)
    return lower, upper


def angle_interval(
    cosine: float,
    uncorrected_cosine: float | None,
    standard_error: float,
    effective_df: float,
    *,
    level: float = DEFAULT_LEVEL,
) -> tuple[float, float]:
    """The split interval of the corrected ``angle``, in degrees, from its unclipped cosine.

    With ``Δ`` the corrected cosine minus the uncorrected one (what the
    correction added) and ``ν`` the noise's effective degrees of freedom, the
    quadratic part of the cosine's error is read as ``Δ·(u − 1)`` with ``u`` a
    chi-square on ``ν`` degrees of freedom over ``ν``, and the rest of the
    jackknife variance, ``max(SE² − 4·Δ²/ν, 0)``, as normal (the jackknife
    counts a quadratic term twice). The two parts are combined on each side by
    the root of the sum of their squares:

        lower = ĉ − √((Δ·(1 − u_lo))² + z²·rest),
        upper = ĉ + √((Δ·(u_hi − 1))² + z²·rest),

    with ``u_lo`` and ``u_hi`` the chi-square quantiles of the level over
    ``ν``. A ``Δ`` at or below zero, or no uncorrected cosine, leaves the
    symmetric interval ``ĉ ± z·SE``. The bounds are clipped to ±1 and mapped
    through the arccosine, so the angle's lower bound comes from the cosine's
    upper one.
    """

    level = _checked_level(level)
    z = _normal_quantile(level)
    correction = 0.0 if uncorrected_cosine is None else cosine - uncorrected_cosine
    if correction <= 0.0:
        below = above = z * standard_error
    else:
        tail = (1.0 - level) / 2.0
        u_lo = float(chi2.ppf(tail, effective_df)) / effective_df
        u_hi = float(chi2.ppf(1.0 - tail, effective_df)) / effective_df
        rest = max(standard_error**2 - 4.0 * correction**2 / effective_df, 0.0)
        below = math.sqrt((correction * (1.0 - u_lo)) ** 2 + z**2 * rest)
        above = math.sqrt((correction * (u_hi - 1.0)) ** 2 + z**2 * rest)
    return _arccos_degrees(cosine + above), _arccos_degrees(cosine - below)


def _arccos_degrees(cosine: float) -> float:
    return math.degrees(math.acos(min(1.0, max(-1.0, cosine))))


def _absolute_interval(lower: float, upper: float) -> tuple[float, float]:
    """The interval of ``|x|`` for ``x`` in ``[lower, upper]``."""

    largest = max(abs(lower), abs(upper))
    if lower <= 0.0 <= upper:
        return 0.0, largest
    return min(abs(lower), abs(upper)), largest


# ── The estimator ────────────────────────────────────────────────────────────


def estimate_corrected_difference(
    Y: Matrix,
    model_matrix: Matrix,
    LS_means: Matrix,
    contrast: Sequence[Sequence[int]],
    *,
    strata: Sequence[Hashable] | np.ndarray | None = None,
    cells: Sequence[Hashable] | np.ndarray | None = None,
    level: float = DEFAULT_LEVEL,
    resolution_floor: float = DEFAULT_RESOLUTION_FLOOR,
) -> CorrectedDifference:
    """Measure two groups' trajectories in the full feature space with the sample geometry's noise removed.

    The path lengths, their signed difference, ``delta``, the net-displacement
    ``angle`` and ``shape`` are read from the Gram matrix of the LS-mean
    vectors (uncorrected) and from that matrix minus its noise excess
    (corrected; :func:`ls_mean_gram`, :func:`gram_statistics`). Each corrected
    statistic carries an interval, or is reported as unresolved with the
    reason. Nothing is drawn and no p-value is returned: the estimates measure
    and do not test.

    Parameters
    ----------
    Y: Union[pd.DataFrame, np.ndarray]
        Outcome matrix, ``n × p``, in the space to measure in.
    model_matrix: Union[pd.DataFrame, np.ndarray]
        Model matrix of the full model (group × stage, plus any covariates), with intercept and of
        full column rank.
    LS_means: Union[pd.DataFrame, np.ndarray]
        LS-mean rows, one per group × stage cell, in the model's columns.
    contrast: Sequence[Sequence[int]]
        The LS-mean rows of each of the two groups, in stage order.
    strata: Optional[Sequence[Hashable]]
        One label per row for the noise traces: ``None`` for one trace, the group labels for one
        per group, the group × stage labels for one per cell. One trace is the most precise when
        the noise dispersion is equal; more strata follow a dispersion that differs between them.
    cells: Optional[Sequence[Hashable]]
        One label per row naming the group × stage cell the jackknife deletes it in. ``None``
        reads the cells from the model: a row belongs to the LS mean whose row it equals on the
        columns that differ between the LS-mean rows.
    level: float
        Confidence level of the intervals, strictly between 0 and 1.
    resolution_floor: float
        A corrected squared length is resolved when it is positive and at least this multiple of
        its jackknife standard error.

    Returns
    -------
    CorrectedDifference
        ``angle`` is resolved when both squared net displacements are; the path lengths, their
        difference, ``delta`` and ``shape`` when every squared stage step of both groups is. A
        statistic whose corrected value or standard error is undefined in the sample or in a
        delete-one sample is also reported as unresolved. The squared lengths, their standard
        errors and the uncorrected statistics are given whatever is resolved.

    Raises
    ------
    ValueError
        Before any estimate, for :func:`ls_mean_gram`'s errors, an invalid level or floor, a
        contrast that does not list two groups of equally many stages, a cell of fewer than three
        samples, a row whose cell cannot be read from the model, or a row of leverage 1.
    """

    level = _checked_level(level)
    floor = float(resolution_floor)
    if not (math.isfinite(floor) and floor >= 0.0):
        raise ValueError(f"resolution_floor must be a finite number at or above 0; got {resolution_floor!r}.")
    fit = _fit(Y, model_matrix, LS_means, strata)
    groups = _contrast_groups(contrast, fit.rows.shape[0])
    _, cell_rows = _jackknife_cells(fit, cells)
    _check_deletable(fit)

    residual_gram = fit.residuals @ fit.residuals.T
    deleted = [_gram_statistics(matrix, groups) for matrix in _delete_one_corrected(fit, residual_gram)]
    uncorrected = _gram_statistics(fit.gram, groups)
    corrected = _gram_statistics(fit.gram - fit.noise, groups)

    def standard_error(read: Any) -> float:
        values = [read(reading) for reading in deleted]
        return _jackknife_se(np.array([math.nan if value is None else value for value in values]), cell_rows)

    def squared_length(value: float, error: float) -> SquaredLength:
        return SquaredLength(
            corrected=value,
            standard_error=error,
            ratio=value / error if error > 0.0 else None,
            resolved=bool(value > 0.0 and math.isfinite(error) and value >= floor * error),
        )

    nets = [
        squared_length(corrected.squared_net[g], standard_error(lambda r, g=g: r.squared_net[g])) for g in (0, 1)
    ]
    steps = [
        [
            squared_length(value, standard_error(lambda r, g=g, k=k: r.squared_steps[g][k]))
            for k, value in enumerate(corrected.squared_steps[g])
        ]
        for g in (0, 1)
    ]
    net_reason = _unresolved_reason(
        [(f"the squared net displacement of group {g + 1}", nets[g]) for g in (0, 1)], floor
    )
    step_reason = _unresolved_reason(
        [(f"squared stage step {k + 1} of group {g + 1}", step) for g in (0, 1) for k, step in enumerate(steps[g])],
        floor,
    )

    def symmetric(
        uncorrected_value: float | None,
        value: float | None,
        error: float,
        reason: str | None,
        name: str,
        *,
        at_least_zero: bool = False,
        absolute: bool = False,
    ) -> CorrectedStatistic:
        reason = reason or _undefined_reason(name, value, error)
        if reason is not None or value is None:
            return CorrectedStatistic(uncorrected_value, None, False, reason, None, None)
        interval = symmetric_interval(value, error, level=level, at_least_zero=at_least_zero, absolute=absolute)
        return CorrectedStatistic(uncorrected_value, abs(value) if absolute else value, True, None, error, interval)

    signed_error = standard_error(lambda r: r.signed_difference)
    signed = symmetric(
        uncorrected.signed_difference, corrected.signed_difference, signed_error, step_reason, "signed difference"
    )
    delta = symmetric(
        uncorrected.delta, corrected.signed_difference, signed_error, step_reason, "signed difference", absolute=True
    )
    shape = symmetric(
        uncorrected.shape, corrected.shape, standard_error(lambda r: r.shape), step_reason, "shape", at_least_zero=True
    )
    paths = [
        symmetric(
            uncorrected.path_lengths[g],
            corrected.path_lengths[g],
            standard_error(lambda r, g=g: r.path_lengths[g]),
            step_reason,
            "path length",
            at_least_zero=True,
        )
        for g in (0, 1)
    ]

    effective_df = _effective_df(fit, residual_gram)
    cosine_error = standard_error(lambda r: r.cosine)
    angle_reason = net_reason or _undefined_reason("cosine", corrected.cosine, cosine_error)
    if angle_reason is not None or corrected.cosine is None or corrected.angle is None:
        angle = CorrectedStatistic(uncorrected.angle, None, False, angle_reason, None, None)
        cosine_corrected: float | None = None
        cosine_standard_error: float | None = None
    else:
        interval = angle_interval(corrected.cosine, uncorrected.cosine, cosine_error, effective_df, level=level)
        angle = CorrectedStatistic(uncorrected.angle, corrected.angle, True, None, None, interval)
        cosine_corrected = corrected.cosine
        cosine_standard_error = cosine_error

    group_lengths = tuple(
        GroupLengths(
            path_length=paths[g],
            squared_net=nets[g],
            net_noise=_squared_distance(fit.noise, groups[g][0], groups[g][-1]),
            squared_steps=tuple(steps[g]),
        )
        for g in (0, 1)
    )
    return CorrectedDifference(
        n_samples=int(fit.outcome.shape[0]),
        n_features=int(fit.outcome.shape[1]),
        level=level,
        resolution_floor=floor,
        strata=fit.labels,
        traces=tuple(float(trace) for trace in fit.traces),
        stratum_sizes=tuple(int(rows_of.size) for rows_of in fit.members),
        noise_effective_df=effective_df,
        groups=(group_lengths[0], group_lengths[1]),
        signed_difference=signed,
        delta=delta,
        angle=angle,
        shape=shape,
        cosine_uncorrected=uncorrected.cosine,
        cosine_corrected=cosine_corrected,
        cosine_standard_error=cosine_standard_error,
        zeroed_steps=corrected.zeroed_steps,
        cosine_clipped=corrected.cosine_clipped,
        shape_projected=corrected.shape_projected,
    )


def _unresolved_reason(lengths: Sequence[tuple[str, SquaredLength]], floor: float) -> str | None:
    """Names every squared length that is not resolved, or ``None`` when all are."""

    unresolved = [
        f"{name} is not resolved ({length.corrected:.4g} against {floor:g} times its standard error "
        f"{length.standard_error:.4g})"
        for name, length in lengths
        if not length.resolved
    ]
    return "; ".join(unresolved) if unresolved else None


def _undefined_reason(name: str, value: float | None, error: float) -> str | None:
    if value is None:
        return f"the corrected {name} has no value in the sample"
    if not math.isfinite(error):
        return f"the corrected {name} has no value in a delete-one sample, so it has no standard error"
    return None


def _json_float(value: float | None) -> float | None:
    if value is None or not math.isfinite(value):
        return None
    return float(value)
