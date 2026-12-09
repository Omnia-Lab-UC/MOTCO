"""``motco.stats.corrected``: the LS-mean Gram and its noise excess, the statistics, the jackknife and the intervals.

The estimator is checked on Gaussian data with known means: against direct computation, against the pre-check
script it was moved from, against brute-force delete-one refits, and against its interval definitions.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2, norm

from motco.simulations.evaluation import build_simulation_trajectory_design
from motco.stats import corrected
from motco.stats.corrected import (
    DEFAULT_RESOLUTION_FLOOR,
    angle_interval,
    delete_one_corrected_grams,
    estimate_corrected_difference,
    gram_statistics,
    jackknife_standard_error,
    ls_mean_gram,
    noise_effective_df,
    symmetric_interval,
)
from motco.stats.trajectory import estimate_difference

CELL_SIZES = ((6, 5, 9), (4, 7, 5))
LARGER_CELLS = ((10, 9, 11), (8, 12, 10))
STRATA = ("pooled", "group", "cell")


def _script(name: str):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


def _design(cell_sizes=CELL_SIZES):
    rows = [
        {"group": group, "stage": f"s{stage}"}
        for group, sizes in zip(("A", "B"), cell_sizes)
        for stage, size in enumerate(sizes)
        for _ in range(size)
    ]
    metadata = pd.DataFrame(rows)
    return metadata, build_simulation_trajectory_design(metadata)


def _cell_index(metadata: pd.DataFrame, stages: int) -> np.ndarray:
    """Each row's LS-mean row: group-major, stage-minor."""

    return (metadata["group"].map({"A": 0, "B": 1}) * stages + metadata["stage"].str[1:].astype(int)).to_numpy()


def _labels(metadata: pd.DataFrame, strata: str) -> np.ndarray | None:
    if strata == "pooled":
        return None
    if strata == "group":
        return metadata["group"].to_numpy()
    return (metadata["group"] + ":" + metadata["stage"]).to_numpy()


def _dataset(seed: int, *, cell_sizes=CELL_SIZES, features: int = 40, means: np.ndarray | None = None):
    """Gaussian rows about cell means, the second group's noise twice as wide."""

    metadata, design = _design(cell_sizes)
    rng = np.random.default_rng(seed)
    stages = len(cell_sizes[0])
    if means is None:
        means = 1.5 * rng.normal(size=(2 * stages, features))
    scale = np.where(metadata["group"] == "B", 2.0, 1.0)[:, None]
    Y = means[_cell_index(metadata, stages)] + scale * rng.normal(size=(len(metadata), means.shape[1]))
    return metadata, design, Y


def _with_covariates(seed: int, metadata: pd.DataFrame, design, Y: np.ndarray):
    """A numeric and a categorical covariate appended to the model, with their effects added to the outcome."""

    rng = np.random.default_rng([seed, 99])
    numeric = rng.normal(size=len(metadata))
    categorical = (rng.random(len(metadata)) < 0.4).astype(float)
    model = np.column_stack([design.model_full, numeric, categorical])
    ls_means = np.column_stack(
        [
            design.ls_means,
            np.full(design.ls_means.shape[0], numeric.mean()),
            np.full(design.ls_means.shape[0], categorical.mean()),
        ]
    )
    shifted = Y + np.outer(numeric, rng.normal(size=Y.shape[1])) + np.outer(categorical, rng.normal(size=Y.shape[1]))
    return model, ls_means, shifted


def _axis(features: int, index: int) -> np.ndarray:
    vector = np.zeros(features)
    vector[index] = 1.0
    return vector


def _planted_means(kind: str, features: int = 40) -> np.ndarray:
    """Three-stage means with a chosen geometry, group A's rows first."""

    u, v, w = (_axis(features, index) for index in range(3))
    if kind == "parallel":  # equal net displacements: a true angle of 0°
        return np.vstack([0 * u, 5 * u + 3 * v, 10 * u, 4 * w, 4 * w + 5 * u - 3 * v, 4 * w + 10 * u])
    if kind == "no_net":  # group B returns to where it started
        return np.vstack([0 * u, 5 * u + 3 * v, 10 * u, 4 * w, 4 * w + 6 * v, 4 * w])
    if kind == "no_step":  # group A does not move at its first step
        return np.vstack([0 * u, 0 * u, 10 * u, 4 * w, 4 * w + 5 * u + 4 * v, 4 * w + 9 * v])
    raise AssertionError(kind)


def _equal_noise_dataset(seed: int, kind: str):
    metadata, design = _design(LARGER_CELLS)
    means = _planted_means(kind)
    rng = np.random.default_rng(seed)
    Y = means[_cell_index(metadata, 3)] + rng.normal(size=(len(metadata), means.shape[1]))
    return metadata, design, Y


# ── The Gram matrix and its noise excess (task 1.1) ──────────────────────────


def test_gram_trace_and_excess_match_direct_computation() -> None:
    _, design, Y = _dataset(1)
    X, L = design.model_full.astype(float), design.ls_means
    betas, *_ = np.linalg.lstsq(X, Y, rcond=None)
    means = L @ betas
    residuals = Y - X @ betas
    trace = float((residuals**2).sum()) / (X.shape[0] - X.shape[1])
    got = ls_mean_gram(Y, X, L)
    np.testing.assert_allclose(got.gram, means @ means.T, rtol=1e-10)
    assert got.traces == pytest.approx((trace,), rel=1e-10)
    np.testing.assert_allclose(got.noise, trace * L @ np.linalg.inv(X.T @ X) @ L.T, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(got.corrected, got.gram - got.noise, rtol=0, atol=0)
    assert got.strata is None and got.stratum_sizes == (X.shape[0],)


def test_noise_free_data_have_no_excess() -> None:
    metadata, design, _ = _dataset(2)
    means = np.random.default_rng(2).normal(size=(6, 12))
    Y = means[_cell_index(metadata, 3)]
    got = ls_mean_gram(Y, design.model_full, design.ls_means)
    scale = float(np.abs(got.gram).max())
    assert abs(got.traces[0]) <= 1e-20 * scale
    assert float(np.abs(got.noise).max()) <= 1e-20 * scale
    np.testing.assert_allclose(got.corrected, got.gram, rtol=1e-12)


def test_one_stratum_is_the_pooled_trace() -> None:
    metadata, design, Y = _dataset(3)
    pooled = ls_mean_gram(Y, design.model_full, design.ls_means)
    single = ls_mean_gram(Y, design.model_full, design.ls_means, strata=["all"] * len(metadata))
    assert single.strata == ("all",)
    assert single.traces == pytest.approx(pooled.traces, rel=1e-12)
    np.testing.assert_allclose(single.noise, pooled.noise, rtol=1e-12)
    np.testing.assert_allclose(single.corrected, pooled.corrected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("strata", ["group", "cell"])
@pytest.mark.parametrize("covariates", [False, True])
def test_stratum_traces_solve_their_defining_equations(strata: str, covariates: bool) -> None:
    metadata, design, Y = _dataset(4)
    X, L = design.model_full.astype(float), design.ls_means
    if covariates:
        X, L, Y = _with_covariates(4, metadata, design, Y)
    labels = _labels(metadata, strata)
    got = ls_mean_gram(Y, X, L, strata=labels)
    assert got.strata == tuple(sorted(set(labels.tolist())))

    hat = X @ np.linalg.inv(X.T @ X) @ X.T
    maker = np.eye(len(metadata)) - hat
    residuals = maker @ Y
    weights = L @ np.linalg.inv(X.T @ X) @ X.T
    excess = np.zeros_like(got.noise)
    for row, label in enumerate(got.strata):
        own = np.flatnonzero(labels == label)
        assert got.stratum_sizes[row] == own.size
        # E[RSS_s] = Σ_t (Σ_{i∈s, j∈t} P_ij²)·tr(Σ_t), at the estimated traces.
        expected = sum(
            float((maker[np.ix_(own, np.flatnonzero(labels == other))] ** 2).sum()) * got.traces[column]
            for column, other in enumerate(got.strata)
        )
        assert float((residuals[own] ** 2).sum()) == pytest.approx(expected, rel=1e-10)
        excess += got.traces[row] * weights[:, own] @ weights[:, own].T
    np.testing.assert_allclose(got.noise, excess, rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize("strata", ["pooled", "group"])
def test_matches_the_precheck_script(strata: str) -> None:
    script = _script("bias_corrected_trajectory_precheck")
    metadata, design, Y = _dataset(5)
    labels = _labels(metadata, strata)
    theirs = script.ls_mean_gram(Y, design.model_full, design.ls_means, strata=labels)
    ours = ls_mean_gram(Y, design.model_full, design.ls_means, strata=labels)
    np.testing.assert_allclose(ours.gram, theirs.gram, rtol=1e-12, atol=0)
    np.testing.assert_allclose(ours.noise, theirs.noise, rtol=1e-12, atol=1e-12)
    assert ours.traces == pytest.approx(theirs.traces, rel=1e-12)
    for matrix in (ours.gram, ours.corrected):
        mine = gram_statistics(matrix, design.contrast)
        expected = script.gram_statistics(matrix, design.contrast)
        assert list(mine.path_lengths) == pytest.approx(expected["path_lengths"], rel=1e-12)
        assert mine.signed_difference == pytest.approx(expected["signed_delta"], rel=1e-12, abs=1e-12)
        assert mine.delta == pytest.approx(expected["delta"], rel=1e-12, abs=1e-12)
        assert list(mine.squared_net) == pytest.approx(expected["squared_net"], rel=1e-12)
        assert mine.cosine == pytest.approx(expected["cosine"], rel=1e-12)
        assert mine.angle == pytest.approx(expected["angle"], rel=1e-12)
        assert mine.shape == pytest.approx(expected["shape"], rel=1e-12)
        assert mine.zeroed_steps == expected["negative_steps"]
        assert mine.cosine_clipped == expected["cosine_clipped"]
        assert mine.shape_projected == expected["shape_projected"]


def _replicated_grams(strata: str, second_group_scale: float, datasets: int = 2000):
    """Corrected and uncorrected Grams and traces over datasets drawn about fixed means."""

    metadata, design = _design()
    rng = np.random.default_rng(2044)
    features = 8
    means = rng.normal(size=(6, features))
    mixing = rng.normal(size=(features, features)) / math.sqrt(features)  # one covariance for every row
    scale = np.where(metadata["group"] == "B", second_group_scale, 1.0)[:, None]
    index = _cell_index(metadata, 3)
    labels = _labels(metadata, strata)
    grams, corrected_grams, traces = [], [], []
    for _ in range(datasets):
        Y = means[index] + scale * (rng.normal(size=(len(metadata), features)) @ mixing)
        got = ls_mean_gram(Y, design.model_full, design.ls_means, strata=labels)
        grams.append(got.gram)
        corrected_grams.append(got.corrected)
        traces.append(got.traces)
    return means @ means.T, np.array(grams), np.array(corrected_grams), np.array(traces)


def _standard_errors_from(values: np.ndarray, target: np.ndarray) -> np.ndarray:
    return (values.mean(axis=0) - target) / (values.std(axis=0, ddof=1) / math.sqrt(values.shape[0]))


def test_the_corrected_gram_is_unbiased() -> None:
    population, grams, corrected_grams, _ = _replicated_grams("pooled", 1.0)
    assert float(np.abs(_standard_errors_from(corrected_grams, population)).max()) < 4.0
    assert float(np.diag(_standard_errors_from(grams, population)).min()) > 4.0


def test_the_corrected_gram_is_unbiased_under_unequal_group_dispersion() -> None:
    population, _, corrected_grams, traces = _replicated_grams("group", 2.0)
    assert float(np.abs(_standard_errors_from(corrected_grams, population)).max()) < 4.0
    # The second group's SD is doubled, so its trace is four times the first's.
    gap = traces[:, 1] - 4.0 * traces[:, 0]
    assert abs(float(gap.mean())) < 4.0 * float(gap.std(ddof=1)) / math.sqrt(gap.size)


def test_one_trace_is_biased_under_unequal_group_dispersion() -> None:
    population, _, corrected_grams, _ = _replicated_grams("pooled", 2.0)
    assert float(np.abs(_standard_errors_from(corrected_grams, population)).max()) > 4.0


def test_validation_errors_are_raised_before_any_estimate() -> None:
    metadata, design, Y = _dataset(6)
    X, L = design.model_full.astype(float), design.ls_means
    deficient = np.column_stack([X, X[:, 1]])
    with pytest.raises(ValueError, match=rf"rank {X.shape[1]} for {X.shape[1] + 1} columns"):
        ls_mean_gram(Y, deficient, np.column_stack([L, L[:, 1]]))
    with pytest.raises(ValueError, match=rf"strata has 3 labels for {len(metadata)} rows"):
        ls_mean_gram(Y, X, L, strata=["a", "b", "c"])
    with pytest.raises(ValueError, match=rf"Y has {len(metadata) - 1} rows but model_matrix has {len(metadata)} rows"):
        ls_mean_gram(Y[:-1], X, L)
    with pytest.raises(ValueError, match=rf"LS_means has {X.shape[1] - 1} columns but model_matrix has {X.shape[1]}"):
        ls_mean_gram(Y, X, L[:, :-1])
    broken = Y.copy()
    broken[0, 0] = np.nan
    with pytest.raises(ValueError, match="Y contains NaN or Inf"):
        ls_mean_gram(broken, X, L)
    with pytest.raises(ValueError, match="Y must be two-dimensional"):
        ls_mean_gram(Y[:, 0], X, L)


def test_a_stratum_without_residual_degrees_of_freedom_is_refused() -> None:
    # One sample in the last cell: the saturated model fits it exactly.
    metadata, design, Y = _dataset(7, cell_sizes=((6, 5, 9), (4, 7, 1)))
    labels = np.array(["rest"] * len(metadata), dtype=object)
    labels[-1] = "alone"
    with pytest.raises(ValueError, match="Stratum 'alone' leaves no residual degrees of freedom"):
        ls_mean_gram(Y, design.model_full, design.ls_means, strata=labels)
    saturated = np.eye(4)
    with pytest.raises(ValueError, match="The model leaves no residual degrees of freedom"):
        ls_mean_gram(np.ones((4, 3)), saturated, saturated)


# ── Statistics from a Gram matrix (task 1.2) ─────────────────────────────────


@pytest.mark.parametrize("cell_sizes", [CELL_SIZES, ((6, 5, 9, 4), (4, 7, 5, 8))])
def test_uncorrected_statistics_are_the_trajectory_statistics(cell_sizes) -> None:
    _, design, Y = _dataset(8, cell_sizes=cell_sizes)
    deltas, angles, shapes = estimate_difference(
        Y, design.model_full, design.ls_means, design.contrast, orientation_estimator="net_displacement"
    )
    got = gram_statistics(ls_mean_gram(Y, design.model_full, design.ls_means).gram, design.contrast)
    assert got.delta == pytest.approx(deltas[0, 1], rel=1e-8)
    assert got.angle == pytest.approx(angles[0, 1], abs=1e-4)
    assert got.shape == pytest.approx(shapes[0, 1], abs=1e-6)
    assert got.zeroed_steps == 0 and not got.cosine_clipped and not got.shape_projected
    assert got.delta == abs(got.signed_difference)
    assert got.signed_difference == got.path_lengths[0] - got.path_lengths[1]
    estimate = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast)
    assert estimate.delta.uncorrected == got.delta
    assert estimate.angle.uncorrected == got.angle
    assert estimate.shape.uncorrected == got.shape


def _numbers(payload) -> list[float]:
    """Every number of a nested mapping, in order; ``None`` as NaN."""

    if isinstance(payload, dict):
        return [number for value in payload.values() for number in _numbers(value)]
    if isinstance(payload, list):
        return [number for value in payload for number in _numbers(value)]
    if isinstance(payload, bool) or isinstance(payload, str):
        return []
    return [math.nan if payload is None else float(payload)]


@pytest.mark.parametrize("strata", STRATA)
def test_statistics_are_unchanged_by_a_rotation_and_a_shift(strata: str) -> None:
    metadata, design, Y = _dataset(9)
    rng = np.random.default_rng(90)
    rotation, _ = np.linalg.qr(rng.normal(size=(Y.shape[1], Y.shape[1])))
    moved = Y @ rotation + rng.normal(size=Y.shape[1])
    labels = _labels(metadata, strata)
    before = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast, strata=labels)
    after = estimate_corrected_difference(moved, design.model_full, design.ls_means, design.contrast, strata=labels)
    np.testing.assert_allclose(_numbers(after.to_dict()), _numbers(before.to_dict()), rtol=1e-8, atol=1e-10)


def _configuration_gram() -> tuple[np.ndarray, list[list[int]]]:
    """A Gram matrix of two three-stage groups with equal net displacements of squared length 4."""

    points = np.array(
        [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 3.0], [1.0, -1.0, 3.0], [2.0, 0.0, 3.0]]
    )
    return points @ points.T, [[0, 1, 2], [3, 4, 5]]


def _bump(gram: np.ndarray, a: int, b: int, amount: float) -> np.ndarray:
    bumped = gram.copy()
    bumped[a, b] += amount
    bumped[b, a] += amount
    return bumped


def test_a_negative_squared_step_is_read_as_zero() -> None:
    gram, contrast = _configuration_gram()
    clean = gram_statistics(gram, contrast)
    assert clean.squared_steps[0] == pytest.approx((2.0, 2.0))
    # Raising the inner product of stages 0 and 1 by 1.5 lowers their squared distance from 2 to −1.
    got = gram_statistics(_bump(gram, 0, 1, 1.5), contrast)
    assert got.squared_steps[0][0] == pytest.approx(-1.0)
    assert got.zeroed_steps == 1
    assert got.path_lengths[0] == pytest.approx(math.sqrt(2.0))
    assert got.path_lengths[1] == pytest.approx(clean.path_lengths[1])
    assert got.shape_projected and got.shape is not None


def test_a_cosine_above_one_is_clipped_and_returned() -> None:
    gram, contrast = _configuration_gram()
    assert gram_statistics(gram, contrast).cosine == pytest.approx(1.0)
    # The cross product of the two net displacements is 4; 0.12 more gives a cosine of 1.03.
    got = gram_statistics(_bump(gram, 2, 5, 0.12), contrast)
    assert got.cosine == pytest.approx(1.03)
    assert got.angle == 0.0
    assert got.cosine_clipped


def test_a_non_positive_net_displacement_leaves_the_angle_without_a_value() -> None:
    gram, contrast = _configuration_gram()
    got = gram_statistics(_bump(gram, 0, 2, 2.5), contrast)
    assert got.squared_net[0] == pytest.approx(-1.0)
    assert got.angle is None and got.cosine is None and not got.cosine_clipped
    assert got.path_lengths[0] > 0.0


def test_a_configuration_without_energy_leaves_the_shape_without_a_value() -> None:
    # Two stages per group; the first group's "squared step" is −2, so its centred configuration has the
    # eigenvalues −1 and 0, in arithmetic that is exact.
    gram = np.array([[0.0, 1.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 0.0]])
    got = gram_statistics(gram, [[0, 1], [2, 3]])
    assert got.squared_steps[0] == (-2.0,)
    assert got.shape is None and got.shape_projected
    assert got.zeroed_steps == 1 and got.path_lengths == (0.0, 1.0)


def test_gram_statistics_refuses_a_malformed_contrast() -> None:
    gram, _ = _configuration_gram()
    with pytest.raises(ValueError, match="compare exactly two groups; the contrast lists 3"):
        gram_statistics(gram, [[0, 1], [2, 3], [4, 5]])
    with pytest.raises(ValueError, match="index 6, but there are only 6 LS-mean rows"):
        gram_statistics(gram, [[0, 1, 2], [3, 4, 6]])
    with pytest.raises(ValueError, match="same number of stages"):
        gram_statistics(gram, [[0, 1, 2], [3, 4]])
    with pytest.raises(ValueError, match="gram must be square"):
        gram_statistics(gram[:, :5], [[0, 1, 2], [3, 4, 5]])
    _, design, Y = _dataset(10)
    with pytest.raises(ValueError, match="compare exactly two groups"):
        estimate_corrected_difference(Y, design.model_full, design.ls_means, [[0, 1], [2, 3], [4, 5]])


# ── The delete-one jackknife (task 1.3) ──────────────────────────────────────


def _brute_force_grams(Y, model, ls_means, labels) -> np.ndarray:
    grams = []
    for row in range(Y.shape[0]):
        keep = np.arange(Y.shape[0]) != row
        strata = None if labels is None else labels[keep]
        grams.append(ls_mean_gram(Y[keep], model[keep], ls_means, strata=strata).corrected)
    return np.array(grams)


@pytest.mark.parametrize("strata", STRATA)
@pytest.mark.parametrize("covariates", [False, True])
def test_delete_one_grams_equal_brute_force_refits(strata: str, covariates: bool) -> None:
    metadata, design, Y = _dataset(11)
    model, ls_means = design.model_full.astype(float), design.ls_means
    if covariates:
        model, ls_means, Y = _with_covariates(11, metadata, design, Y)
    labels = _labels(metadata, strata)
    closed = delete_one_corrected_grams(Y, model, ls_means, strata=labels)
    brute = _brute_force_grams(Y, model, ls_means, labels)
    assert closed.shape == brute.shape == (len(metadata), 6, 6)
    np.testing.assert_allclose(closed, brute, rtol=1e-10, atol=1e-10 * float(np.abs(brute).max()))


@pytest.mark.parametrize("strata", STRATA)
@pytest.mark.parametrize("covariates", [False, True])
def test_standard_errors_are_the_stratified_jackknife_of_the_refits(strata: str, covariates: bool) -> None:
    metadata, design, Y = _dataset(12, cell_sizes=LARGER_CELLS)
    model, ls_means = design.model_full.astype(float), design.ls_means
    if covariates:
        model, ls_means, Y = _with_covariates(12, metadata, design, Y)
    labels = _labels(metadata, strata)
    cells = _labels(metadata, "cell")
    readings = [gram_statistics(gram, design.contrast) for gram in _brute_force_grams(Y, model, ls_means, labels)]

    def stratified(values) -> float:
        values = np.asarray(values, dtype=float)
        total = 0.0
        for cell in sorted(set(cells.tolist())):
            own = values[cells == cell]
            total += (own.size - 1) / own.size * float(((own - own.mean()) ** 2).sum())
        return math.sqrt(total)

    got = estimate_corrected_difference(Y, model, ls_means, design.contrast, strata=labels)
    assert got.signed_difference.resolved and got.angle.resolved and got.shape.resolved
    assert got.signed_difference.standard_error == pytest.approx(
        stratified([r.signed_difference for r in readings]), rel=1e-8
    )
    assert got.delta.standard_error == got.signed_difference.standard_error
    assert got.shape.standard_error == pytest.approx(stratified([r.shape for r in readings]), rel=1e-7)
    assert got.cosine_standard_error == pytest.approx(stratified([r.cosine for r in readings]), rel=1e-8)
    for g, group in enumerate(got.groups):
        assert group.path_length.standard_error == pytest.approx(
            stratified([r.path_lengths[g] for r in readings]), rel=1e-8
        )
        assert group.squared_net.standard_error == pytest.approx(
            stratified([r.squared_net[g] for r in readings]), rel=1e-8
        )
        for k, step in enumerate(group.squared_steps):
            assert step.standard_error == pytest.approx(
                stratified([r.squared_steps[g][k] for r in readings]), rel=1e-8
            )
    values = [r.signed_difference for r in readings]
    assert jackknife_standard_error(values, cells) == pytest.approx(stratified(values), rel=1e-12)


def test_cells_given_as_labels_are_the_cells_read_from_the_model() -> None:
    metadata, design, Y = _dataset(13)
    model, ls_means, Y = _with_covariates(13, metadata, design, Y)
    inferred = estimate_corrected_difference(Y, model, ls_means, design.contrast)
    given = estimate_corrected_difference(Y, model, ls_means, design.contrast, cells=_labels(metadata, "cell"))
    assert given == inferred


def test_a_cell_under_three_samples_is_refused() -> None:
    _, design, Y = _dataset(14, cell_sizes=((6, 5, 9), (4, 2, 5)))
    with pytest.raises(ValueError, match=r"cell of LS-mean row 4 has 2 sample\(s\).*at least 3"):
        estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast)
    metadata, design, Y = _dataset(14)
    cells = _labels(metadata, "cell").astype(object)
    cells[:2] = "A:extra"
    with pytest.raises(ValueError, match=r"cell 'A:extra' has 2 sample\(s\)"):
        estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast, cells=cells)
    with pytest.raises(ValueError, match=rf"cells has 2 labels for {len(metadata)} rows"):
        estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast, cells=["a", "b"])


def test_a_row_of_leverage_one_is_refused() -> None:
    metadata, design, Y = _dataset(15)
    alone = np.zeros(len(metadata))
    alone[3] = 1.0  # a covariate only row 3 carries: the model fits that row exactly
    model = np.column_stack([design.model_full, alone])
    ls_means = np.column_stack([design.ls_means, np.full(6, alone.mean())])
    with pytest.raises(ValueError, match="Row 3 has leverage 1.*cannot be deleted"):
        estimate_corrected_difference(Y, model, ls_means, design.contrast)
    with pytest.raises(ValueError, match="Row 3 has leverage 1"):
        delete_one_corrected_grams(Y, model, ls_means)


def test_a_row_outside_every_cell_is_refused() -> None:
    _, design, Y = _dataset(16)
    with pytest.raises(ValueError, match="Row 0 of model_matrix equals 0 LS-mean rows.*pass `cells`"):
        estimate_corrected_difference(Y, design.model_full, design.ls_means[1:], [[0, 1], [2, 3]])


# ── The noise's effective degrees of freedom (task 1.4) ──────────────────────


def _effective_df_mean(covariance_root: np.ndarray, covariates: bool, datasets: int = 200) -> float:
    metadata, design = _design(((20, 20, 20), (20, 20, 20)))
    rng = np.random.default_rng(77)
    model = design.model_full.astype(float)
    if covariates:
        model = np.column_stack([model, rng.normal(size=len(metadata)), rng.random(len(metadata)) < 0.5])
    values = []
    for _ in range(datasets):
        Y = rng.normal(size=(len(metadata), covariance_root.shape[0])) @ covariance_root
        values.append(noise_effective_df(Y, model))
    return float(np.mean(values))


@pytest.mark.parametrize("covariates", [False, True])
def test_effective_df_of_a_known_spectrum(covariates: bool) -> None:
    # Eight equal eigenvalues in 30 dimensions: tr(Σ)² / tr(Σ²) = 8.
    directions, _ = np.linalg.qr(np.random.default_rng(8).normal(size=(30, 8)))
    assert _effective_df_mean(3.0 * directions.T, covariates) == pytest.approx(8.0, rel=0.10)


@pytest.mark.parametrize("covariates", [False, True])
def test_effective_df_of_isotropic_noise(covariates: bool) -> None:
    assert _effective_df_mean(np.eye(50), covariates) == pytest.approx(50.0, rel=0.15)
    metadata, design = _design(((34, 33, 33), (34, 33, 33)))
    Y = np.random.default_rng(50).normal(size=(len(metadata), 50))
    assert len(metadata) == 200
    assert noise_effective_df(Y, design.model_full) == pytest.approx(50.0, rel=0.15)


def test_effective_df_is_capped_at_the_residual_degrees_of_freedom() -> None:
    metadata, design = _design(((14, 13, 13), (14, 13, 13)))
    Y = np.random.default_rng(80).normal(size=(len(metadata), 5000))
    assert len(metadata) == 80
    assert noise_effective_df(Y, design.model_full) == 80 - design.model_full.shape[1]


def test_effective_df_does_not_depend_on_the_scale() -> None:
    metadata, design, _ = _dataset(17, cell_sizes=((20, 20, 20), (20, 20, 20)))
    rng = np.random.default_rng(170)
    directions, _ = np.linalg.qr(rng.normal(size=(30, 8)))
    Y = rng.normal(size=(len(metadata), 8)) @ directions.T
    base = noise_effective_df(Y, design.model_full)
    assert 1.0 < base < len(metadata) - design.model_full.shape[1]
    assert noise_effective_df(1000.0 * Y, design.model_full) == pytest.approx(base, rel=1e-10)
    # With a trace per group, doubling one group's rows only rescales its trace.
    groups = metadata["group"].to_numpy()
    stretched = Y * np.where(groups == "B", 2.0, 1.0)[:, None]
    by_group = noise_effective_df(Y, design.model_full, strata=groups)
    assert noise_effective_df(stretched, design.model_full, strata=groups) == pytest.approx(by_group, rel=0.02)
    assert noise_effective_df(np.zeros_like(Y), design.model_full) == len(metadata) - design.model_full.shape[1]


# ── Intervals and resolution (task 1.5) ──────────────────────────────────────


def test_symmetric_interval_definitions() -> None:
    z95, z90 = float(norm.ppf(0.975)), float(norm.ppf(0.95))
    assert z95 == pytest.approx(1.96, abs=1e-3) and z90 == pytest.approx(1.645, abs=1e-3)
    assert symmetric_interval(0.4, 0.5) == pytest.approx((0.4 - z95 * 0.5, 0.4 + z95 * 0.5))
    assert symmetric_interval(0.4, 0.5, level=0.90) == pytest.approx((0.4 - z90 * 0.5, 0.4 + z90 * 0.5))
    # delta from a signed difference whose interval holds zero: from 0 to the larger absolute bound.
    assert symmetric_interval(0.4, 0.5, absolute=True) == pytest.approx((0.0, 0.4 + z95 * 0.5))
    assert symmetric_interval(-0.4, 0.5, absolute=True) == pytest.approx((0.0, 0.4 + z95 * 0.5))
    assert symmetric_interval(-3.0, 0.5, absolute=True) == pytest.approx((3.0 - z95 * 0.5, 3.0 + z95 * 0.5))
    # shape near zero: the lower bound stops at zero.
    assert symmetric_interval(0.02, 0.03, at_least_zero=True) == pytest.approx((0.0, 0.02 + z95 * 0.03))
    assert symmetric_interval(2.0, 0.03, at_least_zero=True) == pytest.approx((2.0 - z95 * 0.03, 2.0 + z95 * 0.03))


@pytest.mark.parametrize("level", [0.95, 0.90])
@pytest.mark.parametrize("strata", ["pooled", "group"])
def test_estimator_intervals_equal_their_definitions(level: float, strata: str) -> None:
    metadata, design, Y = _dataset(18, cell_sizes=LARGER_CELLS)
    got = estimate_corrected_difference(
        Y, design.model_full, design.ls_means, design.contrast, strata=_labels(metadata, strata), level=level
    )
    assert got.level == level
    z = float(norm.ppf(0.5 + level / 2))
    signed = got.signed_difference
    assert signed.resolved and signed.interval == pytest.approx(
        (signed.corrected - z * signed.standard_error, signed.corrected + z * signed.standard_error)
    )
    lower, upper = signed.interval
    assert got.delta.corrected == abs(signed.corrected)
    assert got.delta.interval == pytest.approx(
        (0.0 if lower <= 0.0 <= upper else min(abs(lower), abs(upper)), max(abs(lower), abs(upper)))
    )
    shape = got.shape
    assert shape.interval == pytest.approx(
        (max(shape.corrected - z * shape.standard_error, 0.0), shape.corrected + z * shape.standard_error)
    )
    for group in got.groups:
        path = group.path_length
        assert path.interval == pytest.approx(
            (max(path.corrected - z * path.standard_error, 0.0), path.corrected + z * path.standard_error)
        )
    assert got.angle.standard_error is None
    assert got.angle.interval == pytest.approx(
        angle_interval(
            got.cosine_corrected, got.cosine_uncorrected, got.cosine_standard_error, got.noise_effective_df, level=level
        )
    )
    assert got.angle.interval[0] <= got.angle.corrected <= got.angle.interval[1]
    assert got.noise_effective_df == pytest.approx(
        noise_effective_df(Y, design.model_full, strata=_labels(metadata, strata)), rel=1e-12
    )


def test_angle_interval_worked_case() -> None:
    cosine, uncorrected, error, df = 0.70, 0.64, 0.05, 8.0
    u_lo, u_hi = float(chi2.ppf(0.025, df)) / df, float(chi2.ppf(0.975, df)) / df
    assert u_lo == pytest.approx(0.272, abs=1e-3) and u_hi == pytest.approx(2.192, abs=1e-3)
    z = float(norm.ppf(0.975))
    correction = cosine - uncorrected
    rest = max(error**2 - 4.0 * correction**2 / df, 0.0)
    assert rest == pytest.approx(0.0007)
    low = cosine - math.sqrt((correction * (1.0 - u_lo)) ** 2 + z**2 * rest)
    high = cosine + math.sqrt((correction * (u_hi - 1.0)) ** 2 + z**2 * rest)
    expected = (math.degrees(math.acos(high)), math.degrees(math.acos(low)))
    assert angle_interval(cosine, uncorrected, error, df) == pytest.approx(expected, rel=1e-12)
    assert expected[0] < math.degrees(math.acos(cosine)) < expected[1]


def test_angle_interval_tends_to_the_symmetric_one() -> None:
    cosine, error = 0.70, 0.05
    z = float(norm.ppf(0.975))
    symmetric = (math.degrees(math.acos(cosine + z * error)), math.degrees(math.acos(cosine - z * error)))
    # The correction did not raise the cosine, or there is no uncorrected cosine: exactly symmetric.
    assert angle_interval(cosine, 0.70, error, 8.0) == pytest.approx(symmetric, rel=1e-12)
    assert angle_interval(cosine, 0.75, error, 8.0) == pytest.approx(symmetric, rel=1e-12)
    assert angle_interval(cosine, None, error, 8.0) == pytest.approx(symmetric, rel=1e-12)
    # Many effective degrees of freedom and a correction no larger than the standard error.
    wide = angle_interval(cosine, 0.66, error, 5000.0)
    width = symmetric[1] - symmetric[0]
    assert abs(wide[0] - symmetric[0]) <= 0.05 * width and abs(wide[1] - symmetric[1]) <= 0.05 * width
    # A standard error below 2·Δ/√ν leaves the chi-square part alone, which is wider than z·SE on both sides.
    correction, small = 0.10, 0.02
    u_lo, u_hi = float(chi2.ppf(0.025, 8.0)) / 8.0, float(chi2.ppf(0.975, 8.0)) / 8.0
    floor = angle_interval(cosine, cosine - correction, small, 8.0)
    assert floor == pytest.approx(
        (
            math.degrees(math.acos(cosine + correction * (u_hi - 1.0))),
            math.degrees(math.acos(cosine - correction * (1.0 - u_lo))),
        ),
        rel=1e-12,
    )
    narrow = (math.degrees(math.acos(cosine + z * small)), math.degrees(math.acos(cosine - z * small)))
    assert floor[0] < narrow[0] and floor[1] > narrow[1]


def test_an_angle_of_zero_keeps_an_upper_bound() -> None:
    lower, upper = angle_interval(1.01, 0.94, 0.03, 8.0)
    assert lower == 0.0 and upper > 0.0

    _, design, Y = _equal_noise_dataset(0, "parallel")
    got = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast)
    assert got.cosine_corrected is not None and got.cosine_corrected > 1.0
    assert got.cosine_clipped
    assert got.angle.resolved and got.angle.corrected == 0.0
    assert got.angle.interval[0] == 0.0 and got.angle.interval[1] > 0.0
    assert got.angle.uncorrected > 0.0


def test_an_unresolved_net_displacement_leaves_the_angle_unreported() -> None:
    _, design, Y = _equal_noise_dataset(4, "no_net")
    got = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast)
    first, second = got.groups
    assert first.squared_net.resolved and not second.squared_net.resolved
    assert second.squared_net.ratio < DEFAULT_RESOLUTION_FLOOR
    angle = got.angle
    assert not angle.resolved and angle.corrected is None and angle.interval is None
    assert "the squared net displacement of group 2 is not resolved" in angle.reason
    assert "group 1" not in angle.reason
    assert angle.uncorrected is not None
    assert got.cosine_corrected is None and got.cosine_standard_error is None and got.cosine_uncorrected is not None
    # Every stage step is resolved, so the lengths and the shape are reported.
    assert got.signed_difference.resolved and got.delta.resolved and got.shape.resolved
    assert first.path_length.resolved and second.path_length.resolved


def test_an_unresolved_step_leaves_the_lengths_and_the_shape_unreported() -> None:
    _, design, Y = _equal_noise_dataset(4, "no_step")
    got = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast)
    first, second = got.groups
    assert not first.squared_steps[0].resolved and first.squared_steps[1].resolved
    assert all(step.resolved for step in second.squared_steps)
    for statistic in (got.signed_difference, got.delta, got.shape, first.path_length, second.path_length):
        assert not statistic.resolved
        assert statistic.corrected is None and statistic.interval is None and statistic.standard_error is None
        assert "squared stage step 1 of group 1 is not resolved" in statistic.reason
        assert statistic.uncorrected is not None
    # Both net displacements are resolved, so the angle is still reported with its interval.
    assert got.angle.resolved and got.angle.interval is not None and got.angle.reason is None


@pytest.mark.parametrize("kind", ["parallel", "no_net", "no_step"])
def test_diagnostics_are_given_whatever_is_resolved(kind: str) -> None:
    _, design, Y = _equal_noise_dataset(4, kind)
    got = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast)
    payload = got.to_dict()
    assert payload["resolution_floor"] == DEFAULT_RESOLUTION_FLOOR == 2.0
    assert payload["level"] == 0.95
    assert payload["n_samples"] == Y.shape[0] and payload["n_features"] == Y.shape[1]
    for group in payload["groups"]:
        lengths = [group["squared_net_displacement"], *group["squared_steps"]]
        assert len(lengths) == 3
        for length in lengths:
            assert length["corrected"] is not None and length["standard_error"] > 0.0
            assert length["ratio"] == pytest.approx(length["corrected"] / length["standard_error"])
            assert length["resolved"] == (length["corrected"] > 0.0 and length["ratio"] >= 2.0)
        assert group["squared_net_displacement"]["noise"] > 0.0
        assert group["path_length"]["uncorrected"] > 0.0
    for name in ("signed_difference", "delta", "angle", "shape"):
        assert payload[name]["uncorrected"] is not None
    assert payload["angle"]["cosine"]["uncorrected"] is not None
    assert payload["noise_effective_df"] >= 1.0


def test_the_floor_decides_what_is_resolved() -> None:
    _, design, Y = _equal_noise_dataset(4, "parallel")
    strict = estimate_corrected_difference(
        Y, design.model_full, design.ls_means, design.contrast, resolution_floor=1000.0
    )
    assert strict.resolution_floor == 1000.0
    assert not strict.angle.resolved and not strict.shape.resolved
    assert "1000 times its standard error" in strict.angle.reason
    for name in ("resolution_floor", "level"):
        with pytest.raises(ValueError, match=name):
            estimate_corrected_difference(
                Y, design.model_full, design.ls_means, design.contrast, **{name: -1.0}
            )


@pytest.mark.parametrize("level", [0.0, 1.0, 1.5, -0.2])
def test_an_invalid_level_is_refused(level: float) -> None:
    _, design, Y = _dataset(19)
    with pytest.raises(ValueError, match="level must be strictly between 0 and 1"):
        estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast, level=level)
    with pytest.raises(ValueError, match="level must be strictly between 0 and 1"):
        angle_interval(0.7, 0.64, 0.05, 8.0, level=level)


def _keys(payload) -> list[str]:
    if isinstance(payload, dict):
        return [*payload, *(key for value in payload.values() for key in _keys(value))]
    if isinstance(payload, list):
        return [key for value in payload for key in _keys(value)]
    return []


@pytest.mark.parametrize("strata", STRATA)
def test_result_is_deterministic_json_safe_and_carries_no_p_value(strata: str) -> None:
    metadata, design, Y = _equal_noise_dataset(4, "no_net")
    labels = _labels(metadata, strata)
    first = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast, strata=labels)
    second = estimate_corrected_difference(Y, design.model_full, design.ls_means, design.contrast, strata=labels)
    assert first == second
    payload = first.to_dict()
    restored = json.loads(json.dumps(payload, allow_nan=False))
    assert restored == payload
    assert restored["angle"]["corrected"] is None and restored["angle"]["interval"] is None
    assert restored["angle"]["cosine"]["corrected"] is None
    assert not any("p_value" in key or key == "p" for key in _keys(payload))
    traces = restored["traces"]
    if strata == "pooled":
        assert traces == [{"stratum": None, "n_samples": len(metadata), "trace": first.traces[0]}]
    else:
        expected = sorted(set(labels.tolist()))
        assert [trace["stratum"] for trace in traces] == expected
        assert [trace["n_samples"] for trace in traces] == [int((labels == label).sum()) for label in expected]
        assert all(trace["trace"] > 0.0 for trace in traces)


# ── The public surface (task 1.6) ────────────────────────────────────────────


def test_flat_and_direct_imports_are_the_same_object() -> None:
    import motco.stats as flat

    for name in (
        "ls_mean_gram",
        "gram_statistics",
        "estimate_corrected_difference",
        "LSMeanGram",
        "GramStatistics",
        "CorrectedDifference",
    ):
        assert getattr(flat, name) is getattr(corrected, name)
        assert name in flat.__all__


def test_the_trajectory_module_takes_no_correction() -> None:
    import inspect

    from motco.stats.trajectory import estimate_betas, get_observed_vectors, pair_difference

    for function in (estimate_difference, pair_difference, estimate_betas, get_observed_vectors):
        assert not any("correct" in name for name in inspect.signature(function).parameters)
