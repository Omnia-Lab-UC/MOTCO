from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from motco.simulations import diagnostics
from motco.simulations.diagnostics import geometry_from_means
from motco.simulations.generator import logit
from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor
from motco.simulations.realized_geometry_study import (
    monotonicity_summary,
    summarize_phase2_characterization,
)
from motco.simulations.reference import load_reference
from motco.simulations.semisynthetic import (
    SemiSyntheticTrajectoryDataset,
    SemiSyntheticTrajectoryParams,
    generate_semisynthetic_trajectory,
)


@pytest.fixture(scope="module")
def reference():
    return load_reference()


def _means(a: list[list[float]], b: list[list[float]]) -> pd.DataFrame:
    n_stages = len(a)
    return pd.DataFrame(
        np.asarray(a + b, dtype=float),
        index=pd.MultiIndex.from_product(
            [["A", "B"], [str(stage) for stage in range(n_stages)]],
            names=["group", "stage"],
        ),
    )


@pytest.mark.parametrize(
    ("means", "expected_delta", "expected_angle", "shape_positive"),
    [
        (_means([[0, 0], [1, 0], [2, 0]], [[0, 0], [2, 0], [4, 0]]), 2.0, 0.0, False),
        (_means([[0, 0], [1, 0], [2, 0]], [[0, 0], [0, 1], [0, 2]]), 0.0, 90.0, False),
        (_means([[0, 0], [1, 0], [2, 0]], [[0, 0], [1, 1], [2, 0]]), 2**0.5 * 2 - 2, 0.0, True),
        (_means([[0, 0], [1, 0], [2, 0]], [[5, 2], [6, 2], [7, 2]]), 0.0, 0.0, False),
    ],
)
def test_geometry_from_known_trajectories(
    means: pd.DataFrame,
    expected_delta: float,
    expected_angle: float,
    shape_positive: bool,
) -> None:
    result = geometry_from_means(means, ["A", "B"], ["0", "1", "2"])

    assert result.delta == pytest.approx(expected_delta)
    assert result.angle == pytest.approx(expected_angle)
    if shape_positive:
        assert (result.shape or 0.0) > 0.0
    else:
        assert result.shape == pytest.approx(0.0)


def test_geometry_marks_undefined_angle_and_two_stage_shape() -> None:
    zero = geometry_from_means(
        _means([[0, 0], [0, 0]], [[1, 1], [1, 1]]),
        ["A", "B"],
        ["0", "1"],
    )

    assert zero.angle is None
    assert zero.shape is None
    assert zero.availability == {"delta": True, "angle": False, "shape": False}


def test_population_trajectories_match_generator_mean_contract(reference) -> None:
    params = SemiSyntheticTrajectoryParams(
        seed=7,
        trajectory_mode="orientation",
        n_samples=240,
        n_stages=3,
        group_effect_size=0.6,
    )
    dataset = generate_semisynthetic_trajectory(params, reference=reference)
    assert dataset.population_trajectories is not None
    population = dataset.population_trajectories.layers
    indicators = dataset.truth["indicators"]
    deltas = dataset.truth["deltas"]

    expected_a0 = reference.mean_M + deltas["A"][0] * indicators["A"]["methylation"][:, 0]
    np.testing.assert_allclose(population["methylation"].loc[("A", "0")], expected_a0)
    assert list(population["methylation"].columns) == list(reference.cpg_names)
    assert list(population["expression"].columns) == list(reference.gene_names)
    assert list(population["proteomics"].columns) == list(reference.protein_names)

    observed = {
        "methylation": pd.DataFrame(
            logit(dataset.methylation.to_numpy()), index=dataset.metadata.index
        ),
        "expression": dataset.expression,
        "proteomics": dataset.proteomics,
    }
    for layer, matrix in observed.items():
        grouped = matrix.groupby([dataset.metadata["group"], dataset.metadata["stage"]]).mean()
        grouped.index = pd.MultiIndex.from_tuples(
            [(str(group), str(stage)) for group, stage in grouped.index], names=["group", "stage"]
        )
        rmse = np.sqrt(np.mean((grouped.to_numpy() - population[layer].to_numpy()) ** 2))
        assert rmse < 0.35


def test_shared_preprocessor_transforms_population_and_observations_identically() -> None:
    ids = ["a0", "a1", "b0", "b1"]
    metadata = pd.DataFrame(
        {"sample_id": ids, "group": ["A", "A", "B", "B"], "stage": [0, 1, 0, 1]},
        index=ids,
    )
    constant = pd.DataFrame({"f": [0.5] * 4}, index=ids)
    dataset = SemiSyntheticTrajectoryDataset(
        methylation=constant,
        expression=pd.DataFrame({"g": [2.0] * 4}, index=ids),
        proteomics=pd.DataFrame({"p": [3.0] * 4}, index=ids),
        metadata=metadata,
    )
    preprocessor = fit_omics_preprocessor(dataset)
    observed = preprocessor.transform_dataset(dataset)
    joint = concatenate_blocks(observed)

    assert np.isfinite(joint.to_numpy()).all()
    np.testing.assert_allclose(joint.to_numpy(), 0.0)
    assert all(scaler.scale[0] == 1.0 for scaler in preprocessor.scalers.values())


def test_generated_evaluation_contains_full_preintegration_decomposition(reference) -> None:
    from motco.simulations.evaluation import SimulationEvaluationParams, evaluate_semisynthetic_trajectory

    dataset = generate_semisynthetic_trajectory(
        SemiSyntheticTrajectoryParams(
            seed=9,
            trajectory_mode="shape",
            n_samples=120,
            n_stages=3,
            group_effect_size=0.5,
        ),
        reference=reference,
    )
    result = evaluate_semisynthetic_trajectory(
        dataset,
        SimulationEvaluationParams(integration_method="concat", permutations=0),
    )

    diagnostics = result.realized_geometry
    assert diagnostics["schema_version"] == 1
    assert set(diagnostics["checkpoints"]) == {
        "population_native",
        "population_standardized",
        "observed_standardized",
    }
    assert set(diagnostics["checkpoints"]["population_native"]) == {
        "methylation",
        "expression",
        "proteomics",
    }
    assert "joint" in diagnostics["checkpoints"]["population_standardized"]
    assert diagnostics["requested"]["trajectory_mode"] == "shape"


def test_phase2_summary_flattens_geometry_and_excludes_unavailable_values() -> None:
    rows = [
        {
            "seed": seed,
            "mode": "orientation",
            "shape_kind": None,
            "effect_size": effect,
            "population_native.methylation.angle": angle,
            "population_native.methylation.shape": None,
            "population_native.methylation.path_length.A": 2.0,
        }
        for seed, effect, angle in [(0, 0.0, 0.0), (0, 0.5, 20.0), (0, 1.0, 40.0)]
    ]

    summary = summarize_phase2_characterization(rows)
    angle = summary[summary["statistic"] == "angle"]
    shape = summary[summary["statistic"] == "shape"]
    monotonicity = monotonicity_summary(summary)

    assert angle["n_available"].tolist() == [1, 1, 1]
    assert shape["n_available"].tolist() == [0, 0, 0]
    angle_monotonicity = monotonicity[monotonicity["statistic"] == "angle"]
    assert angle_monotonicity.iloc[0]["spearman"] == pytest.approx(1.0)


# ── Wide checkpoints in their row space (feature-count-axis, design D6c) ────


def _wide_means(n_stages: int, n_columns: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    trend = np.linspace(0.0, 1.0, n_stages)[:, None] * rng.standard_normal(n_columns)[None, :]
    a = trend + 0.3 * rng.standard_normal((n_stages, n_columns))
    b = 1.4 * trend[::-1] + 0.3 * rng.standard_normal((n_stages, n_columns)) + 0.2
    return _means(a.tolist(), b.tolist())


def _full_columns(monkeypatch: pytest.MonkeyPatch, means: pd.DataFrame, stages: list[str], estimator: str):
    with monkeypatch.context() as patch:
        patch.setattr(diagnostics, "ROW_SPACE_MIN_COLUMNS", 10**9)
        return geometry_from_means(means, ["A", "B"], stages, orientation_estimator=estimator)


@pytest.mark.parametrize("estimator", ["pc1", "net_displacement"])
@pytest.mark.parametrize("n_stages", [3, 4])
def test_wide_checkpoint_agrees_with_the_full_columns(
    monkeypatch: pytest.MonkeyPatch, estimator: str, n_stages: int
) -> None:
    means = _wide_means(n_stages, 1316, seed=40 + n_stages)
    stages = [str(stage) for stage in range(n_stages)]
    wide = geometry_from_means(means, ["A", "B"], stages, orientation_estimator=estimator)
    full = _full_columns(monkeypatch, means, stages, estimator)
    assert wide.availability == full.availability
    assert wide.path_lengths.keys() == full.path_lengths.keys()
    for group in full.path_lengths:
        assert wide.path_lengths[group] == pytest.approx(full.path_lengths[group], rel=1e-9)
    for statistic in ("delta", "angle", "shape"):
        assert getattr(wide, statistic) == pytest.approx(getattr(full, statistic), rel=1e-9), statistic
    assert full.angle > 1.0 and full.shape > 0.01


def test_row_space_coordinates_preserve_the_gram_matrix() -> None:
    rows = _wide_means(3, 1316, seed=9).to_numpy()
    coordinates = diagnostics.row_space_coordinates(rows)
    assert coordinates.shape == (6, 6)
    assert np.allclose(coordinates @ coordinates.T, rows @ rows.T, rtol=1e-12, atol=1e-9)


@pytest.mark.parametrize("n_columns", [658, diagnostics.ROW_SPACE_MIN_COLUMNS])
def test_narrow_checkpoint_keeps_the_full_column_path(monkeypatch: pytest.MonkeyPatch, n_columns: int) -> None:
    means = _wide_means(3, n_columns, seed=11)
    stages = ["0", "1", "2"]
    expected = geometry_from_means(means, ["A", "B"], stages, orientation_estimator="net_displacement")

    def refuse(rows):
        raise AssertionError("a narrow checkpoint must not be reduced")

    monkeypatch.setattr(diagnostics, "row_space_coordinates", refuse)
    actual = geometry_from_means(means, ["A", "B"], stages, orientation_estimator="net_displacement")
    assert actual == expected
    assert actual == _full_columns(monkeypatch, means, stages, "net_displacement")


def test_one_column_above_the_threshold_is_reduced(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[tuple[int, ...]] = []
    original = diagnostics.row_space_coordinates

    def record(rows):
        calls.append(np.shape(rows))
        return original(rows)

    monkeypatch.setattr(diagnostics, "row_space_coordinates", record)
    geometry_from_means(_wide_means(3, diagnostics.ROW_SPACE_MIN_COLUMNS + 1, seed=12), ["A", "B"], ["0", "1", "2"])
    assert calls == [(6, diagnostics.ROW_SPACE_MIN_COLUMNS + 1)]


@pytest.mark.parametrize("estimator", ["pc1", "net_displacement"])
def test_wide_checkpoint_decomposes_no_columns_by_columns_matrix(
    monkeypatch: pytest.MonkeyPatch, estimator: str
) -> None:
    n_columns = 10528
    means = _wide_means(3, n_columns, seed=13)
    shapes: list[tuple[int, ...]] = []
    for name in ("svd", "qr", "eigh", "eig", "cholesky", "lstsq", "pinv"):
        original = getattr(np.linalg, name)

        def recording(*args, _original=original, **kwargs):
            shapes.append(np.shape(args[0]))
            return _original(*args, **kwargs)

        monkeypatch.setattr(np.linalg, name, recording)
    result = geometry_from_means(means, ["A", "B"], ["0", "1", "2"], orientation_estimator=estimator)
    assert shapes, "the measurement decomposes something"
    assert all(int(np.prod(shape)) <= 6 * n_columns for shape in shapes), shapes
    assert result.shape is not None and result.angle is not None


def test_wide_checkpoint_keeps_unavailable_statistics_unavailable() -> None:
    rng = np.random.default_rng(14)
    two_stages = _means(rng.standard_normal((2, 1316)).tolist(), rng.standard_normal((2, 1316)).tolist())
    two = geometry_from_means(two_stages, ["A", "B"], ["0", "1"])
    assert two.shape is None and two.availability["shape"] is False

    still = np.tile(rng.standard_normal(1316), (3, 1))
    moving = rng.standard_normal((3, 1316))
    zero = geometry_from_means(_means(still.tolist(), moving.tolist()), ["A", "B"], ["0", "1", "2"])
    narrow = geometry_from_means(
        _means(still[:, :20].tolist(), moving[:, :20].tolist()), ["A", "B"], ["0", "1", "2"]
    )
    assert zero.angle is None and zero.availability == narrow.availability
    assert zero.path_lengths["A"] == 0.0 == narrow.path_lengths["A"]


@pytest.mark.parametrize("estimator", ["pc1", "net_displacement"])
def test_wide_closed_trajectory_matches_the_full_columns(monkeypatch: pytest.MonkeyPatch, estimator: str) -> None:
    rng = np.random.default_rng(15)
    start, middle = rng.standard_normal((2, 1316))
    closed = np.vstack([start, middle, start])
    means = _means(closed.tolist(), rng.standard_normal((3, 1316)).tolist())
    wide = geometry_from_means(means, ["A", "B"], ["0", "1", "2"], orientation_estimator=estimator)
    full = _full_columns(monkeypatch, means, ["0", "1", "2"], estimator)
    assert wide.availability == full.availability
    assert (wide.angle is None) == (full.angle is None) == (estimator == "net_displacement")


def test_row_space_coordinates_keep_equal_rows_equal() -> None:
    rng = np.random.default_rng(16)
    row, other = rng.standard_normal((2, 2000))
    coordinates = diagnostics.row_space_coordinates(np.vstack([row, other, row, row]))
    assert np.array_equal(coordinates[0], coordinates[2]) and np.array_equal(coordinates[0], coordinates[3])
    assert not np.array_equal(coordinates[0], coordinates[1])
