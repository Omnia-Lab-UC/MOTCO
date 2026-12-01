"""``SemiSyntheticTrajectoryParams.null_feature_copies`` (feature-count-axis, design D1–D4).

Null copies of the reference are appended to every block, each drawn on its own
stream with no differential feature, so the widened dataset's reference features
are the dataset without the setting byte for byte and the trajectory construction
never sees a copy.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from motco.simulations.attribution_diagnostics import derive_truth_driver_features
from motco.simulations.generator import generate_omics, logit, rev_logit
from motco.simulations.reference import load_reference
from motco.simulations.semisynthetic import (
    NULL_COPY_STREAM,
    SemiSyntheticTrajectoryError,
    SemiSyntheticTrajectoryParams,
    expected_surgery_headroom,
    generate_semisynthetic_trajectory,
    null_copy_feature_name,
)

LAYERS = ("methylation", "expression", "proteomics")
REFERENCE_WIDTHS = {"methylation": 367, "expression": 131, "proteomics": 160}
TABLE = ((5, 6, 7), (8, 4, 9))


def _script(name: str):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


@pytest.fixture(scope="module")
def reference():
    return load_reference()


def _params(**overrides: Any) -> SemiSyntheticTrajectoryParams:
    base: dict[str, Any] = {"seed": 31, "n_samples": 60, "p_dmp": 0.1}
    return SemiSyntheticTrajectoryParams(**{**base, **overrides})


def _generate(reference, **overrides: Any):
    return generate_semisynthetic_trajectory(_params(**overrides), reference=reference)


def _assert_equal(left: Any, right: Any) -> None:
    if isinstance(left, dict):
        assert isinstance(right, dict) and set(left) == set(right), (sorted(left), sorted(right))
        for key in left:
            _assert_equal(left[key], right[key])
    elif isinstance(left, np.ndarray):
        assert isinstance(right, np.ndarray) and left.shape == right.shape and left.tobytes() == right.tobytes()
    elif isinstance(left, list | tuple):
        assert len(left) == len(right)
        for a, b in zip(left, right, strict=True):
            _assert_equal(a, b)
    else:
        assert left == right


def _assert_reference_part_equal(widened, plain) -> None:
    """The widened dataset restricted to its reference features is ``plain``, byte for byte."""

    assert widened.metadata.equals(plain.metadata)
    for layer in LAYERS:
        width = REFERENCE_WIDTHS[layer]
        wide, narrow = getattr(widened, layer), getattr(plain, layer)
        assert list(wide.columns[:width]) == list(narrow.columns)
        assert wide.index.equals(narrow.index)
        assert wide.iloc[:, :width].to_numpy().tobytes() == narrow.to_numpy().tobytes()
        wide_population = widened.population_trajectories.layers[layer]
        narrow_population = plain.population_trajectories.layers[layer]
        assert wide_population.index.equals(narrow_population.index)
        assert wide_population.iloc[:, :width].to_numpy().tobytes() == narrow_population.to_numpy().tobytes()
    truth = dict(widened.truth)
    copies = truth.pop("null_feature_copies")["copies"]
    indicators = truth.pop("indicators")
    expected = dict(plain.truth)
    expected_indicators = expected.pop("indicators")
    _assert_equal(truth, expected)
    for label, by_layer in expected_indicators.items():
        for layer, matrix in by_layer.items():
            wide = indicators[label][layer]
            assert wide.shape == (matrix.shape[0] * (1 + copies), matrix.shape[1])
            assert wide[: matrix.shape[0]].tobytes() == matrix.tobytes()
            assert not np.any(wide[matrix.shape[0] :])


# --------------------------------------------------------------------------- #
# 2.1 The setting, its normalization and its validation
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("value", [0, np.int64(0)])
def test_zero_copies_normalize_to_absent(value) -> None:
    assert _params(null_feature_copies=value).null_feature_copies is None
    assert _params(null_feature_copies=value) == _params()


def test_a_numpy_count_is_held_as_an_int() -> None:
    params = _params(null_feature_copies=np.int64(3))
    assert params.null_feature_copies == 3 and type(params.null_feature_copies) is int


@pytest.mark.parametrize("value", [-1, -3, 1.5, 3.0, True, False, "3", float("nan")])
def test_invalid_counts_are_rejected_naming_the_setting(reference, value) -> None:
    with pytest.raises(SemiSyntheticTrajectoryError, match="null_feature_copies"):
        _generate(reference, null_feature_copies=value)


def test_zero_and_absent_give_byte_identical_datasets(reference) -> None:
    absent = _generate(reference, trajectory_mode="orientation", group_effect_size=0.3)
    zero = _generate(reference, trajectory_mode="orientation", group_effect_size=0.3, null_feature_copies=0)
    for layer in LAYERS:
        assert getattr(zero, layer).equals(getattr(absent, layer))
        assert zero.population_trajectories.layers[layer].equals(absent.population_trajectories.layers[layer])
    assert zero.metadata.equals(absent.metadata)
    _assert_equal(zero.truth, absent.truth)
    assert "null_feature_copies" not in zero.truth


# --------------------------------------------------------------------------- #
# 2.2 Drawing the copies
# --------------------------------------------------------------------------- #


def test_three_copies_widen_every_block_by_whole_copies(reference) -> None:
    dataset = _generate(reference, null_feature_copies=3)
    plain = _generate(reference)
    assert {layer: getattr(dataset, layer).shape[1] for layer in LAYERS} == {
        "methylation": 1468,
        "expression": 524,
        "proteomics": 640,
    }
    for layer in LAYERS:
        columns = list(getattr(dataset, layer).columns)
        names = list(getattr(plain, layer).columns)
        assert columns == names + [null_copy_feature_name(name, copy) for copy in (1, 2, 3) for name in names]
        assert len(set(columns)) == len(columns)


CASES: dict[str, dict[str, Any]] = {
    "none": {},
    "orientation_surgery": {"trajectory_mode": "orientation", "group_effect_size": 0.3},
    "magnitude_surgery": {"trajectory_mode": "magnitude", "group_effect_size": 0.5},
    "translation_surgery": {"trajectory_mode": "translation", "group_effect_size": 0.2},
    "stage_span_null_scale": {"construction": "stage_span", "trajectory_mode": "shape", "group_effect_size": 0.5},
    "stage_span_planted_scale": {
        "construction": "stage_span",
        "trajectory_mode": "orientation",
        "group_effect_size": 0.5,
        "span_scale": "planted",
    },
    "stage_span_aligned": {
        "construction": "stage_span",
        "trajectory_mode": "orientation",
        "group_effect_size": 0.5,
        "span_alignment": 90.0,
        "span_support": 20,
    },
    "size_table": {"n_samples": 600, "group_stage_sizes": TABLE},
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_reference_features_are_the_dataset_without_the_setting(reference, case) -> None:
    plain = _generate(reference, **CASES[case])
    widened = _generate(reference, **CASES[case], null_feature_copies=3)
    _assert_reference_part_equal(widened, plain)


def test_widths_are_nested(reference) -> None:
    three = _generate(reference, trajectory_mode="magnitude", group_effect_size=0.5, null_feature_copies=3)
    fifteen = _generate(reference, trajectory_mode="magnitude", group_effect_size=0.5, null_feature_copies=15)
    for layer in LAYERS:
        width = getattr(three, layer).shape[1]
        assert getattr(fifteen, layer).shape[1] == REFERENCE_WIDTHS[layer] * 16
        assert list(getattr(fifteen, layer).columns[:width]) == list(getattr(three, layer).columns)
        prefix = getattr(fifteen, layer).iloc[:, :width].to_numpy()
        assert prefix.tobytes() == getattr(three, layer).to_numpy().tobytes()


def _zero_indicators(reference, n_stages: int) -> dict[str, np.ndarray]:
    return {
        "indicators_methyl": np.zeros((reference.n_cpg, n_stages)),
        "indicators_expr": np.zeros((reference.n_gene, n_stages)),
        "indicators_protein": np.zeros((reference.n_protein, n_stages)),
    }


@pytest.mark.parametrize("copy", [1, 3])
def test_a_copy_is_a_direct_sampling_call_on_its_stream(reference, copy) -> None:
    params = _params(n_samples=600, group_stage_sizes=TABLE, null_feature_copies=3)
    dataset = generate_semisynthetic_trajectory(params, reference=reference)
    rng = np.random.default_rng([params.seed, NULL_COPY_STREAM, copy])
    zeros = _zero_indicators(reference, params.n_stages)
    gen_a = generate_omics(cell_sizes=list(TABLE[0]), rng=rng, reference=reference, **zeros)
    gen_b = generate_omics(cell_sizes=list(TABLE[1]), rng=rng, reference=reference, **zeros)
    for layer in LAYERS:
        width = REFERENCE_WIDTHS[layer]
        block = getattr(dataset, layer).to_numpy()[:, copy * width : (copy + 1) * width]
        expected = np.vstack([getattr(gen_a, layer), getattr(gen_b, layer)])
        assert block.tobytes() == expected.tobytes()
    methylation = dataset.methylation.to_numpy()
    assert np.all((methylation > 0.0) & (methylation < 1.0))


def _analysed(dataset, layer: str) -> np.ndarray:
    values = getattr(dataset, layer).to_numpy()
    return logit(values) if layer == "methylation" else values


def _row_means(dataset, layer: str, group: str) -> np.ndarray:
    frame = dataset.population_trajectories.layers[layer].loc[group]
    stages = dataset.metadata.loc[dataset.metadata["group"] == group, "stage"].astype(str)
    return frame.loc[stages.to_list()].to_numpy()


def _assert_stretched(scaled, plain, group: str, multipliers: np.ndarray) -> None:
    """``scaled``'s rows of ``group`` are ``plain``'s stretched about their population means."""

    groups = plain.metadata["group"].to_numpy()
    for layer in LAYERS:
        rows = _row_means(plain, layer, group)
        expected = rows + multipliers[:, None] * (_analysed(plain, layer)[groups == group] - rows)
        values = getattr(scaled, layer).to_numpy()[groups == group]
        if layer == "methylation":
            np.testing.assert_allclose(values, rev_logit(expected), rtol=0, atol=1e-10)
        else:
            np.testing.assert_allclose(values, expected, rtol=1e-12, atol=1e-12)


def test_group_dispersion_reaches_the_copies(reference) -> None:
    plain = _generate(reference, null_feature_copies=2)
    scaled = _generate(reference, null_feature_copies=2, group_dispersion_scale=2.0)
    groups = plain.metadata["group"].to_numpy()
    for layer in LAYERS:
        assert getattr(scaled, layer).to_numpy()[groups == "A"].tobytes() == (
            getattr(plain, layer).to_numpy()[groups == "A"].tobytes()
        )
    _assert_stretched(scaled, plain, "B", np.full(int((groups == "B").sum()), 2.0))


def test_stage_dispersion_reaches_the_copies(reference) -> None:
    multipliers = (0.5, 1.0, 2.5)
    plain = _generate(reference, null_feature_copies=2)
    scaled = _generate(reference, null_feature_copies=2, stage_dispersion_scale=multipliers)
    for group in ("A", "B"):
        stages = plain.metadata.loc[plain.metadata["group"] == group, "stage"].to_numpy()
        _assert_stretched(scaled, plain, group, np.asarray(multipliers)[stages])


# --------------------------------------------------------------------------- #
# 2.3 Truth, population trajectories and the construction
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("case", sorted(CASES))
def test_null_copy_population_means_are_equal_across_cells(reference, case) -> None:
    dataset = _generate(reference, **CASES[case], null_feature_copies=3)
    for layer in LAYERS:
        width = REFERENCE_WIDTHS[layer]
        population = dataset.population_trajectories.layers[layer]
        assert population.shape[1] == getattr(dataset, layer).shape[1]
        assert list(population.columns) == list(getattr(dataset, layer).columns)
        copies = population.to_numpy()[:, width:]
        assert np.all(copies == copies[0])
        # Each copy's means are the reference base means of the block.
        assert np.array_equal(copies[0, :width], copies[0, 2 * width :])
        for label in ("A", "B"):
            assert dataset.truth["indicators"][label][layer].shape[0] == population.shape[1]


def test_truth_records_the_copies_and_the_feature_counts(reference) -> None:
    truth = _generate(reference, null_feature_copies=3).truth
    assert truth["null_feature_copies"] == {
        "copies": 3,
        "features": {
            "methylation": {"reference": 367, "total": 1468},
            "expression": {"reference": 131, "total": 524},
            "proteomics": {"reference": 160, "total": 640},
        },
    }
    plain = _generate(reference).truth
    assert truth["indicator_counts"] == plain["indicator_counts"]


def test_stage_span_plant_scale_and_geometry_are_unchanged(reference) -> None:
    case = CASES["stage_span_planted_scale"]
    plain = _generate(reference, **case)
    widened = _generate(reference, **case, null_feature_copies=3)
    _assert_equal(widened.truth["stage_span"], plain.truth["stage_span"])
    assert widened.truth["stage_span"]["scale_iterations"] >= 1
    # No copy is planted: B's copy means are A's.
    for layer in LAYERS:
        width = REFERENCE_WIDTHS[layer]
        population = widened.population_trajectories.layers[layer]
        assert np.array_equal(population.loc["A"].to_numpy()[:, width:], population.loc["B"].to_numpy()[:, width:])


def test_out_of_span_direction_keeps_its_support(reference) -> None:
    case = CASES["stage_span_aligned"]
    plain = _generate(reference, **case)
    widened = _generate(reference, **case, null_feature_copies=3)
    out_of_span = widened.truth["stage_span"]["out_of_span"]
    assert out_of_span == plain.truth["stage_span"]["out_of_span"]
    assert out_of_span["support_size"] == 20
    assert out_of_span["available_features"] <= sum(REFERENCE_WIDTHS.values())


@pytest.mark.parametrize("mode", ["orientation", "translation"])
def test_pool_limited_surgery_and_headroom_are_unchanged(reference, mode) -> None:
    case = {"trajectory_mode": mode, "group_effect_size": 0.4, "surgery_censoring": "clamp"}
    plain = _generate(reference, **case)
    widened = _generate(reference, **case, null_feature_copies=3)
    _assert_equal(widened.truth["transform"], plain.truth["transform"])
    assert expected_surgery_headroom(_params(**case, null_feature_copies=3)) == expected_surgery_headroom(
        _params(**case)
    )


def test_truth_drivers_align_and_never_mark_a_copy(reference) -> None:
    dataset = _generate(reference, trajectory_mode="orientation", group_effect_size=0.3, null_feature_copies=3)
    names = [f"{layer}__{column}" for layer in LAYERS for column in getattr(dataset, layer).columns]
    drivers = derive_truth_driver_features(dataset, feature_names=names, stage_levels=["0", "1", "2"])
    is_copy = np.array([".null" in name for name in names])
    assert drivers.available and drivers.global_mask.shape == (len(names),)
    assert drivers.global_mask[~is_copy].any()
    assert not drivers.global_mask[is_copy].any()


def test_population_null_mask_marks_every_copy(reference) -> None:
    isc = _script("interaction_scan_check")
    dataset = _generate(
        reference, construction="stage_span", trajectory_mode="shape", group_effect_size=0.5, null_feature_copies=3
    )
    names = [f"{layer}__{column}" for layer in LAYERS for column in getattr(dataset, layer).columns]
    mask = isc.population_null_mask(dataset, names, "group", 1e-9)
    is_copy = np.array([".null" in name for name in names])
    assert mask is not None and mask[is_copy].all()
    assert not mask[~is_copy].all()


# --------------------------------------------------------------------------- #
# 2.4 Identifiers
# --------------------------------------------------------------------------- #


def test_the_count_changes_the_cell_identity_and_only_a_set_count_is_recorded() -> None:
    from motco.simulations.grid import _to_jsonable, make_simulation_cell, parameter_signature

    absent = make_simulation_cell(phase="p", generator_params=_params())
    zero = make_simulation_cell(phase="p", generator_params=_params(null_feature_copies=0))
    three = make_simulation_cell(phase="p", generator_params=_params(null_feature_copies=3))
    assert zero.cell_id == absent.cell_id and parameter_signature(zero) == parameter_signature(absent)
    assert three.cell_id != absent.cell_id
    assert parameter_signature(three) != parameter_signature(absent)
    assert "null_feature_copies" not in _to_jsonable(absent.generator_params)
    assert _to_jsonable(three.generator_params)["null_feature_copies"] == 3


def test_a_type_i_grid_keeps_the_count() -> None:
    from motco.simulations.grid import enumerate_type_i_grid

    params = _params(
        construction="stage_span", trajectory_mode="shape", group_effect_size=0.5, null_feature_copies=3
    )
    grid = enumerate_type_i_grid(baseline_generator_params=params, axes={"generator.group_ratio": [0.5, 0.7]})
    assert grid.cells
    for cell in grid.cells:
        assert cell.generator_params.trajectory_mode == "none"
        assert cell.generator_params.construction is None
        assert cell.generator_params.null_feature_copies == 3


# --------------------------------------------------------------------------- #
# 2.5 The evaluation on a widened dataset, end to end
# --------------------------------------------------------------------------- #

FAST_CV = {"n_repeats": 1, "cv2_splits": 3, "cv1_splits": 3, "max_components": 6}


@pytest.mark.parametrize(
    ("layers", "n_features"), [(None, 2632), (["methylation"], 1468)], ids=["three_blocks", "methylation"]
)
def test_widened_evaluation_runs_end_to_end(reference, layers, n_features) -> None:
    from motco.simulations.evaluation import (
        SimulationEvaluationParams,
        evaluate_semisynthetic_trajectory,
        integrate_semisynthetic_dataset,
    )
    from motco.stats.interaction import interaction_feature_scan, interaction_split_test

    ssc = _script("span_split_check")
    dataset = _generate(
        reference, n_samples=90, trajectory_mode="orientation", group_effect_size=0.3, null_feature_copies=3
    )
    integration = dict(FAST_CV) if layers is None else {**FAST_CV, "layers": layers}
    params = SimulationEvaluationParams(
        integration_method="pls",
        integration_params=integration,
        permutations=19,
        seed=5,
        orientation_estimator="net_displacement",
        min_components=2,
        span_capture=True,
    )
    latent = integrate_semisynthetic_dataset(dataset, params)
    assert latent.artifacts is not None and latent.artifacts.features.shape[1] == n_features
    result = evaluate_semisynthetic_trajectory(dataset, params, latent=latent)
    capture = result.realized_geometry["span_capture"]
    assert capture["n_features"] == n_features
    assert 0.0 <= capture["pooled_stage"] <= 1.0
    assert set(result.p_values) == {"delta", "angle", "shape"}

    features, basis, full, reduced = ssc.split_inputs(dataset, latent, params)
    assert features.shape == (90, n_features)
    split = interaction_split_test(features, full, reduced, basis, permutations=19, seed=5)
    assert set(split.parts) == {"total", "span", "complement"}
    scan = interaction_feature_scan(features, full, reduced, permutations=19, seed=5)
    assert scan.n_features == n_features
    assert 0.0 < scan.p_value_global <= 1.0
