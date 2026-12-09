"""Bias-corrected full-space estimates in the real-data entry point (``corrected_estimates``)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

import motco.analysis as analysis_module
from motco.analysis import (
    CORRECTED_ESTIMATE_TRACES,
    SparsitySettings,
    TrajectoryAnalysisError,
    TrajectoryAnalysisParams,
    _trajectory_inputs,
    analyze_trajectories,
    write_analysis_outputs,
)
from motco.analysis import _json_safe as json_safe
from motco.simulations.evaluation import AttributionDiagnosticSettings
from motco.stats.corrected import estimate_corrected_difference
from motco.stats.trajectory import estimate_difference
from tests.test_analysis import STAGES, make_dataset, make_real_like, with_covariates

PERMUTATIONS = 19
SIX_COVARIATES = ["age", "pmi", "rin", "bmi", "education_level", "batch"]


def _no_fit(*args, **kwargs):
    raise AssertionError("the setting must be rejected before any fitting")


def _params(**kwargs) -> TrajectoryAnalysisParams:
    kwargs.setdefault("seed", 3)
    kwargs.setdefault("forced_components", 3)
    return TrajectoryAnalysisParams(**kwargs)


def _six_covariate_dataset(**kwargs):
    """Four numeric and two categorical covariates on the three-stage design."""

    metadata, blocks = with_covariates(**kwargs)
    rng = np.random.default_rng(21)
    n = metadata.shape[0]
    metadata["rin"] = rng.uniform(5.0, 9.0, size=n)
    metadata["bmi"] = 26.0 + 3.0 * rng.normal(size=n)
    metadata["batch"] = rng.choice(["b1", "b2"], size=n)
    return make_dataset(
        metadata, blocks, covariate_cols=SIX_COVARIATES, categorical_covariates=["education_level", "batch"]
    )


def _strata(dataset, trace: str):
    groups = dataset.metadata[dataset.group_col].astype(str).to_numpy()
    stages = dataset.metadata[dataset.stage_col].astype(str).to_numpy()
    if trace == "pooled":
        return None
    if trace == "group":
        return groups
    return np.asarray([f"{group} × {stage}" for group, stage in zip(groups, stages)], dtype=object)


def _primitive_block(dataset, params: TrajectoryAnalysisParams) -> dict:
    inputs = _trajectory_inputs(dataset, params)
    estimate = estimate_corrected_difference(
        inputs.features.to_numpy(dtype=float),
        inputs.model_full,
        inputs.ls_means,
        inputs.design.contrast,
        strata=_strata(dataset, params.corrected_estimates),
    )
    return json_safe(estimate.to_dict())


def _estimator_part(block: dict) -> dict:
    return {key: value for key, value in block.items() if key not in ("trace", "metric", "group_levels")}


def _keys(payload) -> list[str]:
    if isinstance(payload, dict):
        return [*payload, *(key for value in payload.values() for key in _keys(value))]
    if isinstance(payload, list):
        return [key for value in payload for key in _keys(value)]
    return []


# ── The setting and its rejections (task 2.1) ────────────────────────────────


@pytest.mark.parametrize("trace", CORRECTED_ESTIMATE_TRACES)
def test_the_setting_is_recorded_in_the_params_only_when_set(trace: str) -> None:
    assert CORRECTED_ESTIMATE_TRACES == ("pooled", "group", "cell")
    assert TrajectoryAnalysisParams(corrected_estimates=trace).to_dict()["corrected_estimates"] == trace
    assert "corrected_estimates" not in TrajectoryAnalysisParams().to_dict()


@pytest.mark.parametrize("value", ["stage", "Pooled", ""])
def test_unknown_values_are_rejected(value: str) -> None:
    with pytest.raises(
        TrajectoryAnalysisError,
        match=rf"Unknown corrected_estimates '{value}'; allowed: \['pooled', 'group', 'cell'\] or None",
    ):
        TrajectoryAnalysisParams(corrected_estimates=value)


def test_the_pc1_estimator_is_rejected() -> None:
    with pytest.raises(
        TrajectoryAnalysisError,
        match=r"corrected_estimates='group' cannot be combined with orientation_estimator='pc1': the corrected "
        "angle is the net-displacement angle",
    ):
        TrajectoryAnalysisParams(corrected_estimates="group", orientation_estimator="pc1")


def test_a_cell_under_three_samples_is_rejected_before_any_fitting(monkeypatch) -> None:
    metadata, blocks = make_real_like()
    last = (metadata["Sex"] == "M") & (metadata["ADNC"] == STAGES[-1])
    keep = ~last | (metadata.groupby(["Sex", "ADNC"]).cumcount() < 2)
    small = make_dataset(
        metadata[keep].reset_index(drop=True), {name: frame[keep.to_numpy()] for name, frame in blocks.items()}
    )
    monkeypatch.setattr(analysis_module, "fit_pls_latent_space", _no_fit)
    monkeypatch.setattr(analysis_module, "_trajectory_inputs", _no_fit)
    with pytest.raises(
        TrajectoryAnalysisError,
        match=rf"corrected_estimates='cell' needs at least 3 samples in every group × stage cell.*"
        rf"cell \('M', '{STAGES[-1]}'\) has 2",
    ):
        analyze_trajectories(small, _params(corrected_estimates="cell"))


def test_the_rejections_of_the_params_come_before_any_fitting(monkeypatch) -> None:
    monkeypatch.setattr(analysis_module, "fit_pls_latent_space", _no_fit)
    monkeypatch.setattr(analysis_module, "_trajectory_inputs", _no_fit)
    with pytest.raises(TrajectoryAnalysisError, match="Unknown corrected_estimates"):
        analyze_trajectories(make_dataset(), TrajectoryAnalysisParams(corrected_estimates="stage"))


# ── The record block (task 2.2) ──────────────────────────────────────────────


@pytest.mark.parametrize("trace", CORRECTED_ESTIMATE_TRACES)
def test_the_block_is_the_primitive_on_the_analysis_inputs(trace: str) -> None:
    dataset = _six_covariate_dataset()
    params = _params(corrected_estimates=trace)
    record = analyze_trajectories(dataset, params).record
    block = record["corrected_estimates"]
    assert _estimator_part(block) == _primitive_block(dataset, params)
    assert block["trace"] == trace and block["metric"] == "standardized"
    assert block["group_levels"] == record["design"]["group_levels"] == ["F", "M"]
    assert record["params"]["corrected_estimates"] == trace
    # The full model holds the six covariates, appended to the group × stage design.
    inputs = _trajectory_inputs(dataset, params)
    assert inputs.model_full.shape[1] == 6 + len(record["covariates"]["design_columns"])
    assert len(record["covariates"]["columns"]) == 6
    keys = list(record)
    assert keys.index("corrected_estimates") == keys.index("measurement") + 1
    assert keys.index("corrected_estimates") == keys.index("params") - 1


def test_the_block_follows_the_split_test_and_the_scan() -> None:
    record = analyze_trajectories(
        make_dataset(),
        _params(corrected_estimates="pooled", span_split_test=True, interaction_scan=True),
    ).record
    keys = list(record)
    position = keys.index("corrected_estimates")
    assert keys[position - 3 : position + 2] == [
        "measurement", "span_split", "interaction_scan", "corrected_estimates", "params"
    ]


def test_record_contents() -> None:
    dataset = make_dataset()
    record = analyze_trajectories(dataset, _params(corrected_estimates="pooled")).record
    block = record["corrected_estimates"]
    assert block["n_features"] == 25 and block["n_samples"] == 48
    assert block["traces"] == [{"stratum": None, "n_samples": 48, "trace": block["traces"][0]["trace"]}]
    assert block["traces"][0]["trace"] > 0.0
    assert block["level"] == 0.95 and block["resolution_floor"] == 2.0
    assert block["noise_effective_df"] >= 1.0
    assert {"zeroed_steps", "cosine_clipped", "shape_projected"} <= set(block)
    assert len(block["groups"]) == 2
    for group in block["groups"]:
        assert set(group["path_length"]) == {
            "uncorrected", "corrected", "resolved", "reason", "standard_error", "interval"
        }
        net = group["squared_net_displacement"]
        assert set(net) == {"corrected", "standard_error", "ratio", "resolved", "noise"}
        assert net["noise"] > 0.0 and net["ratio"] == pytest.approx(net["corrected"] / net["standard_error"])
        assert len(group["squared_steps"]) == len(STAGES) - 1
        assert min(step["ratio"] for step in group["squared_steps"]) > 0.0
    for name in ("signed_difference", "delta", "angle", "shape"):
        statistic = block[name]
        assert statistic["resolved"] is True and statistic["reason"] is None
        assert statistic["uncorrected"] is not None and statistic["corrected"] is not None
        lower, upper = statistic["interval"]
        assert lower <= statistic["corrected"] <= upper
    assert set(block["angle"]["cosine"]) == {"uncorrected", "corrected", "standard_error"}


@pytest.mark.parametrize("trace", ["group", "cell"])
def test_the_traces_name_their_strata(trace: str) -> None:
    dataset = make_dataset()
    block = analyze_trajectories(dataset, _params(corrected_estimates=trace)).record["corrected_estimates"]
    expected = (
        ["F", "M"] if trace == "group" else sorted(f"{group} × {stage}" for group in "FM" for stage in STAGES)
    )
    assert [entry["stratum"] for entry in block["traces"]] == expected
    assert [entry["n_samples"] for entry in block["traces"]] == [48 // len(expected)] * len(expected)


def test_the_uncorrected_values_are_the_full_space_statistics() -> None:
    dataset = _six_covariate_dataset()
    params = _params(corrected_estimates="cell")
    block = analyze_trajectories(dataset, params).record["corrected_estimates"]
    inputs = _trajectory_inputs(dataset, params)
    deltas, angles, shapes = estimate_difference(
        inputs.features.to_numpy(dtype=float),
        inputs.model_full,
        inputs.ls_means,
        inputs.design.contrast,
        orientation_estimator="net_displacement",
    )
    assert block["delta"]["uncorrected"] == pytest.approx(deltas[0, 1], rel=1e-8)
    assert block["angle"]["uncorrected"] == pytest.approx(angles[0, 1], abs=1e-4)
    assert block["shape"]["uncorrected"] == pytest.approx(shapes[0, 1], abs=1e-6)


def _other_outputs(result) -> dict:
    record = {
        key: value
        for key, value in result.record.items()
        if key not in ("corrected_estimates", "params", "measurement")
    }
    record["measurement"] = {k: v for k, v in result.record["measurement"].items() if k != "runtime_seconds"}
    record["params"] = {k: v for k, v in result.record["params"].items() if k != "corrected_estimates"}
    # The attribution record times itself; everything else in it is compared.
    record["attribution"] = {k: v for k, v in result.record["attribution"].items() if k != "runtime"}
    return record


@pytest.mark.parametrize(
    "extra",
    [
        {},
        {"span_split_test": True, "interaction_scan": True},
        {"attribution": AttributionDiagnosticSettings(enabled=True, bootstrap_replicates=10, bootstrap_seed=2)},
        {"residual_correction": "df", "permutation_strata": "stage"},
        {"sparsity": SparsitySettings("block", (0.5,))},
        {"latent_coordinates": "predictive_orthonormal"},
    ],
    ids=["plain", "split_and_scan", "attribution", "null_settings", "sparsity", "coordinates"],
)
def test_every_other_output_is_unchanged(extra: dict) -> None:
    dataset = make_dataset()
    plain = analyze_trajectories(dataset, _params(permutations=PERMUTATIONS, **extra))
    with_block = analyze_trajectories(dataset, _params(permutations=PERMUTATIONS, corrected_estimates="cell", **extra))
    assert "corrected_estimates" not in plain.record and "corrected_estimates" not in plain.record["params"]
    assert _other_outputs(with_block) == _other_outputs(plain)
    assert with_block.record["p_values"] == plain.record["p_values"]
    assert with_block.record["null_summary"] == plain.record["null_summary"]
    assert with_block.record["latent"]["selected_lv"] == plain.record["latent"]["selected_lv"]
    assert with_block.latent_scores.equals(plain.latent_scores)
    assert with_block.pls_loadings.equals(plain.pls_loadings)
    assert with_block.stage_means.equals(plain.stage_means)
    if plain.interaction_scan is not None:
        assert with_block.interaction_scan.equals(plain.interaction_scan)
    assert not any("p_value" in key for key in _keys(with_block.record["corrected_estimates"]))


def test_the_cross_validated_fit_is_unchanged() -> None:
    dataset = make_dataset()
    cv = {"cv2_splits": 3, "cv1_splits": 2, "n_repeats": 2, "max_components": 5}
    plain = analyze_trajectories(dataset, TrajectoryAnalysisParams(**cv))
    with_block = analyze_trajectories(dataset, TrajectoryAnalysisParams(corrected_estimates="group", **cv))
    assert with_block.record["latent"] == plain.record["latent"]
    assert with_block.latent_scores.equals(plain.latent_scores)


def test_the_block_needs_no_permutation() -> None:
    dataset = make_dataset()
    without = analyze_trajectories(dataset, _params(corrected_estimates="group", permutations=0)).record
    drawn = analyze_trajectories(dataset, _params(corrected_estimates="group", permutations=PERMUTATIONS)).record
    assert without["p_values"] == {} and set(drawn["p_values"]) == {"delta", "angle", "shape"}
    assert without["corrected_estimates"] == drawn["corrected_estimates"]
    for name in ("signed_difference", "delta", "angle", "shape"):
        assert without["corrected_estimates"][name]["interval"] is not None
    assert not any("p_value" in key for key in _keys(without["corrected_estimates"]))


def test_block_weighting_sets_the_metric() -> None:
    dataset = make_dataset()
    params = _params(corrected_estimates="pooled", block_weighting="equal_variance")
    block = analyze_trajectories(dataset, params).record["corrected_estimates"]
    assert block["metric"] == "standardized, block-weighted (equal_variance)"
    assert _estimator_part(block) == _primitive_block(dataset, params)
    unweighted = analyze_trajectories(dataset, _params(corrected_estimates="pooled")).record["corrected_estimates"]
    # The weights rescale the blocks, so the lengths are in another metric.
    assert block["traces"][0]["trace"] != unweighted["traces"][0]["trace"]
    assert block["groups"][0]["path_length"]["uncorrected"] != unweighted["groups"][0]["path_length"]["uncorrected"]


def test_latent_adjustment_leaves_the_block_unchanged() -> None:
    dataset = _six_covariate_dataset()
    plain = analyze_trajectories(dataset, _params(corrected_estimates="cell")).record
    adjusted = analyze_trajectories(
        dataset, _params(corrected_estimates="cell", covariate_latent_adjustment="stage")
    ).record
    assert "latent_adjustment" in adjusted and "latent_adjustment" not in plain
    assert adjusted["corrected_estimates"] == plain["corrected_estimates"]


def test_an_unresolved_step_is_recorded_with_its_reason() -> None:
    # No stage signal between the first two stages: that step is not above its noise.
    rng = np.random.default_rng(31)
    rows, values = [], []
    for stage_index, stage in enumerate(STAGES):
        for group_index, group in enumerate(("F", "M")):
            for replicate in range(8):
                rows.append((f"{group}_{stage}_{replicate}", group, stage))
                shift = 0.0 if stage_index < 2 else 3.0 + group_index
                values.append(shift + rng.normal(size=30))
    ids = [row[0] for row in rows]
    metadata = pd.DataFrame({"donor": ids, "Sex": [row[1] for row in rows], "ADNC": [row[2] for row in rows]})
    blocks = {"rna": pd.DataFrame(np.asarray(values), index=ids, columns=[f"g{j}" for j in range(30)])}
    record = analyze_trajectories(make_dataset(metadata, blocks), _params(corrected_estimates="pooled")).record
    block = record["corrected_estimates"]
    weakest = [group["squared_steps"][0] for group in block["groups"]]
    assert not any(step["resolved"] for step in weakest)
    for statistic in (block["signed_difference"], block["delta"], block["shape"]):
        assert statistic["resolved"] is False
        assert statistic["corrected"] is None and statistic["interval"] is None
        assert "squared stage step 1 of group 1 is not resolved" in statistic["reason"]
        assert statistic["uncorrected"] is not None
    assert block["angle"]["resolved"] is True and block["angle"]["interval"] is not None
    json.dumps(record, allow_nan=False)


def test_two_blocks_of_five_thousand_features() -> None:
    rng = np.random.default_rng(41)
    metadata, _ = make_real_like()
    ids = metadata["donor"].tolist()
    stage = metadata["ADNC"].map({name: index for index, name in enumerate(STAGES)}).to_numpy(dtype=float)
    blocks = {
        name: pd.DataFrame(
            rng.normal(size=(len(ids), 5000)) + 0.3 * stage[:, None],
            index=ids,
            columns=[f"{name}{j}" for j in range(5000)],
        )
        for name in ("rna", "atac")
    }
    record = analyze_trajectories(
        make_dataset(metadata, blocks), _params(corrected_estimates="pooled", forced_components=2)
    ).record
    block = record["corrected_estimates"]
    assert block["n_features"] == 10000
    assert [entry["n_samples"] for entry in block["traces"]] == [48]
    assert record["params"]["corrected_estimates"] == "pooled"


def test_written_record_carries_the_block(tmp_path) -> None:
    result = analyze_trajectories(make_dataset(), _params(corrected_estimates="cell"))
    paths = write_analysis_outputs(result, tmp_path / "out")
    written = json.loads(paths["result"].read_text())
    assert written["corrected_estimates"] == result.record["corrected_estimates"]
    assert set(paths) == {"result", "latent_scores", "pls_loadings", "stage_means"}
