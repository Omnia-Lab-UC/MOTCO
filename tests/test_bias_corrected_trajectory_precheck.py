"""``scripts/bias_corrected_trajectory_precheck.py``: the Gram route, the noise excess, the rule and one unit.

The estimator is checked on Gaussian data with known means; the rule on hand-built records. One real unit of the
latent-space comparison is regenerated to exercise the identity checks.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from motco.simulations.evaluation import build_simulation_trajectory_design
from motco.stats.trajectory import estimate_difference


def _script(name: str):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


bc = _script("bias_corrected_trajectory_precheck")
lsc = bc.lsc

CELL_SIZES = ((6, 5, 9), (4, 7, 5))


def _design(cell_sizes=CELL_SIZES):
    rows = [
        {"group": group, "stage": f"s{stage}"}
        for group, sizes in zip(("A", "B"), cell_sizes)
        for stage, size in enumerate(sizes)
        for _ in range(size)
    ]
    metadata = pd.DataFrame(rows)
    return metadata, build_simulation_trajectory_design(metadata)


def _cell_index(metadata: pd.DataFrame) -> np.ndarray:
    """Each row's LS-mean row: group-major, stage-minor."""

    return (metadata["group"].map({"A": 0, "B": 1}) * 3 + metadata["stage"].str[1:].astype(int)).to_numpy()


def test_gram_statistics_match_the_harness() -> None:
    metadata, design = _design()
    rng = np.random.default_rng(11)
    Y = rng.normal(size=(len(metadata), 40)) + rng.normal(size=(6, 40))[_cell_index(metadata)]
    deltas, angles, shapes = estimate_difference(
        Y, design.model_full, design.ls_means, design.contrast, orientation_estimator="net_displacement"
    )
    estimate = bc.ls_mean_gram(Y, design.model_full, design.ls_means)
    got = bc.gram_statistics(estimate.gram, design.contrast)
    assert got["delta"] == pytest.approx(deltas[0, 1], rel=1e-10)
    assert got["angle"] == pytest.approx(angles[0, 1], abs=1e-8)
    assert got["shape"] == pytest.approx(shapes[0, 1], abs=1e-8)
    assert got["negative_steps"] == 0 and not got["cosine_clipped"] and not got["shape_projected"]


def test_gram_statistics_ignore_a_common_offset() -> None:
    means = np.random.default_rng(3).normal(size=(6, 12))
    contrast = [[0, 1, 2], [3, 4, 5]]
    base = bc.gram_statistics(means @ means.T, contrast)
    shifted = means + 7.0
    moved = bc.gram_statistics(shifted @ shifted.T, contrast)
    for key in ("delta", "angle", "shape"):
        assert moved[key] == pytest.approx(base[key], abs=1e-9)


def test_one_trace_is_the_residual_mean_square_over_cell_sizes() -> None:
    metadata, design = _design()
    Y = np.random.default_rng(5).normal(size=(len(metadata), 30))
    estimate = bc.ls_mean_gram(Y, design.model_full, design.ls_means)
    cells = _cell_index(metadata)
    rss = sum(((Y[cells == c] - Y[cells == c].mean(axis=0)) ** 2).sum() for c in range(6))
    trace = rss / (len(metadata) - 6)
    assert estimate.traces == pytest.approx((trace,))
    sizes = np.array([n for row in CELL_SIZES for n in row], dtype=float)
    assert estimate.noise == pytest.approx(np.diag(trace / sizes), abs=1e-10)
    assert estimate.corrected == pytest.approx(estimate.gram - estimate.noise)


def test_group_strata_give_each_group_its_own_trace() -> None:
    metadata, design = _design()
    Y = np.random.default_rng(6).normal(size=(len(metadata), 30))
    Y[metadata["group"].to_numpy() == "B"] *= 3.0
    estimate = bc.ls_mean_gram(Y, design.model_full, design.ls_means, strata=metadata["group"].to_numpy())
    cells = _cell_index(metadata)
    expected = []
    for group_cells, sizes in zip(((0, 1, 2), (3, 4, 5)), CELL_SIZES):
        rss = sum(((Y[cells == c] - Y[cells == c].mean(axis=0)) ** 2).sum() for c in group_cells)
        expected.append(rss / (sum(sizes) - 3))
    assert estimate.traces == pytest.approx(tuple(expected))
    sizes = np.array([n for row in CELL_SIZES for n in row], dtype=float)
    assert estimate.noise == pytest.approx(np.diag(np.repeat(expected, 3) / sizes), abs=1e-10)


def test_one_stratum_is_the_pooled_correction() -> None:
    metadata, design = _design()
    Y = np.random.default_rng(7).normal(size=(len(metadata), 20))
    pooled = bc.ls_mean_gram(Y, design.model_full, design.ls_means)
    one = bc.ls_mean_gram(Y, design.model_full, design.ls_means, strata=["x"] * len(metadata))
    assert one.traces == pytest.approx(pooled.traces)
    assert one.noise == pytest.approx(pooled.noise)


def test_strata_and_rank_are_validated() -> None:
    metadata, design = _design()
    Y = np.zeros((len(metadata), 4))
    with pytest.raises(ValueError, match="labels"):
        bc.ls_mean_gram(Y, design.model_full, design.ls_means, strata=["x"])
    deficient = np.column_stack([design.model_full, design.model_full[:, 0]])
    with pytest.raises(ValueError, match="full column rank"):
        bc.ls_mean_gram(Y, deficient, np.column_stack([design.ls_means, design.ls_means[:, 0]]))


@pytest.mark.parametrize("scale_second", [1.0, 3.0])
def test_the_corrected_gram_is_unbiased(scale_second: float) -> None:
    """Over draws the corrected Gram averages the population Gram; one trace fails when the groups' noise differs."""

    metadata, design = _design()
    rng = np.random.default_rng(2043)
    p = 25
    means = rng.normal(size=(6, p))
    mixing = rng.normal(size=(p, p)) / np.sqrt(p)  # correlated features
    cells = _cell_index(metadata)
    stretch = np.where(metadata["group"].to_numpy() == "B", scale_second, 1.0)[:, None]
    truth = means @ means.T
    draws = 1500
    totals = {name: np.zeros(6) for name in ("uncorrected", "pooled", "group")}
    squares = {"group": np.zeros(6)}
    for _ in range(draws):
        Y = means[cells] + stretch * (rng.normal(size=(len(metadata), p)) @ mixing)
        pooled = bc.ls_mean_gram(Y, design.model_full, design.ls_means)
        group = bc.ls_mean_gram(Y, design.model_full, design.ls_means, strata=metadata["group"].to_numpy())
        totals["uncorrected"] += np.diag(pooled.gram)
        totals["pooled"] += np.diag(pooled.corrected)
        totals["group"] += np.diag(group.corrected)
        squares["group"] += np.diag(group.corrected) ** 2
    mean_group = totals["group"] / draws
    standard_error = np.sqrt((squares["group"] / draws - mean_group**2) / draws)
    assert np.all(np.abs(mean_group - np.diag(truth)) < 4.5 * standard_error)
    assert np.all(totals["uncorrected"] / draws - np.diag(truth) > 4.5 * standard_error)
    pooled_gap = totals["pooled"] / draws - np.diag(truth)
    if scale_second == 1.0:
        assert np.all(np.abs(pooled_gap) < 4.5 * standard_error)
    else:
        assert np.all(pooled_gap[:3] < -4.5 * standard_error[:3])  # the narrower group is over-corrected
        assert np.all(pooled_gap[3:] > 4.5 * standard_error[3:])  # the wider one under-corrected


def test_a_negative_squared_net_displacement_leaves_the_angle_unavailable() -> None:
    gram = np.eye(6)
    noise = 3.0 * np.eye(6)
    got = bc.gram_statistics(gram - noise, [[0, 1, 2], [3, 4, 5]])
    assert got["angle"] is None and got["cosine"] is None
    assert got["negative_steps"] == 4
    assert got["path_lengths"] == [0.0, 0.0]


def test_a_cosine_beyond_one_is_clipped_and_counted() -> None:
    means = np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [0.0, 1.0], [1.0, 1.0], [2.0, 1.0]])
    noise = np.zeros((6, 6))
    noise[0, 0] = noise[5, 5] = 0.5  # shrinks both squared net displacements, not their inner product
    got = bc.gram_statistics(means @ means.T - noise, [[0, 1, 2], [3, 4, 5]])
    assert got["cosine"] > 1.0 and got["cosine_clipped"]
    assert got["angle"] == 0.0


def _record(cell: str, replicate: int, *, population: float, corrected: float | None, uncorrected: float) -> dict:
    def estimate(angle):
        return {
            "angle": angle, "cosine_clipped": False, "delta": 0.0, "signed_delta": 0.0, "negative_steps": 0,
            "path_lengths": [1.0, 1.0], "shape": 0.1, "shape_projected": False, "squared_net": [1.0, 1.0],
        }

    gaps = {"delta": 0.0, "angle": 0.0, "shape": 0.0}
    return {
        "block": bc.COMPARISON_BLOCK, "design": bc.JUDGED_DESIGN, "cell": cell, "replicate": replicate,
        "population": estimate(population), "population_harness": {"angle": population},
        "traces": {"pooled": 1.0, "group": [1.0, 1.0], "noise_net": [0.5, 0.25]},
        "estimates": {
            "uncorrected": estimate(uncorrected), "corrected": estimate(corrected),
            "corrected_group": estimate(corrected),
        },
        "identity": {"uncorrected": gaps, "population": gaps},
    }


def _records(corrected_error: float, uncorrected_error: float, *, unavailable: int = 0) -> list[dict]:
    rng = np.random.default_rng(1)
    records = []
    for cell in bc.JUDGED_CELLS:
        for replicate in range(40):
            noise = float(rng.normal(scale=0.5))
            records.append(
                _record(
                    cell, replicate, population=45.0,
                    corrected=None if replicate < unavailable else 45.0 + corrected_error + noise,
                    uncorrected=45.0 + uncorrected_error + noise,
                )
            )
    return records


@pytest.fixture(scope="module")
def settings() -> dict:
    return lsc.load_settings(bc.PARENT_DIR)


def test_the_rule_labels(settings) -> None:
    def verdict(records):
        summary = bc.summarize(records, settings, smoke=True)
        return {cell: row["measures"] for cell, row in summary["judged"].items()}, summary

    measures, summary = verdict(_records(0.5, 7.0))
    assert all(measures.values()) and summary["verdict"] == "smoke"
    assert summary["judged"]["orient_e0.5_phi0"]["margin_degrees"] == pytest.approx(4.5)
    assert summary["level"] == pytest.approx(0.05 / 4)
    biased, summary = verdict(_records(5.0, 7.0))
    assert not any(biased.values()) and not summary["judged"]["orient_e0.5_phi0"]["passes_bias"]
    no_gain, summary = verdict(_records(3.0, 1.0))
    assert not any(no_gain.values()) and not summary["judged"]["orient_e0.5_phi0"]["passes_gain"]
    rare, summary = verdict(_records(0.5, 7.0, unavailable=3))
    assert not any(rare.values()) and not summary["judged"]["orient_e0.5_phi0"]["passes_availability"]


def test_the_verdict_needs_the_committed_population_angle(settings, monkeypatch) -> None:
    records = _records(0.5, 7.0)
    monkeypatch.setattr(bc, "committed_population_angle", lambda design, cell: "45")
    assert bc.summarize(records, settings, smoke=False)["verdict"] == "corrected_measures"
    assert bc.summarize(_records(5.0, 7.0), settings, smoke=False)["verdict"] == "no_measurement"
    monkeypatch.setattr(bc, "committed_population_angle", lambda design, cell: "44.9")
    assert bc.summarize(records, settings, smoke=False)["verdict"] == "reproduction_failed"


def test_the_committed_reference_is_read_as_printed() -> None:
    assert bc.committed_population_angle("n200", "orient_e0.5_phi0") == "45.1215"
    assert bc.committed_population_angle("n200", "orient_e0.5_phi90") == "41.6501"


def test_the_cell_table_has_a_row_per_cell_and_estimator() -> None:
    rows = bc.cell_table(_records(0.5, 7.0, unavailable=2))
    assert len(rows) == len(bc.JUDGED_CELLS) * len(bc.ESTIMATORS)
    assert set(rows[0]) == set(bc.TABLE_COLUMNS)
    corrected = next(row for row in rows if row["estimator"] == "corrected")
    assert corrected["angle_available"] == 38 and corrected["units"] == 40
    assert corrected["net_signal_to_noise_median"] == pytest.approx(2.0)


def test_jobs_cover_the_comparison_and_the_dispersion_block(settings) -> None:
    jobs = bc.enumerate_jobs(settings, 2)
    assert len(jobs) == 3 * 14 * 2 + len(bc.DISPERSION_CELLS) * 2
    assert jobs[0] == (bc.COMPARISON_BLOCK, "n200", "anchor", 0)
    assert jobs[-1] == (bc.DISPERSION_BLOCK, bc.DISPERSION_DESIGN, bc.DISPERSION_CELLS[-1], 1)


@pytest.mark.parametrize("block", [bc.COMPARISON_BLOCK, bc.DISPERSION_BLOCK])
def test_one_unit_reproduces_the_harness_statistics(settings, block: str) -> None:
    """The unit passes its own identity checks; in the dispersion block the second group's trace is wider."""

    record = bc.evaluate_unit(block, "n200", "anchor", 0, settings)
    assert record["n_samples"] == 200 and record["n_features"] == 498
    assert record["cell_sizes"] == [[34, 34, 33], [33, 33, 33]]
    assert record["population"]["angle"] == pytest.approx(0.0, abs=1e-4)
    assert set(record["estimates"]) == set(bc.ESTIMATORS)
    first, second = record["traces"]["group"]
    if block == bc.COMPARISON_BLOCK:
        assert second / first == pytest.approx(1.0, abs=0.3)
    else:
        assert second / first > 2.0
