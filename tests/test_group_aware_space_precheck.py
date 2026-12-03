"""``scripts/group_aware_space_precheck.py``: the span geometry, the rule's labels and one unit.

The geometry is checked on spans with known principal angles; the rule on hand-built records. Two real units of
the latent-space comparison are regenerated to exercise the identity checks against the harness's merged basis.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest


def _script(name: str):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


ga = _script("group_aware_space_precheck")
lsc = ga.lsc


def _plane_pair(theta: float, n_features: int = 12) -> tuple[np.ndarray, np.ndarray]:
    """Two planes sharing their first axis, the second axes ``theta`` degrees apart."""

    axes = np.eye(n_features)
    radians = math.radians(theta)
    first = axes[:, [0, 1]]
    second = np.column_stack([axes[:, 0], math.cos(radians) * axes[:, 1] + math.sin(radians) * axes[:, 2]])
    return first, second


@pytest.mark.parametrize("theta", [0.5, 12.0, 45.0, 90.0])
def test_principal_angles_of_two_planes_sharing_an_axis(theta: float) -> None:
    first, second = _plane_pair(theta)
    angles = ga.principal_angles(first, second)
    assert angles == pytest.approx([0.0, theta], abs=1e-6)
    # Any basis of the same spans gives the same angles.
    mixed = second @ np.array([[2.0, 1.0], [0.5, -3.0]])
    assert ga.principal_angles(first, mixed) == pytest.approx(angles, abs=1e-5)


def test_principal_angles_of_an_empty_span_are_none() -> None:
    first, _ = _plane_pair(30.0)
    assert ga.principal_angles(first, np.zeros((first.shape[0], 0))) == []


@pytest.mark.parametrize("theta", [1.0, 3.8, 11.4, 40.0, 90.0])
def test_the_condition_number_is_the_cotangent_of_half_the_smallest_angle(theta: float) -> None:
    axes = np.eye(9)
    radians = math.radians(theta)
    wider = math.radians(min(90.0, theta + 20.0))
    first = axes[:, [0, 1]]
    second = np.column_stack(
        [
            math.cos(radians) * axes[:, 0] + math.sin(radians) * axes[:, 2],
            math.cos(wider) * axes[:, 1] + math.sin(wider) * axes[:, 3],
        ]
    )
    assert min(ga.principal_angles(first, second)) == pytest.approx(theta, abs=1e-8)
    assert ga.stacked_condition([first, second]) == pytest.approx(1.0 / math.tan(radians / 2.0), rel=1e-8)


def test_spans_sharing_a_direction_have_an_unbounded_condition_number() -> None:
    first, second = _plane_pair(30.0)
    assert ga.stacked_condition([first, second]) > 1e12


def test_the_relative_qr_diagonal_reads_collinear_and_orthogonal_rotations() -> None:
    axes = np.eye(8)
    assert ga.qr_relative_diagonal([axes[:, [0, 1]], axes[:, [2, 3]]]) == pytest.approx(1.0)
    assert ga.qr_relative_diagonal([axes[:, [0, 1]], axes[:, [0, 1]] * 3.0]) < 1e-12
    first, second = _plane_pair(10.0)
    # One shared axis: the fourth pivot has nothing left.
    assert ga.qr_relative_diagonal([first, second]) < 1e-12


def test_the_row_space_basis_spans_the_centred_rows() -> None:
    rng = np.random.default_rng(3)
    rows = rng.normal(size=(3, 20))
    basis = ga.row_space_basis(rows)
    assert basis.shape == (20, 2)
    assert basis.T @ basis == pytest.approx(np.eye(2), abs=1e-12)
    centred = rows - rows.mean(axis=0)
    assert centred @ basis @ basis.T == pytest.approx(centred, abs=1e-10)
    # Rows on one line span one direction about their mean; equal rows span none.
    line = np.outer([0.0, 1.0, 3.0], rng.normal(size=20)) + 5.0
    assert ga.row_space_basis(line).shape == (20, 1)
    assert ga.row_space_basis(np.ones((3, 20))).shape == (20, 0)


@pytest.mark.parametrize(
    ("condition", "label"),
    [
        (1.0, "well_conditioned"),
        (9.99, "well_conditioned"),
        (10.0, "moderately_conditioned"),
        (29.99, "moderately_conditioned"),
        (30.0, "ill_conditioned"),
        (1e9, "ill_conditioned"),
    ],
)
def test_the_conditioning_label_follows_the_collinearity_bounds(condition: float, label: str) -> None:
    assert ga.conditioning_label(condition) == label


@pytest.mark.parametrize(("exceeding", "label"), [(100, "separates"), (80, "separates"), (79, "does_not_separate")])
def test_separation_needs_the_floor_above_the_anchor_quantile(exceeding: int, label: str) -> None:
    anchor = np.linspace(10.0, 20.0, 100)
    planted = [30.0] * exceeding + [5.0] * (100 - exceeding)
    result = ga.separation(planted, anchor)
    assert result["anchor_quantile"] == pytest.approx(np.quantile(anchor, 0.95))
    assert result["exceeding"] == exceeding and result["share"] == pytest.approx(exceeding / 100)
    assert result["auc"] == pytest.approx(exceeding / 100)
    assert result["label"] == label


def test_units_like_the_anchor_do_not_separate() -> None:
    rng = np.random.default_rng(8)
    result = ga.separation(rng.normal(20.0, 3.0, size=200), rng.normal(20.0, 3.0, size=200))
    assert result["label"] == "does_not_separate"
    assert result["auc"] == pytest.approx(0.5, abs=0.1)


def _record(
    design: str,
    cell: str,
    replicate: int,
    *,
    theta: tuple[float, float],
    rank: int = 4,
    pca_pooled: float = 0.9,
    pca_difference: float | None = None,
) -> dict:
    planted = cell != "anchor"
    return {
        "design": design,
        "cell": cell,
        "replicate": replicate,
        "n_features": 40,
        "components_per_group": 2,
        "basis_rank": rank,
        "qr_relative_diagonal_min": 0.3 if rank == 4 else 0.0,
        "principal_angles": list(theta),
        "condition_number": 1.0 / math.tan(math.radians(theta[0]) / 2.0),
        "population_principal_angles": [0.0, 45.0 if planted else 0.0],
        "own_principal_angles": [[5.0, 8.0], [6.0, 9.0]],
        "own_program_capture": [0.9, 0.8],
        "merged_program_capture": [0.95, 0.85],
        "sample_program_in_merged": [0.999, 0.99],
        "capture": {
            "merged": {"group_difference": 0.6 if planted else None, "pooled_stage": 0.95, "rank": rank},
            "pca_fixed": {"group_difference": pca_difference, "pooled_stage": pca_pooled, "rank": 4},
        },
        "angle": {
            "population": 45.0 if planted else 0.0,
            "population_merged": 40.0 if planted else 0.0,
            "observed_merged": 50.0 if planted else 12.0,
            "observed_concat": 50.5 if planted else 12.0,
        },
        "identity": {"span": 1e-15, "scores": 0.0},
    }


def _records(*, anchor_theta: tuple[float, float], planted_max: float, units: int = 20) -> list[dict]:
    records = []
    for design in ("n200", "seaad", "seaad_weak"):
        for replicate in range(units):
            jitter = 0.01 * replicate
            records.append(
                _record(design, "anchor", replicate, theta=(anchor_theta[0] + jitter, anchor_theta[1] + jitter))
            )
            records.append(
                _record(
                    design,
                    "orient_e0.5_phi90",
                    replicate,
                    theta=(anchor_theta[0] + jitter, planted_max + jitter),
                    pca_difference=0.02,
                )
            )
    return records


@pytest.fixture(scope="module")
def settings():
    return lsc.load_settings(ga.PARENT_DIR)


def test_a_smoke_reads_the_labels_without_a_verdict(settings) -> None:
    summary = ga.summarize(_records(anchor_theta=(20.0, 25.0), planted_max=50.0), settings, smoke=True)
    assert summary["verdict"] == "smoke" and summary["separation_grade"] == "smoke:separates"
    assert summary["reproduction"] is None
    assert summary["rule_version"] == ga.RULE_VERSION
    judged = summary["designs"]["n200"]
    assert judged["conditioning"]["label"] == "well_conditioned"
    assert judged["conditioning"]["full_rank_units"] == 20
    assert judged["separation"]["orient_e0.5_phi90"]["exceeding"] == 20
    assert set(summary["designs"]) == {"n200", "seaad", "seaad_weak"}
    assert summary["random_subspace_reference"]["n_features"] == 40


@pytest.mark.parametrize(
    ("anchor_theta", "planted_max", "verdict", "grade"),
    [
        ((20.0, 25.0), 50.0, "well_conditioned", "separates"),
        ((8.0, 25.0), 50.0, "moderately_conditioned", "separates"),
        ((2.0, 25.0), 25.0, "ill_conditioned", "does_not_separate"),
    ],
)
def test_the_verdict_is_the_judged_designs_labels(
    settings, monkeypatch, anchor_theta: tuple[float, float], planted_max: float, verdict: str, grade: str
) -> None:
    committed = {"pooled_stage_median": "0.9", "group_difference_median": "0.02"}
    monkeypatch.setattr(ga, "committed_capture", lambda design, cell, arm, column: committed[column])
    summary = ga.summarize(_records(anchor_theta=anchor_theta, planted_max=planted_max), settings, smoke=False)
    assert summary["verdict"] == verdict and summary["separation_grade"] == grade
    assert len(summary["reproduction"]) == 3 * len(ga.REPRODUCTION)
    assert all(check["passed"] for check in summary["reproduction"].values())


def test_the_verdict_needs_the_committed_captures(settings, monkeypatch) -> None:
    committed = {"pooled_stage_median": "0.9", "group_difference_median": "0.021"}
    monkeypatch.setattr(ga, "committed_capture", lambda design, cell, arm, column: committed[column])
    summary = ga.summarize(_records(anchor_theta=(20.0, 25.0), planted_max=50.0), settings, smoke=False)
    assert summary["verdict"] == "reproduction_failed" and summary["separation_grade"] is None
    assert not summary["reproduction"]["n200/orient_e0.5_phi90/group_difference_median"]["passed"]
    assert summary["reproduction"]["n200/anchor/pooled_stage_median"]["passed"]


def test_the_committed_captures_are_read_as_printed() -> None:
    assert ga.committed_capture("n200", "anchor", "pca_fixed", "pooled_stage_median") == "0.975043"
    assert ga.committed_capture("n200", "orient_e0.5_phi90", "pls_cv", "group_difference_median") == "0.00796832"
    assert ga.committed_capture("seaad_weak", "anchor", "pls_cv", "pooled_stage_median") == "0.100198"


def test_the_cell_table_has_a_row_per_design_and_cell() -> None:
    records = _records(anchor_theta=(20.0, 25.0), planted_max=50.0)
    records[0] = _record("n200", "anchor", 0, theta=(20.0, 25.0), rank=3)
    quoted = {("n200", "orient_e0.5_phi90"): {"pooled_stage_median": "0.97", "group_difference_median": "0.008"}}
    rows = ga.cell_table(records, quoted)
    assert len(rows) == 6 and all(set(row) == set(ga.TABLE_COLUMNS) for row in rows)
    anchor, planted = rows[0], rows[1]
    assert (anchor["design"], anchor["cell"], anchor["units"], anchor["full_rank_units"]) == ("n200", "anchor", 20, 19)
    assert anchor["exceeds_anchor_quantile"] is None and anchor["theta_max_auc"] is None
    assert anchor["merged_group_difference_median"] is None
    assert anchor["qr_relative_diagonal_min"] == 0.0
    assert planted["exceeds_anchor_quantile"] == 20 and planted["theta_max_auc"] == pytest.approx(1.0)
    assert planted["theta_max_paired_difference_median"] == pytest.approx(25.0)
    assert planted["committed_pls_cv_group_difference_median"] == "0.008"
    assert planted["observed_merged_angle_error_median"] == pytest.approx(5.0)
    assert planted["observed_merged_angle_rmse"] == pytest.approx(5.0)
    assert planted["population_theta_max_median"] == pytest.approx(45.0)
    assert planted["observed_concat_angle_median"] == pytest.approx(50.5)
    assert planted["merged_concat_angle_gap_abs_max"] == pytest.approx(0.5)
    assert anchor["merged_concat_angle_gap_abs_median"] == pytest.approx(0.0)
    assert planted["sample_program_in_merged_median"] == planted["sample_program_in_merged_min"] == 0.99


def test_jobs_cover_the_comparison(settings) -> None:
    jobs = ga.enumerate_jobs(settings, 2)
    assert len(jobs) == 3 * 14 * 2
    assert jobs[0] == ("n200", "anchor", 0) and jobs[-1] == ("seaad_weak", "orient_e0.5_phi90_k20", 1)


def test_the_random_reference_is_seeded(monkeypatch) -> None:
    monkeypatch.setattr(ga, "RANDOM_REFERENCE_DRAWS", 50)
    first = ga.random_subspace_reference(40, 2)
    assert first == ga.random_subspace_reference(40, 2)
    assert 0.0 < first["theta_min_median"] < first["theta_max_median"] <= 90.0


@pytest.mark.parametrize(("cell", "planted"), [("anchor", False), ("orient_e0.5_phi90", True)])
def test_one_unit_measures_the_harness_basis(settings, cell: str, planted: bool) -> None:
    """The unit passes its identity checks; only the planted cell's population spans differ."""

    record = ga.evaluate_unit("n200", cell, 0, settings)
    assert record["n_samples"] == 200 and record["n_features"] == 498
    assert record["cell_sizes"] == [[34, 34, 33], [33, 33, 33]]
    assert record["components_per_group"] == 2
    assert record["basis_rank"] == record["harness_basis_rank"] == 4
    assert all(record["identity"][name] <= tolerance for name, tolerance in ga.IDENTITY_TOLERANCE.items())
    smallest, largest = record["principal_angles"]
    assert 0.0 < smallest <= largest < 90.0
    assert record["condition_number"] == pytest.approx(1.0 / math.tan(math.radians(smallest) / 2.0), rel=1e-6)
    assert 0.0 < record["qr_relative_diagonal_min"] <= 1.0
    assert all(0.0 < share <= 1.0 for share in record["own_program_capture"] + record["merged_program_capture"])
    # The merged span holds each group's own span, so it holds at least as much of each program.
    assert all(
        merged >= own - 1e-12 for merged, own in zip(record["merged_program_capture"], record["own_program_capture"])
    )
    # Two components per group hold nearly all of its sample stage means, so the merged basis reads the
    # full-space angle.
    assert all(share > 0.99 for share in record["sample_program_in_merged"])
    assert record["angle"]["observed_merged"] == pytest.approx(record["angle"]["observed_concat"], abs=0.5)
    truth = max(record["population_principal_angles"])
    if planted:
        assert truth > 30.0
        assert record["capture"]["merged"]["group_difference"] is not None
        assert record["angle"]["population"] > 30.0
    else:
        assert truth == pytest.approx(0.0, abs=1e-6)
        assert record["capture"]["merged"]["group_difference"] is None
        assert record["angle"]["population"] == pytest.approx(0.0, abs=1e-4)
