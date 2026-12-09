"""``scripts/corrected_estimates_check.py``: settings and seeds, the units, run and merge, and every decision path.

The simulated units are regenerated at one replicate; the real-noise units run on the parents' synthetic stand-in
exports written to ``tmp_path``. No real export is read.
"""

from __future__ import annotations

import copy
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]


def _script(name: str):
    sys.path.insert(0, str(REPO / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


def _tests(name: str):
    sys.path.insert(0, str(REPO))
    try:
        return __import__(f"tests.{name}", fromlist=[name])
    finally:
        sys.path.pop(0)


cec = _script("corrected_estimates_check")
bc, lsc, pc, aac, d10, grade = cec.bc, cec.lsc, cec.pc, cec.aac, cec.d10, cec.grade
plasmode_tests = _tests("test_plasmode_check")
adni_tests = _tests("test_adni_anchor_check")

ADNI_POINTS = (40, 80, 120)


@pytest.fixture(scope="module")
def settings() -> dict:
    return cec.simulation_settings()


@pytest.fixture(scope="module")
def smoke_settings() -> dict:
    return cec.simulation_settings(reps=1)


# ── Settings, units and seeds (task 3.1) ─────────────────────────────────────


def test_simulation_unit_counts(settings) -> None:
    units = cec.enumerate_units(settings)
    counts = {family: sum(unit.family == family for unit in units) for family in cec.SIMULATION_FAMILIES}
    assert counts == {
        "reproduction": 4400, "equal": 16800, "group_dispersion": 9000, "stage_dispersion": 4000,
        "covariates": 1000, "width": 6000,
    }
    assert counts == cec.UNITS_EXPECTED
    assert len({unit.key for unit in units}) == len(units) == 41200
    assert settings["rule_version"] == 1 and settings["base_seed"] == 2044
    assert settings["replicate_cap"] is None


def test_family_designs(settings) -> None:
    families = settings["families"]
    comparison = lsc.load_settings(cec.COMPARISON_DIR)
    for entry in families["equal"]["designs"]:
        assert entry["generator"] == comparison["designs"][entry["name"]]["generator"]
        assert entry["cells"] == [cell[0] for cell in comparison["cells"]] and len(entry["cells"]) == 14
    base = comparison["designs"]["n200"]["generator"]
    dispersion = families["group_dispersion"]["designs"]
    assert [entry["name"] for entry in dispersion] == [
        "n200_r0.5_s1.5", "n200_r0.5_s2", "n200_r0.8_s1.5", "n200_r0.8_s2", "n200_r0.2_s1.5", "n200_r0.2_s2"
    ]
    for entry in dispersion:
        changed = {key for key in entry["generator"] if entry["generator"][key] != base.get(key)}
        assert changed <= {"group_ratio", "group_dispersion_scale"}
        assert entry["generator"]["group_dispersion_scale"] == entry["scale"]
        assert entry["generator"]["group_ratio"] == entry["share"]
    for entry in families["stage_dispersion"]["designs"]:
        assert entry["pattern"] in ("last_narrow_strong", "last_wide_strong")
        assert entry["generator"]["stage_dispersion_scale"] == list(cec.csc.DISPERSION_PATTERNS[entry["pattern"]])
    assert [entry["name"] for entry in families["stage_dispersion"]["designs"]] == [
        "n200_stage_last_narrow_strong", "n200_stage_last_wide_strong", "seaad_stage_last_narrow_strong",
        "seaad_stage_last_wide_strong",
    ]
    widths = families["width"]["designs"]
    assert [(entry["name"], entry["seed_design"], entry["generator"]["null_feature_copies"]) for entry in widths] == [
        ("n200_w4", "n200", 3), ("n200_w16", "n200", 15), ("seaad_w4", "seaad", 3), ("seaad_w16", "seaad", 15)
    ]
    covariates = families["covariates"]
    assert covariates["designs"][0]["models"] == ["covariates", "no_covariates"]
    assert covariates["designs"][0]["generator"] == comparison["designs"]["seaad"]["generator"]
    committed = d10.load_settings(cec.COVARIATE_DIR)
    assert covariates["covariates"] == committed["covariates"] and covariates["injection"] == committed["injection"]
    assert covariates["injection"]["s_z"] == 3.0 and covariates["injection"]["s_c"] == 2.0


def test_fresh_seeds_are_not_the_comparisons_or_the_prechecks(settings) -> None:
    spent = {
        lsc.generator_seed(2035, design, replicate)
        for design in lsc.DESIGNS
        for replicate in range(400)  # the comparison and the pre-check use 0–99, the proposal's probes 100–399
    }
    fresh = {
        cec.unit_seed(settings, unit)
        for unit in cec.enumerate_units(settings)
        if unit.family not in ("reproduction", "covariates")
    }
    assert len(fresh) == 500 * 2 + 200 + 500 * 6 + 500 * 4  # width keeps the equal family's seeds
    assert not fresh & spent
    covariate = {d10.replicate_seeds(2044, replicate)["generator"] for replicate in range(500)}
    assert not covariate & spent and not covariate & fresh
    committed = {d10.replicate_seeds(2026, replicate)["generator"] for replicate in range(500)}
    assert not covariate & committed
    # The reproduction block is the pre-check's own units at its own seeds.
    reproduction = [unit for unit in cec.enumerate_units(settings) if unit.family == "reproduction"]
    assert {unit.design for unit in reproduction} == {
        "comparison/n200", "comparison/seaad", "comparison/seaad_weak", "dispersion/n200"
    }
    assert settings["families"]["reproduction"]["base_seed"] == 2035


def test_width_units_keep_their_designs_seeds(settings) -> None:
    for design in ("n200", "seaad"):
        for replicate in (0, 7, 499):
            equal = cec.unit_seed(settings, cec.Unit("equal", design, "anchor", replicate))
            for width in (4, 16):
                wide = cec.unit_seed(settings, cec.Unit("width", f"{design}_w{width}", "anchor", replicate))
                assert wide == equal == lsc.generator_seed(2044, design, replicate)


def test_the_settings_reuse_no_earlier_runs_names(settings, stand_ins) -> None:
    """Two earlier validations scan every committed settings file: for their design names and for the paper stream."""

    csc = cec.csc
    reserved = [*csc.CONDITION_DESIGNS, *(entry["design"] for entry in csc.dispersion_entries())]
    text = json.dumps(settings)
    assert not [name for name in reserved if f'"{name}"' in text]
    real_noise = _real_noise_settings(stand_ins)
    assert real_noise["exports"]["sead"]["labels"]["stream"] == "corrected_estimates"
    assert '"paper"' not in json.dumps(real_noise)


def test_replicate_cap_is_part_of_the_settings(settings, smoke_settings) -> None:
    assert smoke_settings["replicate_cap"] == 1
    assert len(cec.enumerate_units(smoke_settings)) == 44 + 42 + 18 + 8 + 2 + 12
    assert lsc.settings_hash(smoke_settings) != lsc.settings_hash(settings)


def _copy_parents(root: Path) -> None:
    for relative in (
        "results/bias-corrected-trajectory-precheck-2026-12-03/cell_table.csv",
        "results/latent-space-comparison-2026-11-04/settings.json",
        "results/covariate-type-i-2026-10-16/settings.json",
    ):
        (root / relative).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(REPO / relative, root / relative)


def test_a_changed_bound_file_is_refused_by_name(tmp_path, settings) -> None:
    assert settings["parent_files"] == {
        **cec.SIMULATION_PARENTS,
        "results/covariate-type-i-2026-10-16/settings.json": cec.sha256_of(cec.COVARIATE_DIR / "settings.json"),
    }
    cec.check_parent_files(settings)
    _copy_parents(tmp_path)
    cec.check_parent_files(settings, repo=tmp_path)
    table = tmp_path / "results/bias-corrected-trajectory-precheck-2026-12-03/cell_table.csv"
    text = table.read_text()
    table.write_text(text.replace("comparison,n200,anchor,uncorrected,100", "comparison,n200,anchor,x,100"))
    with pytest.raises(SystemExit, match=r"Bound file results/bias-corrected-trajectory-precheck-2026-12-03/"
                       r"cell_table.csv has changed"):
        cec.check_parent_files(settings, repo=tmp_path)
    with pytest.raises(SystemExit, match="cell_table.csv has changed"):
        cec.simulation_settings(repo=tmp_path)
    table.unlink()
    with pytest.raises(SystemExit, match="cell_table.csv does not exist"):
        cec.check_parent_files(settings, repo=tmp_path)


def test_other_settings_are_refused_naming_the_keys(tmp_path, settings, smoke_settings) -> None:
    cec.ensure_settings(tmp_path, smoke_settings)
    stored = json.loads((tmp_path / "settings.json").read_text())
    assert stored["hash"] == lsc.settings_hash(smoke_settings)
    cec.ensure_settings(tmp_path, smoke_settings)  # the same settings resume
    with pytest.raises(SystemExit, match="different settings; differing:.*replicate_cap") as error:
        cec.ensure_settings(tmp_path, settings)
    assert "families.equal.designs.0.replicates" in str(error.value)
    changed = copy.deepcopy(smoke_settings)
    changed["rule_version"] = 2
    with pytest.raises(SystemExit, match="differing: rule_version"):
        cec.ensure_settings(tmp_path, changed)
    with pytest.raises(SystemExit, match="Unknown profile"):
        cec.profile_dir(tmp_path, "other")
    with pytest.raises(SystemExit, match=r"Unknown family \['nothing'\]"):
        cec.enumerate_units(settings, ["nothing"])


# ── The simulated unit (task 3.2) ────────────────────────────────────────────


def _keys(payload) -> set[str]:
    if isinstance(payload, dict):
        return set(payload) | {key for value in payload.values() for key in _keys(value)}
    if isinstance(payload, list):
        return {key for value in payload for key in _keys(value)}
    return set()


def _longest_list(payload) -> int:
    if isinstance(payload, dict):
        return max([0, *(_longest_list(value) for value in payload.values())])
    if isinstance(payload, list):
        return max([len(payload), *(_longest_list(value) for value in payload)])
    return 0


@pytest.fixture(scope="module")
def equal_record(smoke_settings) -> dict:
    return cec.evaluate_unit(cec.Unit("equal", "n200", "orient_e0.5_phi0", 0), smoke_settings)


def test_a_record_holds_seeds_truth_and_statistics_only(equal_record, smoke_settings) -> None:
    record = equal_record
    assert record["status"] == "completed"
    assert set(record) == {
        "profile", "family", "design", "cell", "replicate", "settings_hash", "status", "seeds", "n_samples",
        "n_features", "cell_sizes", "truth", "readings", "seconds",
    }
    assert record["seeds"] == {"generator": lsc.generator_seed(2044, "n200", 0)}
    assert record["n_samples"] == 200 and record["n_features"] == 498
    assert sum(sum(row) for row in record["cell_sizes"]) == 200
    assert set(record["truth"]) == {"signed_difference", "delta", "angle", "shape", "path_lengths", "squared_net"}
    assert record["truth"]["angle"] == pytest.approx(45.0, abs=2.0)  # the planted reweighting through the scalers
    assert set(record["readings"]) == {"design"} and set(record["readings"]["design"]) == set(cec.TRACES)
    for trace in cec.TRACES:
        reading = record["readings"]["design"][trace]
        for statistic in cec.TABLE_STATISTICS:
            entry = cec.statistic_entry(reading, statistic)
            assert set(entry) >= {"uncorrected", "corrected", "resolved", "interval"}
        assert reading["angle"]["resolved"] and reading["angle"]["interval"][0] <= reading["angle"]["corrected"]
    sizes = {len(record["readings"]["design"][trace]["traces"]) for trace in cec.TRACES}
    assert sizes == {1, 2, 6}
    # Nothing has one entry per sample or per feature, and no p-value is recorded.
    assert _longest_list(record) <= 6
    assert not cec.forbidden_keys(record)
    assert not any("p_value" in key for key in _keys(record))
    json.dumps(record, allow_nan=False)


def test_the_uncorrected_statistics_are_the_harnesss(smoke_settings, monkeypatch) -> None:
    from motco.simulations.evaluation import build_simulation_trajectory_design
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor
    from motco.stats.trajectory import estimate_difference

    unit = cec.Unit("width", "seaad_w4", "anchor", 0)
    dataset = cec.simulated_dataset(unit, smoke_settings)
    features = concatenate_blocks(fit_omics_preprocessor(dataset, lsc.LAYERS).transform_dataset(dataset))
    design = build_simulation_trajectory_design(dataset.metadata)
    Y = features.to_numpy(dtype=float)
    assert Y.shape[1] == 4 * 498
    wide = cec.harness_statistics(Y, design.model_full, design.ls_means, design.contrast)
    deltas, angles, shapes = estimate_difference(
        Y, design.model_full, design.ls_means, design.contrast, orientation_estimator="net_displacement"
    )
    assert wide["delta"] == pytest.approx(deltas[0, 1], rel=1e-8)
    assert wide["angle"] == pytest.approx(angles[0, 1], abs=1e-4)
    assert wide["shape"] == pytest.approx(shapes[0, 1], abs=1e-6)
    # A reading outside the identity tolerances fails the unit.
    monkeypatch.setattr(cec, "harness_statistics", lambda *args: {"delta": 0.0, "angle": 0.0, "shape": 0.0})
    record = cec.evaluate_unit(cec.Unit("equal", "seaad", "anchor", 0), smoke_settings)
    assert record["status"] == "failed" and record["error_type"] == "AssertionError"
    assert "the Gram route reads" in record["error_message"]


def test_a_width_units_reference_features_are_its_equal_units(smoke_settings) -> None:
    cell = "orient_e0.5_phi90"
    equal = cec.simulated_dataset(cec.Unit("equal", "n200", cell, 0), smoke_settings)
    wide = cec.simulated_dataset(cec.Unit("width", "n200_w4", cell, 0), smoke_settings)
    widest = cec.simulated_dataset(cec.Unit("width", "n200_w16", cell, 0), smoke_settings)
    for layer in lsc.LAYERS:
        reference = getattr(equal, layer)
        assert getattr(wide, layer).shape[1] == 4 * reference.shape[1]
        assert getattr(widest, layer).shape[1] == 16 * reference.shape[1]
        for dataset in (wide, widest):
            own = getattr(dataset, layer)[reference.columns]
            assert own.to_numpy().tobytes() == reference.to_numpy().tobytes()
    assert wide.metadata.equals(equal.metadata)


def test_a_covariate_units_two_readings_share_one_feature_matrix(smoke_settings, monkeypatch) -> None:
    unit = cec.Unit("covariates", "seaad_covariates", "orient_e0.5_phi0", 0)
    prepared = cec.covariate_inputs(unit, smoke_settings)
    with_covariates, without = prepared["models"]["covariates"], prepared["models"]["no_covariates"]
    assert with_covariates[0].shape[1] == without[0].shape[1] + 3  # z and the two category dummies
    assert with_covariates[1].shape == (6, with_covariates[0].shape[1])
    built = prepared["built"]
    assert built["seeds"] == d10.replicate_seeds(2044, 0)
    assert list(built["metadata"].columns[-2:]) == ["z", "category"]
    assert prepared["inputs"].group_levels == ["A", "B"] and prepared["inputs"].stage_levels == ["0", "1", "2"]

    seen = []

    def spy(features, model, ls_means, contrast, groups, stages):
        seen.append((features, model.shape[1]))
        return {trace: {} for trace in cec.TRACES}

    monkeypatch.setattr(cec, "read_traces", spy)
    record = cec.evaluate_unit(unit, smoke_settings)
    assert record["status"] == "completed" and set(record["readings"]) == {"covariates", "no_covariates"}
    assert len(seen) == 2 and seen[0][0] is seen[1][0]
    assert {columns for _, columns in seen} == {6, 9}
    assert record["n_features"] == 498 and record["n_samples"] == 80
    assert record["truth"]["angle"] == pytest.approx(45.0, abs=3.0)


def test_covariate_settings_are_the_parents_at_this_runs_seed(smoke_settings) -> None:
    unit = cec.Unit("covariates", "seaad_covariates", "orient_e0.5_phi0", 3)
    built = cec.covariate_build_settings(smoke_settings, unit)
    committed = d10.load_settings(cec.COVARIATE_DIR)
    assert built["base_seed"] == 2044 and committed["base_seed"] == 2026
    assert built["covariates"] == committed["covariates"] and built["injection"] == committed["injection"]
    assert built["generator"]["group_stage_sizes"] == [[11, 10, 28], [9, 10, 12]]
    assert built["generator"]["trajectory_mode"] == "orientation" and built["generator"]["group_effect_size"] == 0.5
    assert built["generator"]["construction"] == "stage_span"


def test_a_failing_unit_is_recorded_and_the_shard_continues(tmp_path, smoke_settings, monkeypatch) -> None:
    real = cec._covariate_unit

    def fragile(unit, settings, reference):
        if unit.cell == "anchor":
            raise RuntimeError("the generator refused this unit")
        return real(unit, settings, reference)

    monkeypatch.setattr(cec, "_covariate_unit", fragile)
    assert cec.run_shard(tmp_path, smoke_settings, 0, 1, families=["covariates"]) == 2
    records, duplicates = cec.collect_records(tmp_path)
    assert duplicates == 0 and len(records) == 2
    by_cell = {record["cell"]: record for record in records}
    assert by_cell["anchor"]["status"] == "failed"
    assert by_cell["anchor"]["error_type"] == "RuntimeError"
    assert by_cell["anchor"]["error_message"] == "the generator refused this unit"
    assert by_cell["orient_e0.5_phi0"]["status"] == "completed"
    summary = cec.accounting(records, smoke_settings, duplicates=duplicates)
    assert summary["families"]["covariates"]["failed_units"] == 1
    assert summary["failures"][0]["error_message"] == "the generator refused this unit"


# ── The reproduction block (tasks 3.2 and 3.4) ───────────────────────────────


@pytest.mark.parametrize(
    "block, design, cell, replicate",
    [
        ("comparison", "n200", "orient_e0.5_phi0", 1),
        ("comparison", "seaad_weak", "anchor", 0),
        ("dispersion", "n200", "anchor", 4),
    ],
)
def test_the_package_rebuilds_the_prechecks_unit_records(block: str, design: str, cell: str, replicate: int) -> None:
    comparison = lsc.load_settings(cec.COMPARISON_DIR)
    theirs = bc.evaluate_unit(block, design, cell, replicate, comparison)
    ours = cec.precheck_record(block, design, cell, replicate, comparison)
    assert set(ours) == set(theirs)
    assert ours["generator_seed"] == theirs["generator_seed"] and ours["cell_sizes"] == theirs["cell_sizes"]
    # The package runs the script's arithmetic, so the readings are the script's bit for bit.
    for key in ("population", "estimates", "traces", "identity", "population_harness"):
        assert json.dumps(ours[key], sort_keys=True) == json.dumps(theirs[key], sort_keys=True)
    assert bc.cell_table([ours]) == bc.cell_table([theirs])


def test_the_rebuilt_table_follows_the_prechecks_order(smoke_settings) -> None:
    comparison = lsc.load_settings(cec.COMPARISON_DIR)
    jobs = [("comparison", "n200", "anchor", 0), ("dispersion", "n200", "anchor", 0)]
    script_records = [bc.evaluate_unit(*job, comparison) for job in jobs]
    records = [
        {
            "family": "reproduction", "design": f"{block}/{design}", "cell": cell, "replicate": replicate,
            "status": "completed", "precheck": cec.precheck_record(block, design, cell, replicate, comparison),
        }
        for block, design, cell, replicate in reversed(jobs)  # the merge restores the script's job order
    ]
    rebuilt = cec.rebuilt_precheck_table(records, smoke_settings).splitlines()
    assert rebuilt[0] == ",".join(bc.TABLE_COLUMNS)
    expected = [
        ",".join(str(bc._csv_value(row[column])) for column in bc.TABLE_COLUMNS)
        for row in bc.cell_table(script_records)
    ]
    assert rebuilt[1:] == expected and len(expected) == 6
    assert [line.split(",")[0] for line in rebuilt[1:]] == ["comparison"] * 3 + ["dispersion"] * 3


# ── Run, resume and merge (task 3.4) ─────────────────────────────────────────


@pytest.fixture(scope="module")
def merged(tmp_path_factory, smoke_settings):
    """A smoke directory with the covariate family run, merged: every other family is missing."""

    out_dir = tmp_path_factory.mktemp("run")
    directory = cec.profile_dir(out_dir, "simulation")
    cec.ensure_settings(directory, smoke_settings)
    evaluated = cec.run_shard(directory, smoke_settings, 0, 2, families=["covariates"])
    evaluated += cec.run_shard(directory, smoke_settings, 1, 2, families=["covariates"])
    return out_dir, directory, evaluated, cec.merge(out_dir, "simulation")


def test_a_resumed_run_skips_recorded_units(merged, smoke_settings) -> None:
    _, directory, evaluated, _ = merged
    assert evaluated == 2
    before = {path.name: path.read_text() for path in (directory / "records").iterdir()}
    assert cec.run_shard(directory, smoke_settings, 0, 2, families=["covariates"]) == 0
    assert cec.run_shard(directory, smoke_settings, 1, 2, families=["covariates"]) == 0
    assert {path.name: path.read_text() for path in (directory / "records").iterdir()} == before
    # A unit's shard does not depend on the families selected with it.
    everything = cec.shard_units(cec.enumerate_units(smoke_settings), 0, 2)
    own = [unit for unit in everything if unit.family == "covariates"]
    recorded = [cec.record_key(json.loads(line)) for line in before["shard_000_of_002.jsonl"].splitlines()]
    assert sorted(recorded) == sorted(unit.key for unit in own)


def test_merge_accounts_for_missing_and_duplicated_units(merged, smoke_settings) -> None:
    out_dir, directory, _, summary = merged
    assert summary["expected_units"] == 126 and summary["recorded_units"] == 2
    assert summary["missing_units"] == 124 and summary["complete"] is False and summary["reproduced"] is False
    assert summary["families"]["covariates"] == {
        **summary["families"]["covariates"], "expected_units": 2, "completed_units": 2, "missing_units": 0,
    }
    assert summary["families"]["equal"]["missing_units"] == 42
    for name in ("accounting.json", "estimate_table.csv", "trace_comparison.csv", "measurement_table.csv",
                 "reproduction.json", "precheck_cell_table.csv"):
        assert (directory / name).exists()
    records, duplicates = cec.collect_records(directory)
    assert duplicates == 0
    twice = cec.accounting([*records], smoke_settings, duplicates=1)
    assert twice["duplicate_records"] == 1 and twice["complete"] is False
    stray = {**records[0], "design": "another_design"}
    assert cec.accounting([*records, stray], smoke_settings, duplicates=0)["unexpected_records"] == 1
    # A second copy of a unit in another shard file is counted when the records are collected.
    extra = directory / "records" / "shard_000_of_009.jsonl"
    extra.write_text(lsc._line(records[0]))
    try:
        assert cec.collect_records(directory)[1] == 1
    finally:
        extra.unlink()


def test_merged_tables(merged) -> None:
    _, directory, _, _ = merged
    rows = cec._read_csv(directory / "estimate_table.csv")
    assert list(rows[0]) == list(cec.ESTIMATE_COLUMNS)
    own = [row for row in rows if row["family"] == "covariates"]
    assert len(own) == 2 * 2 * 3 * 6  # cells × models × traces × statistics
    assert {row["model"] for row in own} == {"covariates", "no_covariates"}
    assert all(row["units"] == "1" for row in own)
    assert all(row["units"] == "0" and row["resolved"] == "0" for row in rows if row["family"] != "covariates")
    assert len(rows) == (42 + 18 + 8 + 12) * 3 * 6 + len(own)
    angle = next(
        row for row in own
        if row["cell"] == "orient_e0.5_phi0" and row["model"] == "covariates" and row["trace"] == "cell"
        and row["statistic"] == "angle"
    )
    assert float(angle["truth_median"]) == pytest.approx(45.0, abs=3.0)
    assert angle["misses"] in ("0", "1") and angle["resolved"] == "1"
    measurement = cec._read_csv(directory / "measurement_table.csv")
    assert list(measurement[0]) == list(cec.MEASUREMENT_COLUMNS) and len(measurement) == 42
    comparison = cec._read_csv(directory / "trace_comparison.csv")
    assert list(comparison[0]) == list(cec.COMPARISON_COLUMNS)
    reproduction = json.loads((directory / "reproduction.json").read_text())
    assert reproduction["reproduced"] is False and reproduction["rebuilt_rows"] == 0
    assert reproduction["committed_sha256"] == next(iter(cec.SIMULATION_PARENTS.values()))
    assert reproduction["committed_rows"] == 132


def test_a_miss_is_an_interval_that_excludes_the_truth() -> None:
    def unit(truth, lower, upper, resolved=True):
        entry = {"uncorrected": 30.0, "corrected": (lower + upper) / 2, "resolved": resolved,
                 "interval": [lower, upper], "standard_error": None}
        if not resolved:
            entry.update(corrected=None, interval=None)
        reading = {statistic: entry for statistic in ("signed_difference", "delta", "angle", "shape")}
        reading["groups"] = [{"path_length": entry}, {"path_length": entry}]
        truth_block = {"signed_difference": truth, "delta": truth, "angle": truth, "shape": truth,
                       "path_lengths": [truth, truth]}
        return {"truth": truth_block, "readings": {"design": {trace: reading for trace in cec.TRACES}}}

    units = [unit(45.0, 40.0, 50.0), unit(45.0, 46.0, 50.0), unit(45.0, 30.0, 44.0), unit(45.0, 0.0, 1.0, False),
             unit(45.0, 45.00005, 50.0)]  # the last one misses by less than the angle's tolerance
    columns = cec._unit_columns(units, "design", "pooled", "angle")
    assert columns["resolved"].tolist() == [True, True, True, False, True]
    assert columns["miss"].tolist() == [False, True, True, False, False]
    assert np.isnan(columns["corrected"][3]) and np.isnan(columns["width"][3])
    assert cec._unit_columns(units, "design", "pooled", "shape")["miss"].tolist() == [False, True, True, False, True]
    assert cec.miss_tolerance("signed_difference", 100.0) == pytest.approx(1e-6)
    null = [{"truth": dict(cec.NULL_TRUTH), "readings": unit(0.0, 0.0, 5.0)["readings"]}]
    assert cec._unit_columns(null, "design", "group", "angle")["miss"].tolist() == [False]
    assert np.isnan(cec._unit_columns(null, "design", "group", "path_length_first")["truth"][0])


# ── The real-noise units on the parents' stand-in exports (task 3.3) ─────────


def _write_settings(directory: Path, settings: dict) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "settings.json").write_text(json.dumps({"hash": lsc.settings_hash(settings), "settings": settings}))


@pytest.fixture(scope="module")
def stand_ins(tmp_path_factory):
    """Stand-in SEA-AD and ADNI exports with stand-in parents that bind their files."""

    root = tmp_path_factory.mktemp("exports")
    sead_dir = plasmode_tests.write_export(root / "sead")
    export = pc.load_export(sead_dir)
    plasmode = pc.build_settings(
        export, {"selected_lv": 2, "cv_mean_auroc": 0.6}, replicates=2, permutations=9, bootstrap=5, e_star=3.0
    )
    plasmode_dir = root / "plasmode"
    _write_settings(plasmode_dir, plasmode)

    adni_dir = adni_tests.write_export(root / "adni" / "motco_input")
    contract = adni_tests._stand_in_contract(fidelity_rank=2, fidelity_auroc=0.5)
    cohort = aac.load_cohort(adni_dir, contract)
    anchor = aac.build_settings(
        cohort, replicates=500, permutations=9, point_sizes=ADNI_POINTS, fixed_ranks=(2, 4), cv=adni_tests.SMALL_CV
    )
    anchor_dir = root / "anchor"
    _write_settings(anchor_dir, anchor)
    return {
        "sead_dir": sead_dir, "adni_dir": adni_dir, "plasmode_dir": plasmode_dir, "anchor_dir": anchor_dir,
        "contract": contract, "export": export, "cohort": cohort, "anchor": anchor,
    }


def _real_noise_settings(stand_ins, **changes) -> dict:
    arguments = {
        "sead_export": stand_ins["sead_dir"], "adni_export": stand_ins["adni_dir"],
        "plasmode_dir": stand_ins["plasmode_dir"], "adni_dir": stand_ins["anchor_dir"],
        "adni_contract": stand_ins["contract"],
    }
    arguments.update(changes)
    return cec.real_noise_settings(**arguments)


def test_real_noise_unit_counts(stand_ins) -> None:
    settings = _real_noise_settings(stand_ins)
    units = cec.enumerate_units(settings)
    sead = [unit for unit in units if unit.design == cec.SEAD_DESIGN]
    adni = [unit for unit in units if unit.design.startswith(cec.ADNI_PREFIX)]
    assert len(sead) == 500 and len(adni) == 2000 and len(units) == 2500
    assert {unit.design for unit in adni} == {"adni_n40", "adni_n80", "adni_n120", "adni_cohort"}
    assert settings["profile"] == "real_noise" and settings["rule_version"] == 1
    assert settings["exports"]["sead"]["files"] == stand_ins["export"].files
    assert settings["exports"]["adni"]["files"] == stand_ins["cohort"].files
    assert settings["exports"]["adni"]["anchor"]["base_seed"] == 2039
    assert settings["exports"]["sead"]["labels"]["base_seed"] == 2044
    assert len(settings["parent_files"]) == 2
    cec.check_parent_files(settings)
    capped = _real_noise_settings(stand_ins, reps=2)
    assert len(cec.enumerate_units(capped)) == 2 * 5 and capped["replicate_cap"] == 2
    with pytest.raises(SystemExit, match="needs --sead-export and --adni-export"):
        cec.real_noise_settings(sead_export=None, adni_export=stand_ins["adni_dir"])


@pytest.mark.parametrize("point, replicate", [("n40", 0), ("n80", 3), ("cohort", 1)])
def test_an_adni_unit_is_the_anchors_unit(stand_ins, point: str, replicate: int) -> None:
    settings = _real_noise_settings(stand_ins, reps=4)
    cohort, contract = stand_ins["cohort"], stand_ins["contract"]
    prepared = cec.adni_unit_inputs(point, replicate, settings, cohort)
    theirs = aac.build_unit(cohort, stand_ins["anchor"], point, replicate)
    assert np.array_equal(prepared["built"]["rows"], theirs["rows"])
    participants = prepared["built"]["metadata"][contract.sample_col].tolist()
    assert participants == theirs["metadata"][contract.sample_col].tolist()
    assert prepared["groups"].tolist() == theirs["metadata"][contract.group_col].astype(str).tolist()
    assert prepared["table"] == theirs["table"]
    assert prepared["seeds"]["labels"] == aac._seed(2039, point, replicate, "labels", 0)
    assert ("subsample" in prepared["seeds"]) == (point != "cohort")
    inputs = prepared["inputs"]
    assert inputs.features.shape == (len(theirs["rows"]), 27)
    assert inputs.model_full.shape[1] == 6 + 6  # the design and age, education, two apoe4, phase and statin columns
    assert not np.array_equal(prepared["groups"], cohort.real_labels[theirs["rows"]])


def test_a_sead_unit_permutes_the_labels_within_stage(stand_ins) -> None:
    settings = _real_noise_settings(stand_ins, reps=2)
    export = stand_ins["export"]
    prepared = cec.sead_unit_inputs(1, settings, export)
    expected, redraws = pc.draw_labels(
        export.real_labels, export.stages, export.stage_order, 2044, "corrected_estimates", 1
    )
    assert prepared["groups"].tolist() == np.asarray(expected).astype(str).tolist()
    assert prepared["redraws"] == {"labels": redraws}
    assert prepared["seeds"] == {"labels": pc.labels_seed(2044, "corrected_estimates", 1, 0)}
    assert prepared["seeds"]["labels"] not in {pc.labels_seed(2034, "paper", replicate, 0) for replicate in range(1000)}
    assert prepared["table"] == [[11, 10, 28], [9, 10, 12]] == export.group_stage_sizes()
    assert prepared["stages"].tolist() == export.stages.tolist()
    assert not np.array_equal(prepared["groups"], export.real_labels)
    inputs = prepared["inputs"]
    assert inputs.features.shape == (80, 60) and inputs.model_full.shape[1] == 6 + 6


@pytest.fixture(scope="module")
def real_noise_run(tmp_path_factory, stand_ins):
    out_dir = tmp_path_factory.mktemp("real_noise_run")
    settings = _real_noise_settings(stand_ins, reps=2)
    directory = cec.profile_dir(out_dir, "real_noise")
    cec.ensure_settings(directory, settings)
    cec.set_export_dirs(sead=stand_ins["sead_dir"], adni=stand_ins["adni_dir"], adni_contract=stand_ins["contract"])
    try:
        evaluated = cec.run_shard(directory, settings, 0, 1)
        summary = cec.merge(out_dir, "real_noise")
    finally:
        cec.set_export_dirs()
    return out_dir, directory, settings, evaluated, summary


def test_real_noise_records_hold_nothing_identifying(real_noise_run, stand_ins) -> None:
    out_dir, directory, settings, evaluated, summary = real_noise_run
    assert evaluated == 10 and summary["complete"] is True and summary["failed_units"] == 0
    records, _ = cec.collect_records(directory)
    for record in records:
        assert record["status"] == "completed"
        assert record["truth"] == cec.NULL_TRUTH
        assert set(record["readings"]) == {"design"}
        assert not cec.forbidden_keys(record)
        assert _longest_list(record) <= 6
    identifiers = {
        *stand_ins["export"].metadata[stand_ins["export"].sample_col].astype(str),
        *stand_ins["cohort"].metadata[stand_ins["contract"].sample_col].astype(str),
    }
    written = "".join(
        path.read_text() for path in [*directory.rglob("*.jsonl"), *directory.glob("*.csv"), *directory.glob("*.json")]
    )
    assert not [identifier for identifier in identifiers if identifier in written]
    rows = cec._read_csv(directory / "estimate_table.csv")
    assert {row["design"] for row in rows} == {"seaad_cohort30", "adni_n40", "adni_n80", "adni_n120", "adni_cohort"}
    assert {row["family"] for row in rows} == {"real_noise"} and {row["model"] for row in rows} == {"design"}
    for row in rows:
        if row["statistic"] in cec.JUDGED_STATISTICS:
            assert float(row["truth_median"]) == 0.0 and row["misses"] != ""
        if row["statistic"].startswith("path_length"):
            assert row["truth_median"] == "" and row["misses"] == ""
    assert cec.forbidden_keys({"seeds": {"labels": 3}}) == []
    # A failure on real noise is recorded without the position of the sample it names.
    message = "Row 56 has leverage 1 in the model: the model fits it exactly, so it cannot be deleted."
    assert cec.error_text(message, "real_noise") == message.replace("Row 56", "Row <masked>")
    assert cec.error_text(message, "simulation") == message
    failed = {**records[0], "status": "failed", "error_type": "ValueError", "error_message": message}
    listed = cec.accounting([failed, *records[1:]], settings, duplicates=0)["failures"]
    assert [entry["error_message"] for entry in listed] == [message.replace("Row 56", "Row <masked>")]
    assert cec.forbidden_keys({"unit": {"labels": ["F", "M"]}, "rows": [1, 2]}) == ["labels", "rows"]


def test_an_export_other_than_the_parents_is_refused_by_name(stand_ins, tmp_path) -> None:
    changed = adni_tests._copy_export(stand_ins["adni_dir"], tmp_path / "adni")
    frame = adni_tests._block(changed, "nmr")
    frame.iloc[0, 0] += 1.0
    frame.index.name = "rid"
    adni_tests._rewrite(changed, "nmr.csv", frame, index=True)  # the manifest follows, so the contract holds
    with pytest.raises(SystemExit, match=r"hashes differ from .*settings.json for: manifest.json, nmr.csv; refusing"):
        _real_noise_settings(stand_ins, adni_export=changed)

    other = tmp_path / "sead"
    shutil.copytree(stand_ins["sead_dir"], other)
    block = other / "atac.csv"
    lines = block.read_text().splitlines()
    values = lines[1].split(",")
    values[1] = repr(float(values[1]) + 1.0)
    lines[1] = ",".join(values)
    block.write_text("\n".join(lines) + "\n")
    with pytest.raises(SystemExit, match=r"hashes differ from .*settings.json for: atac.csv; refusing"):
        _real_noise_settings(stand_ins, sead_export=other)
    # A worker pointed at another export than the settings' refuses before any unit.
    settings = _real_noise_settings(stand_ins, reps=2)
    cec.set_export_dirs(sead=other, adni=stand_ins["adni_dir"], adni_contract=stand_ins["contract"])
    try:
        with pytest.raises(SystemExit, match="is not the export of the settings"):
            cec._export("sead", settings)
    finally:
        cec.set_export_dirs()
    (other / "manifest.json").unlink()
    with pytest.raises(SystemExit, match=r"export contract violation \(manifest\)"):
        _real_noise_settings(stand_ins, sead_export=other)


# ── The decision (task 3.5) ──────────────────────────────────────────────────

REAL_DESIGNS = ("seaad_cohort30", "adni_n80", "adni_n200", "adni_n500", "adni_cohort")


def _estimate_rows(settings: dict) -> tuple[list[dict], list[dict]]:
    """Tables in which every interval covers and is useful: 20 misses of 500, width 11° on a spread of 2.5°."""

    def row(profile, family, design, cell, model, trace, statistic):
        return {
            "profile": profile, "family": family, "design": design, "cell": cell, "model": model, "trace": trace,
            "statistic": statistic, "units": 500, "resolved": 500, "truth_median": 0.0,
            "uncorrected_error_median": 3.0, "uncorrected_error_mean": 3.0, "uncorrected_abs_error_median": 3.0,
            "error_median": -0.5, "error_mean": -0.4, "error_sd": 2.5, "error_rmse": 2.6, "abs_error_median": 1.5,
            "misses": 20, "miss_rate": 0.04, "width_median": 11.0,
        }

    simulated = [
        row("simulation", family, entry["name"], cell, model, trace, statistic)
        for family, entry in cec._designs(settings)
        for cell in entry["cells"]
        for model in entry["models"]
        for trace in cec.TRACES
        for statistic in cec.TABLE_STATISTICS
    ]
    real = [
        row("real_noise", "real_noise", design, "anchor", "design", trace, statistic)
        for design in REAL_DESIGNS
        for trace in cec.TRACES
        for statistic in cec.TABLE_STATISTICS
    ]
    return simulated, real


def _measurement_rows() -> list[dict]:
    return [
        {
            "family": "equal", "design": design, "cell": cell, "trace": "pooled", "units": 500, "resolved": 498,
            "error_median": -0.8, "uncorrected_error_median": 3.1, "paired_abs_error_difference_median": -2.0,
            "wilcoxon_p_less": 1e-12,
        }
        for design in ("n200", "seaad", "seaad_weak")
        for cell in ("anchor", *cec.MEASUREMENT_CELLS)
    ]


def _profiles(settings: dict, *, edit=None, measurement=None, **simulation_changes):
    simulated, real = _estimate_rows(settings)
    rows = [*simulated, *real]
    if edit is not None:
        for entry in rows:
            edit(entry)
    accounting = {"complete": True, "replicate_cap": None}
    simulation = {
        "settings_hash": "a" * 64, "accounting": dict(accounting), "estimates": simulated,
        "measurement": _measurement_rows() if measurement is None else measurement,
        "reproduction": {"reproduced": True},
    }
    simulation.update(simulation_changes)
    real_noise = {"settings_hash": "b" * 64, "accounting": dict(accounting), "estimates": real}
    return simulation, real_noise


def _fail(family: str, trace: str | None = None, statistic: str = "angle"):
    """An edit that puts one judged reading of a family far above the ceiling."""

    def edit(row):
        if row["family"] == family and row["statistic"] == statistic and (trace is None or row["trace"] == trace):
            if row["model"] in ("design", "covariates"):
                row["misses"] = 150
    return edit


def test_everything_holding_validates_every_trace(settings) -> None:
    result = cec.decision(*_profiles(settings))
    assert result["verdict"] == "estimates_validated"
    assert result["labels"] == {"pooled": "validated", "group": "validated", "cell": "validated"}
    assert result["reportable_traces"] == ["pooled", "group", "cell"]
    assert "Open item 3 is done" in result["consequence"]
    assert result["rule_version"] == 1
    assert result["settings_hashes"] == {"simulation": "a" * 64, "real_noise": "b" * 64}
    assert result["set_aside"] == []
    assert result["measurement"]["holds"] and len(result["measurement"]["cells"]) == 8
    assert result["measurement"]["level"] == pytest.approx(0.05 / 8)
    coverage = result["coverage"]
    assert set(coverage["cell"]) == {"equal", "group_dispersion", "stage_dispersion", "covariates", "width",
                                     "real_noise"}
    assert [family for family, reading in coverage["cell"].items() if reading["judged"]] == list(coverage["cell"])
    assert not coverage["pooled"]["group_dispersion"]["judged"] and not coverage["pooled"]["stage_dispersion"]["judged"]
    assert coverage["group"]["group_dispersion"]["judged"] and not coverage["group"]["stage_dispersion"]["judged"]
    # The judged readings are the three statistics over the family's cells, with the covariates in the model.
    assert coverage["pooled"]["equal"]["readings"] == 3 * 14 * 3
    assert coverage["pooled"]["covariates"]["readings"] == 2 * 3
    assert coverage["pooled"]["width"]["readings"] == 4 * 3 * 3
    assert coverage["pooled"]["real_noise"]["readings"] == 5 * 3
    judgement = coverage["pooled"]["equal"]["judgement"]
    assert judgement["rule"] == "count_and_ceiling" and judgement["m"] == 126 and judgement["holds"]
    assert judgement == grade.judge_rates(
        [{key: value for key, value in observation.items() if key in ("design", "cell", "statistic", "units",
                                                                         "n_available", "n_rejected")}
         for observation in judgement["observations"]]
    )
    json.dumps(result, allow_nan=False)


def test_reproduction_gates_everything(settings) -> None:
    failed = cec.decision(*_profiles(settings, reproduction={"reproduced": False}))
    assert failed["verdict"] == "reproduction_failed"
    assert "measurement" not in failed and "coverage" not in failed and "labels" not in failed
    assert failed["reproduction"]["holds"] is False and failed["reproduction"]["reproduced"] is False
    assert "did not rebuild" in failed["consequence"]

    simulation, real_noise = _profiles(settings)
    real_noise["accounting"]["complete"] = False
    incomplete = cec.decision(simulation, real_noise)
    assert incomplete["verdict"] == "reproduction_failed"
    assert incomplete["reproduction"]["complete"] == {"simulation": True, "real_noise": False}
    assert cec.decision(simulation, None)["verdict"] == "reproduction_failed"
    assert cec.decision(None, None)["settings_hashes"] == {"simulation": None, "real_noise": None}

    simulation, real_noise = _profiles(settings)
    simulation["accounting"]["replicate_cap"] = 2
    capped = cec.decision(simulation, real_noise)
    assert capped["verdict"] == "reproduction_failed"
    assert capped["reproduction"]["replicate_capped_profiles"] == ["simulation"]


@pytest.mark.parametrize(
    "change, condition",
    [
        ({"error_median": 5.0}, "bias"),
        ({"resolved": 470}, "resolved"),
        ({"wilcoxon_p_less": 0.01}, "gain"),
        ({"paired_abs_error_difference_median": 0.3}, "gain"),
    ],
)
def test_no_measurement_names_the_cell_and_the_condition(settings, change: dict, condition: str) -> None:
    rows = _measurement_rows()
    for row in rows:
        if row["design"] == "seaad" and row["cell"] == "orient_e0.5_phi30":
            row.update(change)
    result = cec.decision(*_profiles(settings, measurement=rows))
    assert result["verdict"] == "no_measurement"
    assert result["measurement"]["failures"] == [{"cell": "seaad/orient_e0.5_phi30", "condition": condition}]
    assert result["measurement"]["cells"]["seaad/orient_e0.5_phi30"]["measures"] is False
    assert result["measurement"]["cells"]["n200/orient_e0.5_phi0"]["measures"] is True
    assert "coverage" not in result and "labels" not in result
    assert "did not hold on fresh units" in result["consequence"]
    # The weak design and the anchor are tabulated and never judged.
    weak = [row for row in rows if row["design"] == "seaad_weak"]
    for row in weak:
        row.update(error_median=40.0, resolved=0)
    assert cec.measurement_reading(_measurement_rows() + weak)["cells"].keys() == result["measurement"]["cells"].keys()
    missing = [row for row in _measurement_rows() if row["cell"] != "orient_e0.5_phi90"]
    unavailable = cec.measurement_reading(missing)
    assert not unavailable["holds"]
    assert {"cell": "n200/orient_e0.5_phi90", "condition": "unavailable"} in unavailable["failures"]


def test_real_noise_alone_failing_gives_simulation_only(settings) -> None:
    result = cec.decision(*_profiles(settings, edit=_fail("real_noise")))
    assert result["labels"] == {trace: "simulation_only" for trace in cec.TRACES}
    assert result["verdict"] == "simulation_only" and result["reportable_traces"] == []
    assert "not reported on real data" in result["consequence"]
    assert result["coverage"]["cell"]["real_noise"]["status"] == "fails"
    assert result["coverage"]["cell"]["real_noise"]["judgement"]["n_above_ceiling"] == 5
    assert result["coverage"]["cell"]["equal"]["status"] == "holds"


def test_a_simulated_family_failing_gives_undercoverage(settings) -> None:
    result = cec.decision(*_profiles(settings, edit=_fail("width", "pooled")))
    assert result["labels"] == {"pooled": "undercoverage", "group": "validated", "cell": "validated"}
    assert result["verdict"] == "estimates_validated" and result["reportable_traces"] == ["group", "cell"]

    def both(row):
        _fail("width", "pooled")(row)
        _fail("real_noise", "pooled")(row)

    assert cec.decision(*_profiles(settings, edit=both))["labels"]["pooled"] == "undercoverage"


def test_a_trace_outside_a_family_is_tabulated_and_not_judged(settings) -> None:
    def edit(row):
        _fail("group_dispersion", "pooled")(row)
        _fail("stage_dispersion", "pooled")(row)
        _fail("stage_dispersion", "group")(row)

    result = cec.decision(*_profiles(settings, edit=edit))
    assert result["labels"] == {trace: "validated" for trace in cec.TRACES}
    reading = result["coverage"]["pooled"]["group_dispersion"]
    assert reading["judged"] is False and reading["status"] == "fails" and reading["readings"] == 6 * 3 * 3
    assert result["coverage"]["group"]["stage_dispersion"]["status"] == "fails"

    one = cec.decision(*_profiles(settings, edit=_fail("group_dispersion", "group")))
    assert one["labels"] == {"pooled": "validated", "group": "undercoverage", "cell": "validated"}
    other = cec.decision(*_profiles(settings, edit=_fail("stage_dispersion", "cell")))
    assert other["labels"] == {"pooled": "validated", "group": "validated", "cell": "undercoverage"}


def test_the_cell_trace_alone_validated_names_it(settings) -> None:
    def edit(row):
        _fail("equal", "pooled")(row)
        _fail("equal", "group")(row)

    result = cec.decision(*_profiles(settings, edit=edit))
    assert result["labels"] == {"pooled": "undercoverage", "group": "undercoverage", "cell": "validated"}
    assert result["verdict"] == "estimates_validated" and result["reportable_traces"] == ["cell"]


def _width(value: float, *, traces=cec.TRACES, cell: str = "orient_e0.5_phi60"):
    def edit(row):
        if (row["family"], row["design"], row["cell"], row["statistic"]) == ("equal", "n200", cell, "angle"):
            if row["trace"] in traces:
                row["width_median"] = value
    return edit


def test_usefulness(settings) -> None:
    z = 1.959963984540054
    real_spread = 2.0 * z * 2.5
    passing = cec.decision(*_profiles(settings, edit=_width(1.1 * real_spread)))
    assert passing["labels"] == {trace: "validated" for trace in cec.TRACES}
    cell = passing["usefulness"]["pooled"]["cells"]["orient_e0.5_phi60"]
    assert cell["real_spread_width"] == pytest.approx(real_spread) and cell["ratio"] == pytest.approx(1.1)
    assert set(passing["usefulness"]["pooled"]["cells"]) == set(cec.USEFULNESS_CELLS)

    wide = cec.decision(*_profiles(settings, edit=_width(2.0 * real_spread)))
    assert wide["labels"] == {trace: "uninformative" for trace in cec.TRACES}
    assert wide["verdict"] == "uninformative" and "too wide to use" in wide["consequence"]
    assert wide["usefulness"]["cell"]["cells"]["orient_e0.5_phi60"]["passes"] is False
    assert wide["usefulness"]["cell"]["cells"]["orient_e0.5_phi0"]["passes"] is True

    one = cec.decision(*_profiles(settings, edit=_width(2.0 * real_spread, traces=("pooled",))))
    assert one["labels"] == {"pooled": "uninformative", "group": "validated", "cell": "validated"}
    # The other designs' widths are not judged.
    def elsewhere(row):
        if row["family"] == "equal" and row["design"] == "seaad" and row["statistic"] == "angle":
            row["width_median"] = 90.0
    assert cec.decision(*_profiles(settings, edit=elsewhere))["labels"]["pooled"] == "validated"

    def both(row):
        _width(2.0 * real_spread)(row)
        _fail("real_noise")(row)
    # Usefulness fails and every simulated family holds: uninformative, whatever real noise reads.
    assert cec.decision(*_profiles(settings, edit=both))["verdict"] == "uninformative"

    def worst(row):
        _width(2.0 * real_spread)(row)
        _fail("equal")(row)
    assert cec.decision(*_profiles(settings, edit=worst))["verdict"] == "undercoverage"
    assert "miss the truth more often" in cec.decision(*_profiles(settings, edit=worst))["consequence"]


def test_a_reading_below_one_hundred_resolved_units_is_set_aside(settings) -> None:
    def edit(row):
        if (row["family"], row["design"], row["cell"], row["statistic"]) == ("width", "seaad_w16", "anchor", "shape"):
            row["resolved"], row["misses"] = 60, 59
    result = cec.decision(*_profiles(settings, edit=edit))
    assert result["labels"] == {trace: "validated" for trace in cec.TRACES}
    reading = result["coverage"]["pooled"]["width"]
    assert reading["readings"] == 4 * 3 * 3 - 1 and reading["status"] == "holds"
    assert reading["set_aside"] == [
        {"design": "seaad_w16", "cell": "anchor", "statistic": "shape", "units": 500, "n_available": 60,
         "n_rejected": 59}
    ]
    assert len(result["set_aside"]) == 3
    assert {entry["trace"] for entry in result["set_aside"]} == set(cec.TRACES)
    assert all(entry["family"] == "width" for entry in result["set_aside"])


def test_a_family_with_no_reading_left_is_unread_and_does_not_hold(settings) -> None:
    def edit(row):
        if row["family"] == "real_noise":
            row["resolved"], row["misses"] = 12, 0
    result = cec.decision(*_profiles(settings, edit=edit))
    reading = result["coverage"]["group"]["real_noise"]
    assert reading["status"] == "unread" and reading["holds"] is False and reading["judgement"] is None
    assert reading["readings"] == 0 and len(reading["set_aside"]) == 15
    assert result["labels"] == {trace: "simulation_only" for trace in cec.TRACES}
    assert result["verdict"] == "simulation_only"


def test_descriptive_tables_never_change_the_verdict(settings) -> None:
    simulation, real_noise = _profiles(settings)
    rows = [*simulation["estimates"], *real_noise["estimates"]]
    tables = cec.descriptive_tables(rows)
    assert set(tables) == {"resolved_share", "uncorrected_error", "covariates_unadjusted", "real_noise_readings"}
    assert len(tables["resolved_share"]) == len(rows)
    assert all(row["resolved_share"] == 1.0 for row in tables["resolved_share"])
    assert {row["trace"] for row in tables["uncorrected_error"]} == {"pooled"}
    assert {row["model"] for row in tables["covariates_unadjusted"]} == {"no_covariates"}
    assert len(tables["covariates_unadjusted"]) == 2 * 3 * 6
    assert {row["design"] for row in tables["real_noise_readings"]} == set(REAL_DESIGNS)
    before = cec.decision(simulation, real_noise)

    def edit(row):
        if row["model"] == "no_covariates":  # the unadjusted readings miss everywhere and are narrower
            row["misses"], row["width_median"] = 400, 1.0
        if row["statistic"] in ("delta", "path_length_first", "path_length_second"):
            row["misses"] = 300
    after = cec.decision(*_profiles(settings, edit=edit))
    assert after["labels"] == before["labels"] and after["verdict"] == before["verdict"]


def test_decide_writes_the_decision_and_the_tables(merged) -> None:
    out_dir, _, _, _ = merged
    result = cec.decide(out_dir)
    assert result["verdict"] == "reproduction_failed"
    written = json.loads((out_dir / cec.DECISION_NAME).read_text())
    assert written["verdict"] == "reproduction_failed" and written["rule_version"] == 1
    assert written["settings_hashes"]["real_noise"] is None
    assert written["reproduction"]["complete"] == {"simulation": False, "real_noise": False}
    assert (out_dir / "resolved_share.csv").exists() and (out_dir / "covariates_unadjusted.csv").exists()


def test_the_command_line(tmp_path, capsys, monkeypatch) -> None:
    assert cec.main(["run", "--profile", "simulation", "--out-dir", str(tmp_path), "--reps", "1",
                     "--family", "covariates", "--limit", "1"]) == 0
    assert json.loads(capsys.readouterr().out) == {"profile": "simulation", "shard": "0/1", "evaluated": 1}
    assert cec.main(["merge", "--profile", "simulation", "--out-dir", str(tmp_path)]) == 0
    assert json.loads(capsys.readouterr().out)["recorded_units"] == 1
    assert cec.main(["decide", "--out-dir", str(tmp_path)]) == 0
    assert json.loads(capsys.readouterr().out) == {"labels": None, "verdict": "reproduction_failed"}
    with pytest.raises(SystemExit, match="different settings; differing:.*replicate_cap"):
        cec.main(["run", "--profile", "simulation", "--out-dir", str(tmp_path), "--reps", "2", "--limit", "0"])
    with pytest.raises(SystemExit, match="needs --sead-export and --adni-export"):
        cec.main(["run", "--profile", "real_noise", "--out-dir", str(tmp_path)])
