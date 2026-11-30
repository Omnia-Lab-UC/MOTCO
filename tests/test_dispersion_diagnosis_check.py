"""``scripts/dispersion_diagnosis_check.py``: designs, seeds, the parent binding, the unit, the independent sample,
the diagnosis arms, merge, reproduction and the decision.

Units run at fast CV knobs and few permutations; the decision runs on synthetic tables over the real settings. No
real data are read.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd
import pytest


def _script(name: str):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


dd = _script("dispersion_diagnosis_check")
gd = dd.gd
ubc = dd.ubc
lsc = dd.lsc
ssc = dd.ssc

FAST_CV = {"cv1_splits": 3, "cv2_splits": 4, "n_repeats": 1, "max_components": 6, "random_state": 1203}
PERMS = 39
DESIGNS = tuple(dd.DESIGNS)


@pytest.fixture(scope="module")
def settings():
    return dd.build_settings()


@pytest.fixture(scope="module")
def committed():
    _, stored = dd.parent_binding()
    return stored


# ── 1.1 Settings, units and the parent ───────────────────────────────────────


def test_unit_counts(settings) -> None:
    units = dd.run_units(settings)
    assert len(units) == 8_000
    assert len({ubc.unit_key(unit) for unit in units}) == 8_000
    assert settings["replicates"] == 500
    assert {unit.cell for unit in units} == {"anchor"}
    assert all(sum(1 for unit in units if unit.design == design) == 500 for design in DESIGNS)
    unit_settings = settings["unit_settings"]
    assert unit_settings["permutations"] == 999
    assert unit_settings["replicates"] == {"control": 500, "other": 500}
    assert unit_settings["recorded_spaces"] == ["pca_matched"]
    assert unit_settings["designs"] == list(DESIGNS)
    assert unit_settings["units"]["base_seed"] == 2043
    assert settings["min_available"] == 450
    assert settings["judged_arms"] == ["independent_within_delta", "independent_within_angle",
                                       "independent_within_shape"]


def test_the_parent_files_are_bound(settings) -> None:
    expected = {f"results/group-dispersion-2026-11-24/{name}": ssc.sha256_file(dd.PARENT_DIR / name)
                for name in dd.PARENT_FILE_NAMES}
    assert settings["parent_files"] == expected
    assert len(expected) == 8
    assert settings["parent"]["dir"] == "results/group-dispersion-2026-11-24"
    for profile in ("core", "columns"):
        stored = json.loads((dd.PARENT_DIR / profile / "settings.json").read_text())
        assert settings["parent"]["settings_hashes"][profile] == stored["hash"]


def _fake_geometry(lengths=(10.0, 10.5), sds=(1.0, 2.0)):
    return {"groups": ["A", "B"], "path_lengths": list(lengths), "within_cell_sd": list(sds)}


def _fake_diagnosis(*, state="completed", rejects=None, independent="completed", refit="completed",
                    own_lengths=(10.0, 10.5), independent_lengths=(10.0, 9.9)):
    if state != "completed":
        return {"status": "failed", "error_type": "RuntimeError", "error_message": "patched"}
    rejects = rejects or {}

    def block(prefix):
        return {s: bool(rejects.get(f"{prefix}_{s}", False)) for s in gd.STATISTICS}

    out = {"status": "completed", "rank": 2, "basis_seed": 1, "own": {"geometry": _fake_geometry(own_lengths)}}
    if independent == "failed":
        out["independent"] = {"status": "failed", "error_type": "RuntimeError", "error_message": "patched"}
    else:
        out["independent"] = {"status": "completed", "pair_statistics": {"delta": 0.1, "angle": 1.0, "shape": 0.01},
                              "within": {"p_values": {}, "rejects": block("independent_within")},
                              "unrestricted": {"p_values": {}, "rejects": block("independent_unrestricted")},
                              "geometry": _fake_geometry(independent_lengths)}
    if refit == "failed":
        out["refit"] = {"status": "failed", "error_type": "RuntimeError", "error_message": "patched"}
    else:
        out["refit"] = {"status": "completed", "same_statistics": refit != "inconsistent", "p_values": {},
                        "rejects": block("refit_within")}
    return out


def _fake_record(unit, units, *, rejections=None, status="completed", rank=2, within="consistent", **diagnosis):
    fields = ubc.unit_fields(unit, units)
    base = {**fields, "settings_hash": lsc.settings_hash(units), "status": status,
            "runtime_seconds": {"unit": 1.0, "fit": 0.5, "within_group": 0.2, "diagnosis": 0.3}}
    if status != "completed":
        return {**base, "error_type": "RuntimeError", "error_message": "patched",
                "within_group": {"status": "skipped", "reason": "the parent's unit failed"},
                "diagnosis": {"status": "skipped", "reason": "the parent's unit failed"}}
    rejections = rejections or {}
    arms = {arm: {"p_value": 0.01 if rejections.get(arm) else 0.5, "rejects": bool(rejections.get(arm, False))}
            for arm in ubc.ARMS}
    within_block = {"status": "completed", "strata": "group", "rank": rank, "same_statistics": within == "consistent",
                    "rejects": {s: bool(rejections.get(f"within_group_{s}", False)) for s in gd.STATISTICS}}
    return {
        **base,
        "blocks": ["methylation", "expression", "proteomics"],
        "n_features": 658,
        "n_population_null": 100,
        "production": {"rank": rank, "cv_mean_auroc": 0.9,
                       "span_capture": {"group_difference": 0.5, "pooled_stage": 0.9, "random_share": 0.01}},
        "scan": {"hits": 0, "hits_population_null": 0},
        "fdr": {"discoveries": 0, "discoveries_population_null": 0},
        "spaces": {"pca_matched": {"dimension": rank}},
        "arms": arms,
        "within_group": within_block,
        "diagnosis": _fake_diagnosis(rejects=rejections, **diagnosis),
    }


def _small(**overrides):
    overrides.setdefault("designs", ["n200", "n80_r0.5_s2"])
    overrides.setdefault("replicates", 2)
    overrides.setdefault("permutations", PERMS)
    return dd.build_settings(**overrides)


@pytest.fixture()
def fake_units(monkeypatch):
    monkeypatch.setattr(dd, "evaluate_unit", lambda unit, units: _fake_record(unit, units))


def test_resume_skips_complete_units(tmp_path, monkeypatch) -> None:
    settings = _small()
    calls = []

    def fake(unit, units):
        calls.append(ubc.unit_key(unit))
        return _fake_record(unit, units)

    monkeypatch.setattr(dd, "evaluate_unit", fake)
    assert dd.run_shard(tmp_path, settings, 0, 1, limit=3) == 3
    assert dd.run_shard(tmp_path, settings, 0, 1) == 4 - 3
    assert len(calls) == 4 and len(set(calls)) == 4
    assert dd.run_shard(tmp_path, settings, 0, 1) == 0
    summary = dd.merge(tmp_path)
    assert summary["complete_units"] == 4 and summary["missing_units"] == 0


def test_an_interrupted_line_is_rerun_not_duplicated(tmp_path, fake_units) -> None:
    settings = _small()
    dd.run_shard(tmp_path, settings, 0, 1, limit=2)
    path = lsc.shard_path(tmp_path, 0, 1)
    with path.open("a", encoding="utf-8") as handle:
        handle.write('{"design": "n80_r0.5_s2", "cell": "anc')
    assert dd.run_shard(tmp_path, settings, 0, 1) == 2
    assert len(path.read_text().splitlines()) == 4


def test_shards_are_round_robin(tmp_path, fake_units) -> None:
    settings = _small(replicates=3)
    assert [dd.run_shard(tmp_path, settings, index, 4) for index in range(4)] == [2, 2, 1, 1]
    assert dd.merge(tmp_path)["complete_units"] == 6


def test_a_resume_under_other_settings_is_refused_naming_the_keys(tmp_path, fake_units) -> None:
    dd.run_shard(tmp_path, _small(), 0, 1, limit=1)
    with pytest.raises(SystemExit, match=r"differing: unit_settings.permutations"):
        dd.run_shard(tmp_path, _small(permutations=19), 0, 1)
    with pytest.raises(SystemExit, match=r"differing: replicates, unit_settings.replicates.control"):
        dd.run_shard(tmp_path, _small(replicates=3), 0, 1)


def test_merge_refuses_records_written_under_other_settings(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(dd, "evaluate_unit",
                        lambda unit, units: {**_fake_record(unit, units), "settings_hash": "other"})
    dd.run_shard(tmp_path, _small(), 0, 1, limit=2)
    with pytest.raises(SystemExit, match=r"written under other settings"):
        dd.merge(tmp_path)


def _parent_copy(tmp_path: Path) -> Path:
    target = tmp_path / "parent"
    for profile in dd.PARENT_PROFILES:
        (target / profile).mkdir(parents=True)
    for name in dd.PARENT_FILE_NAMES:
        shutil.copy(dd.PARENT_DIR / name, target / name)
    return target


@pytest.mark.parametrize("name", dd.PARENT_FILE_NAMES)
def test_a_changed_parent_file_is_refused_by_name(tmp_path, fake_units, name) -> None:
    parent = _parent_copy(tmp_path)
    settings = _small(parent_dir=parent)
    assert str(parent / name) in settings["parent_files"]
    out = tmp_path / "run"
    dd.run_shard(out, settings, 0, 1)
    dd.merge(out)
    dd.decide(out)
    with (parent / name).open("a") as handle:
        handle.write("\n")
    for call in (lambda: dd.run_shard(out, settings, 0, 1), lambda: dd.merge(out), lambda: dd.decide(out)):
        with pytest.raises(SystemExit, match=rf"parent/{name} has changed since the settings were written"):
            call()


@pytest.mark.parametrize("profile", dd.PARENT_PROFILES)
def test_a_parent_settings_file_failing_its_hash_is_refused(tmp_path, profile) -> None:
    parent = _parent_copy(tmp_path)
    path = parent / profile / "settings.json"
    stored = json.loads(path.read_text())
    stored["hash"] = "0" * 64
    path.write_text(json.dumps(stored))
    with pytest.raises(SystemExit, match=rf"{profile}/settings.json fails its hash"):
        _small(parent_dir=parent)


def _edit_parent_settings(parent: Path, profile: str, edit) -> None:
    path = parent / profile / "settings.json"
    stored = json.loads(path.read_text())
    edit(stored["settings"])
    stored["hash"] = lsc.settings_hash(stored["settings"])
    path.write_text(json.dumps(stored))


@pytest.mark.parametrize("profile", dd.PARENT_PROFILES)
def test_parent_units_other_than_the_group_dispersion_drivers_are_refused(tmp_path, profile) -> None:
    parent = _parent_copy(tmp_path)
    _edit_parent_settings(parent, profile, lambda s: s["unit_settings"]["rules"].update({"delta": "p <= alpha"}))
    with pytest.raises(SystemExit, match=r"differs from the units group_dispersion_check writes in rules.delta"):
        _small(parent_dir=parent)


def test_a_committed_design_other_than_the_declared_one_is_refused(tmp_path) -> None:
    parent = _parent_copy(tmp_path)

    def edit(settings):
        settings["unit_settings"]["units"]["designs"]["n80_r0.5_s2"]["generator"]["group_dispersion_scale"] = 1.5

    _edit_parent_settings(parent, "columns", edit)
    with pytest.raises(SystemExit, match=r"design 'n80_r0.5_s2' is not the three-block design at column 'n80'"):
        _small(parent_dir=parent)


def test_unknown_designs_are_refused() -> None:
    with pytest.raises(SystemExit, match=r"Unknown design\(s\) \['n200_r0.65_s2'\]"):
        dd.build_settings(designs=["n200_r0.65_s2"])


# ── 1.2 The design builder ───────────────────────────────────────────────────


@pytest.mark.parametrize("design", DESIGNS)
def test_every_design_is_the_parents(settings, committed, design) -> None:
    profile = dd.DESIGNS[design][0]
    parent_units = committed[profile]["unit_settings"]
    units = settings["unit_settings"]
    assert units["units"]["designs"][design] == parent_units["units"]["designs"][design]
    for replicate in (0, 1, 137, 250, 499):
        unit = lsc.Unit(design, "anchor", replicate)
        assert ubc.unit_fields(unit, units) == ubc.unit_fields(unit, parent_units)
        assert ubc.stage_span_generator_params(unit, units) == ubc.stage_span_generator_params(unit, parent_units)
        assert ubc.unit_inputs(unit, units, ubc.unit_fields(unit, units))[1] == ubc.unit_inputs(
            unit, parent_units, ubc.unit_fields(unit, parent_units))[1]
    meta = settings["design_index"][design]
    parent_meta = committed[profile]["design_index"][design]
    assert (meta["profile"], meta["column"], meta["share"], meta["scale"]) == (
        profile, parent_meta["column"], parent_meta["share"], parent_meta["scale"])


@pytest.mark.parametrize("profile", dd.PARENT_PROFILES)
def test_the_unit_settings_differ_from_the_parents_only_in_designs_cells_and_grade(settings, committed,
                                                                                   profile) -> None:
    mine = ubc._canonical(settings["unit_settings"])
    theirs = ubc._canonical(committed[profile]["unit_settings"])
    differing = lsc.settings_difference(theirs, mine)
    assert differing
    assert all(key.startswith(("units.designs.", "designs", "units.cells")) for key in differing), differing


def test_families_take_every_design_once(settings) -> None:
    members = settings["families"]
    assert {family: len(designs) for family, designs in members.items()} == {
        "control": 5, "balanced": 7, "unbalanced": 4}
    flat = [design for designs in members.values() for design in designs]
    assert sorted(flat) == sorted(DESIGNS)
    for design, (_, _, share, scale, family) in dd.DESIGNS.items():
        assert design in members[family]
        if family == "control":
            assert scale is None
        elif family == "balanced":
            assert share == 0.5 and scale is not None
        else:
            assert share != 0.5 and scale is not None


def test_no_design_is_new(committed) -> None:
    for design, (profile, *_) in dd.DESIGNS.items():
        assert design in committed[profile]["design_index"], design
        assert design in committed[profile]["unit_settings"]["designs"], design
    committed_names = {entry["design"] for entry in (*gd.core_entries(), *gd.column_entries())}
    assert set(DESIGNS) <= committed_names


def test_the_designs_carry_their_declared_share_and_scale(settings) -> None:
    designs = settings["unit_settings"]["units"]["designs"]
    for design, (_, _, share, scale, _) in dd.DESIGNS.items():
        generator = designs[design]["generator"]
        assert generator["group_ratio"] == share
        assert generator.get("group_dispersion_scale") == scale
        assert generator["construction"] == "stage_span"
        assert designs[design]["layers"] is None


# ── 1.4 The independent sample ───────────────────────────────────────────────


def _same(left, right) -> bool:
    """Exact recursive equality of datasets' parts: mappings, sequences, arrays, frames and scalars."""

    if isinstance(left, pd.DataFrame | pd.Series):
        return isinstance(right, type(left)) and left.equals(right)
    if isinstance(left, np.ndarray) or isinstance(right, np.ndarray):
        return np.array_equal(np.asarray(left), np.asarray(right), equal_nan=np.asarray(left).dtype.kind == "f")
    if isinstance(left, dict):
        return isinstance(right, dict) and left.keys() == right.keys() and all(_same(left[k], right[k]) for k in left)
    if isinstance(left, list | tuple):
        return (isinstance(right, list | tuple) and len(left) == len(right)
                and all(_same(a, b) for a, b in zip(left, right, strict=True)))
    if hasattr(left, "__dataclass_fields__"):
        return type(left) is type(right) and all(_same(getattr(left, name), getattr(right, name))
                                                  for name in left.__dataclass_fields__)
    if isinstance(left, float) and isinstance(right, float) and np.isnan(left) and np.isnan(right):
        return True
    return left == right


BLOCKS = ("methylation", "expression", "proteomics")
BUILDER_DESIGNS = ("n200_r0.8", "n80_r0.5_s2", "n200_r0.2_s2", "n200_delta0.5_r0.5_s2", "band_n320_r0.5_s2")


@pytest.fixture(scope="module")
def reference():
    from motco.simulations.reference import load_reference

    return load_reference()


@pytest.mark.parametrize("design", BUILDER_DESIGNS)
def test_the_builder_handed_the_generators_stream_is_the_generator(settings, reference, design) -> None:
    from motco.simulations.semisynthetic import generate_semisynthetic_trajectory

    params = ubc.stage_span_generator_params(lsc.Unit(design, "anchor", 3), settings["unit_settings"])
    unit = generate_semisynthetic_trajectory(params, reference=reference)
    built = dd.independent_dataset(params, noise_rng=None, reference=reference)
    for block in BLOCKS:
        assert getattr(built, block).equals(getattr(unit, block)), block
    assert built.metadata.equals(unit.metadata)
    assert _same(built.truth, unit.truth)
    assert _same(built.population_trajectories, unit.population_trajectories)


@pytest.mark.parametrize("design", BUILDER_DESIGNS)
def test_the_independent_sample_is_the_same_population_with_other_noise(settings, reference, design) -> None:
    from motco.simulations.semisynthetic import generate_semisynthetic_trajectory

    replicate = 7
    params = ubc.stage_span_generator_params(lsc.Unit(design, "anchor", replicate), settings["unit_settings"])
    unit = generate_semisynthetic_trajectory(params, reference=reference)
    seed = dd.basis_seed(2043, design, replicate)
    built = dd.independent_dataset(params, noise_rng=np.random.default_rng(seed), reference=reference)
    assert _same(built.truth, unit.truth)
    assert _same(built.population_trajectories, unit.population_trajectories)
    assert built.metadata.equals(unit.metadata)
    for block in BLOCKS:
        mine, theirs = getattr(built, block), getattr(unit, block)
        assert mine.shape == theirs.shape and list(mine.columns) == list(theirs.columns)
        assert not np.any(mine.to_numpy() == theirs.to_numpy()), block
    if params.group_dispersion_scale is not None:
        assert built.truth["group_dispersion"]["scale"] == params.group_dispersion_scale


def test_no_basis_seed_is_a_generator_or_rrpp_seed(settings) -> None:
    units = dd.run_units(settings)
    generator = {lsc.generator_seed(2043, unit.design, unit.replicate) for unit in units}
    rrpp = {lsc.rrpp_seed(2043, unit.design, unit.cell, unit.replicate) for unit in units}
    basis = {dd.basis_seed(2043, unit.design, unit.replicate) for unit in units}
    assert len(basis) == 8_000
    assert not basis & (generator | rrpp)


def test_the_builder_refuses_another_construction(settings) -> None:
    import dataclasses

    params = ubc.stage_span_generator_params(lsc.Unit("n200", "anchor", 0), settings["unit_settings"])
    with pytest.raises(ValueError, match="stage_span construction"):
        dd.independent_dataset(dataclasses.replace(params, construction="surgery"))


# ── 1.3, 1.5 and 1.6 The unit and its arms (real units, fast knobs) ──────────


def _fast(settings):
    settings["unit_settings"]["units"]["pls_cv_params"] = dict(FAST_CV)
    return settings


SAMPLED = (("columns", lsc.Unit("n80_r0.5_s2", "anchor", 1)), ("core", lsc.Unit("n200_r0.2_s2", "anchor", 0)))


@pytest.fixture(scope="module")
def unit_records():
    out = {}
    for profile, unit in SAMPLED:
        mine = _fast(_small(designs=[unit.design]))
        parent = _fast(gd.profile_settings(profile, designs=[unit.design], replicates=2, permutations=PERMS))
        out[unit.design] = (unit, dd.evaluate_unit(unit, mine["unit_settings"]),
                            gd.evaluate_unit(unit, parent["unit_settings"]), mine)
    return out


def _strip(record):
    return {key: value for key, value in record.items() if key not in ("settings_hash", "runtime_seconds", "diagnosis")}


@pytest.mark.parametrize("design", [unit.design for _, unit in SAMPLED])
def test_a_unit_record_equals_the_parent_drivers(unit_records, design) -> None:
    unit, record, parent, mine = unit_records[design]
    assert record["status"] == "completed", record.get("error_message")
    assert record["settings_hash"] == lsc.settings_hash(mine["unit_settings"])
    assert _strip(record) == _strip(parent)
    assert record["within_group"]["status"] == "completed"
    assert record["within_group"]["same_statistics"] is True
    assert record["generator_seed"] == lsc.generator_seed(2043, unit.design, unit.replicate)
    assert {"group_dispersion_unit", "parent_unit", "within_group", "diagnosis", "diagnosis_own",
            "diagnosis_independent", "diagnosis_refit", "unit"} <= set(record["runtime_seconds"])
    diagnosis = record["diagnosis"]
    assert diagnosis["status"] == "completed"
    assert diagnosis["rank"] == record["production"]["rank"]
    assert diagnosis["basis_seed"] == dd.basis_seed(2043, unit.design, unit.replicate)
    assert diagnosis["independent"]["status"] == "completed", diagnosis["independent"].get("error_message")
    assert diagnosis["refit"]["status"] == "completed", diagnosis["refit"].get("error_message")


def test_a_failed_unit_is_recorded_and_the_shard_continues(tmp_path) -> None:
    settings = _fast(_small())

    def broken(*args, **kwargs):
        raise RuntimeError("patched scan failure")

    with mock.patch("motco.stats.interaction.interaction_feature_scan", broken):
        assert dd.run_shard(tmp_path, settings, 0, 4, limit=2) == 1
        assert dd.run_shard(tmp_path, settings, 1, 4, limit=2) == 1
    records = [json.loads(line) for path in sorted((tmp_path / "records").glob("*.jsonl")) for line in path.open()]
    assert len(records) == 2
    for record in records:
        assert record["status"] == "failed"
        assert (record["error_type"], record["error_message"]) == ("RuntimeError", "patched scan failure")
        assert record["within_group"]["status"] == "skipped"
        assert record["diagnosis"]["status"] == "skipped"


def _own_inputs(unit, units, rank):
    from motco.simulations.evaluation import integrate_semisynthetic_dataset

    fields = ubc.unit_fields(unit, units)
    dataset, params = ubc.unit_inputs(unit, units, fields)
    own = integrate_semisynthetic_dataset(dataset, gd.forced_rank_params(params, rank))
    return dataset, params, own, gd.group_strata(dataset.metadata, params.group_col, params.stage_col)


@pytest.mark.parametrize("design", [unit.design for _, unit in SAMPLED])
def test_the_own_model_in_place_of_the_independent_one_is_the_within_group_arm(unit_records, design) -> None:
    unit, record, _, mine = unit_records[design]
    dataset, params, own, strata = _own_inputs(unit, mine["unit_settings"], record["production"]["rank"])
    scores = dd.project(own.artifacts.model, own.artifacts.features, own.matrix)
    assert np.max(np.abs(scores.to_numpy() - own.matrix.to_numpy())) < 1e-9
    reading = dd.basis_readings(dataset, scores, params, strata=strata)
    within = record["within_group"]
    for statistic in dd.STATISTICS:
        assert reading["pair_statistics"][statistic] == pytest.approx(within["pair_statistics"][statistic],
                                                                       abs=1e-9, rel=0)
    assert reading["within"]["p_values"] == within["p_values"]
    assert reading["unrestricted"]["p_values"] == record["production"]["p_values"]
    np.testing.assert_allclose(reading["geometry"]["path_lengths"],
                               record["diagnosis"]["own"]["geometry"]["path_lengths"], atol=1e-9, rtol=0)


@pytest.mark.parametrize("design", [unit.design for _, unit in SAMPLED])
def test_one_stratum_reproduces_rrpp_without_strata(unit_records, design) -> None:
    unit, record, _, mine = unit_records[design]
    dataset, params, own, strata = _own_inputs(unit, mine["unit_settings"], record["production"]["rank"])
    one = gd.strata_reading(dataset, own.matrix, params, strata=np.zeros(len(strata), dtype=int))
    none = gd.strata_reading(dataset, own.matrix, params, strata=None)
    assert one == none
    assert one["p_values"] == record["production"]["p_values"]


@pytest.mark.parametrize("design", [unit.design for _, unit in SAMPLED])
def test_path_lengths_agree_with_delta_on_both_bases(unit_records, design) -> None:
    _, record, _, _ = unit_records[design]
    diagnosis = record["diagnosis"]
    bases = {"own": record["production"]["pair_statistics"]["delta"],
             "independent": diagnosis["independent"]["pair_statistics"]["delta"]}
    for basis, delta in bases.items():
        geometry = diagnosis[basis]["geometry"]
        assert geometry["groups"] == ["A", "B"]
        lengths = geometry["path_lengths"]
        assert abs(lengths[0] - lengths[1]) == pytest.approx(delta, abs=1e-9, rel=0), basis
        assert all(value > 0 for value in geometry["within_cell_sd"])


def test_the_dispersion_ratio_follows_the_scale(unit_records) -> None:
    _, record, _, _ = unit_records["n200_r0.2_s2"]
    for basis in dd.BASES:
        sds = record["diagnosis"][basis]["geometry"]["within_cell_sd"]
        assert 1.6 < sds[1] / sds[0] < 2.4, basis


def test_a_failed_independent_fit_is_recorded_for_these_arms_only(unit_records, monkeypatch) -> None:
    unit, record, _, mine = unit_records["n80_r0.5_s2"]

    def broken(*args, **kwargs):
        raise RuntimeError("patched independent failure")

    monkeypatch.setattr(dd, "independent_dataset", broken)
    diagnosis, timing = dd.diagnosis_arms(unit, mine["unit_settings"], record)
    assert diagnosis["status"] == "completed"
    assert diagnosis["independent"] == {"status": "failed", "error_type": "RuntimeError",
                                        "error_message": "patched independent failure"}
    assert diagnosis["refit"] == record["diagnosis"]["refit"]
    assert diagnosis["own"] == record["diagnosis"]["own"]
    assert {"diagnosis_own", "diagnosis_independent", "diagnosis_refit"} == set(timing)
    marked = {**record, "diagnosis": diagnosis}
    index = ubc._index(dd.rate_rows([marked], mine["unit_settings"]), "design", "cell", "arm")
    assert index[(unit.design, "anchor", "independent_within_delta")]["count"] == 0
    assert index[(unit.design, "anchor", "independent_unrestricted_angle")]["failures"] == 1
    assert index[(unit.design, "anchor", "refit_within_delta")]["count"] == 1
    assert index[(unit.design, "anchor", "within_group_delta")]["count"] == 1


@pytest.mark.parametrize("design", [unit.design for _, unit in SAMPLED])
def test_the_refit_reproduces_the_production_statistics(unit_records, design) -> None:
    _, record, _, _ = unit_records[design]
    refit = record["diagnosis"]["refit"]
    assert refit["same_statistics"] is True
    assert refit["pair_statistics"] == record["production"]["pair_statistics"]
    assert set(refit["p_values"]) == set(dd.STATISTICS)
    assert set(refit["rejects"]) == set(dd.STATISTICS)


def _synthetic(permutations=PERMS):
    from motco.simulations.evaluation import SimulationEvaluationParams

    sizes = ((6, 5, 9), (4, 7, 5))
    groups = np.concatenate([[g] * sizes[g][s] for g in range(2) for s in range(3)])
    stages = np.concatenate([[s] * sizes[g][s] for g in range(2) for s in range(3)])
    metadata = pd.DataFrame({"group": np.where(groups == 0, "A", "B"), "stage": stages})
    rng = np.random.default_rng(4)
    features = 2.0 * rng.normal(size=(3, 6))[stages] + rng.normal(size=(groups.size, 6)) * np.where(
        groups == 1, 2.0, 1.0)[:, None]
    params = SimulationEvaluationParams(permutations=permutations, seed=5, orientation_estimator="net_displacement")
    dataset = SimpleNamespace(metadata=metadata)
    strata = gd.group_strata(metadata, "group", "stage")
    return dataset, params, features, strata


def _rrpp_draws(monkeypatch, scores, dataset, params, strata):
    """RRPP's within-group draws at the unit's seed and its null statistics, captured draw by draw."""

    from motco.simulations.evaluation import build_simulation_trajectory_design
    from motco.stats import permutation

    design = build_simulation_trajectory_design(dataset.metadata, group_col="group", stage_col="stage")
    captured = []
    real = permutation._stratified_permutation

    def capture(rng, groups, n):
        idx = real(rng, groups, n)
        captured.append(idx.tolist())
        return idx

    with monkeypatch.context() as patch:
        patch.setattr(permutation, "_stratified_permutation", capture)
        deltas, angles, shapes = permutation.RRPP(
            scores, design.model_full, design.model_reduced, design.ls_means, design.contrast,
            permutations=int(params.permutations), n_jobs=1, progress=False, seed=params.seed,
            orientation_estimator=params.resolved_orientation_estimator, strata=strata,
        )
    nulls = {"delta": [float(m[0, 1]) for m in deltas], "angle": [float(m[0, 1]) for m in angles],
             "shape": [float(m[0, 1]) for m in shapes]}
    return captured, nulls


def test_the_refit_arm_draws_what_the_within_group_arm_draws(monkeypatch) -> None:
    from motco.stats.pls import fit_plsda_model

    dataset, params, features, strata = _synthetic()
    model = fit_plsda_model(features, dataset.metadata["stage"].astype(str), n_components=2)
    observed = {"delta": 1.0, "angle": 10.0, "shape": 0.1}
    indices, _ = _rrpp_draws(monkeypatch, model.x_scores_, dataset, params, strata)
    reading = dd.refit_reading(dataset, features, params, rank=2, strata=strata, observed=observed,
                               return_indices=True)
    assert len(indices) == PERMS
    assert reading["indices"] == indices
    groups = strata
    assert all(np.array_equal(groups[np.asarray(idx)], groups) for idx in indices)
    assert any(idx != list(range(len(idx))) for idx in indices)


def test_without_the_refit_the_arm_is_the_within_group_arm(monkeypatch) -> None:
    from motco.stats.pls import fit_plsda_model

    dataset, params, features, strata = _synthetic()
    model = fit_plsda_model(features, dataset.metadata["stage"].astype(str), n_components=2)
    _, within = _rrpp_draws(monkeypatch, model.x_scores_, dataset, params, strata)
    reading = dd.refit_reading(dataset, features, params, rank=2, strata=strata,
                               observed={"delta": 1.0, "angle": 10.0, "shape": 0.1},
                               refit=lambda matrix: model.transform(matrix), return_nulls=True)
    for statistic in dd.STATISTICS:
        np.testing.assert_allclose(reading["nulls"][statistic], within[statistic], atol=1e-9, rtol=0)


def test_without_the_refit_a_real_unit_is_its_within_group_arm(unit_records, monkeypatch) -> None:
    unit, record, _, mine = unit_records["n80_r0.5_s2"]
    dataset, params, own, strata = _own_inputs(unit, mine["unit_settings"], record["production"]["rank"])
    model = own.artifacts.model
    _, within = _rrpp_draws(monkeypatch, own.matrix.to_numpy(), dataset, params, strata)
    reading = dd.refit_reading(dataset, own.artifacts.features, params, rank=record["production"]["rank"],
                               strata=strata, observed=record["production"]["pair_statistics"],
                               refit=lambda matrix: model.transform(matrix), return_nulls=True)
    for statistic in dd.STATISTICS:
        np.testing.assert_allclose(reading["nulls"][statistic], within[statistic], atol=1e-9, rtol=0)
    assert reading["p_values"] == record["within_group"]["p_values"]


def test_an_inconsistent_refit_is_marked_for_this_arm_only(unit_records, monkeypatch) -> None:
    unit, record, _, mine = unit_records["n80_r0.5_s2"]
    real = dd.refit_reading

    def shifted(*args, observed, **kwargs):
        moved = dict(observed)
        moved["delta"] = moved["delta"] + 1e-9
        return real(*args, observed=moved, **kwargs)

    monkeypatch.setattr(dd, "refit_reading", shifted)
    diagnosis, _ = dd.diagnosis_arms(unit, mine["unit_settings"], record)
    assert diagnosis["refit"]["status"] == "completed" and diagnosis["refit"]["same_statistics"] is False
    marked = {**record, "diagnosis": diagnosis}
    rates, table = dd.diagnosis_rows([marked], mine["unit_settings"])
    row = next(r for r in table if r["design"] == unit.design)
    assert (row["refit_completed"], row["refit_inconsistent"], row["independent_completed"]) == (1, 1, 1)
    index = ubc._index(rates, "design", "cell", "arm")
    assert all(index[(unit.design, "anchor", arm)]["count"] == 0 for arm in dd.REFIT_ARMS)
    assert all(index[(unit.design, "anchor", arm)]["count"] == 1
               for arm in (*dd.INDEPENDENT_WITHIN_ARMS, *dd.INDEPENDENT_UNRESTRICTED_ARMS))


# ── 1.7 The sbatch array ─────────────────────────────────────────────────────


SBATCH = Path(__file__).resolve().parents[1] / "scripts" / "dispersion_diagnosis_array.sbatch"


def test_the_sbatch_parses_and_prints_its_command(tmp_path) -> None:
    subprocess.run(["bash", "-n", str(SBATCH)], check=True)
    env = {**os.environ, "SLURM_ARRAY_TASK_ID": "3", "N_SHARDS": "160", "DD_OUT": str(tmp_path / "run"),
           "DD_DRY_RUN": "1", "DD_ARGS": "--limit 1", "SLURM_SUBMIT_DIR": str(SBATCH.parents[1])}
    result = subprocess.run(["bash", str(SBATCH)], env=env, check=True, capture_output=True, text=True)
    line = result.stdout.strip()
    assert line.startswith(f"PYTHONPATH={SBATCH.parents[1] / 'src'} python ")
    assert "scripts/dispersion_diagnosis_check.py" in line
    assert line.endswith(f"run --out-dir {tmp_path / 'run'} --shard 3/160 --limit 1")
    assert not (tmp_path / "run").exists()
    relative = subprocess.run(["bash", str(SBATCH)], env={**env, "DD_OUT": "relative"}, capture_output=True,
                              text=True)
    assert relative.returncode == 2 and "must be an absolute path" in relative.stderr


# ── 2.1 Merge ────────────────────────────────────────────────────────────────


def _write_shard(out_dir: Path, settings, records, name="shard_000_of_001.jsonl") -> None:
    lsc.ensure_settings(Path(out_dir), settings)
    (Path(out_dir) / "records").mkdir(parents=True, exist_ok=True)
    with (Path(out_dir) / "records" / name).open("a", encoding="utf-8") as handle:
        for record in records:
            handle.write(lsc._line(record))


def test_merge_writes_one_row_per_design_and_arm_and_counts_failures(tmp_path) -> None:
    settings = _small(replicates=5)
    units = settings["unit_settings"]
    records = []
    special = {
        0: dict(status="failed"),
        1: dict(rejections={"independent_within_delta": True, "refit_within_angle": True},
                own_lengths=(10.0, 11.0), independent_lengths=(10.0, 9.0)),
        2: dict(independent="failed", refit="inconsistent", own_lengths=(10.0, 12.0)),
        3: dict(state="failed"),
        4: dict(refit="failed", rejections={"independent_unrestricted_shape": True}, own_lengths=(10.0, 9.0),
                independent_lengths=(10.0, 10.5)),
    }
    for unit in dd.run_units(settings):
        if unit.design == "n80_r0.5_s2":
            records.append(_fake_record(unit, units, **special[unit.replicate]))
        else:
            records.append(_fake_record(unit, units, rejections={"refit_within_shape": True}))
    _write_shard(tmp_path, settings, records)
    # A duplicate written to a second shard file is counted once.
    _write_shard(tmp_path, settings, records[:1], name="shard_001_of_002.jsonl")
    summary = dd.merge(tmp_path)
    assert summary["complete_units"] == 10 and summary["failed_units"] == 1
    assert summary["refit_inconsistent"] == 1
    rates = ubc._read_csv(tmp_path / "rate_table.csv")
    assert len(rates) == 2 * len(dd.RATE_ARMS)
    keys = [(r["design"], r["cell"], r["arm"]) for r in rates]
    assert len(set(keys)) == len(keys)
    assert [r["arm"] for r in rates[:len(dd.RATE_ARMS)]] == list(dd.RATE_ARMS)
    index = ubc._index(rates, "design", "cell", "arm")

    def counts(arm, design="n80_r0.5_s2"):
        row = index[(design, "anchor", arm)]
        return int(row["count"]), int(row["rejections"]), int(row["failures"])

    # Replicates 1 and 4 read the independent basis; 1 and 2 reach the refit, 2 inconsistent.
    assert counts("independent_within_delta") == (2, 1, 3)
    assert counts("independent_unrestricted_shape") == (2, 1, 3)
    assert counts("refit_within_angle") == (1, 1, 4)
    assert counts("delta") == (4, 0, 1)
    assert counts("refit_within_shape", design="n200") == (5, 5, 0)
    assert index[("n80_r0.5_s2", "anchor", "refit_within_angle")]["rule"] == "p < alpha"
    table = ubc._index(ubc._read_csv(tmp_path / "diagnosis_table.csv"), "design", "cell")
    row = table[("n80_r0.5_s2", "anchor")]
    assert {key: int(row[key]) for key in dd.DIAGNOSIS_COLUMNS[len(ubc.CELL_FIELDS):]} == {
        "units": 5, "parent_completed": 4, "own_completed": 3, "own_failed": 1, "independent_completed": 2,
        "independent_failed": 1, "refit_completed": 2, "refit_failed": 1, "refit_inconsistent": 1}
    paths = ubc._index(ubc._read_csv(tmp_path / "path_table.csv"), "design", "cell", "basis")
    own = paths[("n80_r0.5_s2", "anchor", "own")]
    assert int(own["units"]) == 3
    assert float(own["path_excess_mean"]) == pytest.approx((0.1 + 0.2 - 0.1) / 3)
    assert float(own["path_excess_median"]) == pytest.approx(0.1)
    assert float(own["path_excess_share_above_zero"]) == pytest.approx(2 / 3)
    assert float(own["dispersion_ratio_median"]) == pytest.approx(2.0)
    assert float(own["path_length_mean"]) == pytest.approx((10.5 + 11.0 + 9.5) / 3, abs=1e-4)
    independent = paths[("n80_r0.5_s2", "anchor", "independent")]
    assert int(independent["units"]) == 2
    assert float(independent["path_excess_mean"]) == pytest.approx((-0.1 + 0.05) / 2)
    assert float(independent["path_excess_share_above_zero"]) == pytest.approx(0.5)
    accounting = json.loads((tmp_path / "accounting.json").read_text())
    assert accounting["duplicate_records"] == 1
    assert accounting["failures_by_cell"] == {"n80_r0.5_s2/anchor": 1}
    assert accounting["diagnosis"]["own_failed_by_design"] == {"n80_r0.5_s2/anchor": 1}
    assert accounting["diagnosis"]["independent_failed_by_design"] == {"n80_r0.5_s2/anchor": 1}
    assert accounting["diagnosis"]["refit_failed_by_design"] == {"n80_r0.5_s2/anchor": 1}
    assert accounting["diagnosis"]["refit_inconsistent_by_design"] == {"n80_r0.5_s2/anchor": 1}
    for name in ("cell_table.csv", "within_group_table.csv", "reproduction.json", "merged.jsonl"):
        assert (tmp_path / name).exists()


# ── 2.2 Reproduction ─────────────────────────────────────────────────────────


@pytest.fixture(scope="module")
def committed_tables():
    return {profile: (lsc._read_csv(dd.PARENT_DIR / profile / "rate_table.csv"),
                      lsc._read_csv(dd.PARENT_DIR / profile / "within_group_table.csv"))
            for profile in dd.PARENT_PROFILES}


def _as_mine(committed_tables):
    rates, within = [], []
    for design, (profile, *_) in dd.DESIGNS.items():
        committed_rates, committed_within = committed_tables[profile]
        mine = [dict(row) for row in committed_rates if row["design"] == design and row["cell"] == "anchor"]
        mine += [{**mine[0], "arm": arm, "count": "7", "rejections": "1"} for arm in dd.NEW_ARMS]
        rates += mine
        within += [dict(row) for row in committed_within if row["design"] == design and row["cell"] == "anchor"]
    return rates, within


def test_the_committed_tables_resolve_every_compared_row(settings, committed_tables) -> None:
    rates, within = _as_mine(committed_tables)
    result = dd.reproduction(rates, within, committed_tables, settings)
    assert result["passed"] is True
    assert result["rows_compared"] == 16 * (len(gd.RATE_ARMS) + 1) == 352
    assert result["unresolved_rows"] == [] and result["differing"] == []
    assert all(entry == {"rows_compared": 22, "differing": 0} for entry in result["by_design"].values())
    assert result["designs"] == list(DESIGNS)


def test_the_committed_counts_are_the_proposals(committed_tables) -> None:
    rates, _ = _as_mine(committed_tables)
    index = ubc._index(rates, "design", "cell", "arm")
    quoted = {"n200": (34, 36), "n200_r0.5_s2": (332, 319), "n200_r0.8_s2": (412, 288), "n200_r0.2_s2": (109, 223),
              "band_n320_r0.5_s2": (498, 497), "n80_r0.5_s2": (334, 298)}
    for design, (unrestricted, within) in quoted.items():
        assert int(index[(design, "anchor", "delta")]["rejections"]) == unrestricted, design
        assert int(index[(design, "anchor", "within_group_delta")]["rejections"]) == within, design


def test_the_reproduction_fails_and_lists_every_differing_row(settings, committed_tables) -> None:
    rates, within = _as_mine(committed_tables)
    for row in rates:
        if (row["design"], row["arm"]) in (("n200", "delta"), ("band_n320_r0.5_s2", "within_group_shape")):
            row["rejections"] = str(int(row["rejections"]) + 1)
        if row["arm"] in dd.NEW_ARMS:
            row["rejections"] = "3"  # the new arms have no committed row and are never compared
    within[0]["inconsistent"] = "2"
    result = dd.reproduction(rates, within, committed_tables, settings)
    assert result["passed"] is False
    assert result["rows_compared"] == 352
    assert {(d["design"], d["table"], d["arm"]) for d in result["differing"]} == {
        ("n200", "rate_table", "delta"), ("band_n320_r0.5_s2", "rate_table", "within_group_shape"),
        (within[0]["design"], "within_group_table", "within_group")}
    for entry in result["differing"]:
        if entry["table"] == "rate_table":
            assert entry["reproduced"]["rejections"] == entry["committed"]["rejections"] + 1
        else:
            assert (entry["committed"]["inconsistent"], entry["reproduced"]["inconsistent"]) == (0, 2)
    assert result["by_design"]["n200"]["differing"] == 2
    missing = dd.reproduction([row for row in rates if (row["design"], row["arm"]) != ("n500_r0.8", "fdr")],
                              within, committed_tables, settings)
    assert missing["passed"] is False
    assert missing["unresolved_rows"] == [
        {"design": "n500_r0.8", "table": "rate_table", "cell": "anchor", "arm": "fdr", "missing_from": "this run"}]


def test_an_empty_run_does_not_pass(settings, committed_tables) -> None:
    result = dd.reproduction([], [], committed_tables, settings)
    assert result["passed"] is False and result["rows_compared"] == 0
    assert len(result["unresolved_rows"]) == 352


# ── 2.3 and 2.4 Decision (synthetic tables over the real settings) ───────────


def _rates(settings, rejections=25):
    return [{"design": design, "cell": "anchor", "arm": arm, "count": 500, "rejections": rejections,
             "rate": rejections / 500} for design in settings["unit_settings"]["designs"] for arm in dd.RATE_ARMS]


def _cells(settings):
    return [{"design": design, "cell": "anchor", "completed": 500, "rank_q10": 2, "rank_median": 3, "rank_q90": 4,
             "auroc_median": 0.99} for design in settings["unit_settings"]["designs"]]


def _paths(settings):
    return [{"design": design, "cell": "anchor", "basis": basis, "units": 500,
             "path_excess_mean": 0.04 if basis == "own" else 0.0, "path_excess_median": 0.04,
             "path_excess_share_above_zero": 0.98 if basis == "own" else 0.5, "dispersion_ratio_median": 2.0,
             "path_length_mean": 40.0 if basis == "own" else 38.0}
            for design in settings["unit_settings"]["designs"] for basis in dd.BASES]


@pytest.fixture()
def block(settings):
    return {"settings": settings,
            "accounting": {"missing_units": 0, "failed_units": 0, "within_group": {}, "diagnosis": {}},
            "rates": _rates(settings), "cells": _cells(settings), "paths": _paths(settings),
            "reproduction": {"passed": True, "rows_compared": 352}}


def _set(block, design, arm, rejections, count=None):
    for row in block["rates"]:
        if (row["design"], row["arm"]) == (design, arm):
            row["rejections"] = rejections
            if count is not None:
                row["count"] = count
            return
    raise KeyError((design, arm))


VERDICT_CASES = {
    "in_sample_fit": [],
    "reference_failed": [("band_n320_r0.8", "independent_within_angle", 45),
                         ("n200_r0.5_s2", "independent_within_delta", 60)],
    "excess_remains": [("n200_r0.5_s2", "independent_within_delta", 60),
                       ("n200_r0.2_s2", "independent_within_shape", 60)],
    "unbalanced_excess_remains": [("n200_r0.2_s2", "independent_within_delta", 45)],
}


def test_families_have_their_sizes_and_rule(block) -> None:
    result = dd.decision(block)
    assert {family: entry["m"] for family, entry in result["families"].items()} == dd.FAMILY_M_EXPECTED
    assert all(entry["m"] == entry["m_expected"] for entry in result["families"].values())
    # At 500 units a reading exceeds above 34 rejections; the ceilings are 39, 40 and 39 rejections.
    assert {family: entry["allowed_exceedances"] for family, entry in result["families"].items()} == {
        "control": 2, "balanced": 2, "unbalanced": 1}
    assert {family: round(entry["ceiling_at_median"] * 500) for family, entry in result["families"].items()} == {
        "control": 39, "balanced": 40, "unbalanced": 39}
    observations = [row for family in dd.FAMILIES for row in result["criteria"]["size"][family]["observations"]]
    keys = [(row["design"], row["arm"]) for row in observations]
    assert len(keys) == len(set(keys)) == 48
    assert {row["arm"] for row in observations} == set(dd.JUDGED_ARMS)
    assert {row["design"] for row in observations} == set(DESIGNS)


@pytest.mark.parametrize("verdict", sorted(VERDICT_CASES))
def test_each_verdict_and_every_family_recorded(block, verdict) -> None:
    for design, arm, rejections in VERDICT_CASES[verdict]:
        _set(block, design, arm, rejections)
    result = dd.decision(block)
    assert result["verdict"] == verdict
    assert result["consequence"] == dd.CONSEQUENCES[verdict]
    assert set(result["families"]) == set(dd.FAMILIES)
    assert set(result["consequences"]) == set(dd.VERDICTS)
    assert result["rule_version"] == 1
    failing = {family for family in dd.FAMILIES if not result["families"][family]["holds"]}
    assert failing == set(result["failing"])
    for design, arm, _ in VERDICT_CASES[verdict]:
        family = dd.DESIGNS[design][4]
        assert (design, arm) in {(row["design"], row["arm"]) for row in result["failing"][family]}


def test_reference_failed_states_that_nothing_is_read(block) -> None:
    _set(block, "n200", "independent_within_delta", 45)
    result = dd.decision(block)
    assert result["verdict"] == "reference_failed"
    assert "nothing is read about the source of the excess" in result["consequence"]


def test_the_gate_comes_first(block) -> None:
    block["reproduction"] = {"passed": False, "rows_compared": 352,
                             "differing": [{"design": "n200", "table": "rate_table", "cell": "anchor", "arm": "delta"}]}
    _set(block, "n200", "independent_within_delta", 45)
    result = dd.decision(block)
    assert result["verdict"] == "reproduction_failed"
    assert result["families"]["control"]["holds"] is False
    assert set(result["families"]) == set(dd.FAMILIES)
    assert result["failing"]["reproduction"]["differing"][0]["arm"] == "delta"


def test_exceedances_within_the_allowed_count_hold(block) -> None:
    _set(block, "n200", "independent_within_delta", 36)
    _set(block, "n500_r0.8", "independent_within_shape", 37)
    result = dd.decision(block)
    assert result["families"]["control"]["observed_exceedances"] == 2
    assert result["verdict"] == "in_sample_fit"
    _set(block, "band_n320_r0.8", "independent_within_angle", 36)
    assert dd.decision(block)["verdict"] == "reference_failed"


@pytest.mark.parametrize("count", [449, 0])
def test_a_design_short_of_units_fails_its_family(block, count) -> None:
    _set(block, "n500_r0.5_s2", "independent_within_angle", 20, count=count)
    result = dd.decision(block)
    assert result["families"]["balanced"]["holds"] is False
    assert result["families"]["balanced"]["n_unavailable"] == 1
    assert result["verdict"] == "excess_remains"
    [row] = result["failing"]["balanced"]
    assert (row["design"], row["arm"], row["status"]) == ("n500_r0.5_s2", "independent_within_angle", "unavailable")
    _set(block, "n500_r0.5_s2", "independent_within_angle", 20, count=450)
    assert dd.decision(block)["verdict"] == "in_sample_fit"


def test_the_in_sample_arm_is_reported_and_leaves_the_verdict(block) -> None:
    for design in ("n200_r0.5_s2", "n200_r0.8_s2", "n80_r0.5_s2"):
        _set(block, design, "within_group_delta", 300)
    result = dd.decision(block)
    assert result["verdict"] == "in_sample_fit"
    in_sample = result["in_sample"]
    assert in_sample["arms"] == list(gd.WITHIN_ARMS)
    assert {family: entry["label"]["label"] for family, entry in in_sample["families"].items()} == {
        "control": "holds", "balanced": "exceeds", "unbalanced": "exceeds"}
    assert {family: entry["m"] for family, entry in in_sample["families"].items()} == dd.FAMILY_M_EXPECTED
    assert {(row["design"], row["arm"]) for row in in_sample["failing"]["balanced"]} == {
        ("n200_r0.5_s2", "within_group_delta"), ("n80_r0.5_s2", "within_group_delta")}


def test_recorded_arms_are_labelled_and_leave_the_verdict(block) -> None:
    _set(block, "n200_r0.2_s2", "independent_within_delta", 45)
    before = dd.decision(block)
    for row in block["rates"]:
        if row["arm"] not in dd.JUDGED_ARMS:
            row["rejections"] = row["count"] // 2
    after = dd.decision(block)
    assert after["verdict"] == before["verdict"] == "unbalanced_excess_remains"
    assert after["families"] == before["families"]
    assert set(after["recorded_arms"]) == set(dd.RECORDED_ARMS) == {
        "production", "scan", "fdr", "total", "span", "complement", "pca_matched", "independent_unrestricted",
        "refit_within"}
    for name in dd.RECORDED_ARMS:
        assert set(after["recorded_arms"][name]["families"]) == set(dd.FAMILIES)
        for family in dd.FAMILIES:
            assert before["recorded_arms"][name]["families"][family]["label"] == "holds"
            assert after["recorded_arms"][name]["families"][family]["label"] == "exceeds"
    assert after["recorded_arms"]["refit_within"]["rule"] == "p < alpha"
    assert after["recorded_arms"]["refit_within"]["families"]["balanced"]["m"] == 21
    assert after["recorded_arms"]["production"]["rule"] == "min p <= alpha / 3"
    assert after["recorded_arms"]["production"]["families"]["unbalanced"]["m"] == 4
    assert {family: entry["label"]["label"] for family, entry in after["in_sample"]["families"].items()} == {
        family: "exceeds" for family in dd.FAMILIES}


def test_counts_paths_and_fit_are_reported_per_design(block) -> None:
    _set(block, "n200_r0.5_s2", "within_group_delta", 319)
    _set(block, "n200_r0.5_s2", "independent_within_delta", 21)
    result = dd.decision(block)
    assert [entry["design"] for entry in result["counts"]] == list(DESIGNS)
    entry = next(e for e in result["counts"] if e["design"] == "n200_r0.5_s2")
    assert set(entry["counts"]) == {"own_unrestricted", "own_within", "independent_within",
                                    "independent_unrestricted", "refit_within"}
    assert entry["counts"]["own_within"]["delta"]["n_rejected"] == 319
    assert entry["counts"]["independent_within"]["delta"]["n_rejected"] == 21
    assert entry["counts"]["independent_within"]["shape"]["n_available"] == 500
    assert (entry["share"], entry["scale"], entry["family"], entry["profile"]) == (0.5, 2.0, "balanced", "core")
    paths = next(e for e in result["paths"] if e["design"] == "band_n320_r0.5_s2")
    assert paths["own"]["path_excess_share_above_zero"] == 0.98
    assert paths["independent"]["path_excess_mean"] == 0.0
    assert paths["independent_path_share"] == pytest.approx(0.95)
    fit = next(e for e in result["fit"] if e["design"] == "n80_r0.5_s2")
    assert (fit["rank_median"], fit["auroc_median"], fit["column"]) == (3.0, 0.99, "n80")
    rates = next(e for e in result["rates"] if e["design"] == "n200")
    assert set(rates["rates"]) == set(dd.RATE_ARMS)


# ── End to end on fake units: the parent files are only read ────────────────


def test_decide_runs_from_the_aggregates_alone_and_leaves_the_parent_unchanged(tmp_path, fake_units) -> None:
    before = {name: ssc.sha256_file(dd.PARENT_DIR / name) for name in dd.PARENT_FILE_NAMES}
    settings = _small()
    dd.run_shard(tmp_path, settings, 0, 1)
    summary = dd.merge(tmp_path)
    assert summary["reproduction_passed"] is False
    first = dd.decide(tmp_path)
    assert first["verdict"] == "reproduction_failed"
    written = (tmp_path / dd.DECISION_NAME).read_bytes()
    for path in (tmp_path / "merged.jsonl", tmp_path / "diagnosis_table.csv", tmp_path / "within_group_table.csv",
                 *(tmp_path / "records").glob("*.jsonl")):
        path.unlink()
    dd.decide(tmp_path)
    assert (tmp_path / dd.DECISION_NAME).read_bytes() == written
    assert {name: ssc.sha256_file(dd.PARENT_DIR / name) for name in dd.PARENT_FILE_NAMES} == before


def test_decide_requires_the_merge(tmp_path, fake_units) -> None:
    dd.run_shard(tmp_path, _small(), 0, 1, limit=1)
    with pytest.raises(SystemExit, match=r"run `merge` first"):
        dd.decide(tmp_path)
