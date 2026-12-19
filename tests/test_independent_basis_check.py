"""``scripts/independent_basis_check.py``: designs, seeds, the parent binding, the gate and fresh units, the bases,
the population means, the nulls, the geometry, merge, reproduction and the decision.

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


ib = _script("independent_basis_check")
ddc = ib.ddc
gd = ib.gd
ubc = ib.ubc
lsc = ib.lsc
ssc = ib.ssc

REPO = Path(__file__).resolve().parents[1]
FAST_CV = {"cv1_splits": 3, "cv2_splits": 4, "n_repeats": 1, "max_components": 6, "random_state": 1203}
PERMS = 39
FRESH = tuple(ib.FRESH_DESIGNS)
GATE = ib.GATE_DESIGNS


@pytest.fixture(scope="module")
def settings():
    return ib.build_settings()


@pytest.fixture(scope="module")
def committed():
    _, stored = ib.parent_binding()
    return stored


def _small(**overrides):
    overrides.setdefault("designs", ["band_n320_r0.8", "ib_band_r0.5"])
    overrides.setdefault("replicates", 2)
    overrides.setdefault("gate_replicates", 2)
    overrides.setdefault("permutations", PERMS)
    return ib.build_settings(**overrides)


def _fast(settings):
    for kind in ib.KINDS:
        units = settings[kind]["unit_settings"]
        if units is not None:
            units["units"]["pls_cv_params"] = dict(FAST_CV)
    return settings


# ── 1.1 Settings, units and the parent ───────────────────────────────────────


def test_unit_counts(settings) -> None:
    units = ib.run_units(settings)
    assert len(units) == 7_000
    assert len({ubc.unit_key(unit) for unit in units}) == 7_000
    assert {unit.cell for unit in units} == {"anchor"}
    assert [unit.design for unit in units[:1000]] == ["band_n320_r0.8"] * 500 + ["band_n320_r0.5_s2"] * 500
    assert all(sum(1 for unit in units if unit.design == design) == 500 for design in GATE)
    assert all(sum(1 for unit in units if unit.design == design) == 1000 for design in FRESH)
    for kind, count in (("gate", 500), ("fresh", 1000)):
        unit_settings = settings[kind]["unit_settings"]
        assert unit_settings["permutations"] == 999
        assert unit_settings["replicates"] == {"control": count, "other": count}
        assert unit_settings["units"]["base_seed"] == 2043
        assert unit_settings["units"]["cells"] == [list(ib.CELLS[0])]
        assert settings[kind]["replicates"] == count
    assert settings["gate"]["designs"] == list(GATE)
    assert settings["fresh"]["designs"] == list(FRESH)
    assert settings["min_available"] == 900
    assert settings["families"] == {
        "reference": {"basis": "independent", "null": "population_null", "designs": list(FRESH)},
        "replication": {"basis": "independent", "null": "fl_within", "designs": list(ib.BAND_FRESH)},
    }
    assert ib.BAND_FRESH == ("ib_band_r0.8", "ib_band_r0.5", "ib_band_r0.5_s2")
    assert ib.LADDER == ("ib_band_r0.8", "ib_delta0.1_r0.8", "ib_delta0.2_r0.8", "ib_delta0.5_r0.8")


def test_the_parent_files_are_bound(settings) -> None:
    expected = {f"results/dispersion-diagnosis-2026-11-30/{name}": ssc.sha256_file(ib.PARENT_DIR / name)
                for name in ib.PARENT_FILE_NAMES}
    assert settings["parent_files"] == expected
    assert len(expected) == 4
    assert settings["parent"]["dir"] == "results/dispersion-diagnosis-2026-11-30"
    stored = json.loads((ib.PARENT_DIR / "settings.json").read_text())
    assert settings["parent"]["settings_hash"] == stored["hash"]


def _fake_geometry(lengths=(10.0, 10.5), sds=(1.0, 2.0), common=(1.0, 0.5)):
    return {"groups": ["A", "B"], "path_lengths": list(lengths), "within_cell_sd": list(sds),
            "common_observed": common[0], "common_population": common[1]}


def _fake_block(*, state="completed", rejects=None, failed_bases=(), failed_nulls=(), common_mean=2.0,
                lengths=(10.0, 10.5), consistent=True):
    if state != "completed":
        return {"status": "failed", "error_type": "RuntimeError", "error_message": "patched"}
    rejects = rejects or {}
    failed = {"status": "failed", "error_type": "RuntimeError", "error_message": "patched"}
    bases = {}
    for basis in ib.BASES:
        if basis in failed_bases:
            bases[basis] = dict(failed)
            continue
        nulls = {}
        for null in ib.BASIS_NULLS[basis]:
            if (basis, null) in failed_nulls:
                nulls[null] = dict(failed)
                continue
            nulls[null] = {"status": "completed", "p_values": {},
                           "rejects": {s: bool(rejects.get(ib.arm_name(basis, null, s), False))
                                       for s in ib.STATISTICS},
                           "null_median": {}, "common_mean": common_mean, "draws": 999}
        bases[basis] = {"status": "completed", "rank": 3, "pair_statistics": {"delta": 0.5, "angle": 20.0,
                                                                              "shape": 0.1},
                        "nulls": nulls, "geometry": _fake_geometry(lengths)}
        if basis == "own":
            bases[basis]["check"] = {"same_statistics": consistent, "same_p_values": True}
    return {"status": "completed", "rank": 3, "basis_seed": 1, "bases": bases}


def _fake_diagnosis(rejects):
    def block(prefix):
        return {s: bool(rejects.get(f"{prefix}_{s}", False)) for s in gd.STATISTICS}

    return {"status": "completed", "rank": 3, "basis_seed": 1, "own": {"geometry": _fake_geometry()},
            "independent": {"status": "completed", "pair_statistics": {"delta": 0.1, "angle": 1.0, "shape": 0.01},
                            "within": {"p_values": {}, "rejects": block("independent_within")},
                            "unrestricted": {"p_values": {}, "rejects": block("independent_unrestricted")},
                            "geometry": _fake_geometry()},
            "refit": {"status": "completed", "same_statistics": True, "p_values": {}, "rejects": block("refit_within")}}


def _fake_record(unit, settings, *, status="completed", rejects=None, **block):
    kind = ib.unit_kind(settings, unit.design)
    units = settings[kind]["unit_settings"]
    base = {**ubc.unit_fields(unit, units), "settings_hash": lsc.settings_hash(units), "status": status,
            "runtime_seconds": {"unit": 1.0, "fit": 0.5, "independent_basis": 0.3}}
    if status != "completed":
        skipped = {"status": "skipped", "reason": "patched"}
        out = {**base, "error_type": "RuntimeError", "error_message": "patched", "independent_basis": skipped}
        if kind == "gate":
            out.update(within_group=skipped, diagnosis=skipped)
        return out
    rejects = rejects or {}
    record = {**base, "production": {"rank": 3, "cv_mean_auroc": 0.6, "pair_statistics": {}, "p_values": {},
                                     "span_capture": {"group_difference": 0.5, "pooled_stage": 0.4,
                                                      "random_share": 0.01}},
              "independent_basis": _fake_block(rejects=rejects, **block)}
    if kind == "gate":
        record.update({
            "blocks": ["methylation", "expression", "proteomics"], "n_features": 658, "n_population_null": 100,
            "scan": {"hits": 0, "hits_population_null": 0}, "fdr": {"discoveries": 0,
                                                                    "discoveries_population_null": 0},
            "spaces": {"pca_matched": {"dimension": 3}},
            "arms": {arm: {"p_value": 0.5, "rejects": bool(rejects.get(arm, False))} for arm in ubc.ARMS},
            "within_group": {"status": "completed", "strata": "group", "rank": 3, "same_statistics": True,
                             "rejects": {s: bool(rejects.get(f"within_group_{s}", False)) for s in gd.STATISTICS}},
            "diagnosis": _fake_diagnosis(rejects),
        })
    return record


@pytest.fixture()
def fake_units(monkeypatch):
    monkeypatch.setattr(ib, "evaluate_unit", lambda unit, settings: _fake_record(unit, settings))


def test_resume_skips_complete_units(tmp_path, monkeypatch) -> None:
    settings = _small()
    calls = []

    def fake(unit, settings):
        calls.append(ubc.unit_key(unit))
        return _fake_record(unit, settings)

    monkeypatch.setattr(ib, "evaluate_unit", fake)
    assert ib.run_shard(tmp_path, settings, 0, 1, limit=3) == 3
    assert ib.run_shard(tmp_path, settings, 0, 1) == 4 - 3
    assert len(calls) == 4 and len(set(calls)) == 4
    assert ib.run_shard(tmp_path, settings, 0, 1) == 0
    summary = ib.merge(tmp_path)
    assert summary["complete_units"] == 4 and summary["missing_units"] == 0


def test_an_interrupted_line_is_rerun_not_duplicated(tmp_path, fake_units) -> None:
    settings = _small()
    ib.run_shard(tmp_path, settings, 0, 1, limit=2)
    path = lsc.shard_path(tmp_path, 0, 1)
    with path.open("a", encoding="utf-8") as handle:
        handle.write('{"design": "ib_band_r0.5", "cell": "anc')
    assert ib.run_shard(tmp_path, settings, 0, 1) == 2
    assert len(path.read_text().splitlines()) == 4


def test_shards_are_round_robin(tmp_path, fake_units) -> None:
    settings = _small(replicates=3, gate_replicates=1)
    assert [ib.run_shard(tmp_path, settings, index, 3) for index in range(3)] == [2, 1, 1]
    assert ib.merge(tmp_path)["complete_units"] == 4


def test_a_resume_under_other_settings_is_refused_naming_the_keys(tmp_path, fake_units) -> None:
    ib.run_shard(tmp_path, _small(), 0, 1, limit=1)
    with pytest.raises(SystemExit, match=r"differing: fresh.unit_settings.permutations, "
                                         r"gate.unit_settings.permutations, permutations"):
        ib.run_shard(tmp_path, _small(permutations=19), 0, 1)
    with pytest.raises(SystemExit, match=r"differing: fresh.replicates, fresh.unit_settings.replicates.control"):
        ib.run_shard(tmp_path, _small(replicates=3), 0, 1)


def test_merge_refuses_records_written_under_other_settings(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(ib, "evaluate_unit",
                        lambda unit, settings: {**_fake_record(unit, settings), "settings_hash": "other"})
    ib.run_shard(tmp_path, _small(), 0, 1, limit=2)
    with pytest.raises(SystemExit, match=r"written under other settings"):
        ib.merge(tmp_path)


def _parent_copy(tmp_path: Path) -> Path:
    target = tmp_path / "parent"
    target.mkdir(parents=True)
    for name in ib.PARENT_FILE_NAMES:
        shutil.copy(ib.PARENT_DIR / name, target / name)
    return target


@pytest.mark.parametrize("name", ib.PARENT_FILE_NAMES)
def test_a_changed_parent_file_is_refused_by_name(tmp_path, fake_units, name) -> None:
    parent = _parent_copy(tmp_path)
    settings = _small(parent_dir=parent)
    assert str(parent / name) in settings["parent_files"]
    out = tmp_path / "run"
    ib.run_shard(out, settings, 0, 1)
    ib.merge(out)
    ib.decide(out)
    with (parent / name).open("a") as handle:
        handle.write("\n")
    for call in (lambda: ib.run_shard(out, settings, 0, 1), lambda: ib.merge(out), lambda: ib.decide(out)):
        with pytest.raises(SystemExit, match=rf"parent/{name} has changed since the settings were written"):
            call()


def test_a_parent_settings_file_failing_its_hash_is_refused(tmp_path) -> None:
    parent = _parent_copy(tmp_path)
    path = parent / "settings.json"
    stored = json.loads(path.read_text())
    stored["hash"] = "0" * 64
    path.write_text(json.dumps(stored))
    with pytest.raises(SystemExit, match=r"settings.json fails its hash"):
        _small(parent_dir=parent)


def _edit_parent_settings(parent: Path, edit) -> None:
    path = parent / "settings.json"
    stored = json.loads(path.read_text())
    edit(stored["settings"])
    stored["hash"] = lsc.settings_hash(stored["settings"])
    path.write_text(json.dumps(stored))


def test_parent_settings_other_than_the_diagnosis_are_refused(tmp_path) -> None:
    parent = _parent_copy(tmp_path)
    _edit_parent_settings(parent, lambda s: s["unit_settings"]["rules"].update({"delta": "p <= alpha"}))
    with pytest.raises(SystemExit, match=r"differs from the units group_dispersion_check writes in rules.delta"):
        _small(parent_dir=parent)
    parent = _parent_copy(tmp_path / "second")
    _edit_parent_settings(parent, lambda s: s.update(driver="other"))
    with pytest.raises(SystemExit, match=r"is not the dispersion diagnosis's settings"):
        _small(parent_dir=parent)


def test_a_band_design_other_than_the_band_generator_is_refused(tmp_path) -> None:
    parent = _parent_copy(tmp_path)

    def edit(settings):
        settings["unit_settings"]["units"]["designs"]["band_n320_r0.5_s2"]["generator"]["delta_expr"] = 0.06

    _edit_parent_settings(parent, edit)
    with pytest.raises(SystemExit, match=r"differs from the units|is not the band generator"):
        _small(parent_dir=parent)


def test_unknown_designs_are_refused() -> None:
    with pytest.raises(SystemExit, match=r"Unknown design\(s\) \['band_n320_r0.5'\]"):
        ib.build_settings(designs=["band_n320_r0.5"])


# ── 1.2 The design builder ───────────────────────────────────────────────────


@pytest.mark.parametrize("design", GATE)
def test_every_gate_design_is_the_diagnosis(settings, committed, design) -> None:
    units, theirs = settings["gate"]["unit_settings"], committed["unit_settings"]
    assert units["units"]["designs"][design] == theirs["units"]["designs"][design]
    assert units["units"]["cells"] == theirs["units"]["cells"]
    for replicate in (0, 1, 137, 250, 499):
        unit = lsc.Unit(design, "anchor", replicate)
        assert ubc.unit_fields(unit, units) == ubc.unit_fields(unit, theirs)
        assert ubc.stage_span_generator_params(unit, units) == ubc.stage_span_generator_params(unit, theirs)
        assert ubc.unit_inputs(unit, units, ubc.unit_fields(unit, units))[1] == ubc.unit_inputs(
            unit, theirs, ubc.unit_fields(unit, theirs))[1]
        assert ib.basis_seed(2043, design, replicate) == ddc.basis_seed(2043, design, replicate)
    meta = settings["gate"]["design_index"][design]
    assert meta == {key: committed["design_index"][design][key] for key in ("column", "share", "scale", "family")}


def test_the_gate_unit_settings_differ_from_the_diagnosis_only_in_designs_and_grade(settings, committed) -> None:
    differing = lsc.settings_difference(ubc._canonical(committed["unit_settings"]),
                                        ubc._canonical(settings["gate"]["unit_settings"]))
    assert differing
    assert all(key.startswith(("units.designs.", "designs")) for key in differing), differing


def test_the_band_generator_is_the_stage_effect_runs(settings) -> None:
    stored = ssc.load_parent(gd.BAND_DIR)["settings"]
    expected = gd.committed_generator("band_n320", stored, gd.BAND_DIR)
    assert settings["fresh"]["band_generator"] == expected
    assert expected["group_ratio"] == 0.5 and "group_dispersion_scale" not in expected


def _difference(left, right):
    keys = set(left) | set(right)
    return {key for key in keys if left.get(key, "<absent>") != right.get(key, "<absent>")}


@pytest.mark.parametrize("design", FRESH)
def test_a_fresh_design_differs_from_the_band_generator_only_where_declared(settings, design) -> None:
    band = settings["fresh"]["band_generator"]
    generator = settings["fresh"]["unit_settings"]["units"]["designs"][design]["generator"]
    delta, share, scale = ib.FRESH_DESIGNS[design]
    assert generator["group_ratio"] == share
    assert generator.get("group_dispersion_scale") == scale
    assert {generator[key] for key in ubc.STAGE_EFFECT_KEYS} == {delta}
    differing = _difference(band, generator)
    if delta == ib.BAND_DELTA:
        assert differing <= {"group_ratio", "group_dispersion_scale"}
    else:
        assert (share, scale) == (0.8, None)
        assert differing == {"group_ratio", *ubc.STAGE_EFFECT_KEYS}
        assert _difference(gd.design_generator(band, 0.8, None), generator) == set(ubc.STAGE_EFFECT_KEYS)
    assert settings["fresh"]["unit_settings"]["units"]["designs"][design]["layers"] is None


def _committed_design_names() -> set[str]:
    names: set[str] = set()
    paths = [*(REPO / "results" / "dispersion-diagnosis-2026-11-30").glob("settings.json"),
             *(REPO / "results" / "group-dispersion-2026-11-24").glob("*/settings.json"),
             *(REPO / "results" / "stage-effect-scaling-2026-11-24").glob("*/settings.json"),
             *(REPO / "results" / "univariate-baseline-2026-11-23").glob("*/settings.json")]
    assert len(paths) >= 7
    for path in paths:
        stored = json.loads(path.read_text())["settings"]
        names |= set(stored.get("design_index") or {})
        units = stored.get("unit_settings", stored)
        names |= set(units.get("designs") or [])
        names |= set((units.get("units") or {}).get("designs") or {})
    return names


def test_no_fresh_design_name_is_committed() -> None:
    names = _committed_design_names()
    assert {"band_n320", "band_n320_r0.8", "n200"} <= names
    assert not set(FRESH) & names


def _committed_seeds() -> dict[str, set[int]]:
    out: dict[str, set[int]] = {"generator": set(), "rrpp": set(), "basis": set()}
    stored = json.loads((ib.PARENT_DIR / "settings.json").read_text())["settings"]["unit_settings"]
    sources = [(stored, True)]
    for profile in ("core", "columns"):
        path = REPO / "results" / "group-dispersion-2026-11-24" / profile / "settings.json"
        sources.append((json.loads(path.read_text())["settings"]["unit_settings"], False))
    for units, with_basis in sources:
        base = int(units["units"]["base_seed"])
        reps = int(units["replicates"]["control"])
        cells = [cell[0] for cell in units["units"]["cells"]]
        for design in units["designs"]:
            for replicate in range(reps):
                out["generator"].add(lsc.generator_seed(base, design, replicate))
                out["rrpp"] |= {lsc.rrpp_seed(base, design, cell, replicate) for cell in cells}
                if with_basis:
                    out["basis"].add(ddc.basis_seed(base, design, replicate))
    return out


def test_no_fresh_seed_is_a_committed_seed(settings) -> None:
    fresh = [unit for unit in ib.run_units(settings) if unit.design in FRESH]
    assert len(fresh) == 6_000
    mine = {
        "generator": {lsc.generator_seed(2043, u.design, u.replicate) for u in fresh},
        "rrpp": {lsc.rrpp_seed(2043, u.design, u.cell, u.replicate) for u in fresh},
        "basis": {ib.basis_seed(2043, u.design, u.replicate) for u in fresh},
    }
    assert all(len(seeds) == 6_000 for seeds in mine.values())
    theirs = _committed_seeds()
    assert len(theirs["basis"]) == 8_000
    every = set().union(*theirs.values())
    for role, seeds in mine.items():
        assert not seeds & every, role
    assert not mine["generator"] & mine["rrpp"] and not mine["basis"] & (mine["generator"] | mine["rrpp"])


# ── 1.3–1.7 Real units (fast knobs) ──────────────────────────────────────────

GATE_UNIT = lsc.Unit("band_n320_r0.8", "anchor", 1)
FRESH_UNIT = lsc.Unit("ib_band_r0.5_s2", "anchor", 0)


@pytest.fixture(scope="module")
def unit_records():
    mine = _fast(_small(designs=[GATE_UNIT.design, FRESH_UNIT.design]))
    parent = ddc.build_settings(designs=[GATE_UNIT.design], replicates=2, permutations=PERMS)
    parent["unit_settings"]["units"]["pls_cv_params"] = dict(FAST_CV)
    return {
        "settings": mine,
        "gate": ib.evaluate_unit(GATE_UNIT, mine),
        "gate_parent": ddc.evaluate_unit(GATE_UNIT, parent["unit_settings"]),
        "fresh": ib.evaluate_unit(FRESH_UNIT, mine),
        "fresh_baseline": ubc.evaluate_unit(FRESH_UNIT, mine["fresh"]["unit_settings"]),
    }


def _strip(record):
    return {key: value for key, value in record.items()
            if key not in ("settings_hash", "runtime_seconds", "independent_basis")}


def test_a_gate_unit_record_equals_the_diagnosis_drivers(unit_records) -> None:
    record, parent = unit_records["gate"], unit_records["gate_parent"]
    assert record["status"] == "completed", record.get("error_message")
    assert _strip(record) == _strip(parent)
    assert record["settings_hash"] == lsc.settings_hash(unit_records["settings"]["gate"]["unit_settings"])
    assert record["diagnosis"]["status"] == "completed"
    assert {"diagnosis_unit", "own_refit", "independent_sample", "independent_fit", "own_nulls",
            "independent_nulls", "independent_r2_fit", "independent_r19_nulls", "independent_basis",
            "unit"} <= set(record["runtime_seconds"])
    block = record["independent_basis"]
    assert block["status"] == "completed"
    assert block["rank"] == record["production"]["rank"]
    assert block["basis_seed"] == ddc.basis_seed(2043, GATE_UNIT.design, GATE_UNIT.replicate)
    assert {basis: entry["status"] for basis, entry in block["bases"].items()} == dict.fromkeys(ib.BASES,
                                                                                                "completed")


def test_a_fresh_units_production_is_the_univariate_baselines(unit_records) -> None:
    record, baseline = unit_records["fresh"], unit_records["fresh_baseline"]
    assert record["status"] == "completed", record.get("error_message")
    assert baseline["status"] == "completed"
    assert record["production"] == baseline["production"]
    assert {key: record[key] for key in ("generator_seed", "rrpp_seed", "design", "cell", "replicate")} == {
        key: baseline[key] for key in ("generator_seed", "rrpp_seed", "design", "cell", "replicate")}
    assert record["basis_seed"] == ib.basis_seed(2043, FRESH_UNIT.design, FRESH_UNIT.replicate)
    assert {"fit", "evaluation", "independent_basis", "unit"} <= set(record["runtime_seconds"])


def test_a_failed_unit_is_recorded_and_the_shard_continues(tmp_path) -> None:
    settings = _fast(_small(designs=["ib_band_r0.5"]))

    def broken(*args, **kwargs):
        raise RuntimeError("patched evaluation failure")

    with mock.patch("motco.simulations.evaluation.evaluate_semisynthetic_trajectory", broken):
        assert ib.run_shard(tmp_path, settings, 0, 1, limit=2) == 2
    records = [json.loads(line) for line in lsc.shard_path(tmp_path, 0, 1).open()]
    assert len(records) == 2
    for record in records:
        assert record["status"] == "failed"
        assert (record["error_type"], record["error_message"]) == ("RuntimeError", "patched evaluation failure")
        assert record["independent_basis"]["status"] == "skipped"


def _inputs(unit, settings):
    """A unit's dataset, parameters, production fit (fast CV) and production block, as the driver builds them."""

    from motco.simulations.evaluation import evaluate_semisynthetic_trajectory, integrate_semisynthetic_dataset

    units = settings[ib.unit_kind(settings, unit.design)]["unit_settings"]
    dataset, params = ubc.unit_inputs(unit, units, ubc.unit_fields(unit, units))
    latent = integrate_semisynthetic_dataset(dataset, params)
    production = ib.production_block(evaluate_semisynthetic_trajectory(dataset, params, latent=latent))
    return units, dataset, params, latent, production


@pytest.fixture(scope="module")
def fresh_inputs(unit_records):
    return _inputs(FRESH_UNIT, unit_records["settings"])


def _independent_scores(unit, units, params, latent, rank):
    from motco.simulations.evaluation import integrate_semisynthetic_dataset

    generator = ubc.stage_span_generator_params(unit, units)
    seed = ib.basis_seed(2043, unit.design, unit.replicate)
    sample = ddc.independent_dataset(generator, noise_rng=np.random.default_rng(seed))
    fit = integrate_semisynthetic_dataset(sample, gd.forced_rank_params(params, rank))
    return fit.artifacts.model, ddc.project(fit.artifacts.model, latent.artifacts.features, latent.matrix)


def test_the_gate_units_independent_basis_is_the_diagnosis(unit_records) -> None:
    record = unit_records["gate"]
    independent = record["independent_basis"]["bases"]["independent"]
    theirs = record["diagnosis"]["independent"]
    assert independent["pair_statistics"] == theirs["pair_statistics"]
    assert independent["nulls"]["fl_within"]["p_values"] == theirs["within"]["p_values"]
    assert independent["nulls"]["fl_unrestricted"]["p_values"] == theirs["unrestricted"]["p_values"]
    own = record["independent_basis"]["bases"]["own"]
    assert own["check"] == {"same_statistics": True, "same_p_values": True}
    assert own["nulls"]["fl_within"]["p_values"] == record["within_group"]["p_values"]
    np.testing.assert_allclose(independent["geometry"]["path_lengths"], theirs["geometry"]["path_lengths"],
                               atol=1e-12, rtol=0)


def test_the_three_independent_fits_share_one_sample(unit_records, fresh_inputs, monkeypatch) -> None:
    from motco.simulations import evaluation

    units, dataset, params, latent, production = fresh_inputs
    built, fitted = [], []
    real_builder, real_fit = ddc.independent_dataset, evaluation.integrate_semisynthetic_dataset

    def builder(*args, **kwargs):
        built.append(real_builder(*args, **kwargs))
        return built[-1]

    def fit(data, fit_params, **kwargs):
        fitted.append((data, (fit_params.integration_params or {}).get("forced_components")))
        return real_fit(data, fit_params, **kwargs)

    monkeypatch.setattr(ddc, "independent_dataset", builder)
    monkeypatch.setattr(evaluation, "integrate_semisynthetic_dataset", fit)
    block, _ = ib.basis_block(FRESH_UNIT, units, dataset, params, latent, production)
    assert len(built) == 1
    ranks = sorted({rank for _, rank in fitted})
    assert ranks == sorted({production["rank"], 2, 19})
    assert all(data is built[0] for data, _ in fitted)
    assert {basis: block["bases"][basis]["rank"] for basis in ib.INDEPENDENT_BASES} == {
        "independent": production["rank"], "independent_r2": 2, "independent_r19": 19}
    assert block["bases"] == unit_records["fresh"]["independent_basis"]["bases"]


def test_a_failed_independent_fit_is_recorded_for_its_basis_only(unit_records, fresh_inputs, monkeypatch) -> None:
    from motco.simulations import evaluation

    units, dataset, params, latent, production = fresh_inputs
    real_fit = evaluation.integrate_semisynthetic_dataset

    def fit(data, fit_params, **kwargs):
        if (fit_params.integration_params or {}).get("forced_components") == 19 and data is not dataset:
            raise RuntimeError("patched rank-19 failure")
        return real_fit(data, fit_params, **kwargs)

    monkeypatch.setattr(evaluation, "integrate_semisynthetic_dataset", fit)
    block, timing = ib.basis_block(FRESH_UNIT, units, dataset, params, latent, production)
    assert block["status"] == "completed"
    assert block["bases"]["independent_r19"] == {"status": "failed", "error_type": "RuntimeError",
                                                 "error_message": "patched rank-19 failure"}
    reference = unit_records["fresh"]["independent_basis"]["bases"]
    for basis in ("own", "independent", "independent_r2"):
        assert block["bases"][basis] == reference[basis], basis
    assert "independent_r19_nulls" in timing


def test_a_failed_independent_sample_fails_the_three_independent_bases(unit_records, fresh_inputs,
                                                                         monkeypatch) -> None:
    units, dataset, params, latent, production = fresh_inputs

    def broken(*args, **kwargs):
        raise RuntimeError("patched sample failure")

    monkeypatch.setattr(ddc, "independent_dataset", broken)
    block, _ = ib.basis_block(FRESH_UNIT, units, dataset, params, latent, production)
    assert block["bases"]["own"] == unit_records["fresh"]["independent_basis"]["bases"]["own"]
    for basis in ib.INDEPENDENT_BASES:
        assert block["bases"][basis]["error_message"] == "patched sample failure"


def test_the_population_rows_are_the_units_features_columns(fresh_inputs) -> None:
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor

    _, dataset, params, latent, _ = fresh_inputs
    features = latent.artifacts.features
    rows = ib.population_rows(dataset, params, features)
    assert list(rows.columns) == list(features.columns) and rows.shape == features.shape
    assert rows.index.equals(features.index)
    preprocessor = fit_omics_preprocessor(dataset)
    assert np.array_equal(concatenate_blocks(preprocessor.transform_dataset(dataset)).to_numpy(),
                          features.to_numpy())
    joint = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    for position in (0, 100, 319):
        meta = dataset.metadata.iloc[position]
        np.testing.assert_array_equal(rows.iloc[position].to_numpy(),
                                      joint.loc[(str(meta["group"]), str(meta["stage"]))].to_numpy())


@pytest.mark.parametrize("design", ["ib_band_r0.8", "ib_delta0.5_r0.8"])
def test_the_population_means_are_a_large_samples_cell_means(design) -> None:
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor
    from motco.simulations.reference import load_reference

    settings = _small(designs=[design])
    units = settings["fresh"]["unit_settings"]
    unit = lsc.Unit(design, "anchor", 0)
    dataset, params = ubc.unit_inputs(unit, units, ubc.unit_fields(unit, units))
    preprocessor = fit_omics_preprocessor(dataset)
    population = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    generator = ubc.stage_span_generator_params(unit, units)
    reference = load_reference()
    frames, keys = [], []
    for copy in range(40):
        sample = ddc.independent_dataset(generator, noise_rng=np.random.default_rng([20261218, copy]),
                                         reference=reference)
        frames.append(concatenate_blocks(preprocessor.transform_dataset(sample)).to_numpy())
        keys.extend(zip(sample.metadata["group"].astype(str), sample.metadata["stage"].astype(str), strict=True))
    pooled = np.vstack(frames)
    labels = pd.Series([f"{group}|{stage}" for group, stage in keys])
    for (group, stage), expected in population.iterrows():
        rows = pooled[(labels == f"{group}|{stage}").to_numpy()]
        assert rows.shape[0] >= 40 * 20
        mean = rows.mean(axis=0)
        se = rows.std(axis=0, ddof=1) / np.sqrt(rows.shape[0])
        z = np.abs(mean - expected.to_numpy()) / se
        assert np.all(z < 4.0), (group, stage, float(z.max()))


def _synthetic(permutations=PERMS, seed=5):
    from motco.simulations.evaluation import SimulationEvaluationParams, build_simulation_trajectory_design

    sizes = ((6, 5, 9), (4, 7, 5))
    groups = np.concatenate([[g] * sizes[g][s] for g in range(2) for s in range(3)])
    stages = np.concatenate([[s] * sizes[g][s] for g in range(2) for s in range(3)])
    metadata = pd.DataFrame({"group": np.where(groups == 0, "A", "B"), "stage": stages})
    rng = np.random.default_rng(4)
    population = 2.0 * rng.normal(size=(3, 4))[stages]
    errors = rng.normal(size=(groups.size, 4)) * np.where(groups == 1, 2.0, 1.0)[:, None]
    params = SimulationEvaluationParams(permutations=permutations, seed=seed, orientation_estimator="net_displacement")
    dataset = SimpleNamespace(metadata=metadata)
    design = build_simulation_trajectory_design(metadata, group_col="group", stage_col="stage")
    draws = ib.draw_indices(groups.size, seed, permutations, groups=gd.group_strata(metadata, "group", "stage"),
                            stages=stages)
    return dataset, params, design, population, errors, draws


def test_the_freedman_lane_draws_are_rrpps_on_both_bases(unit_records, fresh_inputs) -> None:
    units, dataset, params, latent, production = fresh_inputs
    record = unit_records["fresh"]["independent_basis"]["bases"]
    groups = gd.group_strata(dataset.metadata, params.group_col, params.stage_col)
    _, scores = _independent_scores(FRESH_UNIT, units, params, latent, production["rank"])
    for basis, matrix in (("own", latent.matrix), ("independent", scores)):
        within = gd.strata_reading(dataset, matrix, params, strata=groups)
        one = gd.strata_reading(dataset, matrix, params, strata=np.zeros(len(groups), dtype=int))
        assert record[basis]["nulls"]["fl_within"]["p_values"] == within["p_values"], basis
        assert record[basis]["nulls"]["fl_unrestricted"]["p_values"] == one["p_values"], basis
        assert record[basis]["pair_statistics"] == within["pair_statistics"], basis


def test_the_own_basis_under_unrestricted_draws_is_production(unit_records) -> None:
    record = unit_records["fresh"]
    own = record["independent_basis"]["bases"]["own"]
    assert own["pair_statistics"] == record["production"]["pair_statistics"]
    assert own["nulls"]["fl_unrestricted"]["p_values"] == record["production"]["p_values"]
    assert own["check"] == {"same_statistics": True, "same_p_values": True}


def test_the_draws_are_rrpps_index_for_index(monkeypatch) -> None:
    from motco.stats import permutation

    dataset, params, design, population, errors, draws = _synthetic()
    matrix = population + errors
    groups = gd.group_strata(dataset.metadata, "group", "stage")
    stages = dataset.metadata["stage"].to_numpy()
    for name, strata in (("within", groups), ("exchange", stages)):
        captured = []
        real = permutation._stratified_permutation

        def capture(rng, rows, n, captured=captured, real=real):
            idx = real(rng, rows, n)
            captured.append(idx.tolist())
            return idx

        with monkeypatch.context() as patch:
            patch.setattr(permutation, "_stratified_permutation", capture)
            permutation.RRPP(matrix, design.model_full, design.model_reduced, design.ls_means, design.contrast,
                             permutations=PERMS, n_jobs=1, progress=False, seed=params.seed,
                             orientation_estimator="net_displacement", strata=strata)
        assert [idx.tolist() for idx in draws[name]] == captured, name
    rng = np.random.default_rng(params.seed)
    assert [idx.tolist() for idx in draws["unrestricted"]] == [rng.permutation(len(groups)).tolist()
                                                               for _ in range(PERMS)]


def test_population_means_with_the_fitted_values_is_fl_within() -> None:
    dataset, params, design, population, errors, draws = _synthetic()
    matrix = pd.DataFrame(population + errors)
    fitted, _ = ib.reduced_parts(matrix, design.model_reduced)
    with mock.patch.object(ddc, "path_geometry", lambda *args: {}):
        reading = ib.basis_reading(matrix, fitted, dataset, params, design, draws, ("fl_within", "population_means"),
                                   keep_draws=True)
    within, means = reading["nulls"]["fl_within"], reading["nulls"]["population_means"]
    for statistic in ib.STATISTICS:
        np.testing.assert_allclose(means["null_statistics"][statistic], within["null_statistics"][statistic],
                                   atol=1e-9, rtol=0)
    assert means["p_values"] == within["p_values"]


def test_the_population_null_draws_the_population_means_plus_the_permuted_errors() -> None:
    from motco.stats.trajectory import estimate_difference

    dataset, params, design, population, errors, draws = _synthetic()
    matrix = population + errors
    fitted, residual = ib.reduced_parts(matrix, design.model_reduced)
    parts = ib.null_parts("population_null", matrix, fitted, residual, population)
    assert parts[0] is population
    np.testing.assert_allclose(parts[1], errors, atol=1e-12, rtol=0)
    for idx in draws["within"][:5]:
        np.testing.assert_allclose(ib.null_draw("population_null", *parts, idx), population + errors[idx],
                                   atol=1e-12, rtol=0)
    with mock.patch.object(ddc, "path_geometry", lambda *args: {}):
        reading = ib.basis_reading(matrix, population, dataset, params, design, draws, ("population_null",),
                                   keep_draws=True)
    expected = [estimate_difference(population + errors[idx], design.model_full, design.ls_means, design.contrast,
                                    orientation_estimator="net_displacement")[1][0, 1] for idx in draws["within"]]
    np.testing.assert_allclose(reading["nulls"]["population_null"]["null_statistics"]["angle"], expected,
                               atol=1e-9, rtol=0)


def test_every_exchange_draw_keeps_each_rows_stage_and_the_pooled_stage_means() -> None:
    dataset, _, _, population, errors, draws = _synthetic()
    matrix = population + errors
    stages = dataset.metadata["stage"].to_numpy()
    groups = gd.group_strata(dataset.metadata, "group", "stage")
    assert len(draws["exchange"]) == PERMS
    for idx in draws["exchange"]:
        assert np.array_equal(stages[idx], stages)
        drawn = ib.null_draw("exchange", None, matrix, idx)
        for stage in range(3):
            np.testing.assert_allclose(drawn[stages == stage].mean(axis=0), matrix[stages == stage].mean(axis=0),
                                       atol=1e-12, rtol=0)
    assert any(not np.array_equal(groups[idx], groups) for idx in draws["exchange"])
    assert all(np.array_equal(groups[idx], groups) for idx in draws["within"])


def test_a_failed_null_is_recorded_for_that_null_only(monkeypatch) -> None:
    dataset, params, design, population, errors, draws = _synthetic()
    matrix = population + errors
    with mock.patch.object(ddc, "path_geometry", lambda *args: {}):
        clean = ib.basis_reading(matrix, population, dataset, params, design, draws, ib.NULLS)
        real = ib.null_draw

        def broken(null, *args):
            if null == "population_means":
                raise RuntimeError("patched null failure")
            return real(null, *args)

        monkeypatch.setattr(ib, "null_draw", broken)
        reading = ib.basis_reading(matrix, population, dataset, params, design, draws, ib.NULLS)
    assert reading["nulls"]["population_means"] == {"status": "failed", "error_type": "RuntimeError",
                                                    "error_message": "patched null failure"}
    for null in ib.NULLS:
        if null != "population_means":
            assert reading["nulls"][null] == clean["nulls"][null], null


def test_the_common_trajectory_reading_on_hand_built_ls_means() -> None:
    means = np.array([[0.0, 0.0], [1.0, 0.0], [3.0, 1.0],      # group A, stages 0..2
                      [1.0, 1.0], [1.0, 2.0], [2.0, 5.0]])     # group B
    # Net displacements: A (3, 1), B (1, 4); their mean (2, 2.5).
    assert ib.common_squared_length(means, [[0, 1, 2], [3, 4, 5]]) == pytest.approx(2.0**2 + 2.5**2)


def test_the_common_trajectory_means_are_over_every_draw() -> None:
    dataset, params, design, population, errors, draws = _synthetic()
    matrix = population + errors
    with mock.patch.object(ddc, "path_geometry", lambda *args: {}):
        reading = ib.basis_reading(matrix, population, dataset, params, design, draws, ib.NULLS, keep_draws=True)
    weights = ib.ls_mean_map(design)
    for null, entry in reading["nulls"].items():
        assert entry["draws"] == len(entry["common"]) == PERMS, null
        assert entry["common_mean"] == pytest.approx(float(np.mean(entry["common"])), abs=1e-12)
    exchange = reading["nulls"]["exchange"]
    assert exchange["common"][0] == pytest.approx(
        ib.common_squared_length(weights @ matrix[draws["exchange"][0]], design.contrast), abs=1e-12)
    assert reading["geometry"]["common_observed"] == pytest.approx(
        ib.common_squared_length(weights @ matrix, design.contrast), abs=1e-12)
    assert reading["geometry"]["common_population"] == pytest.approx(
        ib.common_squared_length(weights @ population, design.contrast), abs=1e-12)


def test_the_exchange_mean_is_over_all_999_draws() -> None:
    dataset, params, design, population, errors, draws = _synthetic(permutations=999)
    matrix = population + errors
    with mock.patch.object(ddc, "path_geometry", lambda *args: {}):
        reading = ib.basis_reading(matrix, population, dataset, params, design, draws, ("exchange",),
                                   keep_draws=True)
    exchange = reading["nulls"]["exchange"]
    weights = ib.ls_mean_map(design)
    lengths = [ib.common_squared_length(weights @ matrix[idx], design.contrast) for idx in draws["exchange"]]
    assert exchange["draws"] == len(exchange["common"]) == len(draws["exchange"]) == 999
    np.testing.assert_allclose(exchange["common"], lengths, atol=1e-12, rtol=0)
    assert exchange["common_mean"] == pytest.approx(float(np.mean(lengths)), abs=1e-12)
    assert exchange["common_mean"] != pytest.approx(float(np.mean(lengths[:998])), abs=1e-12)


@pytest.mark.parametrize("kind", ["gate", "fresh"])
def test_path_lengths_agree_with_delta_on_every_basis(unit_records, kind) -> None:
    for basis, entry in unit_records[kind]["independent_basis"]["bases"].items():
        geometry = entry["geometry"]
        assert geometry["groups"] == ["A", "B"]
        lengths = geometry["path_lengths"]
        assert abs(lengths[0] - lengths[1]) == pytest.approx(entry["pair_statistics"]["delta"], abs=1e-9, rel=0)
        assert geometry["common_observed"] > 0 and geometry["common_population"] >= 0
        for null, reading in entry["nulls"].items():
            assert reading["draws"] == PERMS, (basis, null)
        assert set(entry["nulls"]) == set(ib.BASIS_NULLS[basis])


# ── 1.8 The sbatch array ─────────────────────────────────────────────────────


SBATCH = REPO / "scripts" / "independent_basis_array.sbatch"


def test_the_sbatch_parses_and_prints_its_command(tmp_path) -> None:
    subprocess.run(["bash", "-n", str(SBATCH)], check=True)
    env = {**os.environ, "SLURM_ARRAY_TASK_ID": "3", "N_SHARDS": "140", "IB_OUT": str(tmp_path / "run"),
           "IB_DRY_RUN": "1", "IB_ARGS": "--limit 1", "SLURM_SUBMIT_DIR": str(REPO)}
    result = subprocess.run(["bash", str(SBATCH)], env=env, check=True, capture_output=True, text=True)
    line = result.stdout.strip()
    assert line.startswith(f"PYTHONPATH={REPO / 'src'} python ")
    assert "scripts/independent_basis_check.py" in line
    assert line.endswith(f"run --out-dir {tmp_path / 'run'} --shard 3/140 --limit 1")
    assert not (tmp_path / "run").exists()
    relative = subprocess.run(["bash", str(SBATCH)], env={**env, "IB_OUT": "relative"}, capture_output=True,
                              text=True)
    assert relative.returncode == 2 and "must be an absolute path" in relative.stderr
    text = SBATCH.read_text()
    assert "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1" in text
    assert "--array=0-139%48" in text


# ── 2.1 Merge ────────────────────────────────────────────────────────────────


def _write_shard(out_dir: Path, settings, records, name="shard_000_of_001.jsonl") -> None:
    lsc.ensure_settings(Path(out_dir), settings)
    (Path(out_dir) / "records").mkdir(parents=True, exist_ok=True)
    with (Path(out_dir) / "records" / name).open("a", encoding="utf-8") as handle:
        for record in records:
            handle.write(lsc._line(record))


def _rows_per_design() -> int:
    return sum(len(nulls) for nulls in ib.BASIS_NULLS.values()) * len(ib.STATISTICS)


def test_merge_writes_one_row_per_design_basis_null_and_statistic(tmp_path) -> None:
    settings = _small(replicates=5, gate_replicates=1)
    records = []
    special = {
        0: dict(status="failed"),
        1: dict(rejects={"independent.population_null.angle": True, "own.exchange.delta": True},
                lengths=(10.0, 11.0)),
        2: dict(failed_bases=("independent_r19",), failed_nulls=(("independent", "population_means"),)),
        3: dict(state="failed"),
        4: dict(rejects={"independent.population_null.angle": True}, common_mean=4.0, consistent=False),
    }
    for unit in ib.run_units(settings):
        if unit.design == "ib_band_r0.5":
            records.append(_fake_record(unit, settings, **special[unit.replicate]))
        else:
            records.append(_fake_record(unit, settings, rejects={"within_group_delta": True}))
    _write_shard(tmp_path, settings, records)
    _write_shard(tmp_path, settings, records[:1], name="shard_001_of_002.jsonl")
    summary = ib.merge(tmp_path)
    assert summary["complete_units"] == 6 and summary["failed_units"] == 1
    rates = ubc._read_csv(tmp_path / "rate_table.csv")
    new = [row for row in rates if row["basis"]]
    assert len(new) == 2 * _rows_per_design() == 2 * 36
    keys = [(r["design"], r["basis"], r["null"], r["statistic"]) for r in new]
    assert len(set(keys)) == len(keys)
    assert all(r["arm"] == ib.arm_name(r["basis"], r["null"], r["statistic"]) for r in new)
    parent_rows = [row for row in rates if not row["basis"]]
    assert {row["design"] for row in parent_rows} == {"band_n320_r0.8"}
    assert [row["arm"] for row in parent_rows] == list(ddc.RATE_ARMS)
    assert rates[0]["design"] == "band_n320_r0.8" and rates[-1]["design"] == "ib_band_r0.5"
    index = ubc._index(new, "design", "arm")

    def counts(arm, design="ib_band_r0.5"):
        row = index[(design, arm)]
        return int(row["count"]), int(row["rejections"]), int(row["failures"])

    assert counts("independent.population_null.angle") == (3, 2, 2)
    assert counts("independent.population_means.angle") == (2, 0, 3)
    assert counts("independent_r19.fl_within.delta") == (2, 0, 3)
    assert counts("own.exchange.delta") == (3, 1, 2)
    assert counts("own.fl_within.shape", design="band_n320_r0.8") == (1, 0, 0)
    table = ubc._index(ubc._read_csv(tmp_path / "diagnosis_table.csv"), "design")
    row = table[("ib_band_r0.5",)]
    assert {key: int(row[key]) for key in ("units", "completed", "block_completed", "block_failed",
                                           "independent_r19_completed", "independent_r19_failed",
                                           "independent.population_means_completed",
                                           "independent.population_means_failed")} == {
        "units": 5, "completed": 4, "block_completed": 3, "block_failed": 1, "independent_r19_completed": 2,
        "independent_r19_failed": 1, "independent.population_means_completed": 2,
        "independent.population_means_failed": 1}
    cells = ubc._index(ubc._read_csv(tmp_path / "cell_table.csv"), "design")
    assert int(cells[("ib_band_r0.5",)]["completed"]) == 4 and int(cells[("ib_band_r0.5",)]["own_consistent"]) == 2
    geometry = ubc._index(ubc._read_csv(tmp_path / "geometry_table.csv"), "design", "basis")
    own = geometry[("ib_band_r0.5", "own")]
    assert int(own["units"]) == 3
    assert float(own["common_observed_mean"]) == pytest.approx(1.0)
    assert float(own["common_population_ratio"]) == pytest.approx(0.5)
    assert float(own["common_fl_within_mean"]) == pytest.approx((2.0 + 2.0 + 4.0) / 3, abs=1e-4)
    assert float(own["common_fl_within_ratio"]) == pytest.approx(8.0 / 3, abs=1e-4)
    assert own["common_population_null_mean"] == ""
    assert float(own["path_excess_mean"]) == pytest.approx((0.05 + 0.1 + 0.05) / 3, abs=1e-6)
    accounting = json.loads((tmp_path / "accounting.json").read_text())
    assert accounting["duplicate_records"] == 1
    assert accounting["failures_by_cell"] == {"ib_band_r0.5/anchor": 1}
    assert accounting["readings"]["failed_by_design"] == {
        "block_failed": {"ib_band_r0.5/anchor": 1}, "independent_r19_failed": {"ib_band_r0.5/anchor": 1},
        "independent.population_means_failed": {"ib_band_r0.5/anchor": 1}}
    assert set(accounting["by_kind"]) == {"gate", "fresh"}
    for name in ("reproduction.json", "merged.jsonl"):
        assert (tmp_path / name).exists()


# ── 2.2 Reproduction ─────────────────────────────────────────────────────────


@pytest.fixture(scope="module")
def committed_tables():
    return {name: lsc._read_csv(ib.PARENT_DIR / f"{name}.csv")
            for name in ("rate_table", "within_group_table", "diagnosis_table")}


def _as_mine(committed_tables):
    out = {name: [dict(row) for row in rows if row["design"] in GATE and row["cell"] == "anchor"]
           for name, rows in committed_tables.items()}
    template = out["rate_table"][0]
    out["rate_table"] += [{**template, "arm": "independent.fl_within.angle", "basis": "independent",
                           "null": "fl_within", "statistic": "angle", "count": "7", "rejections": "1"}]
    return out


ROWS_PER_GATE_DESIGN = len(ddc.RATE_ARMS) + 2


def test_the_committed_tables_resolve_every_compared_row(settings, committed_tables) -> None:
    result = ib.reproduction(_as_mine(committed_tables), committed_tables, settings)
    assert result["passed"] is True
    assert result["rows_compared"] == 2 * ROWS_PER_GATE_DESIGN
    assert result["unresolved_rows"] == [] and result["differing"] == []
    assert result["by_design"] == {design: {"rows_compared": ROWS_PER_GATE_DESIGN, "differing": 0}
                                   for design in GATE}


def test_the_committed_counts_are_the_proposals(committed_tables) -> None:
    index = ubc._index(committed_tables["rate_table"], "design", "cell", "arm")
    quoted = {"band_n320_r0.8": (13, 42, 19), "band_n320_r0.5_s2": (14, 49, 26)}
    for design, counts in quoted.items():
        assert tuple(int(index[(design, "anchor", f"independent_within_{s}")]["rejections"])
                     for s in ib.STATISTICS) == counts
        assert int(index[(design, "anchor", "independent_within_angle")]["count"]) == 500


def test_the_reproduction_fails_and_lists_every_differing_row(settings, committed_tables) -> None:
    mine = _as_mine(committed_tables)
    for row in mine["rate_table"]:
        if (row["design"], row["arm"]) == ("band_n320_r0.8", "independent_within_angle"):
            row["rejections"] = str(int(row["rejections"]) - 1)
        if row.get("basis"):
            row["rejections"] = "3"  # the new readings have no committed row and are never compared
    mine["within_group_table"][0]["inconsistent"] = "2"
    mine["diagnosis_table"][1]["refit_failed"] = "1"
    result = ib.reproduction(mine, committed_tables, settings)
    assert result["passed"] is False
    assert result["rows_compared"] == 2 * ROWS_PER_GATE_DESIGN
    assert {(d["design"], d["table"], d["arm"]) for d in result["differing"]} == {
        ("band_n320_r0.8", "rate_table", "independent_within_angle"),
        (mine["within_group_table"][0]["design"], "within_group_table", "within_group_table"),
        (mine["diagnosis_table"][1]["design"], "diagnosis_table", "diagnosis_table")}
    angle = next(d for d in result["differing"] if d["table"] == "rate_table")
    assert (angle["committed"]["rejections"], angle["reproduced"]["rejections"]) == (42, 41)
    missing = ib.reproduction({**mine, "rate_table": [row for row in mine["rate_table"]
                                                      if (row["design"], row["arm"]) != ("band_n320_r0.5_s2", "fdr")]},
                              committed_tables, settings)
    assert {"design": "band_n320_r0.5_s2", "table": "rate_table", "cell": "anchor", "arm": "fdr",
            "missing_from": "this run"} in missing["unresolved_rows"]


def test_an_empty_run_does_not_pass(settings, committed_tables) -> None:
    empty = {name: [] for name in committed_tables}
    result = ib.reproduction(empty, committed_tables, settings)
    assert result["passed"] is False and result["rows_compared"] == 0
    assert len(result["unresolved_rows"]) == 2 * ROWS_PER_GATE_DESIGN
    no_gate = ib.reproduction(empty, committed_tables, _small(designs=["ib_band_r0.5"]))
    assert no_gate["passed"] is False and no_gate["reason"] == "no gate design is in this run"


# ── 2.3 and 2.4 Decision (synthetic tables over the real settings) ───────────


def _rates(rejections=50, count=1000):
    rows = []
    for design in (*GATE, *FRESH):
        for basis in ib.BASES:
            for null in ib.BASIS_NULLS[basis]:
                for statistic in ib.STATISTICS:
                    rows.append({"design": design, "cell": "anchor", "arm": ib.arm_name(basis, null, statistic),
                                 "basis": basis, "null": null, "statistic": statistic,
                                 "count": 500 if design in GATE else count,
                                 "rejections": 25 if design in GATE else rejections,
                                 "rate": (25 / 500) if design in GATE else rejections / count})
    return rows


@pytest.fixture()
def block(settings, committed_tables):
    cells = [{"design": design, "cell": "anchor", "completed": 1000, "rank_q10": 2, "rank_median": 5,
              "rank_q90": 12, "auroc_median": 0.62, "capture_pooled_stage_median": 0.3, "own_consistent": 1000}
             for design in (*GATE, *FRESH)]
    geometry = [{"design": design, "cell": "anchor", "basis": basis, "units": 1000, "common_observed_mean": 2.0,
                 "common_population_mean": 1.0, "common_fl_within_mean": 3.0, "common_fl_within_ratio": 1.5}
                for design in (*GATE, *FRESH) for basis in ib.BASES]
    return {"settings": settings, "accounting": {"missing_units": 0, "failed_units": 0, "readings": {}},
            "rates": _rates(), "cells": cells, "geometry": geometry,
            "reproduction": {"passed": True, "rows_compared": 2 * ROWS_PER_GATE_DESIGN},
            "committed_rates": committed_tables["rate_table"]}


def _set(block, design, arm, rejections, count=None):
    for row in block["rates"]:
        if (row["design"], row["arm"]) == (design, arm):
            row["rejections"] = rejections
            if count is not None:
                row["count"] = count
            return
    raise KeyError((design, arm))


VERDICT_CASES = {
    "not_replicated": [],
    "estimated_null": [("ib_band_r0.5", "independent.fl_within.angle", 75),
                       ("ib_band_r0.8", "independent.fl_within.angle", 66)],
    "reference_invalid": [("ib_band_r0.5", "independent.population_null.angle", 75),
                          ("ib_band_r0.5", "independent.fl_within.angle", 75)],
}


def test_families_have_their_sizes_and_rule(block) -> None:
    result = ib.decision(block)
    assert {family: entry["m"] for family, entry in result["families"].items()} == ib.FAMILY_M_EXPECTED
    # At 1,000 units a reading exceeds above 63 rejections; the ceilings are 70 and 68.
    assert {family: entry["allowed_exceedances"] for family, entry in result["families"].items()} == {
        "reference": 2, "replication": 1}
    assert {family: round(entry["ceiling_at_median"] * 1000) for family, entry in result["families"].items()} == {
        "reference": 70, "replication": 68}
    reference = result["criteria"]["size"]["reference"]["observations"]
    assert {(row["design"], row["basis"], row["null"]) for row in reference} == {
        (design, "independent", "population_null") for design in FRESH}
    replication = result["criteria"]["size"]["replication"]["observations"]
    assert {(row["design"], row["null"]) for row in replication} == {
        (design, "fl_within") for design in ib.BAND_FRESH}


@pytest.mark.parametrize("verdict", sorted(VERDICT_CASES))
def test_each_verdict_and_both_families_recorded(block, verdict) -> None:
    for design, arm, rejections in VERDICT_CASES[verdict]:
        _set(block, design, arm, rejections)
    result = ib.decision(block)
    assert result["verdict"] == verdict
    assert result["consequence"] == ib.CONSEQUENCES[verdict]
    assert set(result["families"]) == set(ib.FAMILIES)
    assert set(result["consequences"]) == set(ib.VERDICTS)
    assert result["rule_version"] == 1
    failing = {family for family in ib.FAMILIES if not result["families"][family]["holds"]}
    assert failing == set(result["failing"])


def test_reference_invalid_states_that_nothing_is_read(block) -> None:
    _set(block, "ib_delta0.5_r0.8", "independent.population_null.delta", 71)
    result = ib.decision(block)
    assert result["verdict"] == "reference_invalid"
    assert "nothing is read about the Freedman-Lane draws" in result["consequence"]


def test_the_gate_comes_first(block) -> None:
    block["reproduction"] = {"passed": False, "rows_compared": 46,
                             "differing": [{"design": "band_n320_r0.8", "table": "rate_table", "cell": "anchor",
                                            "arm": "independent_within_angle"}]}
    _set(block, "ib_band_r0.5", "independent.fl_within.angle", 75)
    result = ib.decision(block)
    assert result["verdict"] == "reproduction_failed"
    assert set(result["families"]) == set(ib.FAMILIES)
    assert result["families"]["replication"]["holds"] is False
    assert result["failing"]["reproduction"]["differing"][0]["arm"] == "independent_within_angle"


def test_exceedances_within_the_allowed_count_hold(block) -> None:
    _set(block, "ib_band_r0.5", "independent.population_null.delta", 65)
    _set(block, "ib_delta0.2_r0.8", "independent.population_null.shape", 66)
    _set(block, "ib_band_r0.8", "independent.fl_within.angle", 64)
    result = ib.decision(block)
    assert result["families"]["reference"]["observed_exceedances"] == 2
    assert result["families"]["replication"]["observed_exceedances"] == 1
    assert result["verdict"] == "not_replicated"
    _set(block, "ib_band_r0.5_s2", "independent.fl_within.delta", 64)
    assert ib.decision(block)["verdict"] == "estimated_null"


@pytest.mark.parametrize("count", [899, 0])
def test_a_design_short_of_units_fails_its_family(block, count) -> None:
    _set(block, "ib_delta0.1_r0.8", "independent.population_null.angle", 40, count=count)
    result = ib.decision(block)
    assert result["families"]["reference"]["holds"] is False
    assert result["families"]["reference"]["n_unavailable"] == 1
    assert result["verdict"] == "reference_invalid"
    [row] = result["failing"]["reference"]
    assert (row["design"], row["statistic"], row["status"]) == ("ib_delta0.1_r0.8", "angle", "unavailable")
    _set(block, "ib_delta0.1_r0.8", "independent.population_null.angle", 40, count=900)
    assert ib.decision(block)["verdict"] == "not_replicated"


def test_a_missing_design_fails_its_family(block) -> None:
    block["rates"] = [row for row in block["rates"] if row["design"] != "ib_band_r0.5_s2"]
    result = ib.decision(block)
    assert result["families"]["replication"]["n_unavailable"] == 3
    assert result["verdict"] == "reference_invalid"


def test_the_gate_designs_new_readings_leave_the_verdict(block) -> None:
    _set(block, "ib_band_r0.5", "independent.fl_within.angle", 75)
    before = ib.decision(block)
    for row in block["rates"]:
        if row["design"] in GATE:
            row["rejections"] = 400
    after = ib.decision(block)
    assert after["verdict"] == before["verdict"] == "estimated_null"
    assert after["families"] == before["families"]
    assert after["gate"] != before["gate"]


def test_recorded_readings_are_labelled_and_leave_the_verdict(block) -> None:
    _set(block, "ib_band_r0.5", "independent.fl_within.angle", 75)
    before = ib.decision(block)
    judged = {ib.arm_name("independent", "population_null", s) for s in ib.STATISTICS} | {
        ib.arm_name("independent", "fl_within", s) for s in ib.STATISTICS}
    for row in block["rates"]:
        if row["arm"] not in judged:
            row["rejections"] = 500
    after = ib.decision(block)
    assert after["verdict"] == before["verdict"] == "estimated_null"
    assert after["families"] == before["families"]
    for basis in ib.BASES:
        assert set(after["labels"][basis]) == set(ib.BASIS_NULLS[basis])
        for null in ib.BASIS_NULLS[basis]:
            assert set(after["labels"][basis][null]) == {"band", "ladder"}
            if (basis, null) in (("independent", "population_null"), ("independent", "fl_within")):
                continue
            assert before["labels"][basis][null]["ladder"]["label"] == "holds"
            assert after["labels"][basis][null]["band"]["label"] == "exceeds"
            assert after["labels"][basis][null]["band"]["m"] == 9
    assert before["labels"]["independent"]["fl_within"]["band"]["label"] == "exceeds"
    assert after["production"]["band_angle_exceeds"] is True
    assert before["production"]["band_angle_exceeds"] is False


def test_the_ladder_fixed_ranks_common_trajectory_gate_and_fit_are_reported(block) -> None:
    _set(block, "ib_delta0.2_r0.8", "independent.population_means.angle", 33)
    _set(block, "ib_delta0.1_r0.8", "independent_r19.population_null.delta", 44)
    result = ib.decision(block)
    assert [entry["design"] for entry in result["ladder"]] == list(ib.LADDER)
    assert [entry["delta"] for entry in result["ladder"]] == [0.05, 0.1, 0.2, 0.5]
    step = next(entry for entry in result["ladder"] if entry["design"] == "ib_delta0.2_r0.8")
    assert set(step["counts"]) == {"independent", "own"}
    assert set(step["counts"]["independent"]) == {"fl_within", "population_means", "population_null"}
    assert set(step["counts"]["own"]) == {"fl_unrestricted", "exchange"}
    assert step["counts"]["independent"]["population_means"]["angle"]["n_rejected"] == 33
    fixed = next(entry for entry in result["fixed_ranks"] if entry["design"] == "ib_delta0.1_r0.8")
    assert fixed["counts"]["independent_r19"]["population_null"]["delta"]["n_rejected"] == 44
    assert [entry["design"] for entry in result["fixed_ranks"]] == list(FRESH)
    common = [entry for entry in result["common_trajectory"] if entry["design"] == "ib_band_r0.8"]
    assert [entry["basis"] for entry in common] == list(ib.BASES)
    assert common[0]["common_fl_within_ratio"] == 1.5
    gate = {entry["design"]: entry for entry in result["gate"]}
    assert set(gate) == set(GATE)
    beside = gate["band_n320_r0.8"]["committed"]["independent.fl_within"]
    assert beside["arms"] == list(ddc.INDEPENDENT_WITHIN_ARMS)
    assert beside["committed"]["angle"] == {"n_available": 500, "n_rejected": 42}
    assert beside["equal"] is False
    fit = {entry["design"]: entry for entry in result["fit"]}
    assert (fit["ib_band_r0.5"]["rank_median"], fit["ib_band_r0.5"]["auroc_median"]) == (5.0, 0.62)
    production = result["production"]
    assert [entry["design"] for entry in production["counts"]] == list(FRESH)
    assert [row["design"] for row in production["band_angle"]] == list(ib.BAND_FRESH)


def test_the_gate_readings_equal_their_committed_counts_when_they_match(block, committed_tables) -> None:
    committed = ubc._index(committed_tables["rate_table"], "design", "cell", "arm")
    for (basis, null), arms in ib.GATE_COMMITTED_ARMS.items():
        for design in GATE:
            for statistic, arm in zip(ib.STATISTICS, arms, strict=True):
                row = committed[(design, "anchor", arm)]
                _set(block, design, ib.arm_name(basis, null, statistic), int(row["rejections"]),
                     count=int(row["count"]))
    result = ib.decision(block)
    for entry in result["gate"]:
        assert all(reading["equal"] for reading in entry["committed"].values()), entry["design"]


# ── End to end on fake units: the parent files are only read ────────────────


def test_decide_runs_from_the_aggregates_alone_and_leaves_the_parent_unchanged(tmp_path, fake_units) -> None:
    before = {name: ssc.sha256_file(ib.PARENT_DIR / name) for name in ib.PARENT_FILE_NAMES}
    settings = _small()
    ib.run_shard(tmp_path, settings, 0, 1)
    summary = ib.merge(tmp_path)
    assert summary["reproduction_passed"] is False
    first = ib.decide(tmp_path)
    assert first["verdict"] == "reproduction_failed"
    written = (tmp_path / ib.DECISION_NAME).read_bytes()
    for path in (tmp_path / "merged.jsonl", *(tmp_path / "records").glob("*.jsonl")):
        path.unlink()
    ib.decide(tmp_path)
    assert (tmp_path / ib.DECISION_NAME).read_bytes() == written
    assert {name: ssc.sha256_file(ib.PARENT_DIR / name) for name in ib.PARENT_FILE_NAMES} == before


def test_decide_requires_the_merge(tmp_path, fake_units) -> None:
    ib.run_shard(tmp_path, _small(), 0, 1, limit=1)
    with pytest.raises(SystemExit, match=r"run `merge` first"):
        ib.decide(tmp_path)


def test_the_cli_runs_merges_and_decides(tmp_path, fake_units) -> None:
    out = tmp_path / "cli"
    assert ib.main(["run", "--out-dir", str(out), "--reps", "1", "--gate-reps", "1", "--perms", str(PERMS),
                    "--designs", "band_n320_r0.8,ib_band_r0.5"]) == 0
    assert ib.main(["merge", "--out-dir", str(out)]) == 0
    assert ib.main(["decide", "--out-dir", str(out)]) == 0
    assert (out / ib.DECISION_NAME).exists()
