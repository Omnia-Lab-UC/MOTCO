"""``scripts/feature_count_check.py``: settings, units, seeds, the unit, merge, reproduction and decision.

The driver reads committed simulated designs with null feature copies appended (feature-count-axis). Builders and
seeds are checked against the committed parents; the decision is checked on synthetic tables built for each case.
"""

from __future__ import annotations

import copy
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest


def _script(name: str):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


fcc = _script("feature_count_check")
ubc = fcc.ubc
lsc = fcc.lsc
ses = fcc.ses
grade = fcc.grade

REPO = Path(__file__).resolve().parents[1]
FAST_CV = {"n_repeats": 1, "cv2_splits": 3, "cv1_splits": 3, "max_components": 6, "random_state": 1203}


def _fast(block: dict[str, Any]) -> dict[str, Any]:
    out = copy.deepcopy(block)
    out["units"]["pls_cv_params"] = dict(FAST_CV)
    return out


# ── 4.1 Settings, unit counts, resume and refusals ───────────────────────────


@pytest.mark.parametrize("profile", ["core", "band", "small"])
@pytest.mark.parametrize("width", [1, 4, 16])
def test_unit_counts(profile: str, width: int) -> None:
    settings = fcc.profile_settings(profile, width)
    assert len(fcc.profile_units(settings)) == fcc.UNITS_EXPECTED[profile][width]
    keys = [ubc.unit_key(unit) for unit in fcc.profile_units(settings)]
    assert len(keys) == len(set(keys))


def test_unit_totals_by_width() -> None:
    totals = {width: sum(fcc.UNITS_EXPECTED[p][width] for p in fcc.PROFILES) for width in fcc.WIDTHS}
    assert totals == {1: 16600, 4: 16600, 16: 12600}


def _fake_record(unit, block, *, status: str = "completed") -> dict[str, Any]:
    fields = ubc.unit_fields(unit, block)
    return {**fields, "settings_hash": lsc.settings_hash(block), "status": status, "arms": {},
            "runtime_seconds": {"unit": 0.0}}


def test_resume_skips_complete_units(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    settings = fcc.profile_settings("small", 4, control_replicates=3, replicates=1, permutations=9)
    calls: list[str] = []

    def fake(unit, block):
        calls.append(ubc.unit_key(unit))
        return _fake_record(unit, block)

    monkeypatch.setattr(fcc, "evaluate_unit", fake)
    assert fcc.run_shard(tmp_path, settings, 0, 1, limit=2) == 2
    assert fcc.run_shard(tmp_path, settings, 0, 1) == 4
    assert fcc.run_shard(tmp_path, settings, 0, 1) == 0
    assert len(calls) == len(set(calls)) == 6


def test_round_robin_shards_cover_every_unit_once(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    settings = fcc.profile_settings("small", 1, control_replicates=5, replicates=1, permutations=9)
    monkeypatch.setattr(fcc, "evaluate_unit", lambda unit, block: _fake_record(unit, block))
    for index in range(3):
        fcc.run_shard(tmp_path, settings, index, 3)
    raw = []
    for path in sorted((fcc.unit_dir(tmp_path, "small", 1) / "records").glob("shard_*.jsonl")):
        raw.extend(fcc.ssc.read_records([path], ubc.record_key).values())
    assert sorted(ubc.record_key(r) for r in raw) == sorted(ubc.unit_key(u) for u in fcc.profile_units(settings))


def test_settings_mismatch_is_refused_naming_the_keys(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(fcc, "evaluate_unit", lambda unit, block: _fake_record(unit, block))
    fcc.run_shard(tmp_path, fcc.profile_settings("small", 1, control_replicates=2, permutations=9), 0, 1, limit=1)
    with pytest.raises(SystemExit, match=r"differing: blocks\.0\.permutations"):
        fcc.run_shard(tmp_path, fcc.profile_settings("small", 1, control_replicates=2, permutations=19), 0, 1)
    settings = fcc.profile_settings("small", 1, control_replicates=2, permutations=9)
    settings["blocks"][0]["units"]["min_components"] = 3
    with pytest.raises(SystemExit, match=r"blocks\.0\.units\.min_components"):
        fcc.run_shard(tmp_path, settings, 0, 1)


def _parent_copies(tmp_path: Path) -> tuple[Path, Path]:
    univariate, band = tmp_path / "univariate", tmp_path / "band"
    shutil.copytree(fcc.UNIVARIATE_DIR, univariate)
    shutil.copytree(fcc.BAND_DIR, band)
    return univariate, band


@pytest.mark.parametrize("name", fcc.PARENT_FILE_NAMES)
@pytest.mark.parametrize("parent", ["univariate", "band"])
def test_a_changed_parent_file_is_refused_by_name(tmp_path: Path, parent: str, name: str) -> None:
    univariate, band = _parent_copies(tmp_path)
    settings = fcc.profile_settings("core", 1, univariate_dir=univariate, band_dir=band)
    assert len(settings["parent_files"]) == 8
    target = (univariate if parent == "univariate" else band) / name
    target.write_text(target.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    with pytest.raises(SystemExit, match=name.replace(".", r"\.")):
        fcc.check_parent_files(settings)


def test_a_parent_whose_settings_differ_from_the_rebuild_is_refused(tmp_path: Path) -> None:
    univariate, band = _parent_copies(tmp_path)
    path = univariate / "settings.json"
    stored = json.loads(path.read_text(encoding="utf-8"))
    stored["settings"]["units"]["min_components"] = 1
    stored["hash"] = lsc.settings_hash(stored["settings"])
    path.write_text(json.dumps(stored), encoding="utf-8")
    with pytest.raises(SystemExit, match="units.min_components"):
        fcc.profile_settings("core", 1, univariate_dir=univariate, band_dir=band)


# ── 4.2 The builders ─────────────────────────────────────────────────────────


def _committed(directory: Path) -> dict[str, Any]:
    return json.loads((directory / "settings.json").read_text(encoding="utf-8"))["settings"]


def test_width_one_blocks_are_the_parents() -> None:
    core = fcc.profile_settings("core", 1)
    assert len(core["blocks"]) == 1
    assert ubc._canonical(core["blocks"][0]) == ubc._canonical(_committed(fcc.UNIVARIATE_DIR))
    band = fcc.profile_settings("band", 1)
    committed = copy.deepcopy(_committed(fcc.BAND_DIR)["unit_settings"])
    committed["designs"] = ["band_n320"]
    committed["units"]["designs"] = {"band_n320": committed["units"]["designs"]["band_n320"]}
    assert ubc._canonical(band["blocks"][0]) == ubc._canonical(committed)
    for settings in (core, band, fcc.profile_settings("small", 1)):
        assert settings["null_feature_copies"] is None
        assert "null_feature_copies" not in json.dumps(settings["blocks"])


@pytest.mark.parametrize("profile", ["core", "band", "small"])
@pytest.mark.parametrize("width", [4, 16])
def test_wider_generators_differ_only_in_the_copies(profile: str, width: int) -> None:
    narrow, wide = fcc.profile_settings(profile, 1), fcc.profile_settings(profile, width)
    for design in wide["designs"]:
        before = fcc.block_of(narrow, design)["units"]["designs"][design]["generator"]
        after = fcc.block_of(wide, design)["units"]["designs"][design]["generator"]
        assert lsc.settings_difference(before, after) == ["null_feature_copies"]
        assert after["null_feature_copies"] == width - 1
        block_before = fcc._restrict(fcc.block_of(narrow, design), [design])
        block_after = fcc._restrict(fcc.block_of(wide, design), [design])
        differing = lsc.settings_difference(block_before, block_after)
        allowed = {f"units.designs.{design}.generator.null_feature_copies"}
        if width == 16 and design in fcc.CONTROLS_ONLY_AT_WIDEST:
            allowed.add("units.cells")
        assert set(differing) == allowed, differing


def test_widest_width_keeps_the_controls_of_n500_and_the_band() -> None:
    core, band = fcc.profile_settings("core", 16), fcc.profile_settings("band", 16)
    assert [b["designs"] for b in core["blocks"]] == [["n80", "n200", "n200_delta0.5"], ["n500"]]
    assert [cell[0] for cell in core["blocks"][1]["units"]["cells"]] == ["anchor", "translation"]
    assert [cell[0] for cell in band["blocks"][0]["units"]["cells"]] == ["anchor", "translation"]
    assert len(core["blocks"][0]["units"]["cells"]) == 13


@pytest.mark.parametrize("profile, design, cell, replicate", [
    ("core", "n80", "shape_e0.25", 17), ("core", "n200_delta0.5", "anchor", 431), ("core", "n500", "translation", 3),
    ("band", "band_n320", "orient_e0.5_phi0", 99), ("small", "band_n80", "anchor", 250),
])
def test_seeds_are_equal_across_widths_and_to_the_committed_runs(profile, design, cell, replicate) -> None:
    unit = lsc.Unit(design, cell, replicate)
    widths = [w for w in fcc.WIDTHS
              if cell in ubc._cell_names(fcc.block_of(fcc.profile_settings(profile, w), design))]
    assert widths[:2] == [1, 4]
    fields = [ubc.unit_fields(unit, fcc.block_of(fcc.profile_settings(profile, w), design)) for w in widths]
    assert len({(f["generator_seed"], f["rrpp_seed"]) for f in fields}) == 1
    if profile in ("core", "band"):
        committed = _committed(fcc.UNIVARIATE_DIR if profile == "core" else fcc.BAND_DIR)
        parent_block = committed if profile == "core" else committed["unit_settings"]
        parent = ubc.unit_fields(unit, parent_block)
        assert (parent["generator_seed"], parent["rrpp_seed"]) == (fields[0]["generator_seed"], fields[0]["rrpp_seed"])


def test_band_n80_is_new_and_at_the_band_stage_effect() -> None:
    univariate, band = _committed(fcc.UNIVARIATE_DIR), _committed(fcc.BAND_DIR)
    assert "band_n80" not in univariate["designs"] and "band_n80" not in band["unit_settings"]["designs"]
    generator = fcc.profile_settings("small", 1)["blocks"][0]["units"]["designs"]["band_n80"]["generator"]
    assert generator["n_samples"] == 80
    assert all(generator[key] == 0.05 for key in ubc.STAGE_EFFECT_KEYS)
    assert float(band["calibration"]["delta"]) == 0.05


def test_generated_units_measure_the_width_and_share_the_reference_features() -> None:
    from motco.simulations.reference import load_reference
    from motco.simulations.semisynthetic import generate_semisynthetic_trajectory

    unit = lsc.Unit("n80", "orient_e0.25_phi0", 4)
    datasets = {
        width: generate_semisynthetic_trajectory(
            ubc.stage_span_generator_params(unit, fcc.block_of(fcc.profile_settings("core", width), "n80")),
            reference=load_reference(),
        )
        for width in fcc.WIDTHS
    }
    for width, dataset in datasets.items():
        assert sum(getattr(dataset, layer).shape[1] for layer in ("methylation", "expression", "proteomics")) == (
            658 * width
        )
    for layer, n_reference in (("methylation", 367), ("expression", 131), ("proteomics", 160)):
        reference = getattr(datasets[1], layer).to_numpy()
        for width in (4, 16):
            assert getattr(datasets[width], layer).to_numpy()[:, :n_reference].tobytes() == reference.tobytes()
        assert np.array_equal(getattr(datasets[16], layer).to_numpy()[:, : 4 * n_reference],
                              getattr(datasets[4], layer).to_numpy())


# ── 4.3 The unit ─────────────────────────────────────────────────────────────


def _strip(record: dict[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in record.items() if key != "runtime_seconds"}


def test_width_one_record_equals_the_parent_driver_and_fits_once(monkeypatch: pytest.MonkeyPatch) -> None:
    import motco.simulations.evaluation as evaluation

    grade_args = {"replicates": 1, "control_replicates": 1, "permutations": 19}
    block = _fast(fcc.profile_settings("core", 1, designs=["n80"], **grade_args)["blocks"][0])
    parent = _fast(ubc.stage_span_settings(designs=["n80"], **grade_args))
    fits = []
    original = evaluation.plsda_doubleCV

    def counting(*args, **kwargs):
        fits.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(evaluation, "plsda_doubleCV", counting)
    unit = lsc.Unit("n80", "magnitude_e0.1", 0)
    ours = fcc.evaluate_unit(unit, block)
    assert ours["status"] == "completed", ours.get("error_message")
    assert len(fits) == 1
    assert _strip(ours) == _strip(ubc.evaluate_unit(unit, parent))
    assert ours["n_features"] == 658


def test_width_four_unit_records_every_copy_as_population_null() -> None:
    grade_args = {"replicates": 1, "control_replicates": 1, "permutations": 19}
    unit = lsc.Unit("n80", "anchor", 0)
    records = {
        width: fcc.evaluate_unit(unit, _fast(fcc.profile_settings("core", width, designs=["n80"],
                                                                   **grade_args)["blocks"][0]))
        for width in (1, 4)
    }
    for record in records.values():
        assert record["status"] == "completed", record.get("error_message")
    assert records[4]["n_features"] == 2632
    assert records[4]["n_population_null"] - records[1]["n_population_null"] == 3 * 658
    assert records[4]["generator_seed"] == records[1]["generator_seed"]


def test_a_failed_unit_is_recorded_and_the_next_one_runs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import motco.simulations.semisynthetic as semisynthetic

    settings = fcc.profile_settings("small", 1, control_replicates=1, permutations=9)
    settings["blocks"] = [_fast(block) for block in settings["blocks"]]
    original = semisynthetic.generate_semisynthetic_trajectory

    def failing(params, **kwargs):
        if params.trajectory_mode == "none":
            raise RuntimeError("patched failure")
        return original(params, **kwargs)

    monkeypatch.setattr(semisynthetic, "generate_semisynthetic_trajectory", failing)
    assert fcc.run_shard(tmp_path, settings, 0, 1) == 2
    records = fcc.ssc.read_records(
        [fcc.lsc.shard_path(fcc.unit_dir(tmp_path, "small", 1), 0, 1)], ubc.record_key
    )
    by_cell = {record["cell"]: record for record in records.values()}
    assert by_cell["anchor"]["status"] == "failed" and by_cell["anchor"]["error_message"] == "patched failure"
    assert by_cell["translation"]["status"] == "completed"


# ── 5.1 Merge ────────────────────────────────────────────────────────────────


def _synthetic_record(unit, block, *, rejects: dict[str, bool | None], status: str = "completed") -> dict:
    record = _fake_record(unit, block, status=status)
    if status != "completed":
        record.update(error_type="RuntimeError", error_message="x")
        record.pop("arms")
        return record
    arms = {arm: {"p_value": None, "rejects": rejects.get(arm)} for arm in ubc.ARMS}
    record.update(arms=arms, production={"rank": 2, "cv_mean_auroc": 0.9, "span_capture": {}},
                  scan={"hits": 0, "hits_population_null": 0}, fdr={"discoveries": 0,
                                                                     "discoveries_population_null": 0},
                  spaces={"pca_matched": {"dimension": 2}}, n_features=658, n_population_null=100)
    return record


def _write_shard(directory: Path, records: list[dict[str, Any]]) -> None:
    path = lsc.shard_path(directory, 0, 1)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(lsc._line(record) for record in records), encoding="utf-8")


def test_merge_tables_count_failures_and_duplicates(tmp_path: Path) -> None:
    settings = fcc.profile_settings("core", 16, replicates=2, control_replicates=3, permutations=9)
    directory = fcc.unit_dir(tmp_path, "core", 16)
    lsc.ensure_settings(directory, settings)
    records = []
    for unit in fcc.profile_units(settings):
        block = fcc.block_of(settings, unit.design)
        if unit.design == "n80" and unit.cell == "anchor" and unit.replicate == 0:
            records.append(_synthetic_record(unit, block, rejects={}, status="failed"))
            continue
        records.append(_synthetic_record(unit, block, rejects={"production": unit.replicate == 0, "fdr": True}))
    _write_shard(directory, records + records[:2])
    summary = fcc.merge(tmp_path, "core", 16, allow_unreproduced=True)
    assert summary["failed_units"] == 1 and summary["missing_units"] == 0
    rates = lsc._read_csv(directory / "rate_table.csv")
    keys = [(r["design"], r["cell"], r["arm"]) for r in rates]
    assert len(keys) == len(set(keys)) == (3 * 13 + 2) * len(ubc.ARMS)
    ranks = lsc._read_csv(directory / "rank_table.csv")
    assert {(r["design"], r["cell"], r["rank"]) for r in ranks} == {
        (design, cell, "2") for design in ("n80", "n200", "n200_delta0.5", "n500")
        for cell in ubc._cell_names(fcc.block_of(settings, design))
    }
    anchor = {r["arm"]: r for r in rates if (r["design"], r["cell"]) == ("n80", "anchor")}
    assert anchor["production"]["count"] == "2" and anchor["production"]["failures"] == "1"
    assert anchor["production"]["rejections"] == "0"
    accounting = json.loads((directory / "accounting.json").read_text(encoding="utf-8"))
    assert accounting["failures_by_cell"] == {"n80/anchor": 1}
    assert accounting["merged_without_reproduction"] is True
    # Duplicates are read once per key by the shard reader; a stale record is refused.
    stale = copy.deepcopy(records[0])
    stale["settings_hash"] = "0" * 64
    _write_shard(directory, [stale, *records[1:]])
    with pytest.raises(SystemExit, match="other settings"):
        fcc.merge(tmp_path, "core", 16, allow_unreproduced=True)


def test_wide_merge_waits_for_the_width_one_reproduction(tmp_path: Path) -> None:
    settings = fcc.profile_settings("band", 4, replicates=1, control_replicates=1, permutations=9)
    lsc.ensure_settings(fcc.unit_dir(tmp_path, "band", 4), settings)
    with pytest.raises(SystemExit, match="width 1 first"):
        fcc.merge(tmp_path, "band", 4)
    path = fcc.unit_dir(tmp_path, "band", 1) / "reproduction.json"
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps({"passed": False}), encoding="utf-8")
    with pytest.raises(SystemExit, match="failed reproduction"):
        fcc.merge(tmp_path, "band", 4)


# ── 5.2 Reproduction ─────────────────────────────────────────────────────────


def _committed_tables(profile: str) -> dict[str, list[dict[str, Any]]]:
    directory = fcc.UNIVARIATE_DIR if profile == "core" else fcc.BAND_DIR
    return {"rates": lsc._read_csv(directory / "rate_table.csv"),
            "paired": lsc._read_csv(directory / "paired_table.csv")}


@pytest.mark.parametrize("profile", ["core", "band"])
def test_reproduction_passes_on_the_committed_tables_and_resolves_every_row(profile: str) -> None:
    settings = fcc.profile_settings(profile, 1)
    committed = _committed_tables(profile)
    mine = {name: [row for row in rows if row["design"] in settings["designs"]] for name, rows in committed.items()}
    result = fcc.width_one_reproduction(mine, committed, settings)
    assert result["passed"] and result["paired"]["passed"]
    assert not result["unresolved_rows"]
    expected_cells = 13 * 4 if profile == "core" else 11
    assert result["rows_compared"] == expected_cells * len(ubc.ARMS)
    assert set(result["files"]) == {path for path in settings["parent_files"]
                                    if Path(path).parent == Path(settings["parents"][
                                        "univariate" if profile == "core" else "band"]["dir"])}


def test_reproduction_fails_naming_every_differing_row() -> None:
    settings = fcc.profile_settings("band", 1)
    committed = _committed_tables("band")
    mine = {name: [dict(row) for row in rows if row["design"] == "band_n320"] for name, rows in committed.items()}
    changed = next(row for row in mine["rates"] if (row["cell"], row["arm"]) == ("anchor", "delta"))
    changed["rejections"] = str(int(changed["rejections"]) + 1)
    dropped = mine["rates"].pop()
    result = fcc.width_one_reproduction(mine, committed, settings)
    assert not result["passed"]
    assert result["differing"] == [{"design": "band_n320", "cell": "anchor", "arm": "delta",
                                    "committed": {"count": int(changed["count"]),
                                                  "rejections": int(changed["rejections"]) - 1},
                                    "reproduced": {"count": int(changed["count"]),
                                                   "rejections": int(changed["rejections"])}}]
    assert result["unresolved_rows"] == [{"design": "band_n320", "cell": dropped["cell"], "arm": dropped["arm"],
                                          "missing_from": "this run"}]


# ── 5.3–5.5 The decision on synthetic tables ─────────────────────────────────


def _settings_all() -> dict[tuple[str, int], dict[str, Any]]:
    return {(p, w): fcc.profile_settings(p, w) for p in fcc.PROFILES for w in fcc.WIDTHS}


SETTINGS = None


def _all_settings() -> dict[tuple[str, int], dict[str, Any]]:
    global SETTINGS
    if SETTINGS is None:
        SETTINGS = _settings_all()
    return SETTINGS


def _rate_row(design, cell, arm, count, rejections) -> dict[str, Any]:
    return {"design": design, "cell": cell, "arm": arm, "count": str(count), "rejections": str(rejections),
            "rate": str(rejections / count if count else "")}


def _synthetic_blocks(
    *,
    size: dict[tuple[str, int, str, str, str], int] | None = None,
    labels: dict[tuple[int, str, str], tuple[int, int, int]] | None = None,
    reproduced: bool = True,
) -> dict[tuple[str, int], dict[str, Any]]:
    """Every profile-width at full counts: controls reject 20 of 500, signal cells 100 of 200.

    ``size`` overrides a control's rejections by (profile, width, design, cell, arm); ``labels`` sets a signal
    cell's paired row against every baseline arm by (width, design, cell) → (n_paired, b, c).
    """

    size, labels = size or {}, labels or {}
    blocks = {}
    for (profile, width), settings in _all_settings().items():
        rates, paired, cells = [], [], []
        for block in settings["blocks"]:
            for design in block["designs"]:
                for cell in ubc._cell_names(block):
                    control = cell in fcc.CONTROL_CELLS
                    count = 500 if control else 200
                    for arm in ubc.ARMS:
                        default = 20 if control else 100
                        rejections = size.get((profile, width, design, cell, arm), default)
                        rates.append(_rate_row(design, cell, arm, count, rejections))
                    for arm in ubc.BASELINE_ARMS:
                        n, b, c = labels.get((width, design, cell), (count, 0, 0))
                        paired.append({"design": design, "cell": cell, "arm": arm, "n_paired": str(n), "b": str(b),
                                       "c": str(c), "rate_production": "0.5", "rate_arm": "0.5"})
                    cells.append({"design": design, "cell": cell, "rank_median": "2", "auroc_median": "0.9",
                                  "completed": str(count)})
        entry: dict[str, Any] = {"settings": settings, "rates": rates, "paired": paired, "cells": cells,
                                 "accounting": {"missing_units": 0, "failed_units": 0}}
        if width == 1 and profile in fcc.REPRODUCED_PROFILES:
            entry["reproduction"] = {"passed": reproduced, "rows_compared": 1, "differing": [],
                                     "paired": {"passed": True}}
        blocks[(profile, width)] = entry
    return blocks


def test_size_families_have_the_predeclared_sizes() -> None:
    reading = fcc.size_reading(_synthetic_blocks())
    assert reading["reference"]["judged"]["m"] == 6
    assert reading["reference"]["judged"]["allowed_exceedances"] == 1
    assert round(reading["reference"]["judged"]["ceiling_at_median"] * 500) == 37
    for name in ("width_4", "width_16"):
        judged = reading["families"][name]
        assert (judged["m"], judged["allowed_exceedances"], round(judged["ceiling_at_median"] * 500)) == (36, 3, 41)
    assert grade.exceedance_threshold(500) == 34


def test_band_n80_leaves_the_families_when_its_reference_fails() -> None:
    size = {("small", 1, "band_n80", "anchor", statistic): 60 for statistic in fcc.STATISTICS}
    reading = fcc.size_reading(_synthetic_blocks(size=size))
    assert not reading["reference"]["holds"] and not reading["band_n80_in_families"]
    for name in ("width_4", "width_16"):
        judged = reading["families"][name]
        assert (judged["m"], judged["allowed_exceedances"], round(judged["ceiling_at_median"] * 500)) == (30, 3, 40)
        assert all(row["design"] != "band_n80" for row in judged["observations"])
    assert reading["holds"]


def test_an_unavailable_reading_fails_its_family() -> None:
    blocks = _synthetic_blocks()
    rows = blocks[("core", 4)]["rates"]
    row = next(r for r in rows if (r["design"], r["cell"], r["arm"]) == ("n200", "anchor", "angle"))
    row["count"], row["rejections"] = "449", "10"
    reading = fcc.size_reading(blocks)
    assert not reading["families"]["width_4"]["holds"]
    assert reading["families"]["width_4"]["n_unavailable"] == 1
    assert reading["failing_families"] == ["width_4"]


def test_signal_and_pair_cell_counts() -> None:
    blocks = _synthetic_blocks()
    assert {width: len(fcc.signal_cells_at(blocks, width)) for width in fcc.WIDTHS} == {1: 53, 4: 53, 16: 33}
    costs, level = fcc.width_costs(blocks, _units_for(blocks))
    assert len(costs) == fcc.PAIR_CELLS_EXPECTED == 86
    assert level == pytest.approx(0.025 / 86)


def _units_for(blocks, rejects=None) -> dict[tuple[str, int], dict]:
    """Per-unit rejections: every signal unit rejects on every arm unless ``rejects`` says otherwise."""

    rejects = rejects or {}
    out: dict[tuple[str, int], dict] = {}
    for (profile, width), block in blocks.items():
        units = {}
        for settings in block["settings"]["blocks"]:
            for unit in ubc.profile_units(_reps(settings, 20)):
                arms = {arm: rejects.get((width, unit.design, unit.cell, unit.replicate, arm), True)
                        for arm in ("production", *fcc.STATISTICS, *fcc.PER_FEATURE_ARMS)}
                units[(unit.design, unit.cell, unit.replicate)] = {"status": "completed", "arms": arms}
        out[(profile, width)] = units
    return out


def _reps(settings: dict[str, Any], n: int) -> dict[str, Any]:
    out = copy.deepcopy(settings)
    out["replicates"] = {"control": n, "other": n}
    return out


def _decide(blocks, units=None) -> dict[str, Any]:
    return fcc.decision(blocks, units if units is not None else _units_for(blocks))


GAIN = (200, 0, 120)  # production leads: 120 discordant gains of 200
LOSS = (200, 120, 0)  # the per-feature arm leads


def _labelled(width: int, kinds: dict[tuple[str, str], tuple[int, int, int]]) -> dict:
    return {(width, design, cell): value for (design, cell), value in kinds.items()}


def test_every_verdict_is_reachable_and_every_criterion_recorded() -> None:
    cases: dict[str, dict[str, Any]] = {
        "reproduction_failed": {"reproduced": False},
        "size_excess": {"size": {("core", 16, "n80", "anchor", "angle"): 80}},
        "no_admissible_baseline": {"size": {("core", 16, "n80", cell, arm): 80 for cell in fcc.CONTROL_CELLS
                                            for arm in fcc.PER_FEATURE_ARMS}},
        "complementary": {"labels": _labelled(16, {("n80", "shape_e0.25"): GAIN, ("n200", "orient_e0.5_phi90"): LOSS})},
        "production_leads": {"labels": _labelled(16, {("n80", "shape_e0.25"): GAIN})},
        "baseline_leads": {"labels": _labelled(16, {("n200", "orient_e0.5_phi90"): LOSS})},
        "unresolved": {},
    }
    for verdict, options in cases.items():
        result = _decide(_synthetic_blocks(**options))
        assert result["verdict"] == verdict, (verdict, result["failing"])
        assert set(VERDICT_KEYS) <= set(result)
        assert set(result["criteria"]) == {"size", "admissibility", "admissibility_families", "maps",
                                           "width_verdicts"}
        assert set(result["criteria"]["maps"]) == {"width_1", "width_4", "width_16"}
        assert result["width_costs"]["m_pair_cells"] == 86
    assert set(cases) == set(fcc.VERDICTS)


VERDICT_KEYS = ("verdict", "consequence", "failing", "criteria", "width_costs", "fit", "grades", "recorded_arms",
                "small", "reproduction")


def test_size_failing_at_the_widest_width_alone_names_it_and_keeps_the_width_four_map() -> None:
    labels = _labelled(4, {("n80", "shape_e0.25"): GAIN})
    result = _decide(_synthetic_blocks(size={("core", 16, "n500", "anchor", "delta"): 80}, labels=labels))
    assert result["verdict"] == "size_excess"
    assert result["failing"]["size"]["narrowest_failing_width"] == 16
    assert result["criteria"]["size"]["failing_families"] == ["width_16"]
    width_4 = result["criteria"]["maps"]["width_4"]
    assert width_4["verdict"] == "production_leads"
    assert any(entry["label"] == "production_leads" for entry in width_4["labels"])


def test_an_inadmissible_arm_leaves_the_map_at_that_width() -> None:
    size = {("band", 4, "band_n320", cell, "fdr"): 80 for cell in fcc.CONTROL_CELLS}
    result = _decide(_synthetic_blocks(size=size))
    assert result["criteria"]["admissibility"]["width_4"] == {"fdr": False, "total": True}
    assert result["criteria"]["maps"]["width_4"]["admissible_arms"] == ["total"]
    assert all(set(entry["against"]) <= {"total"} for entry in result["criteria"]["maps"]["width_4"]["labels"])


def test_width_one_paired_rows_equal_the_parents_committed_tables() -> None:
    for profile in fcc.REPRODUCED_PROFILES:
        settings = fcc.profile_settings(profile, 1)
        committed = _committed_tables(profile)
        mine = {name: [row for row in rows if row["design"] in settings["designs"]]
                for name, rows in committed.items()}
        paired = fcc.table_reproduction(mine["paired"], committed["paired"], settings["designs"],
                                        keys=("design", "cell", "arm"), values=("n_paired", "b", "c"))
        assert paired["passed"] and paired["rows_compared"] == (13 * 4 if profile == "core" else 11) * 3


def test_a_difference_below_the_margin_is_unresolved_whatever_its_p_value() -> None:
    narrow = {("d", "c", r): {"status": "completed", "arms": {"production": True}} for r in range(1000)}
    wide = {key: {"status": "completed", "arms": {"production": key[2] >= 99}} for key in narrow}
    reading = fcc.width_pair_label(narrow, wide, "d", "c", "production", level=0.025 / 86)
    assert reading["b"] == 99 and reading["c"] == 0
    assert reading["p_loss"] < 1e-20 and reading["difference"] > -0.10
    assert reading["label"] == "unresolved"
    wide = {key: {"status": "completed", "arms": {"production": key[2] >= 100}} for key in narrow}
    assert fcc.width_pair_label(narrow, wide, "d", "c", "production", level=0.025 / 86)["label"] == "width_costs"


def test_pairs_are_units_and_a_failed_unit_leaves_its_pair() -> None:
    narrow = {("d", "c", r): {"status": "completed", "arms": {"fdr": r % 2 == 0}} for r in range(10)}
    wide = {("d", "c", r): {"status": "completed", "arms": {"fdr": r % 2 == 1}} for r in range(10)}
    wide[("d", "c", 3)] = {"status": "failed", "arms": {}}
    del narrow[("d", "c", 4)]
    reading = fcc.width_pair_label(narrow, wide, "d", "c", "fdr", level=0.01)
    assert reading["n_paired"] == 8 and reading["failed_pairs"] == 2
    # Equal rates, but every pair is discordant: the pairing is by replicate, not by rate.
    assert (reading["b"], reading["c"]) == (4, 4)
    assert reading["rate_width_1"] == reading["rate_width"] == 0.5


def test_width_costs_read_the_target_statistic_of_each_plant() -> None:
    blocks = _synthetic_blocks()
    rejects = {(16, "n80", "shape_e0.25", r, "shape"): False for r in range(20)}
    costs, _ = fcc.width_costs(blocks, _units_for(blocks, rejects))
    entry = next(e for e in costs if (e["width"], e["design"], e["cell"]) == (16, "n80", "shape_e0.25"))
    assert entry["arms"]["target"]["statistic"] == "shape"
    assert (entry["arms"]["target"]["b"], entry["arms"]["target"]["rate_width"]) == (20, 0.0)
    assert entry["arms"]["production"]["b"] == 0


def test_recorded_arms_and_pair_labels_do_not_move_the_verdict_or_the_map() -> None:
    labels = _labelled(16, {("n80", "shape_e0.25"): GAIN, ("n200", "orient_e0.5_phi90"): LOSS})
    base = _synthetic_blocks(labels=labels)
    reference = _decide(base)
    recorded = {("core", w, design, cell, arm): 90 for w in fcc.WIDTHS for design in fcc.CORE_DESIGNS
                for cell in fcc.CONTROL_CELLS for arm in ("scan", "span", "complement", "pca_matched")}
    changed = _synthetic_blocks(labels=labels, size=recorded)
    rejects = {(16, "n80", "shape_e0.25", r, arm): False for r in range(20) for arm in ("production", "shape")}
    moved = _decide(changed, _units_for(changed, rejects))
    assert moved["verdict"] == reference["verdict"] == "complementary"
    assert moved["criteria"]["maps"] == reference["criteria"]["maps"]
    assert moved["recorded_arms"] != reference["recorded_arms"]
    assert moved["width_costs"] != reference["width_costs"]


def test_decision_reports_fit_grade_and_small_profile() -> None:
    result = _decide(_synthetic_blocks())
    fit = {(row["profile"], row["design"], row["width"]): row for row in result["fit"]}
    assert len(fit) == 3 * (4 + 1 + 1)
    assert fit[("core", "n80", 16)]["features_per_sample"] == pytest.approx(10528 / 80)
    assert {row["design"] for row in result["small"]} == {"band_n80"}
    assert {(entry["design"], entry["width"]) for entry in result["grades"]} >= {("n80", 1), ("n500", 16)}
    assert set(result["recorded_arms"]) == {"band_n80_width_1", "width_1", "width_4", "width_16"}


# ── 4.4 The array script ─────────────────────────────────────────────────────


def test_array_script_parses_and_dry_runs(tmp_path: Path) -> None:
    script = REPO / "scripts" / "feature_count_array.sbatch"
    assert subprocess.run(["bash", "-n", str(script)], check=False).returncode == 0
    env = {"PATH": "/usr/bin:/bin:/run/current-system/sw/bin", "FCC_PROFILE": "core", "FCC_WIDTH": "16",
           "FCC_OUT": str(tmp_path), "N_SHARDS": "40", "SLURM_ARRAY_TASK_ID": "7", "FCC_DRY_RUN": "1",
           "SLURM_SUBMIT_DIR": str(REPO)}
    out = subprocess.run(["bash", str(script)], env=env, capture_output=True, text=True, check=True).stdout
    assert "feature_count_check.py run --profile core --width 16" in out
    assert f"--out-dir {tmp_path}" in out and "--shard 7/40" in out
    assert f"PYTHONPATH={REPO}/src" in out
    for bad in ({"FCC_WIDTH": "8"}, {"FCC_PROFILE": "wide"}, {"FCC_OUT": "relative"}):
        result = subprocess.run(["bash", str(script)], env={**env, **bad}, capture_output=True, text=True)
        assert result.returncode == 2
