"""``scripts/candidate_feature_count_check.py``: settings, units, the arms, merge, both gates and the decision.

The driver reads the measurement candidates on the feature-count validation's units (candidates-at-feature-count).
Builders are checked against the committed parents, the arms against the parent drivers' own units on fast
cross-validation knobs, and the decision on synthetic tables built for each case.
"""

from __future__ import annotations

import copy
import dataclasses
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest


def _script(name: str):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    try:
        return __import__(name)
    finally:
        sys.path.pop(0)


cfc = _script("candidate_feature_count_check")
fcc = cfc.fcc
csc = cfc.csc
gdc = cfc.gdc
ubc = cfc.ubc
lsc = cfc.lsc

REPO = Path(__file__).resolve().parents[1]
FAST_CV = {"n_repeats": 1, "cv2_splits": 3, "cv1_splits": 3, "max_components": 6, "random_state": 1203}
SMALL_GRADE = {"replicates": 1, "control_replicates": 1, "permutations": 19}


def _fast(settings: dict[str, Any]) -> dict[str, Any]:
    """The settings with the fast CV knobs in every block, and the candidate wrapper rebuilt around them."""

    out = copy.deepcopy(settings)
    for block in out["feature_count"]["blocks"]:
        block["units"]["pls_cv_params"] = dict(FAST_CV)
    out["candidates"] = cfc.candidate_wrapper(out["profile"], out["feature_count"]["blocks"])
    return out


def _fast_csc(settings: dict[str, Any]) -> dict[str, Any]:
    out = copy.deepcopy(settings)
    for group in out["groups"]:
        group["settings"]["units"]["pls_cv_params"] = dict(FAST_CV)
    return out


# ── 2.1 Settings, unit counts, refusals and resume ───────────────────────────


@pytest.mark.parametrize("profile", cfc.PROFILES)
@pytest.mark.parametrize("width", cfc.WIDTHS)
def test_unit_counts_and_rebuilt_settings_equal_the_committed_ones(profile: str, width: int) -> None:
    settings = cfc.profile_settings(profile, width)
    units = cfc.profile_units(settings)
    assert len(units) == cfc.UNITS_EXPECTED[profile][width]
    assert len({ubc.unit_key(unit) for unit in units}) == len(units)
    committed = cfc.committed_feature_count(profile, width)
    assert ubc._canonical(settings["feature_count"]) == ubc._canonical(committed)
    # Every parent: the nine profile-widths' three files, item 28's two and the eight item 30 bound.
    assert len(settings["parent_files"]) == 9 * 3 + 2 + 8
    wrapper = settings["candidates"]
    assert wrapper["sparse_designs"] == list(committed["designs"])
    assert wrapper["arm_definitions"][cfc.WEIGHTED_ARM] == csc.arm_catalogue()[cfc.WEIGHTED_ARM]
    assert (wrapper["arm_definitions"][cfc.SPARSE_ARM]["integration_params"]
            == csc.arm_catalogue()[cfc.SPARSE_ARM]["integration_params"])


def test_unit_totals_by_width() -> None:
    totals = {width: sum(cfc.UNITS_EXPECTED[p][width] for p in cfc.PROFILES) for width in cfc.WIDTHS}
    assert totals == {1: 16600, 4: 16600, 16: 12600}
    assert sum(totals.values()) == 45800


def _parent_copies(tmp_path: Path) -> tuple[Path, Path]:
    root, candidate = tmp_path / "feature-count", tmp_path / "candidate"
    shutil.copytree(cfc.FEATURE_COUNT_DIR, root)
    shutil.copytree(cfc.CANDIDATE_DIR, candidate)
    return root, candidate


def test_a_committed_profile_width_that_differs_from_the_rebuild_is_refused(tmp_path: Path) -> None:
    root, candidate = _parent_copies(tmp_path)
    path = cfc.feature_count_dir("core", 4, root) / "settings.json"
    stored = json.loads(path.read_text(encoding="utf-8"))
    stored["settings"]["blocks"][0]["units"]["min_components"] = 3
    stored["hash"] = lsc.settings_hash(stored["settings"])
    path.write_text(json.dumps(stored), encoding="utf-8")
    with pytest.raises(SystemExit, match=r"differing: blocks\.0\.units\.min_components"):
        cfc.profile_settings("core", 4, feature_count_root=root, candidate_dir=candidate)
    cfc.profile_settings("core", 1, feature_count_root=root, candidate_dir=candidate)


@pytest.mark.parametrize("target", ["core/width_16/paired_table.csv", "small/width_1/settings.json",
                                    "candidate/rate_table.csv"])
def test_a_changed_parent_file_is_refused_by_name(tmp_path: Path, target: str, monkeypatch) -> None:
    root, candidate = _parent_copies(tmp_path)
    settings = cfc.profile_settings("band", 1, feature_count_root=root, candidate_dir=candidate)
    path = candidate / target.split("/", 1)[1] if target.startswith("candidate/") else root / target
    path.write_text(path.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    pattern = str(path.relative_to(tmp_path)).replace(".", r"\.")
    with pytest.raises(SystemExit, match=pattern):
        cfc.check_parent_files(settings)
    monkeypatch.setattr(cfc, "evaluate_unit", _fake_evaluate)
    with pytest.raises(SystemExit, match=pattern):
        cfc.run_shard(tmp_path / "run", settings, 0, 1, arms=("production",), limit=0)


def _fake_baseline(unit, settings, *, status: str = "completed", rejects=None, rank: int = 2) -> dict[str, Any]:
    block = cfc.block_of(settings, unit.design)
    record = {**ubc.unit_fields(unit, block), "settings_hash": lsc.settings_hash(block), "arm": cfc.BASELINE_ARM,
              "status": status, "runtime_seconds": {"unit": 2.0}}
    if status != "completed":
        return {**record, "error_type": "RuntimeError", "error_message": "patched"}
    rejects = rejects or {}
    record.update(
        arms={arm: {"p_value": None, "rejects": rejects.get(arm, False)} for arm in ubc.ARMS},
        production={"rank": rank, "cv_mean_auroc": 0.9, "pair_statistics": {}, "p_values": {},
                    "span_capture": {"pooled_stage": 0.9, "group_difference": 0.4}},
        scan={"hits": 0, "hits_population_null": 0}, fdr={"discoveries": 0, "discoveries_population_null": 0},
        spaces={"pca_matched": {"dimension": rank}}, n_features=658, n_population_null=100,
    )
    return record


def _fake_candidate(unit, settings, arm: str, *, status: str = "completed", rejects=None,
                    keep_fraction: float | None = 0.2) -> dict[str, Any]:
    if arm in cfc.OWN_FIT_ARMS:
        wrapper = settings["candidates"]
        record = {**csc.unit_fields(unit, wrapper), "settings_hash": lsc.settings_hash(wrapper)}
    else:
        block = cfc.block_of(settings, unit.design)
        record = {**ubc.unit_fields(unit, block), "settings_hash": lsc.settings_hash(block)}
    record.update(arm=arm, status=status, seconds={"arm": 3.0})
    if status in ("failed", "skipped"):
        return {**record, "error_type": "RuntimeError" if status == "failed" else "Skipped", "error_message": "x"}
    rejects = rejects or {}
    record.update(rank=2, cv_mean_auroc=0.9, p_values={}, span_capture={"pooled_stage": 0.8, "group_difference": 0.3},
                  rejects={reading: rejects.get(reading, False) for reading in cfc.READINGS})
    if arm == cfc.SPARSE_ARM:
        record.update(keep_fraction=keep_fraction, support=[{"methylation": 10, "expression": 4, "proteomics": 5}])
    if arm == cfc.PREDICTIVE_ARM:
        record["consistency"] = {"consistent": status == "completed"}
    return record


def _fake_evaluate(unit, settings, arms, *, baseline=None) -> list[dict[str, Any]]:
    out = []
    for arm in arms:
        out.append(_fake_baseline(unit, settings) if arm == cfc.BASELINE_ARM else _fake_candidate(unit, settings, arm))
    return out


def _shard_lines(directory: Path) -> dict[str, list[str]]:
    return {path.name: path.read_text(encoding="utf-8").splitlines()
            for path in sorted((directory / "records").glob("shard_*.jsonl"))}


def test_resume_skips_complete_unit_arm_keys(tmp_path: Path, monkeypatch) -> None:
    settings = cfc.profile_settings("small", 4, control_replicates=3, replicates=1, permutations=9)
    calls: list[tuple[str, tuple[str, ...]]] = []

    def fake(unit, settings, arms, *, baseline=None):
        calls.append((ubc.unit_key(unit), tuple(arms)))
        return _fake_evaluate(unit, settings, arms, baseline=baseline)

    monkeypatch.setattr(cfc, "evaluate_unit", fake)
    assert cfc.run_shard(tmp_path, settings, 0, 1, arms=("production",), limit=2) == 2
    assert cfc.run_shard(tmp_path, settings, 0, 1, arms=("production",)) == 4
    assert cfc.run_shard(tmp_path, settings, 0, 1, arms=("production",)) == 0
    assert len(calls) == len({key for key, _ in calls}) == 6
    assert {arms for _, arms in calls} == {(cfc.BASELINE_ARM, cfc.PREDICTIVE_ARM)}


def test_a_pending_predictive_arm_reads_its_recorded_baseline(tmp_path: Path, monkeypatch) -> None:
    settings = cfc.profile_settings("small", 1, control_replicates=1, replicates=1, permutations=9)
    directory = cfc.unit_dir(tmp_path, "small", 1)
    cfc.ensure_settings(directory, settings, {"arms": ["production"], "designs": None})
    unit = cfc.profile_units(settings)[0]
    baseline = _fake_baseline(unit, settings, rank=5)
    path = lsc.shard_path(directory, 0, 1)
    path.parent.mkdir(parents=True)
    path.write_text(lsc._line(baseline), encoding="utf-8")
    seen = []

    def fake(unit, settings, arms, *, baseline=None):
        seen.append((tuple(arms), None if baseline is None else baseline["production"]["rank"]))
        return [_fake_candidate(unit, settings, arm) for arm in arms]

    monkeypatch.setattr(cfc, "evaluate_unit", fake)
    cfc.run_shard(tmp_path, settings, 0, 1, arms=("production",), limit=1)
    assert seen == [((cfc.PREDICTIVE_ARM,), 5)]


def test_settings_mismatch_is_refused_naming_the_keys_and_selections_stay_outside_the_hash(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr(cfc, "evaluate_unit", _fake_evaluate)
    settings = cfc.profile_settings("small", 1, control_replicates=2, permutations=9)
    cfc.run_shard(tmp_path, settings, 0, 1, arms=("production",), limit=1)
    cfc.run_shard(tmp_path, settings, 0, 1, arms=("sparse_block",), designs=["band_n80"], limit=1)
    stored = json.loads((cfc.unit_dir(tmp_path, "small", 1) / "settings.json").read_text(encoding="utf-8"))
    assert stored["hash"] == lsc.settings_hash(settings)
    assert stored["selections"] == [{"arms": ["production"], "designs": None},
                                    {"arms": ["sparse_block"], "designs": ["band_n80"]}]
    with pytest.raises(SystemExit, match=r"differing: .*feature_count\.blocks\.0\.permutations"):
        cfc.run_shard(tmp_path, cfc.profile_settings("small", 1, control_replicates=2, permutations=19), 0, 1,
                      arms=("production",))


def test_a_later_selection_appends_without_rewriting_records(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(cfc, "evaluate_unit", _fake_evaluate)
    settings = cfc.profile_settings("small", 16, control_replicates=3, replicates=1, permutations=9)
    directory = cfc.unit_dir(tmp_path, "small", 16)
    cfc.run_shard(tmp_path, settings, 0, 1, arms=("production", "weighted"))
    before = set(_shard_lines(directory)["shard_000_of_001.jsonl"])
    assert cfc.run_shard(tmp_path, settings, 0, 1, arms=("sparse_block",)) == 6
    after = _shard_lines(directory)["shard_000_of_001.jsonl"]
    assert before <= set(after)
    added = [json.loads(line) for line in set(after) - before]
    assert len(added) == 6 and {record["arm"] for record in added} == {cfc.SPARSE_ARM}


def test_two_selections_with_their_own_shard_counts_write_disjoint_files(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(cfc, "evaluate_unit", _fake_evaluate)
    settings = cfc.profile_settings("small", 1, control_replicates=5, replicates=1, permutations=9)
    for index in range(2):
        cfc.run_shard(tmp_path, settings, index, 2, arms=("production",))
    for index in range(3):
        cfc.run_shard(tmp_path, settings, index, 3, arms=("weighted",))
    files = _shard_lines(cfc.unit_dir(tmp_path, "small", 1))
    assert set(files) == {"shard_000_of_002.jsonl", "shard_001_of_002.jsonl", "shard_000_of_003.jsonl",
                          "shard_001_of_003.jsonl", "shard_002_of_003.jsonl"}
    arms_by_file = {name: {json.loads(line)["arm"] for line in lines} for name, lines in files.items()}
    for name, arms in arms_by_file.items():
        expected_arms = {cfc.BASELINE_ARM, cfc.PREDICTIVE_ARM} if name.endswith("_of_002.jsonl") else {cfc.WEIGHTED_ARM}
        assert arms == expected_arms, name
    keys = [cfc.record_key(json.loads(line)) for lines in files.values() for line in lines]
    expected = [cfc.unit_arm_key(unit, arm) for unit in cfc.profile_units(settings)
                for arm in (cfc.BASELINE_ARM, cfc.PREDICTIVE_ARM, cfc.WEIGHTED_ARM)]
    assert sorted(keys) == sorted(expected)


def test_parse_arms_and_designs() -> None:
    assert cfc.parse_arms("all") == ("production", "weighted", "sparse_block")
    assert cfc.parse_arms("sparse_block,production") == ("production", "sparse_block")
    assert cfc.record_arms(("production",)) == (cfc.BASELINE_ARM, cfc.PREDICTIVE_ARM)
    with pytest.raises(SystemExit, match="--arms"):
        cfc.parse_arms("pls_cv")
    settings = cfc.profile_settings("core", 16)
    assert cfc.parse_designs("n500,n80", settings) == ["n80", "n500"]
    assert cfc.parse_designs(None, settings) is None
    with pytest.raises(SystemExit, match="band_n320"):
        cfc.parse_designs("band_n320", settings)


# ── 2.2 The production call ──────────────────────────────────────────────────


def _strip(record: dict[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in record.items() if key not in ("runtime_seconds", "arm")}


def test_production_call_fits_once_and_its_baseline_is_the_parents(monkeypatch) -> None:
    import motco.simulations.evaluation as evaluation

    settings = _fast(cfc.profile_settings("core", 1, **SMALL_GRADE))
    block = cfc.block_of(settings, "n80")
    fits = []
    original = evaluation.plsda_doubleCV

    def counting(*args, **kwargs):
        fits.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(evaluation, "plsda_doubleCV", counting)
    unit = lsc.Unit("n80", "orient_e0.25_phi0", 0)
    baseline, predictive = cfc.evaluate_production(unit, block, (cfc.BASELINE_ARM, cfc.PREDICTIVE_ARM))
    assert len(fits) == 1
    assert baseline["arm"] == cfc.BASELINE_ARM and baseline["status"] == "completed"
    assert _strip(baseline) == _strip(fcc.evaluate_unit(unit, block))
    assert predictive["status"] == "completed", predictive.get("error_message")
    assert predictive["rank"] == baseline["production"]["rank"]
    assert predictive["consistency"]["consistent"] and predictive["consistency"]["same_statistics"]
    assert predictive["consistency"]["same_p_values"]
    assert predictive["consistency"]["refit_rank"] == predictive["rank"]
    assert predictive["cv_mean_auroc"] == baseline["production"]["cv_mean_auroc"]
    assert predictive["generator_seed"] == baseline["generator_seed"]
    assert predictive["rrpp_seed"] == baseline["rrpp_seed"]
    assert predictive["n_features"] == 658
    assert set(predictive["rejects"]) == set(cfc.READINGS)


def _candidate_comparison_records(design: str, cell: str, arms) -> dict[str, dict[str, Any]]:
    """The candidate comparison's own records for one committed-profile unit, on the fast knobs."""

    settings = _fast_csc(csc.profile_settings("committed", replicates=1, control_replicates=1, permutations=19,
                                              designs=[design]))
    return {record["arm"]: record for record in csc.evaluate_unit(lsc.Unit(design, cell, 0), settings, arms)}


@pytest.mark.parametrize("design", ["n200", "n200_delta0.5"])
def test_the_predictive_arm_equals_the_candidate_comparisons_on_the_cross_validated_fit(design: str) -> None:
    settings = _fast(cfc.profile_settings("core", 1, **SMALL_GRADE))
    unit = lsc.Unit(design, "orient_e0.5_phi0", 0)
    ours = {r["arm"]: r for r in cfc.evaluate_production(unit, cfc.block_of(settings, design),
                                                         (cfc.BASELINE_ARM, cfc.PREDICTIVE_ARM))}
    theirs = _candidate_comparison_records(design, unit.cell, (csc.REFERENCE_ARM, csc.PREDICTIVE_ARM))
    mine, parent = ours[cfc.PREDICTIVE_ARM], theirs[csc.PREDICTIVE_ARM]
    assert mine["status"] == "completed" and parent["status"] == "completed"
    assert mine["rank"] == parent["rank"]
    assert mine["pair_statistics"] == parent["pair_statistics"]
    assert mine["p_values"] == parent["p_values"]
    assert mine["span_capture"] == parent["span_capture"]
    assert ours[cfc.BASELINE_ARM]["production"]["p_values"] == theirs[csc.REFERENCE_ARM]["p_values"]


def test_a_patched_difference_marks_the_unit_inconsistent(monkeypatch) -> None:
    settings = _fast(cfc.profile_settings("small", 1, **SMALL_GRADE))
    block = cfc.block_of(settings, "band_n80")
    unit = lsc.Unit("band_n80", "anchor", 0)
    baseline = cfc.evaluate_production(unit, block, (cfc.BASELINE_ARM,))[0]
    monkeypatch.setattr(gdc, "same_statistics", lambda left, right: False)
    record = cfc.predictive_record(unit, block, baseline)
    assert record["status"] == "inconsistent"
    assert not record["consistency"]["consistent"] and not record["consistency"]["same_statistics"]
    tampered = copy.deepcopy(baseline)
    tampered["production"]["p_values"]["delta"] = 0.123
    monkeypatch.undo()
    record = cfc.predictive_record(unit, block, tampered)
    assert record["status"] == "inconsistent" and not record["consistency"]["same_p_values"]


def test_a_failed_baseline_leaves_the_predictive_arm_skipped(monkeypatch) -> None:
    import motco.simulations.semisynthetic as semisynthetic

    def failing(params, **kwargs):
        raise RuntimeError("patched failure")

    monkeypatch.setattr(semisynthetic, "generate_semisynthetic_trajectory", failing)
    settings = _fast(cfc.profile_settings("small", 1, **SMALL_GRADE))
    unit = lsc.Unit("band_n80", "anchor", 0)
    baseline, predictive = cfc.evaluate_production(unit, cfc.block_of(settings, "band_n80"),
                                                   (cfc.BASELINE_ARM, cfc.PREDICTIVE_ARM))
    assert baseline["status"] == "failed" and baseline["error_message"] == "patched failure"
    assert predictive["status"] == "skipped" and predictive["error_type"] == "Skipped"
    assert predictive["design"] == "band_n80" and predictive["arm"] == cfc.PREDICTIVE_ARM


# ── 2.3 The own-fit arms ─────────────────────────────────────────────────────


def test_own_fit_parameters_differ_from_production_only_in_integration_params(monkeypatch) -> None:
    import motco.simulations.evaluation as evaluation

    settings = _fast(cfc.profile_settings("core", 1, **SMALL_GRADE))
    seen = []
    original = evaluation.integrate_semisynthetic_dataset

    def spying(dataset, params, **kwargs):
        seen.append(params)
        return original(dataset, params, **kwargs)

    monkeypatch.setattr(evaluation, "integrate_semisynthetic_dataset", spying)
    unit = lsc.Unit("n80", "anchor", 0)
    records = cfc.evaluate_unit(unit, settings, (cfc.BASELINE_ARM, cfc.WEIGHTED_ARM, cfc.SPARSE_ARM))
    assert [r["status"] for r in records] == ["completed"] * 3
    # The baseline's recorded pca_matched space is integrated too; the PLS fits are production's and the arms'.
    production, weighted, sparse = [params for params in seen if params.integration_method == "pls"]
    for own, arm in ((weighted, cfc.WEIGHTED_ARM), (sparse, cfc.SPARSE_ARM)):
        assert dataclasses.replace(own, integration_params=production.integration_params) == production
        added = {key: value for key, value in own.integration_params.items()
                 if production.integration_params.get(key) != value}
        assert added == csc.arm_catalogue()[arm]["integration_params"]
    for record in records[1:]:
        assert record["p_min"] == ubc.omnibus_p(record["p_values"])
        assert record["rejects"] == cfc.rejections(record["p_values"])
        assert record["rrpp_seed"] == records[0]["rrpp_seed"]
        assert record["generator_seed"] == records[0]["generator_seed"]


def test_own_fit_arms_equal_the_candidate_comparisons_committed_unit() -> None:
    settings = _fast(cfc.profile_settings("core", 1, **SMALL_GRADE))
    unit = lsc.Unit("n200", "shape_e0.25", 0)
    ours = {r["arm"]: r for r in cfc.evaluate_unit(unit, settings, cfc.OWN_FIT_ARMS)}
    theirs = _candidate_comparison_records("n200", unit.cell, cfc.OWN_FIT_ARMS)
    for arm in cfc.OWN_FIT_ARMS:
        assert ours[arm]["status"] == theirs[arm]["status"] == "completed"
        for key in ("p_values", "pair_statistics", "rank", "cv_mean_auroc", "keep_fraction", "support",
                    "span_capture"):
            assert ours[arm][key] == theirs[arm][key], (arm, key)
    assert ours[cfc.SPARSE_ARM]["keep_fraction"] is not None


def test_a_width_four_unit_measures_its_widened_features(monkeypatch) -> None:
    import motco.simulations.evaluation as evaluation

    settings = _fast(cfc.profile_settings("small", 4, **SMALL_GRADE))
    widths = []
    original = evaluation.fit_pls_latent_space

    def spying(X, y, integration_params, **kwargs):
        widths.append((X.shape[1], sum(kwargs["layer_feature_counts"].values())))
        return original(X, y, integration_params, **kwargs)

    monkeypatch.setattr(evaluation, "fit_pls_latent_space", spying)
    records = cfc.evaluate_unit(lsc.Unit("band_n80", "translation", 0), settings, cfc.RECORD_ARMS)
    assert [r["status"] for r in records] == ["completed"] * 4, [r.get("error_message") for r in records]
    assert widths and all(width == (2632, 2632) for width in widths)
    assert records[0]["n_features"] == records[1]["n_features"] == 2632


def test_a_failed_own_fit_arm_is_recorded_and_the_next_unit_runs(tmp_path: Path, monkeypatch) -> None:
    import motco.simulations.evaluation as evaluation

    settings = _fast(cfc.profile_settings("small", 1, control_replicates=1, replicates=1, permutations=9))
    original = evaluation.integrate_semisynthetic_dataset
    weighted_fits: list[int] = []

    def failing(dataset, params, **kwargs):
        if "block_weighting" in (params.integration_params or {}):
            weighted_fits.append(1)
            if len(weighted_fits) == 1:  # the first unit's (the anchor's) weighted fit
                raise RuntimeError("patched weighted failure")
        return original(dataset, params, **kwargs)

    monkeypatch.setattr(evaluation, "integrate_semisynthetic_dataset", failing)
    assert cfc.run_shard(tmp_path, settings, 0, 1, arms=("weighted",)) == 2
    records = cfc.read_records([lsc.shard_path(cfc.unit_dir(tmp_path, "small", 1), 0, 1)])
    by_cell = {record["cell"]: record for record in records}
    assert by_cell["anchor"]["status"] == "failed"
    assert by_cell["anchor"]["error_message"] == "patched weighted failure"
    assert by_cell["translation"]["status"] == "completed"


# ── 2.4 The array script ─────────────────────────────────────────────────────


def test_array_script_parses_and_dry_runs(tmp_path: Path) -> None:
    script = REPO / "scripts" / "candidate_feature_count_array.sbatch"
    assert subprocess.run(["bash", "-n", str(script)], check=False).returncode == 0
    env = {"PATH": "/usr/bin:/bin:/run/current-system/sw/bin", "CFC_PROFILE": "core", "CFC_WIDTH": "16",
           "CFC_ARMS": "production,weighted", "CFC_OUT": str(tmp_path), "N_SHARDS": "40",
           "SLURM_ARRAY_TASK_ID": "7", "CFC_DRY_RUN": "1", "SLURM_SUBMIT_DIR": str(REPO)}
    out = subprocess.run(["bash", str(script)], env=env, capture_output=True, text=True, check=True).stdout
    assert "candidate_feature_count_check.py run --profile core --width 16 --arms production\\,weighted" in out \
        or "candidate_feature_count_check.py run --profile core --width 16 --arms production,weighted" in out
    assert f"--out-dir {tmp_path}" in out and "--shard 7/40" in out and "--designs" not in out
    assert f"PYTHONPATH={REPO}/src" in out
    designed = subprocess.run(["bash", str(script)], env={**env, "CFC_DESIGNS": "n200,n500"}, capture_output=True,
                              text=True, check=True).stdout
    assert "--designs n200\\,n500" in designed or "--designs n200,n500" in designed
    for bad in ({"CFC_WIDTH": "8"}, {"CFC_PROFILE": "wide"}, {"CFC_OUT": "relative"}):
        result = subprocess.run(["bash", str(script)], env={**env, **bad}, capture_output=True, text=True)
        assert result.returncode == 2
    missing = {key: value for key, value in env.items() if key != "CFC_ARMS"}
    assert subprocess.run(["bash", str(script)], env=missing, capture_output=True, text=True).returncode != 0


# ── 3.1 Merge ────────────────────────────────────────────────────────────────


def _write_shard(directory: Path, records: list[dict[str, Any]], index: int = 0, count: int = 1) -> None:
    path = lsc.shard_path(directory, index, count)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(lsc._line(record) for record in records), encoding="utf-8")


def _rows(path: Path) -> list[dict[str, Any]]:
    return lsc._read_csv(path)


def test_merge_writes_one_row_per_cell_arm_and_reading_and_pairs_within_unit(tmp_path: Path) -> None:
    settings = cfc.profile_settings("band", 1, replicates=2, control_replicates=3, permutations=9)
    directory = cfc.unit_dir(tmp_path, "band", 1)
    cfc.ensure_settings(directory, settings, {"arms": ["production", "weighted", "sparse_block"], "designs": None})
    records = []
    target = ("band_n320", "orient_e0.25_phi0")
    for unit in cfc.profile_units(settings):
        here = (unit.design, unit.cell) == target
        fdr = here and unit.replicate == 1
        records.append(_fake_baseline(unit, settings, rejects={"fdr": fdr, "production": here}))
        if here and unit.replicate == 1:
            records.append(_fake_candidate(unit, settings, cfc.PREDICTIVE_ARM, status="inconsistent"))
        else:
            records.append(_fake_candidate(unit, settings, cfc.PREDICTIVE_ARM,
                                           rejects={"omnibus": here and unit.replicate == 0}))
        if not (here and unit.replicate == 1):  # one weighted unit missing
            records.append(_fake_candidate(unit, settings, cfc.WEIGHTED_ARM,
                                           rejects={"omnibus": here and unit.replicate == 0}))
        status = "failed" if (unit.cell, unit.replicate) == ("anchor", 2) else "completed"
        records.append(_fake_candidate(unit, settings, cfc.SPARSE_ARM, status=status,
                                       keep_fraction=0.05 if unit.replicate == 0 else 1.0))
    records.append(records[0])  # a duplicate line
    _write_shard(directory, records)
    summary = cfc.merge(tmp_path, "band", 1)
    rates = _rows(directory / "candidate_rate_table.csv")
    cells = cfc.cell_plan(settings)
    assert len(rates) == len(cells) * 3 * 4 == 11 * 12
    assert len({(r["design"], r["cell"], r["arm"], r["reading"]) for r in rates}) == len(rates)
    by = {(r["cell"], r["arm"], r["reading"]): r for r in rates}
    sparse_anchor = by[("anchor", cfc.SPARSE_ARM, "delta")]
    assert (sparse_anchor["failures"], sparse_anchor["count"], sparse_anchor["records"]) == ("1", "2", "3")
    predictive = by[(target[1], cfc.PREDICTIVE_ARM, "omnibus")]
    assert (predictive["inconsistent"], predictive["count"], predictive["rejections"]) == ("1", "1", "1")
    weighted = by[(target[1], cfc.WEIGHTED_ARM, "omnibus")]
    assert (weighted["status"], weighted["count"]) == ("partial", "1")
    assert by[("anchor", cfc.WEIGHTED_ARM, "omnibus")]["status"] == "complete"
    paired = {(r["cell"], r["arm"], r["comparison"], r["reference"], r["reading"]): r
              for r in _rows(directory / "candidate_paired_table.csv")}
    fdr = paired[(target[1], cfc.PREDICTIVE_ARM, "per_feature", "fdr", "omnibus")]
    # Replicate 0: only the candidate rejects; replicate 1: inconsistent, so it leaves its pair.
    assert (fdr["n_paired"], fdr["b"], fdr["c"], fdr["failed_pairs"], fdr["missing_pairs"]) == ("1", "0", "1", "1",
                                                                                                "0")
    weighted_fdr = paired[(target[1], cfc.WEIGHTED_ARM, "per_feature", "fdr", "omnibus")]
    assert (weighted_fdr["n_paired"], weighted_fdr["missing_pairs"]) == ("1", "1")
    versus = paired[(target[1], cfc.WEIGHTED_ARM, "production", "production", "omnibus")]
    assert (versus["b"], versus["c"]) == ("0", "0")  # both reject replicate 0
    assert (target[1], cfc.WEIGHTED_ARM, "production", "production", "angle") in paired
    assert ("anchor", cfc.WEIGHTED_ARM, "production", "production", "angle") not in paired
    assert not any(key[2] == "width_1" for key in paired)
    sparse_cells = {r["cell"]: r for r in _rows(directory / "candidate_cell_table.csv") if r["arm"] == cfc.SPARSE_ARM}
    assert sparse_cells["translation"]["keep_0.05"] == "1" and sparse_cells["translation"]["keep_1"] == "2"
    assert float(sparse_cells["translation"]["keep_floor_share"]) == pytest.approx(1 / 3)
    accounting = json.loads((directory / "accounting.json").read_text(encoding="utf-8"))
    assert accounting["arms"][cfc.BASELINE_ARM]["duplicate_records"] == 1
    assert accounting["arms"][cfc.SPARSE_ARM]["failed"] == 1
    assert accounting["arms"][cfc.PREDICTIVE_ARM]["inconsistent"] == 1
    assert accounting["arms"][cfc.WEIGHTED_ARM]["missing_units"] == 1
    assert summary["g2"] is not None
    reproduction = json.loads((directory / "reproduction.json").read_text(encoding="utf-8"))
    assert not reproduction["g1"]["passed"] and set(reproduction["g2"]["arms"]) == set(cfc.CANDIDATE_ARMS)
    assert (directory / "rate_table.csv").exists() and (directory / "rank_table.csv").exists()


def test_merge_refuses_a_record_under_other_settings(tmp_path: Path) -> None:
    settings = cfc.profile_settings("small", 1, control_replicates=1, permutations=9)
    directory = cfc.unit_dir(tmp_path, "small", 1)
    cfc.ensure_settings(directory, settings, {"arms": ["production"], "designs": None})
    record = _fake_baseline(cfc.profile_units(settings)[0], settings)
    record["settings_hash"] = "0" * 64
    _write_shard(directory, [record])
    with pytest.raises(SystemExit, match="other settings"):
        cfc.merge(tmp_path, "small", 1)


def test_a_wide_merge_waits_for_both_gates_and_reads_its_width_one_units(tmp_path: Path) -> None:
    grade_args = {"replicates": 1, "control_replicates": 1, "permutations": 9}
    narrow = cfc.profile_settings("band", 1, **grade_args)
    wide = cfc.profile_settings("band", 4, **grade_args)
    directory = cfc.unit_dir(tmp_path, "band", 4)
    cfc.ensure_settings(directory, wide, {"arms": ["production"], "designs": None})
    _write_shard(directory, [record for unit in cfc.profile_units(wide)
                             for record in (_fake_baseline(unit, wide),
                                            _fake_candidate(unit, wide, cfc.PREDICTIVE_ARM,
                                                            rejects={"omnibus": True}))])
    with pytest.raises(SystemExit, match="merge --profile band --width 1 first"):
        cfc.merge(tmp_path, "band", 4)
    one = cfc.unit_dir(tmp_path, "band", 1)
    one.mkdir(parents=True)
    path = one / "reproduction.json"
    path.write_text(json.dumps({"g1": {"passed": False}, "g2": {"arms": {}}}), encoding="utf-8")
    with pytest.raises(SystemExit, match="G1"):
        cfc.merge(tmp_path, "band", 4)
    path.write_text(json.dumps({"g1": {"passed": True},
                                "g2": {"arms": {cfc.PREDICTIVE_ARM: {"status": "pending"}}}}), encoding="utf-8")
    with pytest.raises(SystemExit, match="predictive_orthonormal"):
        cfc.merge(tmp_path, "band", 4)
    path.write_text(json.dumps({"g1": {"passed": True},
                                "g2": {"arms": {cfc.PREDICTIVE_ARM: {"status": "passed"},
                                                cfc.SPARSE_ARM: {"status": "pending"}}}}), encoding="utf-8")
    with pytest.raises(SystemExit, match="merged.jsonl"):
        cfc.merge(tmp_path, "band", 4)
    # The width-1 units, each rejecting nothing, for the width pairs.
    cfc.ensure_settings(one, narrow, {"arms": ["production"], "designs": None})
    (one / "merged.jsonl").write_text("".join(
        lsc._line(record) for unit in cfc.profile_units(narrow)
        for record in (_fake_baseline(unit, narrow), _fake_candidate(unit, narrow, cfc.PREDICTIVE_ARM))),
        encoding="utf-8")
    result = cfc.merge(tmp_path, "band", 4)
    assert result["g2"] is None and result["g1_passed"] is False
    accounting = json.loads((directory / "accounting.json").read_text(encoding="utf-8"))
    assert "merged_without_reproduction" not in accounting
    pairs = [r for r in _rows(directory / "candidate_paired_table.csv")
             if r["comparison"] == "width_1" and r["arm"] == cfc.PREDICTIVE_ARM and r["reading"] == "omnibus"]
    assert pairs and all((r["n_paired"], r["b"], r["c"]) == ("1", "0", "1") for r in pairs)
    path.write_text(json.dumps({"g1": {"passed": False}}), encoding="utf-8")
    cfc.merge(tmp_path, "band", 4, allow_unreproduced=True)
    accounting = json.loads((directory / "accounting.json").read_text(encoding="utf-8"))
    assert accounting["merged_without_reproduction"] is True


# ── 3.2 Gate G1 ──────────────────────────────────────────────────────────────


def _committed_tables(profile: str, width: int) -> dict[str, list[dict[str, Any]]]:
    directory = cfc.feature_count_dir(profile, width)
    return {"rates": lsc._read_csv(directory / "rate_table.csv"),
            "paired": lsc._read_csv(directory / "paired_table.csv")}


@pytest.mark.parametrize("profile", cfc.PROFILES)
@pytest.mark.parametrize("width", cfc.WIDTHS)
def test_g1_passes_on_the_committed_tables_and_they_resolve_every_row(profile: str, width: int) -> None:
    settings = cfc.profile_settings(profile, width)
    committed = _committed_tables(profile, width)
    passed = cfc.g1_reproduction(committed, committed, settings)
    assert passed["passed"]
    empty = fcc.merged_tables([], settings["feature_count"])
    assert len(empty["rates"]) == len(cfc.cell_plan(settings)) * len(ubc.ARMS)
    assert len(empty["paired"]) == len(cfc.cell_plan(settings)) * len(ubc.BASELINE_ARMS)
    reading = cfc.g1_reproduction(empty, committed, settings)
    for table, rows in (("rates", empty["rates"]), ("paired", empty["paired"])):
        assert reading[table]["unresolved_rows"] == []
        assert reading[table]["rows_compared"] == len(rows) == passed[table]["rows_compared"]


def test_g1_fails_naming_every_differing_row_with_both_counts() -> None:
    settings = cfc.profile_settings("band", 16)
    committed = _committed_tables("band", 16)
    mine = copy.deepcopy(committed)
    row = next(r for r in mine["rates"] if (r["cell"], r["arm"]) == ("translation", "fdr"))
    row["rejections"] = str(int(row["rejections"]) + 1)
    pair = next(r for r in mine["paired"] if (r["cell"], r["arm"]) == ("anchor", "total"))
    pair["b"] = str(int(pair["b"]) + 2)
    reading = cfc.g1_reproduction(mine, committed, settings)
    assert not reading["passed"]
    assert len(reading["rates"]["differing"]) == 1 and len(reading["paired"]["differing"]) == 1
    differing = reading["rates"]["differing"][0]
    assert differing["committed"]["rejections"] + 1 == differing["reproduced"]["rejections"]


# ── 3.3 Gate G2 ──────────────────────────────────────────────────────────────


def _candidate_committed() -> list[dict[str, Any]]:
    return lsc._read_csv(cfc.CANDIDATE_DIR / "rate_table.csv")


def _reproduced_rates(settings, committed, *, arms=cfc.CANDIDATE_ARMS) -> list[dict[str, Any]]:
    """Candidate rate rows that copy the committed counts for ``arms`` on this profile's designs."""

    index = {(r["design"], r["cell"], r["arm"], r["statistic"]): r for r in committed}
    rows = []
    for cell in cfc.cell_plan(settings):
        for arm in cfc.CANDIDATE_ARMS:
            for reading in cfc.READINGS:
                source = index.get((cell["design"], cell["cell"], arm, reading))
                ran = arm in arms and source is not None and source["status"] != "not_run"
                rows.append({"design": cell["design"], "cell": cell["cell"], "arm": arm, "reading": reading,
                             "status": "complete" if ran else "not_run",
                             "count": source["count"] if ran else 0, "rejections": source["rejections"] if ran else 0})
    return rows


def test_g2_passes_on_the_committed_counts_with_the_predeclared_row_counts() -> None:
    committed = _candidate_committed()
    rows: dict[str, int] = {arm: 0 for arm in cfc.CANDIDATE_ARMS}
    for profile in ("core", "band"):
        settings = cfc.profile_settings(profile, 1)
        reading = cfc.g2_reproduction(_reproduced_rates(settings, committed), committed, settings)
        for arm, entry in reading["arms"].items():
            assert entry["status"] == "passed", (profile, arm, entry["differing"][:2], entry["pending"][:2])
            assert entry["rows_compared"] == entry["rows"]
            rows[arm] += entry["rows"]
    assert rows[cfc.PREDICTIVE_ARM] + rows[cfc.WEIGHTED_ARM] == cfc.G2_ROWS_EXPECTED["predictive_and_weighted"]
    assert rows[cfc.SPARSE_ARM] == cfc.G2_ROWS_EXPECTED[cfc.SPARSE_ARM] == 111
    small = cfc.profile_settings("small", 1)
    reading = cfc.g2_reproduction(_reproduced_rates(small, committed), committed, small)
    assert {entry["status"] for entry in reading["arms"].values()} == {"not_applicable"}


def test_g2_fails_on_a_differing_count_and_an_arm_not_run_is_pending() -> None:
    committed = _candidate_committed()
    settings = cfc.profile_settings("core", 1)
    rates = _reproduced_rates(settings, committed, arms=(cfc.PREDICTIVE_ARM, cfc.WEIGHTED_ARM))
    row = next(r for r in rates if (r["design"], r["cell"], r["arm"], r["reading"])
               == ("n500", "translation", cfc.WEIGHTED_ARM, "shape"))
    row["rejections"] = int(row["rejections"]) + 1
    reading = cfc.g2_reproduction(rates, committed, settings)
    assert reading["arms"][cfc.PREDICTIVE_ARM]["status"] == "passed"
    assert reading["arms"][cfc.WEIGHTED_ARM]["status"] == "failed"
    assert reading["arms"][cfc.WEIGHTED_ARM]["differing"] == [
        {"design": "n500", "cell": "translation", "statistic": "shape",
         "committed": {"count": int(row["count"]), "rejections": int(row["rejections"]) - 1},
         "reproduced": {"count": int(row["count"]), "rejections": int(row["rejections"])}}]
    sparse = reading["arms"][cfc.SPARSE_ARM]
    assert sparse["status"] == "pending" and sparse["rows_compared"] == 0 and sparse["rows"] == 78


# ── 4. The decision on synthetic tables ──────────────────────────────────────

_SETTINGS: dict[tuple[str, int], dict[str, Any]] = {}


def _all_settings() -> dict[tuple[str, int], dict[str, Any]]:
    if not _SETTINGS:
        _SETTINGS.update({(p, w): cfc.profile_settings(p, w) for p in cfc.PROFILES for w in cfc.WIDTHS})
    return _SETTINGS


GAIN = (200, 0, 120)  # the candidate leads: 120 discordant gains of 200
LOSS = (200, 120, 0)  # the per-feature arm leads


def _synthetic_blocks(
    *,
    size: dict[tuple, int] | None = None,
    labels: dict[tuple, tuple[int, int, int]] | None = None,
    not_run: set[tuple] | None = None,
    versus: dict[tuple, tuple[int, int, int]] | None = None,
    g1: bool = True,
    g2: str = "passed",
) -> dict[tuple[str, int], dict[str, Any]]:
    """Every profile-width at full counts: controls reject 20 of 500, signal cells 100 of 200, every arm.

    ``size`` overrides a candidate's rejections by (arm, profile, width, design, cell, reading); ``labels`` sets the
    candidate's per-feature pairs by (arm, width, design, cell) → (n_paired, b, c); ``not_run`` holds (arm,
    profile, width, design) the arm did not run; ``versus`` sets the production and width-1 pairs by (arm, width,
    design, cell, comparison).
    """

    size, labels, not_run, versus = size or {}, labels or {}, not_run or set(), versus or {}
    blocks = {}
    for (profile, width), settings in _all_settings().items():
        rates, paired, cells = [], [], []
        candidate_rates, candidate_paired, candidate_cells = [], [], []
        for cell in cfc.cell_plan(settings):
            design, name = cell["design"], cell["cell"]
            control = cell["kind"] == "control"
            count = cell["expected"]
            default = 20 if control else 100
            for arm in ubc.ARMS:
                rates.append({"design": design, "cell": name, "arm": arm, "count": str(count),
                              "rejections": str(default), "rate": str(default / count)})
            for arm in ubc.BASELINE_ARMS:
                paired.append({"design": design, "cell": name, "arm": arm, "n_paired": str(count), "b": "0",
                               "c": "0", "rate_production": "0.5", "rate_arm": "0.5"})
            cells.append({"design": design, "cell": name, "rank_median": "4", "auroc_median": "0.9",
                          "capture_pooled_stage_median": "0.5", "completed": str(count)})
            fields = {key: cell[key] for key in (*cfc.CELL_FIELDS, "kind")}
            for arm in cfc.CANDIDATE_ARMS:
                ran = (arm, profile, width, design) not in not_run
                for reading in cfc.READINGS:
                    rejections = size.get((arm, profile, width, design, name, reading), default)
                    candidate_rates.append({**fields, "arm": arm, "reading": reading,
                                            "status": "complete" if ran else "not_run",
                                            "count": count if ran else 0, "rejections": rejections if ran else 0,
                                            "inconsistent": 0})
                n, b, c = labels.get((arm, width, design, name), (count, 0, 0))
                for reference in cfc.PER_FEATURE_ARMS:
                    candidate_paired.append({**fields, "arm": arm, "comparison": "per_feature",
                                             "reference": reference, "reading": "omnibus",
                                             "n_paired": n if ran else 0, "b": b if ran else 0,
                                             "c": c if ran else 0, "failed_pairs": 0,
                                             "missing_pairs": 0 if ran else count,
                                             "rate_arm": 0.5, "rate_reference": 0.5})
                comparisons = ("production", "width_1") if width != 1 else ("production",)
                for comparison in comparisons:
                    for reading in ["omnibus"] + ([cell["target"]] if cell["target"] else []):
                        n, b, c = versus.get((arm, width, design, name, comparison), (count, 0, 0))
                        candidate_paired.append({**fields, "arm": arm, "comparison": comparison,
                                                 "reference": comparison, "reading": reading, "n_paired": n,
                                                 "b": b, "c": c, "failed_pairs": 0, "missing_pairs": 0})
                candidate_cells.append({**fields, "arm": arm, "rank_median": "2", "auroc_median": "1.0",
                                        "capture_pooled_stage_median": "0.9", "completed": str(count),
                                        "keep_0.05": "1" if arm == cfc.SPARSE_ARM else "0",
                                        "keep_floor_share": "0.5" if arm == cfc.SPARSE_ARM else ""})
        reproduction: dict[str, Any] = {"g1": {"passed": g1}}
        if width == 1:
            status = "not_applicable" if profile == "small" else g2
            reproduction["g2"] = {"arms": {arm: {"status": status} for arm in cfc.CANDIDATE_ARMS}}
        blocks[(profile, width)] = {
            "settings": settings,
            "accounting": {"arms": {arm: {"missing_units": 0, "failed": 0, "skipped": 0} for arm in cfc.RECORD_ARMS},
                           "settings_hash": lsc.settings_hash(settings)},
            "reproduction": reproduction,
            "rates": rates, "paired": paired, "cells": cells,
            "candidate_rates": candidate_rates, "candidate_paired": candidate_paired,
            "candidate_cells": candidate_cells,
        }
    return blocks


NO_LEVERS = {"stop": [], "levers": {}}


def _decide(blocks, levers=NO_LEVERS) -> dict[str, Any]:
    return cfc.decision(blocks, levers)


def _views(blocks, arm: str) -> dict[tuple[str, int], dict[str, Any]]:
    return {key: cfc.arm_view(block, arm) for key, block in blocks.items()}


def _families(size_reading) -> dict[str, tuple[int, int, int]]:
    return {name: (judged["m"], judged["allowed_exceedances"], round(judged["ceiling_at_median"] * 500))
            for name, judged in size_reading["families"].items()}


def test_size_families_have_the_predeclared_sizes_per_arm() -> None:
    blocks = _synthetic_blocks(size={(cfc.SPARSE_ARM, "small", 1, "band_n80", "anchor", s): 60
                                     for s in cfc.STATISTICS})
    for arm in (cfc.PREDICTIVE_ARM, cfc.WEIGHTED_ARM):
        reading = cfc.size_for_arm(blocks, _views(blocks, arm), stop=False)
        assert reading["band_n80_in_families"]
        assert _families(reading) == {"width_4": (36, 3, 41), "width_16": (36, 3, 41)}
    sparse = cfc.size_for_arm(blocks, _views(blocks, cfc.SPARSE_ARM), stop=False)
    assert not sparse["reference"]["holds"] and not sparse["band_n80_in_families"]
    assert _families(sparse) == {"width_4": (30, 3, 40), "width_16": (30, 3, 40)}
    assert all(row["design"] != "band_n80" for row in sparse["families"]["width_16"]["observations"])


def test_a_design_the_arm_did_not_run_leaves_its_families_and_is_named() -> None:
    blocks = _synthetic_blocks(not_run={(cfc.WEIGHTED_ARM, "core", 16, "n500")})
    reading = cfc.size_for_arm(blocks, _views(blocks, cfc.WEIGHTED_ARM), stop=False)
    assert _families(reading)["width_16"] == (30, 3, 40)
    assert _families(reading)["width_4"] == (36, 3, 41)
    assert reading["left_out"] == [{"profile": "core", "width": 16, "design": "n500", "reason": "not run"}]
    lever = cfc.size_for_arm(blocks, _views(blocks, cfc.WEIGHTED_ARM), stop=False, levers=["n500_controls"])
    assert lever["left_out"][0]["reason"] == "lever n500_controls"


def test_a_reading_below_450_available_units_fails_its_family() -> None:
    blocks = _synthetic_blocks()
    row = next(r for r in blocks[("core", 4)]["candidate_rates"]
               if (r["design"], r["cell"], r["arm"], r["reading"]) == ("n200", "anchor", cfc.PREDICTIVE_ARM, "angle"))
    row["count"], row["rejections"] = 449, 10
    reading = cfc.size_for_arm(blocks, _views(blocks, cfc.PREDICTIVE_ARM), stop=False)
    assert not reading["families"]["width_4"]["holds"]
    assert reading["families"]["width_4"]["n_unavailable"] == 1
    assert reading["holds_by_width"]["width_4"] is False and reading["narrowest_failing_width"] == 4


def test_a_difference_below_the_margin_is_never_candidate_leads() -> None:
    labels = {(cfc.WEIGHTED_ARM, 16, "n80", "shape_e0.25"): (200, 0, 19),
              (cfc.WEIGHTED_ARM, 16, "n200", "shape_e0.25"): (200, 0, 20)}
    result = _decide(_synthetic_blocks(labels=labels))
    by_cell = {(e["design"], e["cell"]): e for e in result["arms"][cfc.WEIGHTED_ARM]["maps"]["width_16"]["labels"]}
    assert by_cell[("n80", "shape_e0.25")]["label"] == "unresolved"
    assert by_cell[("n80", "shape_e0.25")]["against"]["fdr"]["p_gain"] < 1e-5
    assert by_cell[("n200", "shape_e0.25")]["label"] == "candidate_leads"
    assert result["arm_verdicts"][cfc.WEIGHTED_ARM] == "restores_leads"


def test_map_levels_are_fixed_whatever_arms_ran() -> None:
    not_run = {(cfc.SPARSE_ARM, p, w, d)
               for (p, w), s in _all_settings().items() for d in s["feature_count"]["designs"]}
    result = _decide(_synthetic_blocks(not_run=not_run))
    for arm in cfc.CANDIDATE_ARMS:
        maps = result["arms"][arm]["maps"]
        assert maps["width_16"]["levels"]["candidate_leads"] == pytest.approx(0.025 / 99)
        assert maps["width_1"]["levels"]["candidate_leads"] == pytest.approx(0.025 / 159)
        assert maps["width_4"]["levels"]["candidate_leads"] == pytest.approx(0.025 / 159)
        assert {maps[f"width_{w}"]["m_cells"] for w in cfc.WIDTHS} == {53, 33}
    assert result["arm_verdicts"][cfc.SPARSE_ARM] == "not_run"
    sparse = result["arms"][cfc.SPARSE_ARM]["maps"]["width_16"]["labels"]
    assert all(e["label"] == "unresolved" and e["reason"] == "the arm did not run this cell" for e in sparse)


@pytest.mark.parametrize("width", cfc.WIDTHS)
def test_with_productions_readings_the_map_is_the_feature_count_validations(width: int) -> None:
    decision = json.loads((cfc.FEATURE_COUNT_DIR / "feature_count_decision.json").read_text(encoding="utf-8"))
    committed = decision["criteria"]["maps"][f"width_{width}"]
    views = {(profile, width): {"settings": cfc.committed_feature_count(profile, width),
                                "paired": lsc._read_csv(cfc.feature_count_dir(profile, width) / "paired_table.csv")}
             for profile in ("core", "band")}
    reading = cfc.map_for_arm(views, width, committed["admissible_arms"], m=committed["m_cells"])
    names = {"candidate_leads": "production_leads", "baseline_leads": "baseline_leads", "unresolved": "unresolved"}
    mine = {(e["design"], e["cell"]): names[e["label"]] for e in reading["labels"]}
    theirs = {(e["design"], e["cell"]): e["label"] for e in committed["labels"]}
    assert mine == theirs
    assert reading["levels"]["candidate_leads"] == pytest.approx(committed["levels"]["production_leads"])


def test_every_arm_and_run_verdict_is_reachable() -> None:
    widest = {(p, cfc.WIDEST, d) for (p, w), s in _all_settings().items() if w == cfc.WIDEST
              for d in s["feature_count"]["designs"]}

    def failing(arm: str) -> dict[tuple, int]:
        return {(arm, "core", 16, "n80", "anchor", "angle"): 80}

    cases: dict[str, tuple[dict[str, Any], dict[str, str]]] = {
        "reproduction_failed": ({"g1": False}, {}),
        "candidate_restores": ({"labels": {(cfc.SPARSE_ARM, 16, "n80", "shape_e0.25"): GAIN},
                                "size": failing(cfc.WEIGHTED_ARM)},
                               {cfc.SPARSE_ARM: "restores_leads", cfc.WEIGHTED_ARM: "size_excess",
                                cfc.PREDICTIVE_ARM: "unresolved"}),
        "baseline_leads": ({"labels": {(cfc.PREDICTIVE_ARM, 16, "n200", "orient_e0.5_phi90"): LOSS},
                            "not_run": {(cfc.SPARSE_ARM, p, w, d) for p, w, d in widest}},
                           {cfc.PREDICTIVE_ARM: "baseline_leads", cfc.SPARSE_ARM: "not_run",
                            cfc.WEIGHTED_ARM: "unresolved"}),
        "unresolved": ({}, {arm: "unresolved" for arm in cfc.CANDIDATE_ARMS}),
        "size_excess": ({"size": {k: v for arm in cfc.CANDIDATE_ARMS for k, v in failing(arm).items()}},
                        {arm: "size_excess" for arm in cfc.CANDIDATE_ARMS}),
    }
    for verdict, (options, arms) in cases.items():
        result = _decide(_synthetic_blocks(**options))
        assert result["verdict"] == verdict, (verdict, result["arm_verdicts"])
        assert result["consequence"] == cfc.CONSEQUENCES[verdict]
        for arm, expected in arms.items():
            assert result["arm_verdicts"][arm] == expected, (verdict, arm)
        for arm in cfc.CANDIDATE_ARMS:
            assert set(result["arms"][arm]["verdicts"]) == {"width_1", "width_4", "width_16"}
            assert set(result["arms"][arm]["maps"]) == {"width_1", "width_4", "width_16"}
    assert set(cases) == set(cfc.VERDICTS)


def test_g2_failing_or_unconfirmed_for_an_arm_read_at_width_16_is_a_reproduction_failure() -> None:
    assert _decide(_synthetic_blocks(g2="failed"))["verdict"] == "reproduction_failed"
    assert _decide(_synthetic_blocks(g2="pending"))["verdict"] == "reproduction_failed"


def test_size_failing_with_a_led_cell_is_size_excess_and_keeps_the_map() -> None:
    blocks = _synthetic_blocks(labels={(cfc.PREDICTIVE_ARM, 16, "n80", "shape_e0.25"): GAIN},
                               size={(cfc.PREDICTIVE_ARM, "band", 16, "band_n320", "translation", "delta"): 80})
    result = _decide(blocks)
    arm = result["arms"][cfc.PREDICTIVE_ARM]
    assert arm["verdict"] == "size_excess"
    assert arm["led_cells_width_16"] == [{"profile": "core", "design": "n80", "cell": "shape_e0.25",
                                          "family": "shape", "trajectory_mode": "shape", "effect_size": 0.25}]
    assert arm["size"]["narrowest_failing_width"] == 16


def _tier_three_unrun() -> set[tuple]:
    return {(cfc.SPARSE_ARM, "core", 16, d) for d in ("n200", "n200_delta0.5", "n500")} | {
        (cfc.SPARSE_ARM, "band", 16, "band_n320")}


def test_the_stop_gives_size_excess_with_the_map_on_the_designs_run() -> None:
    exceeding = {(cfc.SPARSE_ARM, "core", 16, "n80", cell, s): 36
                 for cell in cfc.CONTROL_CELLS for s in ("delta", "angle")}
    blocks = _synthetic_blocks(size=exceeding, not_run=_tier_three_unrun(),
                               labels={(cfc.SPARSE_ARM, 16, "n80", "shape_e0.25"): GAIN})
    stopped = _decide(blocks, {"stop": [cfc.SPARSE_ARM], "levers": {}})
    arm = stopped["arms"][cfc.SPARSE_ARM]
    assert arm["stop_declared"] and arm["size"]["stop"]["valid"] and arm["verdict"] == "size_excess"
    assert arm["size"]["stop"]["best_case"]["observed_exceedances"] == 4
    assert arm["size"]["stop"]["best_case"]["m"] == 36
    assert len(arm["size"]["stop"]["unread"]) == 4
    assert {entry["reason"] for entry in arm["size"]["left_out"]} == {"stop"}
    assert stopped["levers"]["stop"] == [cfc.SPARSE_ARM]
    labels = {(e["design"], e["cell"]): e for e in arm["maps"]["width_16"]["labels"]}
    assert labels[("n80", "shape_e0.25")]["label"] == "candidate_leads"
    assert labels[("n200", "shape_e0.25")]["reason"] == "the arm did not run this cell"
    # A stop the readings in hand do not justify is recorded as invalid and changes nothing.
    mild = _synthetic_blocks(size={(cfc.SPARSE_ARM, "core", 16, "n80", "anchor", "delta"): 36},
                             not_run=_tier_three_unrun())
    invalid = _decide(mild, {"stop": [cfc.SPARSE_ARM], "levers": {}})["arms"][cfc.SPARSE_ARM]
    assert invalid["size"]["stop"]["valid"] is False
    assert invalid["size"]["holds_by_width"]["width_16"] is True


def test_levers_are_validated_and_recorded(tmp_path: Path) -> None:
    assert cfc.read_levers(tmp_path) == NO_LEVERS
    cfc.take_lever(tmp_path, cfc.SPARSE_ARM, "band_n320_controls")
    cfc.take_lever(tmp_path, cfc.SPARSE_ARM, "n500_controls")
    taken = cfc.take_lever(tmp_path, cfc.SPARSE_ARM, "stop")
    assert taken == {"stop": [cfc.SPARSE_ARM], "levers": {cfc.SPARSE_ARM: ["n500_controls", "band_n320_controls"]}}
    assert cfc.read_levers(tmp_path) == taken
    with pytest.raises(SystemExit, match="Only sparse_block"):
        cfc.validate_levers({"stop": [cfc.WEIGHTED_ARM]})
    with pytest.raises(SystemExit, match="Only sparse_block"):
        cfc.validate_levers({"levers": {cfc.SPARSE_ARM: ["n80_controls"]}})


def test_recorded_comparisons_fit_and_grade_leave_every_verdict_unchanged() -> None:
    base = _synthetic_blocks(labels={(cfc.SPARSE_ARM, 16, "n80", "shape_e0.25"): GAIN})
    reference = _decide(base)
    changed = _synthetic_blocks(
        labels={(cfc.SPARSE_ARM, 16, "n80", "shape_e0.25"): GAIN},
        versus={(cfc.SPARSE_ARM, 16, "n80", "shape_e0.25", "production"): GAIN,
                (cfc.WEIGHTED_ARM, 4, "n200", "magnitude_e0.1", "width_1"): LOSS},
        size={(arm, "core", 16, "n200", "orient_e0.5_phi0", reading): 0
              for arm in cfc.CANDIDATE_ARMS for reading in ("omnibus", "delta", "shape")},
    )
    for block in changed.values():
        for row in block["candidate_cells"]:
            row["rank_median"], row["keep_floor_share"] = "7", "1.0"
    result = _decide(changed)
    assert result["verdict"] == reference["verdict"] == "candidate_restores"
    assert result["arm_verdicts"] == reference["arm_verdicts"]
    for arm in cfc.CANDIDATE_ARMS:
        assert result["arms"][arm]["verdicts"] == reference["arms"][arm]["verdicts"]
    assert result["recorded"] != reference["recorded"]
    versus = {(e["width"], e["arm"], e["design"], e["cell"]): e for e in result["recorded"]["versus_production"]
              ["entries"]}
    assert versus[(16, cfc.SPARSE_ARM, "n80", "shape_e0.25")]["readings"]["omnibus"]["label"] == "candidate_gains"
    width_one = {(e["width"], e["arm"], e["design"], e["cell"]): e for e in result["recorded"]["versus_width_1"]
                 ["entries"]}
    assert width_one[(4, cfc.WEIGHTED_ARM, "n200", "magnitude_e0.1")]["readings"]["omnibus"]["label"] == "width_costs"
    assert result["recorded"]["versus_production"]["pair_cells"] == 86 * 3


@pytest.mark.parametrize(("n", "b", "c", "label"), [
    (200, 0, 19, "unresolved"),    # the level holds, the difference 0.095 is below the margin
    (200, 0, 20, "gain"),          # both hold
    (20, 0, 3, "unresolved"),      # the margin holds (0.15), the level does not
    (200, 20, 0, "loss"),
    (0, 0, 0, "unresolved"),
])
def test_a_pair_label_needs_both_the_level_and_the_margin(n: int, b: int, c: int, label: str) -> None:
    reading = cfc.count_pair_label(n, b, c, level=cfc.PAIR_LEVEL, labels=("loss", "gain"))
    assert reading["label"] == label


def test_count_pair_label_is_the_width_pair_rule() -> None:
    import numpy as np

    rng = np.random.default_rng(20261202)
    for _ in range(40):
        n = int(rng.integers(1, 60))
        first, second = rng.random(n) < rng.random(), rng.random(n) < rng.random()
        narrow = {("d", "c", r): {"status": "completed", "arms": {"x": bool(first[r])}} for r in range(n)}
        wide = {("d", "c", r): {"status": "completed", "arms": {"x": bool(second[r])}} for r in range(n)}
        level = float(rng.choice([0.5, 0.05, 0.01]))
        theirs = fcc.width_pair_label(narrow, wide, "d", "c", "x", level=level)
        mine = cfc.count_pair_label(theirs["n_paired"], theirs["b"], theirs["c"], level=level,
                                    labels=("width_costs", "width_gains"))
        assert mine["label"] == theirs["label"]


def test_decision_records_fit_grades_inconsistency_and_new_width_one_rates() -> None:
    blocks = _synthetic_blocks()
    next(r for r in blocks[("core", 4)]["candidate_rates"]
         if r["arm"] == cfc.PREDICTIVE_ARM and r["reading"] == "omnibus" and r["design"] == "n80")["inconsistent"] = 2
    result = _decide(blocks)
    recorded = result["recorded"]
    assert {row["arm"] for row in recorded["fit"]} == {"production", *cfc.CANDIDATE_ARMS}
    assert len(recorded["fit"]) == sum(len(s["feature_count"]["designs"]) for s in _all_settings().values()) * 4
    sparse_fit = next(row for row in recorded["fit"] if (row["arm"], row["design"], row["width"])
                      == (cfc.SPARSE_ARM, "n80", 16))
    assert sparse_fit["keep_fraction_counts"]["keep_0.05"] == 13
    assert {row["arm"] for row in recorded["grades"]} == set(cfc.CANDIDATE_ARMS)
    assert {"inconsistent": 2, "design": "n80", "profile": "core", "width": 4} in recorded["inconsistent"]
    new = {(row["arm"], row["design"]) for row in recorded["new_width_1_rates"]}
    assert new == {(cfc.PREDICTIVE_ARM, "band_n80"), (cfc.WEIGHTED_ARM, "band_n80"), (cfc.SPARSE_ARM, "n80"),
                   (cfc.SPARSE_ARM, "n500"), (cfc.SPARSE_ARM, "band_n80")}
    assert result["production"]["map_verdicts"] == {"width_1": "unresolved", "width_4": "unresolved",
                                                    "width_16": "unresolved"}


def _write_tables(out_dir: Path, blocks) -> None:
    for (profile, width), block in blocks.items():
        directory = cfc.unit_dir(out_dir, profile, width)
        cfc.ensure_settings(directory, block["settings"], {"arms": ["production"], "designs": None})
        lsc._write_json(directory / "accounting.json", block["accounting"])
        lsc._write_json(directory / "reproduction.json", block["reproduction"])
        for name, key, columns in (
            ("rate_table.csv", "rates", ("design", "cell", "arm", "count", "rejections", "rate")),
            ("paired_table.csv", "paired", ("design", "cell", "arm", "n_paired", "b", "c", "rate_production",
                                            "rate_arm")),
            ("cell_table.csv", "cells", ubc.CELL_COLUMNS),
            ("candidate_rate_table.csv", "candidate_rates", cfc.RATE_COLUMNS),
            ("candidate_paired_table.csv", "candidate_paired", cfc.PAIRED_COLUMNS),
            ("candidate_cell_table.csv", "candidate_cells", cfc.CELL_COLUMNS),
        ):
            lsc._write_csv(directory / name, block[key], columns)


def test_decide_on_tables_alone_reproduces_its_own_output(tmp_path: Path) -> None:
    _write_tables(tmp_path, _synthetic_blocks(labels={(cfc.WEIGHTED_ARM, 16, "n80", "shape_e0.25"): GAIN}))
    cfc.take_lever(tmp_path, cfc.SPARSE_ARM, "n500_controls")
    assert not list(tmp_path.rglob("*.jsonl"))
    first = cfc.decide(tmp_path)
    written = (tmp_path / cfc.DECISION_NAME).read_bytes()
    assert first["verdict"] == "candidate_restores"
    assert first["levers"] == {"stop": [], "levers": {cfc.SPARSE_ARM: ["n500_controls"]}}
    cfc.decide(tmp_path)
    assert (tmp_path / cfc.DECISION_NAME).read_bytes() == written
    assert cfc.main(["decide", "--out-dir", str(tmp_path)]) == 0
    assert (tmp_path / cfc.DECISION_NAME).read_bytes() == written
