"""`motco analyze` and the `motco de --orientation-estimator` flag."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from motco.cli import main
from motco.stats.design import build_ls_means, get_model_matrix
from motco.stats.trajectory import estimate_difference
from tests.test_analysis import STAGES, make_real_like
from tests.test_phase6_byte_identity import _assert_close


@pytest.fixture()
def analyze_files(tmp_path: Path) -> dict[str, Path]:
    metadata, blocks = make_real_like()
    paths = {"meta": tmp_path / "meta.csv"}
    metadata.to_csv(paths["meta"], index=False)
    for name, frame in blocks.items():
        paths[name] = tmp_path / f"{name}.csv"
        frame.rename_axis("donor").to_csv(paths[name])
    return paths


def _analyze_args(files: dict[str, Path], out_dir: Path, *extra: str) -> list[str]:
    return [
        "analyze",
        "--block", f"rna={files['rna']}",
        "--block", f"atac={files['atac']}",
        "--metadata", str(files["meta"]),
        "--sample-col", "donor",
        "--group-col", "Sex",
        "--stage-col", "ADNC",
        "--out-dir", str(out_dir),
        "--cv2-splits", "3", "--cv1-splits", "2", "--n-repeats", "2", "--max-components", "5",
        *extra,
    ]


def test_analyze_two_blocks(tmp_path: Path, analyze_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--permutations", "19",
                       "--seed", "1"))
    record = json.loads((out_dir / "result.json").read_text())
    assert set(record["p_values"]) == {"delta", "angle", "shape"}
    assert record["design"]["stage_levels"] == STAGES
    printed = capsys.readouterr().out
    assert f"{record['latent']['selected_lv']} component(s) (cv; rank floor 2)" in printed
    assert "net_displacement" in printed
    assert record["latent"]["integration_params"]["min_components"] == 2
    assert record["params"]["min_components"] == 2
    assert record["latent"]["selected_lv"] >= 2
    assert str(out_dir / "result.json") in printed
    for name in ("latent_scores.csv", "pls_loadings.csv", "stage_means.csv"):
        assert (out_dir / name).exists()


def test_analyze_min_components_one_is_the_unfloored_rule(tmp_path: Path, analyze_files,
                                                           capsys: pytest.CaptureFixture) -> None:
    from motco.analysis import OmicsBlock, TrajectoryAnalysisParams, TrajectoryDataset, analyze_trajectories

    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--permutations", "19",
                       "--seed", "1", "--min-components", "1"))
    record = json.loads((out_dir / "result.json").read_text())
    assert "min_components" not in record["params"]
    assert "min_components" not in record["latent"]["integration_params"]
    assert "rank floor 1" in capsys.readouterr().out
    # Same inputs through the API at the unfloored rule: the same artifact.
    metadata, blocks = make_real_like()
    dataset = TrajectoryDataset(
        blocks=[OmicsBlock(name, blocks[name]) for name in ("rna", "atac")],
        metadata=metadata, sample_col="donor", group_col="Sex", stage_col="ADNC", stage_order=STAGES,
    )
    api = analyze_trajectories(
        dataset,
        TrajectoryAnalysisParams(permutations=19, seed=1, cv2_splits=3, cv1_splits=2, n_repeats=2,
                                 max_components=5, min_components=1),
    ).record
    # The CLI reads the blocks back from CSV, so floats agree to round-trip precision only.
    assert record["params"] == api["params"]
    assert record["p_values"] == api["p_values"]
    assert record["latent"]["selected_lv"] == api["latent"]["selected_lv"]
    for key in ("statistics", "null_summary", "latent"):
        _assert_close(record[key], json.loads(json.dumps(api[key])), key)
    for name in ("latent_scores.csv", "pls_loadings.csv", "stage_means.csv"):
        assert (out_dir / name).exists()


def test_analyze_invalid_min_components_exits(tmp_path: Path, analyze_files) -> None:
    with pytest.raises(SystemExit, match="min_components must be an integer of at least 1"):
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--min-components", "0"))


def test_analyze_refuses_existing_result(tmp_path: Path, analyze_files) -> None:
    out_dir = tmp_path / "out"
    args = _analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2")
    main(args)
    with pytest.raises(SystemExit, match="already exists"):
        main(args)
    main([*args, "--overwrite"])


def test_analyze_undeclared_transform_block(tmp_path: Path, analyze_files) -> None:
    args = _analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                         "--transform", "methyl=beta_to_mvalue")
    with pytest.raises(SystemExit, match="undeclared block\\(s\\) \\['methyl'\\]"):
        main(args)


def test_analyze_missing_stage_order(tmp_path: Path, analyze_files) -> None:
    with pytest.raises(SystemExit, match="--stage-order is required"):
        main(_analyze_args(analyze_files, tmp_path / "out"))


def test_analyze_validation_error_is_clean(tmp_path: Path, analyze_files) -> None:
    with pytest.raises(SystemExit, match="Error: stage_order must list every observed stage"):
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", "Low,High"))


def test_analyze_malformed_block(tmp_path: Path, analyze_files) -> None:
    args = _analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES))
    args[2] = str(analyze_files["rna"])
    with pytest.raises(SystemExit, match="--block expects NAME=VALUE"):
        main(args)


# ── de --orientation-estimator ───────────────────────────────────────────────


@pytest.fixture()
def de_three_stage(tmp_path: Path) -> dict[str, Path]:
    rng = np.random.default_rng(5)
    factors = pd.DataFrame({"group": ["A"] * 15 + ["B"] * 15, "level": ["t0", "t1", "t2"] * 10})
    Y = rng.standard_normal((30, 4)) + np.outer(factors["level"].map({"t0": 0, "t1": 1, "t2": 3}), [1, 0.5, 0, 0])
    model = get_model_matrix(factors, group_col="group", level_col="level", full=True)
    reduced = get_model_matrix(factors, group_col="group", level_col="level", full=False)
    paths = {name: tmp_path / f"{name}.csv" for name in ("Y", "model", "reduced", "ls")}
    pd.DataFrame(Y).to_csv(paths["Y"], index=False)
    pd.DataFrame(model).to_csv(paths["model"], index=False)
    pd.DataFrame(reduced).to_csv(paths["reduced"], index=False)
    pd.DataFrame(build_ls_means(["A", "B"], ["t0", "t1", "t2"], full=True)).to_csv(paths["ls"], index=False)
    paths["contrast"] = tmp_path / "contrast.json"
    paths["contrast"].write_text(json.dumps([[0, 1, 2], [3, 4, 5]]))
    return paths


def _de(files: dict[str, Path], out: Path, *extra: str) -> dict:
    main([
        "de", "--Y", str(files["Y"]), "--model-matrix", str(files["model"]), "--ls-means", str(files["ls"]),
        "--contrast", str(files["contrast"]), "--out-json", str(out), *extra,
    ])
    return json.loads(out.read_text())


def test_de_default_output_is_unchanged(tmp_path: Path, de_three_stage) -> None:
    out = _de(de_three_stage, tmp_path / "default.json")
    assert set(out) == {"deltas", "angles", "shapes"}
    Y = pd.read_csv(de_three_stage["Y"]).values
    X = pd.read_csv(de_three_stage["model"]).values
    LS = pd.read_csv(de_three_stage["ls"]).values
    deltas, angles, shapes = estimate_difference(Y=Y, model_matrix=X, LS_means=LS, contrast=[[0, 1, 2], [3, 4, 5]])
    assert out == {
        "deltas": np.asarray(deltas).tolist(),
        "angles": np.asarray(angles).tolist(),
        "shapes": np.asarray(shapes).tolist(),
    }


def test_de_net_displacement_changes_only_angles(tmp_path: Path, de_three_stage) -> None:
    default = _de(de_three_stage, tmp_path / "default.json")
    net = _de(de_three_stage, tmp_path / "net.json", "--orientation-estimator", "net_displacement")
    assert net["orientation_estimator"] == "net_displacement"
    assert net["deltas"] == default["deltas"]
    assert net["shapes"] == default["shapes"]
    assert net["angles"] != default["angles"]
    explicit_pc1 = _de(de_three_stage, tmp_path / "pc1.json", "--orientation-estimator", "pc1")
    assert explicit_pc1["orientation_estimator"] == "pc1"
    assert explicit_pc1["angles"] == default["angles"]


def test_de_rrpp_uses_net_displacement(tmp_path: Path, de_three_stage) -> None:
    out = tmp_path / "rrpp.json"
    main([
        "de", "--Y", str(de_three_stage["Y"]), "--model-full", str(de_three_stage["model"]),
        "--model-reduced", str(de_three_stage["reduced"]), "--ls-means", str(de_three_stage["ls"]),
        "--contrast", str(de_three_stage["contrast"]), "--rrpp-permutations", "3",
        "--orientation-estimator", "net_displacement", "--out-json", str(out),
    ])
    result = json.loads(out.read_text())
    assert result["orientation_estimator"] == "net_displacement"
    assert len(result["angles"]) == 3


def test_de_unknown_estimator_exits(tmp_path: Path, de_three_stage, capsys: pytest.CaptureFixture) -> None:
    with pytest.raises(SystemExit) as exc:
        _de(de_three_stage, tmp_path / "bad.json", "--orientation-estimator", "procrustes")
    assert exc.value.code != 0
    err = capsys.readouterr().err
    assert "pc1" in err and "net_displacement" in err


@pytest.fixture()
def covariate_files(tmp_path: Path) -> dict[str, Path]:
    metadata, blocks = make_real_like()
    rng = np.random.default_rng(9)
    n = metadata.shape[0]
    metadata["age_at_death"] = 80.0 + 6.0 * rng.normal(size=n)
    metadata["pmi"] = rng.uniform(2.0, 12.0, size=n)
    metadata.loc[[3, 17], "pmi"] = np.nan
    metadata["education_level"] = rng.choice(["College", "Graduate", "HighSchool"], size=n)
    paths = {"meta": tmp_path / "meta.csv"}
    metadata.to_csv(paths["meta"], index=False)
    for name, frame in blocks.items():
        paths[name] = tmp_path / f"{name}.csv"
        frame.rename_axis("donor").to_csv(paths[name])
    return paths


def test_analyze_with_covariates(tmp_path: Path, covariate_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case"))
    block = json.loads((out_dir / "result.json").read_text())["covariates"]
    assert block["columns"] == ["age_at_death", "pmi", "education_level"]
    assert block["kinds"] == {"age_at_death": "numeric", "pmi": "numeric", "education_level": "categorical"}
    assert block["n_dropped"] == 2 and block["missing_policy"] == "complete_case"
    printed = capsys.readouterr().out
    assert "Covariates: age_at_death (numeric), pmi (numeric), education_level (categorical)" in printed
    assert "dropped samples: 2" in printed


def test_analyze_missing_covariate_column(tmp_path: Path, analyze_files) -> None:
    args = _analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES), "--covariate", "rin")
    with pytest.raises(SystemExit, match="'rin'"):
        main(args)


def test_analyze_missing_covariate_value_errors_by_default(tmp_path: Path, covariate_files) -> None:
    args = _analyze_args(covariate_files, tmp_path / "out", "--stage-order", ",".join(STAGES), "--covariate", "pmi")
    with pytest.raises(SystemExit, match="'pmi' has missing values"):
        main(args)


def test_analyze_with_latent_adjustment(tmp_path: Path, covariate_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES),
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                       "--latent-adjustment", "stage"))
    record = json.loads((out_dir / "result.json").read_text())
    block = record["latent_adjustment"]
    assert block["conditioning"] == "stage"
    assert block["covariates"] == ["age_at_death", "pmi", "education_level"]
    assert block["residual_df"] == 46 - 1 - 2 - 4
    assert record["params"]["covariate_latent_adjustment"] == "stage"
    printed = capsys.readouterr().out
    assert "Latent adjustment:" in printed and "conditioning stage" in printed
    assert f"residual df {block['residual_df']}" in printed


def test_analyze_latent_adjustment_requires_covariates(tmp_path: Path, analyze_files) -> None:
    args = _analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                         "--latent-adjustment", "stage")
    with pytest.raises(SystemExit, match="--latent-adjustment requires declared covariates") as exc:
        main(args)
    assert exc.value.code != 0
    assert not (tmp_path / "out").exists()


def test_analyze_with_residual_correction(tmp_path: Path, covariate_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                       "--permutations", "19", "--seed", "1", "--residual-correction", "df"))
    record = json.loads((out_dir / "result.json").read_text())
    block = record["measurement"]["residual_correction"]
    # 46 complete cases; intercept, group, two stages, two numeric covariates and two education levels.
    assert block == {"kind": "df", "n": 46, "reduced_rank": 8, "kappa": pytest.approx((46 / 38) ** 0.5)}
    assert record["params"]["residual_correction"] == "df"
    printed = capsys.readouterr().out
    assert f"RRPP null: residual correction df (kappa = {block['kappa']:.4g}" in printed


def test_analyze_unknown_residual_correction_exits(tmp_path: Path, analyze_files,
                                                   capsys: pytest.CaptureFixture) -> None:
    with pytest.raises(SystemExit) as exc:
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--residual-correction", "hc3"))
    assert exc.value.code != 0
    err = capsys.readouterr().err
    assert "hc3" in err and "df" in err and "leverage" in err
    assert not (tmp_path / "out").exists()


def test_analyze_without_residual_correction_prints_no_line(tmp_path: Path, analyze_files,
                                                            capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--permutations", "9", "--seed", "1"))
    printed = capsys.readouterr().out
    assert "residual correction" not in printed
    assert "draws restricted" not in printed
    record = json.loads((out_dir / "result.json").read_text())
    assert "residual_correction" not in record["measurement"]
    assert "residual_correction" not in record["params"]
    assert "permutation_strata" not in record["measurement"]
    assert "permutation_strata" not in record["params"]


def test_analyze_with_permutation_strata(tmp_path: Path, analyze_files, capsys: pytest.CaptureFixture) -> None:
    from motco.analysis import TrajectoryAnalysisParams, analyze_trajectories
    from tests.test_analysis import make_dataset

    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--permutations", "19", "--seed", "1", "--permutation-strata", "stage"))
    record = json.loads((out_dir / "result.json").read_text())
    assert record["measurement"]["permutation_strata"] == {"value": "stage", "sizes": [16, 16, 16]}
    assert record["params"]["permutation_strata"] == "stage"
    assert "RRPP null: draws restricted within stage (stage sizes 16, 16, 16)" in capsys.readouterr().out
    direct = analyze_trajectories(
        make_dataset(),
        TrajectoryAnalysisParams(forced_components=2, permutations=19, seed=1, permutation_strata="stage",
                                 cv2_splits=3, cv1_splits=2, n_repeats=2, max_components=5),
    )
    assert record["p_values"] == direct.record["p_values"]


@pytest.mark.parametrize("other", ["--interaction-scan", "--span-split-test"])
def test_analyze_permutation_strata_with_an_unrestricted_test_exits(tmp_path: Path, analyze_files,
                                                                    other: str) -> None:
    with pytest.raises(SystemExit, match="permutation_strata='stage' cannot be combined with") as exc:
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--permutations", "9", "--seed", "1", "--permutation-strata", "stage", other))
    assert exc.value.code != 0
    assert not (tmp_path / "out").exists()


def test_analyze_unknown_permutation_strata_exits(tmp_path: Path, analyze_files,
                                                  capsys: pytest.CaptureFixture) -> None:
    with pytest.raises(SystemExit) as exc:
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--permutation-strata", "group"))
    assert exc.value.code != 0
    assert "group" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_analyze_covariate_adjusted_attribution(tmp_path: Path, covariate_files,
                                                capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                       "--attribution", "--bootstrap-replicates", "20", "--bootstrap-seed", "3"))
    configuration = pd.read_csv(out_dir / "attribution" / "configuration.csv")
    assert dict(zip(configuration["setting"], configuration["value"]))["mean_source"] == "covariate_adjusted"
    record = json.loads((out_dir / "result.json").read_text())
    adjustment = record["attribution"]["adjustment"]
    assert adjustment["design_columns"] == record["covariates"]["design_columns"]
    assert adjustment["reference_row"] == record["covariates"]["reference_row"]
    assert adjustment["bootstrap_replicates"] == 20
    printed = capsys.readouterr().out
    assert (
        "Attribution: covariate-adjusted means at the reference row; "
        f"{adjustment['rank_deficient_replicates']} of 20 bootstrap replicates rank-deficient"
    ) in printed


def test_analyze_attribution_with_latent_adjustment_exits(tmp_path: Path, covariate_files) -> None:
    args = _analyze_args(covariate_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                         "--covariate", "age_at_death", "--covariate", "pmi",
                         "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                         "--latent-adjustment", "stage", "--attribution")
    with pytest.raises(SystemExit, match="Attribution is not available with latent adjustment") as exc:
        main(args)
    assert exc.value.code != 0
    assert not (tmp_path / "out").exists()


def test_analyze_attribution_without_covariates_prints_no_adjustment(tmp_path: Path, analyze_files,
                                                                    capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--attribution", "--bootstrap-replicates", "5"))
    assert "covariate-adjusted" not in capsys.readouterr().out
    assert "adjustment" not in json.loads((out_dir / "result.json").read_text())["attribution"]


def test_analyze_span_split_test(tmp_path: Path, covariate_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                       "--permutations", "99", "--seed", "1", "--residual-correction", "df", "--span-split-test"))
    record = json.loads((out_dir / "result.json").read_text())
    block = record["span_split"]
    assert list(block["parts"]) == ["total", "span", "complement"]
    assert [block["parts"][part]["dimension"] for part in block["parts"]] == [25, 2, 23]
    assert block["residual_correction"] == "df" and block["permutations"] == 99
    assert record["params"]["span_split_test"] is True
    parts = block["parts"]
    printed = capsys.readouterr().out
    assert (
        "Split interaction test (pseudo-F p): "
        f"total {parts['total']['p_value_f']:.4g}, span {parts['span']['p_value_f']:.4g}, "
        f"complement {parts['complement']['p_value_f']:.4g}; in-span share {block['span_share']:.4g}"
    ) in printed


def test_analyze_without_span_split_test_prints_no_line(tmp_path: Path, analyze_files,
                                                         capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--permutations", "9", "--seed", "1"))
    assert "Split interaction test" not in capsys.readouterr().out
    record = json.loads((out_dir / "result.json").read_text())
    assert "span_split" not in record and "span_split_test" not in record["params"]


def test_analyze_span_split_test_with_latent_adjustment_exits(tmp_path: Path, covariate_files,
                                                              capsys: pytest.CaptureFixture) -> None:
    args = _analyze_args(covariate_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                         "--covariate", "age_at_death", "--covariate", "pmi",
                         "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                         "--latent-adjustment", "stage", "--span-split-test")
    with pytest.raises(SystemExit, match="--span-split-test is not available with --latent-adjustment") as exc:
        main(args)
    assert exc.value.code != 0
    assert "Traceback" not in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_analyze_interaction_scan(tmp_path: Path, covariate_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                       "--permutations", "99", "--seed", "1", "--residual-correction", "df", "--interaction-scan"))
    record = json.loads((out_dir / "result.json").read_text())
    scan = record["interaction_scan"]
    assert scan["n_features"] == 25 and scan["permutations"] == 99 and scan["residual_correction"] == "df"
    assert record["params"]["interaction_scan"] is True
    table = pd.read_csv(out_dir / "interaction_scan.csv")
    assert table.shape[0] == 25
    assert list(table.columns[:7]) == ["block", "feature", "ss_interaction", "rss", "f", "p_value_adjusted",
                                       "degenerate"]
    assert [column for column in table.columns if column.startswith("difference[")] == [
        f"difference[{stage}]" for stage in STAGES
    ]
    printed = capsys.readouterr().out
    assert (
        f"Interaction scan (25 features): max F {scan['max_f']:.4g} ({scan['max_block']}/{scan['max_feature']}); "
        f"global p = {scan['p_value_global']:.4g}; {len(scan['hits'])} feature(s) at adjusted p <= 0.05"
    ) in printed
    assert str(out_dir / "interaction_scan.csv") in printed


def test_analyze_interaction_scan_by_block(tmp_path: Path, covariate_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                       "--permutations", "99", "--seed", "1", "--residual-correction", "df", "--interaction-scan",
                       "--interaction-scan-by-block"))
    record = json.loads((out_dir / "result.json").read_text())
    scan = record["interaction_scan"]
    assert scan["combination"] == "block_bonferroni" and scan["n_blocks_tested"] == 2
    assert record["params"]["interaction_scan_by_block"] is True
    for values in scan["blocks"].values():
        assert {"max_f", "max_feature", "p_value"} <= set(values)
    table = pd.read_csv(out_dir / "interaction_scan.csv")
    assert list(table.columns[:7]) == ["block", "feature", "ss_interaction", "rss", "f", "p_value_adjusted",
                                       "degenerate"]
    assert table["p_value_adjusted"].min() == pytest.approx(scan["p_value_global"])
    printed = capsys.readouterr().out
    assert (
        f"Interaction scan (25 features; block_bonferroni over 2 block(s)): max F {scan['max_f']:.4g} "
        f"({scan['max_block']}/{scan['max_feature']}); global p = {scan['p_value_global']:.4g}; "
        f"{len(scan['hits'])} feature(s) at adjusted p <= 0.05"
    ) in printed


def test_analyze_interaction_scan_by_block_requires_the_scan(tmp_path: Path, analyze_files,
                                                             capsys: pytest.CaptureFixture) -> None:
    with pytest.raises(SystemExit) as exc:
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--interaction-scan-by-block"))
    assert exc.value.code != 0
    assert "--interaction-scan-by-block requires --interaction-scan" in str(exc.value.code)
    assert "Traceback" not in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_analyze_interaction_scan_with_latent_adjustment(tmp_path: Path, covariate_files,
                                                         capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(covariate_files, out_dir, "--stage-order", ",".join(STAGES),
                       "--covariate", "age_at_death", "--covariate", "pmi",
                       "--categorical-covariate", "education_level", "--missing-covariates", "complete_case",
                       "--latent-adjustment", "stage", "--permutations", "19", "--seed", "2", "--interaction-scan"))
    record = json.loads((out_dir / "result.json").read_text())
    assert record["latent_adjustment"]["conditioning"] == "stage"
    assert record["interaction_scan"]["permutations"] == 19
    assert "Interaction scan (25 features): max F" in capsys.readouterr().out
    assert (out_dir / "interaction_scan.csv").exists()


@pytest.mark.parametrize("kind", ["equal_variance", "mfa"])
def test_analyze_block_weighting(tmp_path: Path, analyze_files, capsys: pytest.CaptureFixture, kind: str) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--permutations", "9",
                       "--seed", "1", "--block-weighting", kind))
    record = json.loads((out_dir / "result.json").read_text())
    assert record["block_weighting"]["kind"] == kind
    assert [block["n_features"] for block in record["block_weighting"]["blocks"]] == [15, 10]
    assert record["latent"]["integration_params"]["block_weighting"] == kind
    assert record["params"]["block_weighting"] == kind
    assert f"(cv; rank floor 2; block weighting {kind})" in capsys.readouterr().out


def test_analyze_without_block_weighting_prints_and_records_nothing(tmp_path: Path, analyze_files,
                                                                    capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2"))
    assert "block weighting" not in capsys.readouterr().out
    record = json.loads((out_dir / "result.json").read_text())
    assert "block_weighting" not in record and "block_weighting" not in record["params"]


def test_analyze_block_weighting_help_and_choices(capsys: pytest.CaptureFixture) -> None:
    with pytest.raises(SystemExit):
        main(["analyze", "--help"])
    printed = capsys.readouterr().out
    assert "--block-weighting {equal_variance,mfa}" in printed
    with pytest.raises(SystemExit):
        main(["analyze", "--block-weighting", "pareto"])
    assert "invalid choice: 'pareto'" in capsys.readouterr().err


def test_analyze_sparsity_round_trip(tmp_path: Path, analyze_files, capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--permutations", "9",
                       "--seed", "1", "--sparsity", "block", "--sparsity-ladder", "1.0,0.2"))
    record = json.loads((out_dir / "result.json").read_text())
    assert record["sparsity"]["scope"] == "block"
    assert record["sparsity"]["keep_fractions"] == [1.0, 0.2]
    assert record["params"]["sparsity"] == {"scope": "block", "keep_fractions": [1.0, 0.2]}
    fraction = record["sparsity"]["selected_keep_fraction"]
    assert fraction in (1.0, 0.2)
    assert f"; block sparsity, keep fraction {fraction:g})" in capsys.readouterr().out


def test_analyze_sparsity_default_ladder(tmp_path: Path, analyze_files) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--sparsity", "joint"))
    record = json.loads((out_dir / "result.json").read_text())
    assert record["sparsity"]["keep_fractions"] == [1.0, 0.5, 0.2, 0.1, 0.05]


def test_analyze_sparsity_ladder_requires_sparsity(tmp_path: Path, analyze_files) -> None:
    with pytest.raises(SystemExit, match=r"--sparsity-ladder requires --sparsity"):
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--sparsity-ladder", "1.0,0.2"))
    with pytest.raises(SystemExit, match=r"expects comma-separated fractions, got 'half'"):
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--sparsity", "joint", "--sparsity-ladder", "half"))
    with pytest.raises(SystemExit, match=r"keep fraction 2\.0 is outside \(0, 1\]"):
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--sparsity", "joint", "--sparsity-ladder", "1.0,2.0"))
    assert not (tmp_path / "out").exists()


def test_analyze_without_sparsity_prints_and_records_nothing(tmp_path: Path, analyze_files,
                                                             capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2"))
    assert "keep fraction" not in capsys.readouterr().out
    record = json.loads((out_dir / "result.json").read_text())
    assert "sparsity" not in record and "sparsity" not in record["params"]


def test_analyze_interaction_scan_without_permutations(tmp_path: Path, analyze_files,
                                                       capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--interaction-scan"))
    assert "no permutations, no p-values" in capsys.readouterr().out
    assert "p_value_adjusted" not in pd.read_csv(out_dir / "interaction_scan.csv").columns


def test_analyze_without_interaction_scan_prints_no_line(tmp_path: Path, analyze_files,
                                                         capsys: pytest.CaptureFixture) -> None:
    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--permutations", "9", "--seed", "1"))
    assert "Interaction scan" not in capsys.readouterr().out
    record = json.loads((out_dir / "result.json").read_text())
    assert "interaction_scan" not in record and "interaction_scan" not in record["params"]
    assert not (out_dir / "interaction_scan.csv").exists()


# ── Bias-corrected estimates (--corrected-estimates) ─────────────────────────


def test_analyze_with_corrected_estimates(tmp_path: Path, analyze_files, capsys: pytest.CaptureFixture) -> None:
    from motco.analysis import TrajectoryAnalysisParams, analyze_trajectories
    from tests.test_analysis import make_dataset

    out_dir = tmp_path / "out"
    main(_analyze_args(analyze_files, out_dir, "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--corrected-estimates", "cell"))
    record = json.loads((out_dir / "result.json").read_text())
    direct = analyze_trajectories(
        make_dataset(),
        TrajectoryAnalysisParams(forced_components=2, corrected_estimates="cell",
                                 cv2_splits=3, cv1_splits=2, n_repeats=2, max_components=5),
    )
    block = record["corrected_estimates"]
    # The command reads the blocks back from CSV, so the features differ in their last digits.
    _assert_close(block, direct.record["corrected_estimates"])
    assert block["trace"] == "cell" and record["params"]["corrected_estimates"] == "cell"
    printed = capsys.readouterr().out
    angle, signed = block["angle"], block["signed_difference"]
    assert (
        "Corrected angle (full feature space, cell trace, level 0.95; measured, not tested): "
        f"{angle['corrected']:.4g} deg, interval {angle['interval'][0]:.4g} to {angle['interval'][1]:.4g}; "
        f"uncorrected {angle['uncorrected']:.4g} deg"
    ) in printed
    assert (
        "Corrected path-length difference (first group minus second): "
        f"{signed['corrected']:.4g}, interval {signed['interval'][0]:.4g} to {signed['interval'][1]:.4g}; "
        f"uncorrected {signed['uncorrected']:.4g}"
    ) in printed
    assert "p = " not in printed  # no permutation was asked for, and the estimates carry no p-value


def test_analyze_without_corrected_estimates_writes_the_same_files(tmp_path: Path, analyze_files,
                                                                   capsys: pytest.CaptureFixture) -> None:
    common = ("--stage-order", ",".join(STAGES), "--forced-components", "2", "--permutations", "19", "--seed", "1")
    main(_analyze_args(analyze_files, tmp_path / "plain", *common))
    plain_printed = capsys.readouterr().out
    main(_analyze_args(analyze_files, tmp_path / "with", *common, "--corrected-estimates", "pooled"))
    assert "Corrected angle" not in plain_printed
    plain = json.loads((tmp_path / "plain" / "result.json").read_text())
    with_block = json.loads((tmp_path / "with" / "result.json").read_text())
    assert "corrected_estimates" not in plain and "corrected_estimates" not in plain["params"]
    assert with_block["params"].pop("corrected_estimates") == "pooled"
    assert with_block.pop("corrected_estimates")["trace"] == "pooled"
    for record in (plain, with_block):
        record["measurement"].pop("runtime_seconds")
    assert with_block == plain
    assert sorted(path.name for path in (tmp_path / "with").iterdir()) == sorted(
        path.name for path in (tmp_path / "plain").iterdir()
    )
    for name in ("latent_scores.csv", "pls_loadings.csv", "stage_means.csv"):
        assert (tmp_path / "with" / name).read_bytes() == (tmp_path / "plain" / name).read_bytes()


def test_analyze_corrected_estimates_unresolved_is_printed(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    rng = np.random.default_rng(31)
    rows, values = [], []
    for stage in STAGES:
        for group in ("F", "M"):
            for replicate in range(8):
                rows.append((f"{group}_{stage}_{replicate}", group, stage))
                values.append(rng.normal(size=30))  # no stage signal: nothing is above its noise
    ids = [row[0] for row in rows]
    files = {"meta": tmp_path / "meta.csv", "rna": tmp_path / "rna.csv", "atac": tmp_path / "atac.csv"}
    pd.DataFrame({"donor": ids, "Sex": [r[1] for r in rows], "ADNC": [r[2] for r in rows]}).to_csv(
        files["meta"], index=False
    )
    frame = pd.DataFrame(np.asarray(values), index=ids, columns=[f"g{j}" for j in range(30)]).rename_axis("donor")
    frame.iloc[:, :15].to_csv(files["rna"])
    frame.iloc[:, 15:].to_csv(files["atac"])
    main(_analyze_args(files, tmp_path / "out", "--stage-order", ",".join(STAGES), "--forced-components", "2",
                       "--corrected-estimates", "pooled"))
    block = json.loads((tmp_path / "out" / "result.json").read_text())["corrected_estimates"]
    assert block["angle"]["resolved"] is False and block["signed_difference"]["resolved"] is False
    printed = capsys.readouterr().out
    assert f"unresolved ({block['angle']['reason']}); uncorrected {block['angle']['uncorrected']:.4g} deg" in printed
    assert f"unresolved ({block['signed_difference']['reason']}); uncorrected" in printed


def test_analyze_corrected_estimates_with_pc1_exits(tmp_path: Path, analyze_files) -> None:
    with pytest.raises(SystemExit, match="the corrected angle is the net-displacement angle") as exc:
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--corrected-estimates", "group", "--orientation-estimator", "pc1"))
    assert exc.value.code != 0
    assert not (tmp_path / "out").exists()


def test_analyze_unknown_corrected_estimates_exits(tmp_path: Path, analyze_files,
                                                   capsys: pytest.CaptureFixture) -> None:
    with pytest.raises(SystemExit) as exc:
        main(_analyze_args(analyze_files, tmp_path / "out", "--stage-order", ",".join(STAGES),
                           "--corrected-estimates", "stage"))
    assert exc.value.code != 0
    assert "stage" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_analyze_help_states_that_the_estimates_do_not_test(capsys: pytest.CaptureFixture) -> None:
    with pytest.raises(SystemExit) as exc:
        main(["analyze", "--help"])
    assert exc.value.code == 0
    shown = " ".join(capsys.readouterr().out.split())
    assert "--corrected-estimates {pooled,group,cell}" in shown
    assert "The estimates measure and do not test" in shown
