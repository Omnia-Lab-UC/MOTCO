"""Pre-check of noise-aware stage supervision (roadmap, open item 4): does the capture rise?

At the weak design's anchor the production stage-PLS span keeps a median
0.100 of the pooled population stage program (the latent-space comparison,
``results/latent-space-comparison-2026-11-04/capture_table.csv``, design
``seaad_weak``, cell ``anchor``, arm ``pls_cv``). This probe regenerates those
100 datasets at their committed seeds, refits production on each, and measures
on the same data the ``pooled_stage`` capture of two group-blind fits that
account for the noise covariance:

- ``lda_shrinkage`` — sklearn's ``LinearDiscriminantAnalysis`` (eigen solver,
  Ledoit–Wolf shrinkage) on the production fit's input coordinates; its
  K − 1 discriminant directions are the span.
- ``residual_removal_k<k>`` — the top ``k`` right singular vectors of the
  stage-residualized inputs are projected out of the inputs, and stage-PLS is
  fitted to what is left: at production's CV rank for the unit (``_rank``,
  judged, so the two spans have the same dimension) and at its own CV rank
  (``_cv``, recorded; the factors are estimated once on all samples, before
  the cross-validation). The span is the row space of the composed map in the
  production input coordinates, so the share is measured against the whole
  program, the part removed with the factors included.

Recorded beside them, never judged: production forced to rank 2, the
predictive subspace of the production fit (K − 1 dimensions), and the span of
the sample's own centred stage means (K − 1 dimensions, no whitening).

No permutation is drawn and nothing is tested for size: this is the gate of
open item 4, not a validation.

Rule (version 1, fixed before any unit ran):

1. Reproduction. The median ``pls_cv`` capture over the units must print as
   the committed table's value (``%g``); otherwise ``reproduction_failed`` and
   nothing is read.
2. A judged arm *rises* when the median of its paired difference against
   ``pls_cv`` is at least 0.05 and a one-sided Wilcoxon signed-rank test of
   the differences rejects at 0.05 / (number of judged arms).
3. ``capture_rises`` when any judged arm rises, else ``no_rise`` (the item
   closes at its gate).

Usage::

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
        python scripts/noise_aware_stage_precheck.py --out-dir <dir> --workers 12
"""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import latent_space_comparison as lsc  # noqa: E402  (the weak design, its seeds and settings)

sys.path.pop(0)

RULE_VERSION = 1
REPO = Path(__file__).resolve().parents[1]
PARENT_DIR = REPO / "results" / "latent-space-comparison-2026-11-04"
DESIGN = "seaad_weak"
CELL = "anchor"
REFERENCE_ARM = "pls_cv"
FACTOR_COUNTS: tuple[int, ...] = (1, 2, 5, 10)
JUDGED_ARMS: tuple[str, ...] = ("lda_shrinkage", *(f"residual_removal_k{k}_rank" for k in FACTOR_COUNTS))
RECORDED_ARMS: tuple[str, ...] = (
    "pls_rank2",
    "pls_predictive",
    "sample_stage_means",
    *(f"residual_removal_k{k}_cv" for k in FACTOR_COUNTS),
)
MARGIN = 0.05
LEVEL = 0.05


def committed_reference() -> str:
    """The committed median ``pooled_stage`` capture of ``pls_cv`` at the weak anchor, as printed."""

    table = pd.read_csv(PARENT_DIR / "capture_table.csv", dtype=str)
    row = table[(table["design"] == DESIGN) & (table["cell"] == CELL) & (table["arm"] == REFERENCE_ARM)]
    if len(row) != 1:
        raise SystemExit(f"{PARENT_DIR / 'capture_table.csv'} holds {len(row)} rows for the weak anchor's pls_cv.")
    return str(row.iloc[0]["pooled_stage_median"])


def _orthonormal(columns: np.ndarray) -> np.ndarray:
    basis, _ = np.linalg.qr(np.asarray(columns, dtype=float))
    return basis


def _stage_residuals(inputs: np.ndarray, stages: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Stage-residualized rows and the stage means (one row per sorted stage)."""

    residuals = inputs.copy()
    means = []
    for level in sorted(pd.unique(stages).tolist()):
        mask = stages == level
        mean = inputs[mask].mean(axis=0)
        residuals[mask] -= mean
        means.append(mean)
    return residuals, np.vstack(means)


def evaluate_unit(replicate: int, settings: Mapping[str, Any]) -> dict[str, Any]:
    from sklearn.discriminant_analysis import LinearDiscriminantAnalysis

    from motco.simulations.diagnostics import LinearLatentMap, span_share
    from motco.simulations.evaluation import (
        _layers_metadata,
        fit_pls_latent_space,
        integrate_semisynthetic_dataset,
    )
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor

    unit = lsc.Unit(DESIGN, CELL, replicate)
    dataset = lsc.unit_dataset(unit, settings)
    n_stages = int(settings["designs"][DESIGN]["generator"]["n_stages"])
    params = lsc.arm_params(REFERENCE_ARM, settings, seed=0, n_stages=n_stages)
    pls = integrate_semisynthetic_dataset(dataset, params)
    model = pls.artifacts.model
    production = pls.linear_map
    rank = int(pls.metadata["selected_lv"])

    # The pooled population stage program in the production fit's input coordinates.
    preprocessor = fit_omics_preprocessor(dataset, lsc.LAYERS)
    population = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    groups = sorted(pd.unique(dataset.metadata["group"].astype(str)).tolist())
    stage_levels = sorted(pd.unique(dataset.metadata["stage"].astype(str)).tolist())
    ordered = np.vstack(
        [np.asarray(population.loc[(g, s)], dtype=float) for g in groups for s in stage_levels]
    )
    population_inputs = production.inputs(ordered)
    program = (population_inputs[:n_stages] + population_inputs[n_stages : 2 * n_stages]) / 2.0
    program = program - program.mean(axis=0)

    features = pls.artifacts.features
    inputs = production.inputs(features.to_numpy(dtype=float))
    stages = dataset.metadata["stage"].astype(str).to_numpy()
    y = dataset.metadata["stage"].reset_index(drop=True).astype(str)
    n_features = inputs.shape[1]

    captures: dict[str, float] = {}
    dimensions: dict[str, int] = {}

    def record(arm: str, basis: np.ndarray) -> None:
        captures[arm] = span_share(program, basis)
        dimensions[arm] = int(basis.shape[1])

    def fit_pls(matrix: np.ndarray, forced: int | None) -> Any:
        integration = {**settings["pls_cv_params"], "layers": list(lsc.LAYERS)}
        if forced is not None:
            integration["forced_components"] = int(forced)
        return fit_pls_latent_space(
            pd.DataFrame(matrix, columns=features.columns),
            y,
            integration,
            stage_col="stage",
            sample_ids=dataset.metadata["sample_id"].astype(str).tolist(),
            layer_feature_counts={layer: int(getattr(dataset, layer).shape[1]) for layer in lsc.LAYERS},
            layers_metadata=_layers_metadata(integration),
            original_scales=np.ones(n_features),
            methylation_units=preprocessor.methylation_units,
            min_components=int(settings["min_components"]),
        )

    record(REFERENCE_ARM, production.basis)
    record("pls_rank2", LinearLatentMap.from_pls(fit_pls(features.to_numpy(dtype=float), 2).artifacts.model).basis)
    record("pls_predictive", LinearLatentMap.from_pls_predictive(model, "predictive_orthonormal").basis)

    residuals, stage_means = _stage_residuals(inputs, stages)
    record("sample_stage_means", _orthonormal((stage_means - stage_means.mean(axis=0)).T)[:, : n_stages - 1])

    lda = LinearDiscriminantAnalysis(solver="eigen", shrinkage="auto").fit(inputs, stages)
    record("lda_shrinkage", _orthonormal(np.asarray(lda.scalings_, dtype=float)[:, : n_stages - 1]))

    _, singular_values, right = np.linalg.svd(residuals, full_matrices=False)
    energy = singular_values**2
    factors: dict[str, dict[str, float]] = {}
    ranks: dict[str, int] = {REFERENCE_ARM: rank}
    for k in FACTOR_COUNTS:
        axes = right[:k].T
        factors[str(k)] = {
            "residual_energy_share": float(energy[:k].sum() / energy.sum()),
            "program_share_removed": span_share(program, axes),
        }
        deflated = inputs - (inputs @ axes) @ axes.T
        for label, forced in (("rank", rank), ("cv", None)):
            fit = fit_pls(deflated, forced)
            fitted = fit.artifacts.model
            rotations = np.asarray(fitted.x_rotations_, dtype=float) / np.asarray(fitted._x_std, dtype=float)[:, None]
            composed = rotations - axes @ (axes.T @ rotations)
            arm = f"residual_removal_k{k}_{label}"
            record(arm, _orthonormal(composed))
            ranks[arm] = int(fit.metadata["selected_lv"])

    return {
        "replicate": replicate,
        "generator_seed": lsc.generator_seed(settings["base_seed"], DESIGN, replicate),
        "n_samples": int(inputs.shape[0]),
        "n_features": int(n_features),
        "cv_mean_auroc": pls.metadata.get("cv_mean_auroc"),
        "lda_shrinkage_intensity": None if np.ndim(lda.covariance_) == 0 else _lda_shrinkage(inputs, stages),
        "capture": captures,
        "dimension": dimensions,
        "rank": ranks,
        "factors": factors,
    }


def _lda_shrinkage(inputs: np.ndarray, stages: np.ndarray) -> float:
    """The mean Ledoit–Wolf intensity over the stages, as sklearn's ``shrinkage='auto'`` estimates it."""

    from sklearn.covariance import ledoit_wolf_shrinkage
    from sklearn.preprocessing import StandardScaler

    values = []
    for level in sorted(pd.unique(stages).tolist()):
        rows = StandardScaler().fit_transform(inputs[stages == level])
        values.append(float(ledoit_wolf_shrinkage(rows)))
    return float(np.mean(values))


def summarize(records: list[dict[str, Any]]) -> dict[str, Any]:
    from scipy.stats import wilcoxon

    reference = np.array([r["capture"][REFERENCE_ARM] for r in records])
    committed = committed_reference()
    reproduced = f"{float(np.median(reference)):g}" == committed
    arms: dict[str, Any] = {}
    for arm in (REFERENCE_ARM, *JUDGED_ARMS, *RECORDED_ARMS):
        values = np.array([r["capture"][arm] for r in records])
        difference = values - reference
        row: dict[str, Any] = {
            "role": "reference" if arm == REFERENCE_ARM else "judged" if arm in JUDGED_ARMS else "recorded",
            "capture_median": float(np.median(values)),
            "capture_q10": float(np.quantile(values, 0.1)),
            "capture_q90": float(np.quantile(values, 0.9)),
            "dimension_median": float(np.median([r["dimension"][arm] for r in records])),
            "paired_difference_median": float(np.median(difference)),
            "units_above_reference": int(np.sum(difference > 0)),
        }
        if arm in JUDGED_ARMS:
            p_value = float(wilcoxon(difference, alternative="greater").pvalue)
            row["wilcoxon_p_greater"] = p_value
            row["rises"] = bool(
                row["paired_difference_median"] >= MARGIN and p_value < LEVEL / len(JUDGED_ARMS)
            )
        arms[arm] = row
    if not reproduced:
        verdict = "reproduction_failed"
    elif any(arms[arm]["rises"] for arm in JUDGED_ARMS):
        verdict = "capture_rises"
    else:
        verdict = "no_rise"
    factor_summary = {
        str(k): {
            key: float(np.median([r["factors"][str(k)][key] for r in records]))
            for key in ("residual_energy_share", "program_share_removed")
        }
        for k in FACTOR_COUNTS
    }
    return {
        "rule_version": RULE_VERSION,
        "verdict": verdict,
        "units": len(records),
        "reproduction": {
            "committed": committed,
            "observed": f"{float(np.median(reference)):g}",
            "passed": reproduced,
        },
        "margin": MARGIN,
        "level": LEVEL / len(JUDGED_ARMS),
        "rank_median": float(np.median([r["rank"][REFERENCE_ARM] for r in records])),
        "cv_mean_auroc_median": float(np.median([r["cv_mean_auroc"] for r in records])),
        "lda_shrinkage_intensity_median": float(np.median([r["lda_shrinkage_intensity"] for r in records])),
        "residual_removal_cv_rank_median": {
            str(k): float(np.median([r["rank"][f"residual_removal_k{k}_cv"] for r in records]))
            for k in FACTOR_COUNTS
        },
        "factors_median": factor_summary,
        "arms": arms,
    }


def _work(args: tuple[int, dict[str, Any]]) -> dict[str, Any]:
    return evaluate_unit(*args)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--reps", type=int, default=None, help="Fewer units, for a smoke (no reproduction).")
    args = parser.parse_args()

    settings = lsc.load_settings(PARENT_DIR)
    replicates = int(settings["replicates"]) if args.reps is None else int(args.reps)
    jobs = [(replicate, settings) for replicate in range(replicates)]
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            records = list(pool.map(_work, jobs))
    else:
        records = [_work(job) for job in jobs]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "records.jsonl").open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
    summary = summarize(records)
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
