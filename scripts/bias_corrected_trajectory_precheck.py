"""Pre-check of bias-corrected trajectory estimates in the full feature space (roadmap, open item 3).

In the standardized concatenation (``concat``) nothing is projected away, so an
out-of-span group difference is all there, but the LS-mean vectors carry noise
in every one of the p dimensions and the statistics read it as geometry.
``delta`` and ``angle`` are functions of the Gram matrix of the LS-mean vectors
``M̂ = L·B̂``. With independent rows of one covariance Σ,

    E[M̂·M̂ᵀ] = M·Mᵀ + tr(Σ)·L·(XᵀX)⁻¹·Lᵀ,

and the full model's residuals estimate tr(Σ) without bias (RSS / (n − q)), so
the excess is subtracted in closed form: no basis, no group-aware fit, no
refit. When the strata of the rows (here the two groups) have their own
covariances, the excess is Σ_s tr(Σ_s)·W_s·W_sᵀ with ``W = L·X⁺``, and the
traces solve the linear system E[RSS_s] = Σ_t (Σ_{i∈s, j∈t} P_ij²)·tr(Σ_t) with
``P`` the residual-maker; one stratum gives the pooled correction back.

This probe regenerates the latent-space comparison's datasets at their
committed seeds (``results/latent-space-comparison-2026-11-04``; three designs,
fourteen cells, 100 replicates) and measures on each, in the ``concat``
coordinates the harness measures:

- ``uncorrected``: the harness's statistics (the Gram of the LS means as it is);
- ``corrected``: the Gram minus the excess under one trace (judged);
- ``corrected_group``: the Gram minus the excess under one trace per group
  (recorded);

each against the unit's population means through its own sample scaler (the
``population_latent`` checkpoint of ``concat``). From a Gram matrix the
statistics are the harness's: path length is the sum of the stage steps'
norms, ``angle`` the angle between the two net displacements, ``shape`` the
Procrustes distance of the centred unit-size configurations (which depends on
each group's own Gram alone). A corrected squared step below zero is counted
and read as zero; a corrected squared net displacement at or below zero leaves
``angle`` unavailable; a corrected cosine beyond ±1 is clipped and counted; a
corrected configuration Gram with a negative eigenvalue is projected onto the
positive semi-definite cone and counted.

A second block (recorded) reruns the ``n200`` anchor and in-span 45° rotation
with ``group_dispersion_scale = 2`` on the second group, where one trace is the
wrong correction and the per-group trace is the candidate.

No permutation is drawn and nothing is tested: the permutation null carries
the same excess, so this is about measurement, and it is the gate of open
item 3, not a validation.

Rule (version 1, fixed before any unit ran):

1. Reproduction. On each judged cell the median over the units of the
   population ``angle`` through ``concat`` must print (``%g``) as the committed
   ``capture_table.csv`` value (arm ``concat``, ``population_latent_angle_median``);
   otherwise ``reproduction_failed`` and nothing is read.
2. Judged cells: ``n200``, orientation e = 0.5 (a planted 45° rotation) at
   φ = 0 / 30 / 60 / 90. On a cell the ``corrected`` angle *measures* when
   (a) it is available in at least 95 % of the units;
   (b) the median of its error against the unit's population angle is within
       a tenth of the planted rotation (4.5°); and
   (c) its absolute error is smaller than the uncorrected angle's on the same
       units: the median paired difference is below zero and a one-sided
       Wilcoxon signed-rank test rejects at 0.05 / 4.
3. ``corrected_measures`` when all four cells measure, else ``no_measurement``
   (the item closes at its check).

Everything else (the other cells and designs, ``delta``, ``shape``, the
per-group trace, the dispersion block) is recorded beside the verdict.

Usage::

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
        python scripts/bias_corrected_trajectory_precheck.py --out-dir <dir> --workers 12

It writes ``summary.json`` (the rule's reading), ``cell_table.csv`` (one row
per block, design, cell and estimator) and ``records.jsonl`` (one line per
unit, about 9 MB, not committed: the 4,400 units take about three minutes on
twelve cores).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import latent_space_comparison as lsc  # noqa: E402  (the designs, cells, seeds and settings)

sys.path.pop(0)

RULE_VERSION = 1
REPO = Path(__file__).resolve().parents[1]
PARENT_DIR = REPO / "results" / "latent-space-comparison-2026-11-04"
ORIENTATION_ESTIMATOR = "net_displacement"
ESTIMATORS: tuple[str, ...] = ("uncorrected", "corrected", "corrected_group")
JUDGED_ESTIMATOR = "corrected"
JUDGED_DESIGN = "n200"
JUDGED_CELLS: tuple[str, ...] = (
    "orient_e0.5_phi0",
    "orient_e0.5_phi30",
    "orient_e0.5_phi60",
    "orient_e0.5_phi90",
)
AVAILABILITY_FLOOR = 0.95
BIAS_MARGIN_FRACTION = 0.10
LEVEL = 0.05
COMPARISON_BLOCK = "comparison"
DISPERSION_BLOCK = "dispersion"
DISPERSION_DESIGN = "n200"
DISPERSION_SCALE = 2.0
DISPERSION_CELLS: tuple[str, ...] = ("anchor", "orient_e0.5_phi0")
# The Gram route against the harness's statistics on the same means: angles in degrees (arccos near 1 turns
# rounding into about 1e-6°), shapes absolute (a zero shape is the root of a rounding error), sizes relative.
IDENTITY_TOLERANCE = {"delta": 1e-8, "angle": 1e-4, "shape": 1e-6}

TABLE_COLUMNS: tuple[str, ...] = (
    "block",
    "design",
    "cell",
    "estimator",
    "units",
    "net_signal_to_noise_median",
    "population_angle_median",
    "angle_available",
    "cosine_clipped",
    "angle_median",
    "angle_q10",
    "angle_q90",
    "angle_error_median",
    "angle_error_mean",
    "angle_error_q10",
    "angle_error_q90",
    "angle_abs_error_median",
    "angle_rmse",
    "population_delta_median",
    "delta_median",
    "delta_error_median",
    "signed_delta_error_mean",
    "signed_delta_error_sd",
    "path_length_ratio_median_first",
    "path_length_ratio_median_second",
    "negative_step_units",
    "population_shape_median",
    "shape_available",
    "shape_projected",
    "shape_median",
    "shape_error_median",
)


# ── The estimator ────────────────────────────────────────────────────────────


@dataclass(frozen=True)
class LsMeanGram:
    """The Gram matrix of the LS-mean vectors and its expected noise excess."""

    gram: np.ndarray
    noise: np.ndarray
    traces: tuple[float, ...]

    @property
    def corrected(self) -> np.ndarray:
        return self.gram - self.noise


def ls_mean_gram(
    Y: np.ndarray,
    model: np.ndarray,
    ls_means: np.ndarray,
    strata: Sequence[Any] | None = None,
) -> LsMeanGram:
    """``M̂·M̂ᵀ`` for ``M̂ = L·B̂`` and the unbiased estimate of its excess over ``M·Mᵀ``.

    ``strata`` (one label per row) gives every stratum its own covariance
    trace, in sorted label order; omitted, the rows share one. The model must
    have full column rank.
    """

    y = np.asarray(Y, dtype=float)
    x = np.asarray(model, dtype=float)
    rows = np.asarray(ls_means, dtype=float)
    n, q = x.shape
    if np.linalg.matrix_rank(x) < q:
        raise ValueError("The model matrix must have full column rank.")
    basis, _ = np.linalg.qr(x)
    residuals = y - basis @ (basis.T @ y)
    row_ss = np.einsum("ij,ij->i", residuals, residuals)
    weights = rows @ np.linalg.pinv(x)  # cells × n: the LS means are weights @ Y
    means = weights @ y
    if strata is None:
        members = [np.arange(n)]
    else:
        labels = np.asarray([str(label) for label in strata])
        if labels.shape[0] != n:
            raise ValueError(f"strata has {labels.shape[0]} labels for {n} rows.")
        members = [np.flatnonzero(labels == level) for level in sorted(set(labels.tolist()))]
    squared = (np.eye(n) - basis @ basis.T) ** 2
    system = np.array([[squared[np.ix_(a, b)].sum() for b in members] for a in members])
    traces = np.linalg.solve(system, np.array([row_ss[a].sum() for a in members]))
    noise = np.zeros((rows.shape[0], rows.shape[0]))
    for trace, a in zip(traces, members):
        noise += float(trace) * (weights[:, a] @ weights[:, a].T)
    return LsMeanGram(gram=means @ means.T, noise=noise, traces=tuple(float(t) for t in traces))


def _squared_distance(gram: np.ndarray, a: int, b: int) -> float:
    return float(gram[a, a] + gram[b, b] - 2.0 * gram[a, b])


def _shape_from_gram(gram: np.ndarray, contrast: Sequence[Sequence[int]]) -> tuple[float | None, bool]:
    """Procrustes distance of the two centred unit-size configurations, from their own Gram matrices."""

    projected = False
    parts = []
    for rows in contrast:
        k = len(rows)
        centering = np.eye(k) - 1.0 / k
        block = centering @ gram[np.ix_(rows, rows)] @ centering
        values, vectors = np.linalg.eigh((block + block.T) / 2.0)
        if values.min() < -1e-9 * max(float(np.abs(values).max()), 1e-300):
            projected = True
        values = np.clip(values, 0.0, None)
        total = float(values.sum())
        if total <= 0.0:
            return None, projected
        # A factor F with F·Fᵀ the unit-trace configuration Gram: the configuration up to an isometry.
        parts.append(vectors * np.sqrt(values / total))
    factor_a, factor_b = parts
    # The alignment's gain is the nuclear norm of the stage-paired cross product, whose singular values are
    # those of F_bᵀ·F_a (taken directly: a root of the eigenvalues would turn a zero's rounding into 1e-9).
    overlap = float(np.linalg.svd(factor_b.T @ factor_a, compute_uv=False).sum())
    return math.sqrt(max(0.0, 2.0 - 2.0 * overlap)), projected


def gram_statistics(gram: np.ndarray, contrast: Sequence[Sequence[int]]) -> dict[str, Any]:
    """Path lengths, ``delta``, the net-displacement ``angle`` and ``shape`` of two groups from a Gram matrix.

    ``contrast`` lists each group's rows in stage order. The statistics use
    only differences between rows, so the matrix is double-centred first.
    """

    if len(contrast) != 2:
        raise ValueError("gram_statistics compares exactly two groups.")
    size = gram.shape[0]
    centering = np.eye(size) - 1.0 / size
    g = centering @ np.asarray(gram, dtype=float) @ centering
    lengths: list[float] = []
    negative_steps = 0
    for rows in contrast:
        total = 0.0
        for a, b in zip(rows[:-1], rows[1:]):
            squared = _squared_distance(g, a, b)
            if squared < 0.0:
                negative_steps += 1
                squared = 0.0
            total += math.sqrt(squared)
        lengths.append(total)
    first, second = contrast
    squared_net = [_squared_distance(g, rows[0], rows[-1]) for rows in contrast]
    cross = float(
        g[first[-1], second[-1]] - g[first[-1], second[0]] - g[first[0], second[-1]] + g[first[0], second[0]]
    )
    angle: float | None = None
    cosine: float | None = None
    clipped = False
    if min(squared_net) > 0.0:
        cosine = cross / math.sqrt(squared_net[0] * squared_net[1])
        clipped = abs(cosine) > 1.0
        angle = math.degrees(math.acos(min(1.0, max(-1.0, cosine))))
    shape, projected = _shape_from_gram(g, contrast)
    return {
        "path_lengths": lengths,
        "delta": abs(lengths[0] - lengths[1]),
        "signed_delta": lengths[0] - lengths[1],
        "negative_steps": negative_steps,
        "squared_net": squared_net,
        "angle": angle,
        "cosine": cosine,
        "cosine_clipped": clipped,
        "shape": shape,
        "shape_projected": projected,
    }


# ── Units ────────────────────────────────────────────────────────────────────


def enumerate_jobs(settings: Mapping[str, Any], replicates: int) -> list[tuple[str, str, str, int]]:
    """``(block, design, cell, replicate)`` for the comparison's units and the dispersion block."""

    jobs = [
        (COMPARISON_BLOCK, design, cell[0], replicate)
        for design in settings["designs"]
        for cell in settings["cells"]
        for replicate in range(replicates)
    ]
    jobs += [
        (DISPERSION_BLOCK, DISPERSION_DESIGN, cell, replicate)
        for cell in DISPERSION_CELLS
        for replicate in range(replicates)
    ]
    return jobs


def unit_dataset(block: str, unit: lsc.Unit, settings: Mapping[str, Any], reference: Any = None) -> Any:
    """The comparison's dataset for the unit; in the dispersion block, with the second group's noise stretched."""

    if block == COMPARISON_BLOCK:
        return lsc.unit_dataset(unit, settings, reference)
    from motco.simulations.reference import load_reference
    from motco.simulations.semisynthetic import generate_semisynthetic_trajectory

    cell = lsc.cell_spec(settings, unit.cell)
    params = lsc._generator_params(
        settings["designs"][unit.design]["generator"],
        seed=lsc.generator_seed(settings["base_seed"], unit.design, unit.replicate),
        trajectory_mode=cell["mode"],
        group_effect_size=float(cell["effect"]),
        span_alignment=cell["phi"],
        span_support=cell["support"],
        group_dispersion_scale=DISPERSION_SCALE,
    )
    return generate_semisynthetic_trajectory(params, reference=reference if reference is not None else load_reference())


def _identity(name: str, got: Mapping[str, Any], expected: Mapping[str, float]) -> dict[str, float]:
    """Absolute (``angle``, ``shape``) and relative (``delta``) gaps of the Gram route; raises beyond tolerance."""

    gaps = {}
    for statistic, tolerance in IDENTITY_TOLERANCE.items():
        gap = abs(float(got[statistic]) - float(expected[statistic]))
        if statistic == "delta":
            gap /= max(abs(float(expected[statistic])), 1.0)
        if not gap <= tolerance:
            raise AssertionError(
                f"{name}: the Gram route reads {statistic} = {got[statistic]!r} "
                f"against the harness's {expected[statistic]!r}."
            )
        gaps[statistic] = gap
    return gaps


def evaluate_unit(
    block: str, design_name: str, cell: str, replicate: int, settings: Mapping[str, Any], reference: Any = None
) -> dict[str, Any]:
    from motco.simulations.diagnostics import geometry_from_means
    from motco.simulations.evaluation import build_simulation_trajectory_design
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor
    from motco.stats.trajectory import estimate_difference

    unit = lsc.Unit(design_name, cell, replicate)
    dataset = unit_dataset(block, unit, settings, reference)
    metadata = dataset.metadata
    preprocessor = fit_omics_preprocessor(dataset, lsc.LAYERS)
    features = concatenate_blocks(preprocessor.transform_dataset(dataset))
    if features.index.astype(str).tolist() != metadata["sample_id"].astype(str).tolist():
        raise AssertionError("The concatenated features are not in the metadata's sample order.")
    Y = features.to_numpy(dtype=float)
    design = build_simulation_trajectory_design(metadata)
    contrast = design.contrast

    # The harness's uncorrected statistics and its population checkpoint through concat.
    deltas, angles, shapes = estimate_difference(
        Y, design.model_full, design.ls_means, contrast, orientation_estimator=ORIENTATION_ESTIMATOR
    )
    harness = {"delta": float(deltas[0, 1]), "angle": float(angles[0, 1]), "shape": float(shapes[0, 1])}
    population_joint = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    ordered = np.vstack(
        [
            np.asarray(population_joint.loc[(group, stage)], dtype=float)
            for group in design.group_levels
            for stage in design.stage_levels
        ]
    )
    checkpoint = geometry_from_means(
        ordered, design.group_levels, design.stage_levels, orientation_estimator=ORIENTATION_ESTIMATOR
    )
    population_harness = {"delta": checkpoint.delta, "angle": checkpoint.angle, "shape": checkpoint.shape}

    population = gram_statistics(ordered @ ordered.T, contrast)
    pooled = ls_mean_gram(Y, design.model_full, design.ls_means)
    by_group = ls_mean_gram(Y, design.model_full, design.ls_means, strata=metadata["group"].astype(str).to_numpy())
    estimates = {
        "uncorrected": gram_statistics(pooled.gram, contrast),
        "corrected": gram_statistics(pooled.corrected, contrast),
        "corrected_group": gram_statistics(by_group.corrected, contrast),
    }
    identity = {
        "uncorrected": _identity(f"{unit.key} uncorrected", estimates["uncorrected"], harness),
        "population": _identity(f"{unit.key} population", population, population_harness),
    }
    noise_net = [_squared_distance(pooled.noise, rows[0], rows[-1]) for rows in contrast]
    cell_sizes = [
        [int(((metadata["group"].astype(str) == group) & (metadata["stage"].astype(str) == stage)).sum())
         for stage in design.stage_levels]
        for group in design.group_levels
    ]
    return {
        "block": block,
        "design": design_name,
        "cell": cell,
        "replicate": replicate,
        "generator_seed": lsc.generator_seed(settings["base_seed"], design_name, replicate),
        "n_samples": int(Y.shape[0]),
        "n_features": int(Y.shape[1]),
        "cell_sizes": cell_sizes,
        "population": population,
        "population_harness": population_harness,
        "traces": {"pooled": pooled.traces[0], "group": list(by_group.traces), "noise_net": noise_net},
        "estimates": estimates,
        "identity": identity,
    }


# ── Reading ──────────────────────────────────────────────────────────────────


def committed_population_angle(design: str, cell: str) -> str:
    """The committed median population ``angle`` through ``concat`` on a cell, as printed."""

    with (PARENT_DIR / "capture_table.csv").open(encoding="utf-8", newline="") as handle:
        rows = [
            row
            for row in csv.DictReader(handle)
            if row["design"] == design and row["cell"] == cell and row["arm"] == "concat"
        ]
    if len(rows) != 1:
        raise SystemExit(f"{PARENT_DIR / 'capture_table.csv'} holds {len(rows)} concat rows for {design}/{cell}.")
    return str(rows[0]["population_latent_angle_median"])


def _floats(values: Sequence[Any]) -> np.ndarray:
    return np.array([np.nan if value is None else float(value) for value in values], dtype=float)


def _stat(values: np.ndarray, kind: str) -> float | None:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return None
    if kind == "median":
        return float(np.median(finite))
    if kind == "mean":
        return float(np.mean(finite))
    if kind == "sd":
        return float(np.std(finite, ddof=1)) if finite.size > 1 else None
    if kind == "rmse":
        return float(np.sqrt(np.mean(finite**2)))
    return float(np.quantile(finite, float(kind)))


def cell_table(records: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """One row per (block, design, cell, estimator), in the records' order of first appearance."""

    cells: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for record in records:
        cells.setdefault((record["block"], record["design"], record["cell"]), []).append(record)
    rows = []
    for (block, design, cell), units in cells.items():
        population = [unit["population"] for unit in units]
        population_angle = _floats([p["angle"] for p in population])
        population_delta = _floats([p["delta"] for p in population])
        population_signed = _floats([p["signed_delta"] for p in population])
        population_shape = _floats([p["shape"] for p in population])
        population_lengths = np.array([p["path_lengths"] for p in population], dtype=float)
        signal_to_noise = np.array(
            [
                min(s / n for s, n in zip(unit["population"]["squared_net"], unit["traces"]["noise_net"]))
                for unit in units
            ]
        )
        for estimator in ESTIMATORS:
            estimates = [unit["estimates"][estimator] for unit in units]
            angle = _floats([e["angle"] for e in estimates])
            angle_error = angle - population_angle
            shape = _floats([e["shape"] for e in estimates])
            lengths = np.array([e["path_lengths"] for e in estimates], dtype=float)
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(population_lengths > 0, lengths / population_lengths, np.nan)
            signed_error = _floats([e["signed_delta"] for e in estimates]) - population_signed
            rows.append(
                {
                    "block": block,
                    "design": design,
                    "cell": cell,
                    "estimator": estimator,
                    "units": len(units),
                    "net_signal_to_noise_median": _stat(signal_to_noise, "median"),
                    "population_angle_median": _stat(population_angle, "median"),
                    "angle_available": int(np.isfinite(angle).sum()),
                    "cosine_clipped": int(sum(bool(e["cosine_clipped"]) for e in estimates)),
                    "angle_median": _stat(angle, "median"),
                    "angle_q10": _stat(angle, "0.1"),
                    "angle_q90": _stat(angle, "0.9"),
                    "angle_error_median": _stat(angle_error, "median"),
                    "angle_error_mean": _stat(angle_error, "mean"),
                    "angle_error_q10": _stat(angle_error, "0.1"),
                    "angle_error_q90": _stat(angle_error, "0.9"),
                    "angle_abs_error_median": _stat(np.abs(angle_error), "median"),
                    "angle_rmse": _stat(angle_error, "rmse"),
                    "population_delta_median": _stat(population_delta, "median"),
                    "delta_median": _stat(_floats([e["delta"] for e in estimates]), "median"),
                    "delta_error_median": _stat(_floats([e["delta"] for e in estimates]) - population_delta, "median"),
                    "signed_delta_error_mean": _stat(signed_error, "mean"),
                    "signed_delta_error_sd": _stat(signed_error, "sd"),
                    "path_length_ratio_median_first": _stat(ratio[:, 0], "median"),
                    "path_length_ratio_median_second": _stat(ratio[:, 1], "median"),
                    "negative_step_units": int(sum(e["negative_steps"] > 0 for e in estimates)),
                    "population_shape_median": _stat(population_shape, "median"),
                    "shape_available": int(np.isfinite(shape).sum()),
                    "shape_projected": int(sum(bool(e["shape_projected"]) for e in estimates)),
                    "shape_median": _stat(shape, "median"),
                    "shape_error_median": _stat(shape - population_shape, "median"),
                }
            )
    return rows


def judge_cell(units: Sequence[Mapping[str, Any]], *, planted: float, committed: str | None) -> dict[str, Any]:
    """Rule steps 1 and 2 on one judged cell's units."""

    from scipy.stats import wilcoxon

    observed = f"{float(np.median([unit['population_harness']['angle'] for unit in units])):g}"
    population = _floats([unit["population"]["angle"] for unit in units])
    corrected = _floats([unit["estimates"][JUDGED_ESTIMATOR]["angle"] for unit in units]) - population
    uncorrected = _floats([unit["estimates"]["uncorrected"]["angle"] for unit in units]) - population
    available = np.isfinite(corrected)
    paired = np.abs(corrected[available]) - np.abs(uncorrected[available])
    margin = BIAS_MARGIN_FRACTION * planted
    level = LEVEL / len(JUDGED_CELLS)
    p_value = float(wilcoxon(paired, alternative="less").pvalue) if np.any(paired != 0) else 1.0
    result: dict[str, Any] = {
        "units": len(units),
        "committed_population_angle": committed,
        "observed_population_angle": observed,
        "reproduced": None if committed is None else observed == committed,
        "available": int(available.sum()),
        "margin_degrees": margin,
        "corrected_error_median": _stat(corrected, "median"),
        "uncorrected_error_median": _stat(uncorrected, "median"),
        "paired_abs_error_difference_median": float(np.median(paired)) if paired.size else None,
        "wilcoxon_p_less": p_value,
    }
    result["passes_availability"] = bool(available.sum() >= AVAILABILITY_FLOOR * len(units))
    result["passes_bias"] = bool(paired.size and abs(float(np.median(corrected[available]))) <= margin)
    result["passes_gain"] = bool(paired.size and float(np.median(paired)) < 0.0 and p_value < level)
    result["measures"] = bool(result["passes_availability"] and result["passes_bias"] and result["passes_gain"])
    return result


def summarize(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any], *, smoke: bool) -> dict[str, Any]:
    judged = {}
    for cell in JUDGED_CELLS:
        units = [
            r for r in records
            if r["block"] == COMPARISON_BLOCK and r["design"] == JUDGED_DESIGN and r["cell"] == cell
        ]
        planted = 90.0 * float(lsc.cell_spec(settings, cell)["effect"])
        committed = None if smoke else committed_population_angle(JUDGED_DESIGN, cell)
        judged[cell] = judge_cell(units, planted=planted, committed=committed)
    if smoke:
        verdict = "smoke"
    elif not all(cell["reproduced"] for cell in judged.values()):
        verdict = "reproduction_failed"
    elif all(cell["measures"] for cell in judged.values()):
        verdict = "corrected_measures"
    else:
        verdict = "no_measurement"
    identity = {
        route: {
            statistic: float(max(record["identity"][route][statistic] for record in records))
            for statistic in IDENTITY_TOLERANCE
        }
        for route in ("uncorrected", "population")
    }
    return {
        "rule_version": RULE_VERSION,
        "verdict": verdict,
        "units": len(records),
        "judged_estimator": JUDGED_ESTIMATOR,
        "judged_design": JUDGED_DESIGN,
        "availability_floor": AVAILABILITY_FLOOR,
        "bias_margin_fraction": BIAS_MARGIN_FRACTION,
        "level": LEVEL / len(JUDGED_CELLS),
        "dispersion_scale": DISPERSION_SCALE,
        "parent_settings_hash": lsc.settings_hash(settings),
        "identity_max_gap": identity,
        "judged": judged,
    }


# ── Entry point ──────────────────────────────────────────────────────────────

_REFERENCE: Any = None


def _work(args: tuple[str, str, str, int, dict[str, Any]]) -> dict[str, Any]:
    global _REFERENCE
    if _REFERENCE is None:
        from motco.simulations.reference import load_reference

        _REFERENCE = load_reference()
    block, design, cell, replicate, settings = args
    return evaluate_unit(block, design, cell, replicate, settings, _REFERENCE)


def _csv_value(value: Any) -> Any:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:g}"
    return value


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--reps", type=int, default=None, help="Fewer units, for a smoke (no reproduction, no label).")
    args = parser.parse_args()

    settings = lsc.load_settings(PARENT_DIR)
    replicates = int(settings["replicates"]) if args.reps is None else int(args.reps)
    jobs = [(*job, settings) for job in enumerate_jobs(settings, replicates)]
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            records = list(pool.map(_work, jobs, chunksize=8))
    else:
        records = [_work(job) for job in jobs]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "records.jsonl").open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
    with (args.out_dir / "cell_table.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(TABLE_COLUMNS), lineterminator="\n")
        writer.writeheader()
        for row in cell_table(records):
            writer.writerow({column: _csv_value(row[column]) for column in TABLE_COLUMNS})
    summary = summarize(records, settings, smoke=args.reps is not None)
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
