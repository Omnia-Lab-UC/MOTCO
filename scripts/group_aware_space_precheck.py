"""Pre-check of a group-aware stage space (roadmap, open item 5): how ill-conditioned is the merged basis?

Open item 5 would measure in a group-stratified stage space: stage-PLS fitted
within each group and the two fits merged into one basis, so a group-specific
stage direction (the φ = 90 rotation every pooled space is blind to) is in the
span. The harness has the construction as the diagnostic ``pls_within_group``
(K − 1 components per group, stacked rotations orthonormalized by pivoted QR
with a relative rank tolerance, pooled-centred projection). On a null dataset
both groups have one stage program, so the two per-group spans are two
estimates of the same K − 1 dimensions and the merged basis's other K − 1
dimensions hold what the estimates disagree on.

This probe regenerates the latent-space comparison's datasets at their
committed seeds (``results/latent-space-comparison-2026-11-04``; three designs,
fourteen cells, 100 replicates) and measures on each, in the pooled-standardized
concatenation the diagnostic is fitted in:

- the principal angles between the two per-group stage-PLS spans (K − 1 of
  them, in degrees), and the condition number κ of the two spans' stacked
  orthonormal bases, which is cot(θ₁ / 2) for the smallest angle θ₁;
- what the harness's rank tolerance acts on: the smallest pivoted-QR diagonal
  of the stacked rotations relative to the largest, and the rank it keeps;
- beside them (recorded): the principal angles between each group's fitted
  span and its own population stage span, and between the two population
  spans (zero on a null dataset, the planted truth on a rotation cell); the
  share of each group's population stage program inside its own fitted span
  and inside the merged span; the ``pooled_stage`` and ``group_difference``
  span capture of the merged basis and of ``pca_fixed`` (PCA at 2·(K − 1)
  components, the merged basis's dimension, the comparison's label-free arm);
  and the ``angle`` the merged basis reads, on the sample's LS means and on
  the population means, against the unit's population angle in the full space.
- added after the first reading, which the rule's labels had already taken
  and which this did not change (recorded): the harness's ``angle`` on the
  same unit in the full space (``concat``, uncorrected), and the share of
  each group's centred sample stage means inside the merged span.

The per-group fits are the harness's (``fit_plsda_model`` at ``scale=False`` on
each group's rows) and the merged basis is ``within_group_pls_basis``'s; each
unit checks that the basis holds both groups' rotations and that the harness's
``pls_within_group`` scores are the pooled-centred projection on it.

No permutation is drawn and nothing is tested: the basis is fitted once on the
real labels, which is the construction the orientation probe found invalid
without a refit per draw. This reads the geometry of that basis, not its size
or power.

Rule (version 1, fixed before any unit ran). The roadmap names no gate for open
item 5, so these labels are this pre-check's own and decide nothing about the
item:

1. Reproduction. At every design the median over the units of ``pca_fixed``'s
   ``pooled_stage`` capture at ``anchor`` and of its ``group_difference``
   capture at ``orient_e0.5_phi90`` must print (``%g``) as the committed
   ``capture_table.csv`` values; otherwise ``reproduction_failed`` and nothing
   is read.
2. Conditioning, per design, on the ``anchor`` cell's units (the null
   datasets): by the median κ against the collinearity bounds of Belsley, Kuh
   and Welsch, ``ill_conditioned`` at 30 or more (θ₁ at most 3.8°),
   ``moderately_conditioned`` from 10 (θ₁ at most 11.4°), else
   ``well_conditioned``.
3. Separation, per design, on ``orient_e0.5_phi90`` (a planted 45° rotation
   toward a direction outside the stage span): the planted direction
   *separates* when the largest principal angle of at least 0.80 of the cell's
   units exceeds the 0.95 quantile of the anchor units' largest principal
   angle; ``separates`` or ``does_not_separate``.
4. The verdict is ``n200``'s conditioning label and the grade its separation
   label. The other designs' labels, the other rotation cells' separation
   and every other quantity are recorded beside them.

Usage::

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
        python scripts/group_aware_space_precheck.py --out-dir <dir> --workers 12

It writes ``summary.json`` (the rule's reading), ``cell_table.csv`` (one row
per design and cell) and ``records.jsonl`` (one line per unit, not committed).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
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
JUDGED_DESIGN = "n200"
ANCHOR_CELL = "anchor"
SEPARATION_CELL = "orient_e0.5_phi90"
COMPARATOR_ARM = "pca_fixed"
PRODUCTION_ARM = "pls_cv"
# (cell, committed column) pairs the comparator must reproduce at every design.
REPRODUCTION: tuple[tuple[str, str], ...] = (
    (ANCHOR_CELL, "pooled_stage_median"),
    (SEPARATION_CELL, "group_difference_median"),
)
CONDITION_BOUNDS: tuple[float, float] = (10.0, 30.0)
SEPARATION_QUANTILE = 0.95
SEPARATION_FLOOR = 0.80
POPULATION_RANK_TOLERANCE = 1e-10
# The merged basis must hold each group's rotations, and the harness's scores must be the projection on it.
IDENTITY_TOLERANCE = {"span": 1e-8, "scores": 1e-9}
RANDOM_REFERENCE_DRAWS = 2000
RANDOM_REFERENCE_SEED = 5

TABLE_COLUMNS: tuple[str, ...] = (
    "design",
    "cell",
    "units",
    "full_rank_units",
    "qr_relative_diagonal_min",
    "theta_min_median",
    "theta_min_q10",
    "theta_min_q90",
    "theta_max_median",
    "theta_max_q10",
    "theta_max_q90",
    "condition_median",
    "condition_q90",
    "condition_max",
    "population_theta_max_median",
    "own_theta_max_median_first",
    "own_theta_max_median_second",
    "own_program_capture_median_first",
    "own_program_capture_median_second",
    "merged_program_capture_median_first",
    "merged_program_capture_median_second",
    "merged_pooled_stage_median",
    "merged_group_difference_median",
    "pca_fixed_pooled_stage_median",
    "pca_fixed_group_difference_median",
    "committed_pls_cv_pooled_stage_median",
    "committed_pls_cv_group_difference_median",
    "anchor_theta_max_quantile",
    "exceeds_anchor_quantile",
    "theta_max_auc",
    "theta_max_paired_difference_median",
    "population_angle_median",
    "population_merged_angle_median",
    "observed_merged_angle_median",
    "observed_merged_angle_q10",
    "observed_merged_angle_q90",
    "observed_merged_angle_error_median",
    "observed_merged_angle_rmse",
    "observed_concat_angle_median",
    "merged_concat_angle_gap_abs_median",
    "merged_concat_angle_gap_abs_max",
    "sample_program_in_merged_median",
    "sample_program_in_merged_min",
)


# ── Geometry of two spans ────────────────────────────────────────────────────


def orthonormal(columns: np.ndarray) -> np.ndarray:
    """An orthonormal basis of the columns' span (reduced QR; the columns must be independent)."""

    basis, _ = np.linalg.qr(np.asarray(columns, dtype=float))
    return basis


def row_space_basis(rows: np.ndarray, *, tolerance: float = POPULATION_RANK_TOLERANCE) -> np.ndarray:
    """An orthonormal basis (columns) of the span of the rows about their mean."""

    centred = np.asarray(rows, dtype=float)
    centred = centred - centred.mean(axis=0)
    _, singular_values, right = np.linalg.svd(centred, full_matrices=False)
    if singular_values.size == 0 or singular_values[0] <= 0.0:
        return np.zeros((centred.shape[1], 0))
    return right[singular_values > tolerance * singular_values[0]].T.copy()


def principal_angles(first: np.ndarray, second: np.ndarray) -> list[float]:
    """The principal angles between two column spans, in degrees, ascending."""

    from scipy.linalg import subspace_angles

    if first.shape[1] == 0 or second.shape[1] == 0:
        return []
    return sorted(float(angle) for angle in np.degrees(subspace_angles(first, second)))


def stacked_condition(bases: Sequence[np.ndarray]) -> float:
    """The condition number of the spans' orthonormal bases stacked column-wise.

    For two spans of one dimension it is cot(θ₁ / 2), with θ₁ their smallest
    principal angle; ``inf`` when the spans share a direction.
    """

    singular_values = np.linalg.svd(np.hstack([orthonormal(basis) for basis in bases]), compute_uv=False)
    smallest = float(singular_values[-1])
    return math.inf if smallest <= 0.0 else float(singular_values[0]) / smallest


def qr_relative_diagonal(rotations: Sequence[np.ndarray]) -> float:
    """The smallest pivoted-QR diagonal of the stacked rotations over the largest: what the rank tolerance reads."""

    from scipy.linalg import qr

    _, upper, _ = qr(np.hstack(list(rotations)), mode="economic", pivoting=True)
    diagonal = np.abs(np.diag(upper))
    return float(diagonal.min() / diagonal[0])


# ── Units ────────────────────────────────────────────────────────────────────


def enumerate_jobs(settings: Mapping[str, Any], replicates: int) -> list[tuple[str, str, int]]:
    """``(design, cell, replicate)`` for the comparison's units."""

    return [
        (design, cell[0], replicate)
        for design in settings["designs"]
        for cell in settings["cells"]
        for replicate in range(replicates)
    ]


def _finite(value: Any) -> float | None:
    return float(value) if value is not None and math.isfinite(float(value)) else None


def evaluate_unit(
    design_name: str, cell: str, replicate: int, settings: Mapping[str, Any], reference: Any = None
) -> dict[str, Any]:
    from motco.simulations.diagnostics import LinearLatentMap, geometry_from_means, measure_span_capture, span_share
    from motco.simulations.evaluation import (
        SimulationEvaluationParams,
        build_simulation_trajectory_design,
        integrate_semisynthetic_dataset,
        within_group_pls_basis,
    )
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor
    from motco.stats.pls import fit_plsda_model
    from motco.stats.trajectory import estimate_difference

    unit = lsc.Unit(design_name, cell, replicate)
    dataset = lsc.unit_dataset(unit, settings, reference)
    metadata = dataset.metadata
    preprocessor = fit_omics_preprocessor(dataset, lsc.LAYERS)
    observed_blocks = preprocessor.transform_dataset(dataset)
    features = concatenate_blocks(observed_blocks)
    if features.index.astype(str).tolist() != metadata["sample_id"].astype(str).tolist():
        raise AssertionError("The concatenated features are not in the metadata's sample order.")
    values = features.to_numpy(dtype=float)
    n_features = int(values.shape[1])
    design = build_simulation_trajectory_design(metadata)
    groups = metadata["group"].astype(str).to_numpy()
    stages = metadata["stage"].astype(str).to_numpy()
    n_stages = len(design.stage_levels)
    components = n_stages - 1

    # The harness's per-group fits and its merged basis.
    rotations = [
        np.asarray(
            fit_plsda_model(values[groups == group], stages[groups == group], n_components=components, scale=False)
            .x_rotations_,
            dtype=float,
        )
        for group in design.group_levels
    ]
    spans = [orthonormal(rotation) for rotation in rotations]
    merged = within_group_pls_basis(values, groups, stages, components_per_group=components)
    center = values.mean(axis=0)
    within = integrate_semisynthetic_dataset(
        dataset,
        SimulationEvaluationParams(
            integration_method="pls_within_group",
            integration_params={"layers": list(lsc.LAYERS)},
            orientation_estimator=settings["orientation_estimator"],
            min_components=int(settings["min_components"]),
        ),
        preprocessor=preprocessor,
        observed_blocks=observed_blocks,
    )
    scores = within.matrix.to_numpy(dtype=float)
    identity = {
        "span": max(
            float(np.linalg.norm(rotation - merged @ (merged.T @ rotation)) / np.linalg.norm(rotation))
            for rotation in rotations
        ),
        "scores": float(np.abs(scores - (values - center) @ merged).max() / max(float(np.abs(scores).max()), 1.0))
        if scores.shape[1] == merged.shape[1]
        else math.inf,
    }
    for name, tolerance in IDENTITY_TOLERANCE.items():
        if not identity[name] <= tolerance:
            raise AssertionError(f"{unit.key}: the merged basis fails its {name} identity ({identity[name]!r}).")
    merged_map = LinearLatentMap(
        method="pls_within_group",
        center=center,
        scale=np.ones(n_features),
        basis=merged,
        transform=lambda rows: (np.asarray(rows, dtype=float) - center) @ merged,
    )
    comparator = integrate_semisynthetic_dataset(
        dataset,
        lsc.arm_params(COMPARATOR_ARM, settings, seed=0, n_stages=n_stages),
        preprocessor=preprocessor,
        observed_blocks=observed_blocks,
    ).linear_map

    # The population means in the same coordinates, group-major and stage-minor.
    population_joint = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    ordered = np.vstack(
        [
            np.asarray(population_joint.loc[(group, stage)], dtype=float)
            for group in design.group_levels
            for stage in design.stage_levels
        ]
    )
    programs = [ordered[index * n_stages : (index + 1) * n_stages] for index in range(len(design.group_levels))]
    programs = [program - program.mean(axis=0) for program in programs]
    population_spans = [row_space_basis(program) for program in programs]

    captures = {}
    for name, latent_map in (("merged", merged_map), (COMPARATOR_ARM, comparator)):
        capture = measure_span_capture(latent_map, ordered, n_groups=len(design.group_levels))
        captures[name] = {
            "group_difference": capture.group_difference,
            "pooled_stage": capture.pooled_stage,
            "rank": capture.rank,
        }

    def angle_of(means: np.ndarray) -> float | None:
        geometry = geometry_from_means(
            means, design.group_levels, design.stage_levels, orientation_estimator=ORIENTATION_ESTIMATOR
        )
        return _finite(geometry.angle)

    _, angles, _ = estimate_difference(
        scores, design.model_full, design.ls_means, design.contrast, orientation_estimator=ORIENTATION_ESTIMATOR
    )
    _, full_space_angles, _ = estimate_difference(
        values, design.model_full, design.ls_means, design.contrast, orientation_estimator=ORIENTATION_ESTIMATOR
    )
    sample_programs = [
        np.vstack([values[(groups == group) & (stages == stage)].mean(axis=0) for stage in design.stage_levels])
        for group in design.group_levels
    ]
    cell_sizes = [
        [int(((groups == group) & (stages == stage)).sum()) for stage in design.stage_levels]
        for group in design.group_levels
    ]
    return {
        "design": design_name,
        "cell": cell,
        "replicate": replicate,
        "generator_seed": lsc.generator_seed(settings["base_seed"], design_name, replicate),
        "n_samples": int(values.shape[0]),
        "n_features": n_features,
        "cell_sizes": cell_sizes,
        "components_per_group": components,
        "basis_rank": int(merged.shape[1]),
        "harness_basis_rank": int(within.metadata["basis_rank"]),
        "qr_relative_diagonal_min": qr_relative_diagonal(rotations),
        "principal_angles": principal_angles(spans[0], spans[1]),
        "condition_number": stacked_condition(spans),
        "population_principal_angles": principal_angles(population_spans[0], population_spans[1]),
        "own_principal_angles": [principal_angles(span, truth) for span, truth in zip(spans, population_spans)],
        "own_program_capture": [span_share(program, span) for program, span in zip(programs, spans)],
        "merged_program_capture": [span_share(program, merged) for program in programs],
        "sample_program_in_merged": [
            span_share(program - program.mean(axis=0), merged) for program in sample_programs
        ],
        "capture": captures,
        "angle": {
            "population": angle_of(ordered),
            "population_merged": angle_of(merged_map.transform(ordered)),
            "observed_merged": _finite(angles[0, 1]),
            "observed_concat": _finite(full_space_angles[0, 1]),
        },
        "identity": identity,
    }


# ── Reading ──────────────────────────────────────────────────────────────────


def committed_capture(design: str, cell: str, arm: str, column: str) -> str:
    """A committed ``capture_table.csv`` value of the latent-space comparison, as printed."""

    with (PARENT_DIR / "capture_table.csv").open(encoding="utf-8", newline="") as handle:
        rows = [
            row
            for row in csv.DictReader(handle)
            if row["design"] == design and row["cell"] == cell and row["arm"] == arm
        ]
    if len(rows) != 1:
        raise SystemExit(f"{PARENT_DIR / 'capture_table.csv'} holds {len(rows)} {arm} rows for {design}/{cell}.")
    return str(rows[0][column])


def conditioning_label(condition: float) -> str:
    """Rule step 2: the label of a median condition number."""

    moderate, strong = CONDITION_BOUNDS
    if condition >= strong:
        return "ill_conditioned"
    if condition >= moderate:
        return "moderately_conditioned"
    return "well_conditioned"


def separation(planted: Sequence[float], anchor: Sequence[float]) -> dict[str, Any]:
    """Rule step 3 on one cell: the planted units' largest angles against the anchor units' quantile."""

    from scipy.stats import mannwhitneyu

    planted_values = np.asarray(planted, dtype=float)
    anchor_values = np.asarray(anchor, dtype=float)
    threshold = float(np.quantile(anchor_values, SEPARATION_QUANTILE))
    exceeding = int(np.sum(planted_values > threshold))
    statistic = float(mannwhitneyu(planted_values, anchor_values, alternative="two-sided").statistic)
    share = exceeding / planted_values.size
    return {
        "units": int(planted_values.size),
        "anchor_units": int(anchor_values.size),
        "anchor_quantile": threshold,
        "exceeding": exceeding,
        "share": share,
        "auc": statistic / (planted_values.size * anchor_values.size),
        "label": "separates" if share >= SEPARATION_FLOOR else "does_not_separate",
    }


def _floats(values: Sequence[Any]) -> np.ndarray:
    return np.array([np.nan if value is None else float(value) for value in values], dtype=float)


def _stat(values: np.ndarray, kind: str) -> float | None:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return None
    if kind == "median":
        return float(np.median(finite))
    if kind == "min":
        return float(np.min(finite))
    if kind == "max":
        return float(np.max(finite))
    if kind == "rmse":
        return float(np.sqrt(np.mean(finite**2)))
    return float(np.quantile(finite, float(kind)))


def _largest(angles: Sequence[float]) -> float | None:
    return max(angles) if len(angles) else None


def _cells(records: Sequence[Mapping[str, Any]]) -> dict[tuple[str, str], list[Mapping[str, Any]]]:
    cells: dict[tuple[str, str], list[Mapping[str, Any]]] = {}
    for record in records:
        cells.setdefault((record["design"], record["cell"]), []).append(record)
    return cells


def cell_table(
    records: Sequence[Mapping[str, Any]],
    committed: Mapping[tuple[str, str], Mapping[str, str]] | None = None,
) -> list[dict[str, Any]]:
    """One row per (design, cell), in the records' order of first appearance.

    ``committed`` gives the parent table's production values per cell, quoted
    as printed beside the merged basis's.
    """

    cells = _cells(records)
    rows = []
    for (design, cell), units in cells.items():
        theta_min = _floats([min(unit["principal_angles"]) for unit in units])
        theta_max = _floats([max(unit["principal_angles"]) for unit in units])
        condition = _floats([unit["condition_number"] for unit in units])
        observed = _floats([unit["angle"]["observed_merged"] for unit in units])
        population = _floats([unit["angle"]["population"] for unit in units])
        error = observed - population
        full_space = _floats([unit["angle"]["observed_concat"] for unit in units])
        gap = np.abs(observed - full_space)
        sample_share = _floats([min(unit["sample_program_in_merged"]) for unit in units])
        anchor = cells.get((design, ANCHOR_CELL))
        versus: dict[str, Any] = {}
        paired: float | None = None
        if anchor is not None and cell != ANCHOR_CELL:
            anchor_max = {unit["replicate"]: max(unit["principal_angles"]) for unit in anchor}
            versus = separation(theta_max.tolist(), list(anchor_max.values()))
            differences = [
                max(unit["principal_angles"]) - anchor_max[unit["replicate"]]
                for unit in units
                if unit["replicate"] in anchor_max
            ]
            paired = float(np.median(differences)) if differences else None
        quoted = (committed or {}).get((design, cell), {})

        def by_group(key: str, index: int, reduce: Any = None) -> float | None:
            values = [unit[key][index] for unit in units]
            return _stat(_floats([reduce(value) if reduce else value for value in values]), "median")

        def capture(arm: str, key: str) -> float | None:
            return _stat(_floats([unit["capture"][arm][key] for unit in units]), "median")

        rows.append(
            {
                "design": design,
                "cell": cell,
                "units": len(units),
                "full_rank_units": int(
                    sum(unit["basis_rank"] == 2 * unit["components_per_group"] for unit in units)
                ),
                "qr_relative_diagonal_min": _stat(_floats([unit["qr_relative_diagonal_min"] for unit in units]), "min"),
                "theta_min_median": _stat(theta_min, "median"),
                "theta_min_q10": _stat(theta_min, "0.1"),
                "theta_min_q90": _stat(theta_min, "0.9"),
                "theta_max_median": _stat(theta_max, "median"),
                "theta_max_q10": _stat(theta_max, "0.1"),
                "theta_max_q90": _stat(theta_max, "0.9"),
                "condition_median": _stat(condition, "median"),
                "condition_q90": _stat(condition, "0.9"),
                "condition_max": _stat(condition, "max"),
                "population_theta_max_median": _stat(
                    _floats([_largest(unit["population_principal_angles"]) for unit in units]), "median"
                ),
                "own_theta_max_median_first": by_group("own_principal_angles", 0, _largest),
                "own_theta_max_median_second": by_group("own_principal_angles", 1, _largest),
                "own_program_capture_median_first": by_group("own_program_capture", 0),
                "own_program_capture_median_second": by_group("own_program_capture", 1),
                "merged_program_capture_median_first": by_group("merged_program_capture", 0),
                "merged_program_capture_median_second": by_group("merged_program_capture", 1),
                "merged_pooled_stage_median": capture("merged", "pooled_stage"),
                "merged_group_difference_median": capture("merged", "group_difference"),
                "pca_fixed_pooled_stage_median": capture(COMPARATOR_ARM, "pooled_stage"),
                "pca_fixed_group_difference_median": capture(COMPARATOR_ARM, "group_difference"),
                "committed_pls_cv_pooled_stage_median": quoted.get("pooled_stage_median") or None,
                "committed_pls_cv_group_difference_median": quoted.get("group_difference_median") or None,
                "anchor_theta_max_quantile": versus.get("anchor_quantile"),
                "exceeds_anchor_quantile": versus.get("exceeding"),
                "theta_max_auc": versus.get("auc"),
                "theta_max_paired_difference_median": paired,
                "population_angle_median": _stat(population, "median"),
                "population_merged_angle_median": _stat(
                    _floats([unit["angle"]["population_merged"] for unit in units]), "median"
                ),
                "observed_merged_angle_median": _stat(observed, "median"),
                "observed_merged_angle_q10": _stat(observed, "0.1"),
                "observed_merged_angle_q90": _stat(observed, "0.9"),
                "observed_merged_angle_error_median": _stat(error, "median"),
                "observed_merged_angle_rmse": _stat(error, "rmse"),
                "observed_concat_angle_median": _stat(full_space, "median"),
                "merged_concat_angle_gap_abs_median": _stat(gap, "median"),
                "merged_concat_angle_gap_abs_max": _stat(gap, "max"),
                "sample_program_in_merged_median": _stat(sample_share, "median"),
                "sample_program_in_merged_min": _stat(sample_share, "min"),
            }
        )
    return rows


def random_subspace_reference(n_features: int, dimension: int) -> dict[str, Any]:
    """The principal angles between two independent uniformly random subspaces, by simulation (medians)."""

    rng = np.random.default_rng(RANDOM_REFERENCE_SEED)
    smallest, largest = [], []
    for _ in range(RANDOM_REFERENCE_DRAWS):
        first = orthonormal(rng.normal(size=(n_features, dimension)))
        second = orthonormal(rng.normal(size=(n_features, dimension)))
        cosines = np.clip(np.linalg.svd(first.T @ second, compute_uv=False), 0.0, 1.0)
        angles = np.degrees(np.arccos(cosines))
        smallest.append(float(angles.min()))
        largest.append(float(angles.max()))
    return {
        "n_features": n_features,
        "dimension": dimension,
        "draws": RANDOM_REFERENCE_DRAWS,
        "theta_min_median": float(np.median(smallest)),
        "theta_max_median": float(np.median(largest)),
    }


def reproduction(records: Sequence[Mapping[str, Any]], designs: Sequence[str]) -> dict[str, Any]:
    """Rule step 1: the comparator's medians against the committed table, as printed."""

    cells = _cells(records)
    checks: dict[str, Any] = {}
    for design in designs:
        for cell, column in REPRODUCTION:
            key = column.removesuffix("_median")
            values = [unit["capture"][COMPARATOR_ARM][key] for unit in cells.get((design, cell), [])]
            observed = f"{float(np.median(values)):g}" if values and all(v is not None for v in values) else None
            committed = committed_capture(design, cell, COMPARATOR_ARM, column)
            checks[f"{design}/{cell}/{column}"] = {
                "committed": committed,
                "observed": observed,
                "passed": observed == committed,
            }
    return checks


def summarize(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any], *, smoke: bool) -> dict[str, Any]:
    cells = _cells(records)
    designs: dict[str, Any] = {}
    for design in settings["designs"]:
        anchor = cells.get((design, ANCHOR_CELL), [])
        if not anchor:
            continue
        condition = _floats([unit["condition_number"] for unit in anchor])
        theta_min = _floats([min(unit["principal_angles"]) for unit in anchor])
        theta_max = _floats([max(unit["principal_angles"]) for unit in anchor])
        median = _stat(condition, "median")
        conditioning = {
            "units": len(anchor),
            "condition_median": median,
            "condition_q90": _stat(condition, "0.9"),
            "theta_min_median": _stat(theta_min, "median"),
            "theta_max_median": _stat(theta_max, "median"),
            "full_rank_units": int(sum(unit["basis_rank"] == 2 * unit["components_per_group"] for unit in anchor)),
            "qr_relative_diagonal_min": _stat(_floats([unit["qr_relative_diagonal_min"] for unit in anchor]), "min"),
            "label": None if median is None else conditioning_label(median),
        }
        separations = {
            cell: separation(
                [max(unit["principal_angles"]) for unit in units], [max(unit["principal_angles"]) for unit in anchor]
            )
            for (cell_design, cell), units in cells.items()
            if cell_design == design and lsc.cell_spec(settings, cell)["mode"] == "orientation"
        }
        designs[design] = {"conditioning": conditioning, "separation": separations}
    checks = None if smoke else reproduction(records, list(settings["designs"]))
    judged = designs.get(JUDGED_DESIGN, {})
    grade = (judged.get("separation", {}).get(SEPARATION_CELL) or {}).get("label")
    if smoke:
        verdict, grade = "smoke", None if grade is None else f"smoke:{grade}"
    elif not all(check["passed"] for check in (checks or {}).values()):
        verdict, grade = "reproduction_failed", None
    else:
        verdict = judged["conditioning"]["label"]
    first = records[0]
    from motco.simulations.evaluation import _BASIS_RANK_TOLERANCE

    return {
        "rule_version": RULE_VERSION,
        "verdict": verdict,
        "separation_grade": grade,
        "labels_declared_by": "this pre-check (the roadmap names no gate for open item 5)",
        "units": len(records),
        "judged_design": JUDGED_DESIGN,
        "separation_cell": SEPARATION_CELL,
        "condition_bounds": list(CONDITION_BOUNDS),
        "separation_quantile": SEPARATION_QUANTILE,
        "separation_floor": SEPARATION_FLOOR,
        "basis_rank_tolerance": _BASIS_RANK_TOLERANCE,
        "components_per_group": int(first["components_per_group"]),
        "parent_settings_hash": lsc.settings_hash(settings),
        "reproduction": checks,
        "identity_max_gap": {
            name: float(max(record["identity"][name] for record in records)) for name in IDENTITY_TOLERANCE
        },
        "random_subspace_reference": random_subspace_reference(
            int(first["n_features"]), int(first["components_per_group"])
        ),
        "designs": designs,
    }


# ── Entry point ──────────────────────────────────────────────────────────────

_REFERENCE: Any = None


def _work(args: tuple[str, str, int, dict[str, Any]]) -> dict[str, Any]:
    global _REFERENCE
    if _REFERENCE is None:
        from motco.simulations.reference import load_reference

        _REFERENCE = load_reference()
    design, cell, replicate, settings = args
    return evaluate_unit(design, cell, replicate, settings, _REFERENCE)


def _csv_value(value: Any) -> Any:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:g}"
    return value


def committed_production(settings: Mapping[str, Any]) -> dict[tuple[str, str], dict[str, str]]:
    """The parent table's production medians per (design, cell), as printed."""

    return {
        (design, cell[0]): {
            column: committed_capture(design, cell[0], PRODUCTION_ARM, column)
            for column in ("pooled_stage_median", "group_difference_median")
        }
        for design in settings["designs"]
        for cell in settings["cells"]
    }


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
        for row in cell_table(records, committed_production(settings)):
            writer.writerow({column: _csv_value(row[column]) for column in TABLE_COLUMNS})
    summary = summarize(records, settings, smoke=args.reps is not None)
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
