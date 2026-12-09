#!/usr/bin/env python3
"""Validation of the bias-corrected trajectory estimates in the full feature space (roadmap, open item 3).

``motco.stats.corrected`` measures two groups' stage trajectories in the full
standardized feature space with the noise of the sample geometry removed, and
gives every estimate an interval or reports it as unresolved. This driver
reads those estimates and intervals against known truths. No permutation is
drawn: the estimates measure and do not test.

**The unit** is one dataset, standardized as the latent-space comparison
standardizes ``concat`` (pooled per-feature scalers on the measured blocks),
on which ``estimate_corrected_difference`` runs once per noise trace
(``pooled``, ``group``, ``cell``) with the unit's full model, LS-mean rows and
contrast. The truth is the statistics of the population stage means through
the unit's own scalers. The uncorrected statistics are checked against
``estimate_difference`` within the pre-check's identity tolerances, and a
failing unit is recorded without stopping its shard.

**Profile ``simulation``**, six families:

- ``reproduction``: the pre-check's 4,400 units at their seeds, through the
  package's ``ls_mean_gram`` and ``gram_statistics``. Its committed
  ``cell_table.csv`` must be rebuilt byte for byte (``reproduction.json``).
- ``equal``: the latent-space comparison's three designs and fourteen cells at
  base seed 2044: 500 replicates at ``n200`` and ``seaad``, 200 at
  ``seaad_weak`` (16,800 units).
- ``group_dispersion``: ``n200`` with the second group's noise SD scaled by 1.5
  and by 2, at first-group shares 0.5, 0.8 and 0.2, on the anchor, the 5 %
  stage-effect scaling and the 45° feature reweighting within the stage
  program (9,000 units).
- ``stage_dispersion``: ``n200`` and ``seaad`` under the candidate comparison's
  ``last_narrow_strong`` and ``last_wide_strong`` stage patterns, on the anchor
  and the 45° feature reweighting within the stage program (4,000 units).
- ``covariates``: the SEA-AD table with ``covariate_type_i_check``'s numeric and
  categorical covariates and their injection at its committed strengths, on the
  anchor and the 45° feature reweighting within the stage program, read with
  the covariates in the model (judged) and without them (recorded) on one
  feature matrix (1,000 units).
- ``width``: ``n200`` and ``seaad`` with ``null_feature_copies`` 3 and 15 (4 and
  16 times the features), on the anchor and the 45° feature reweightings within
  the stage program (φ = 0) and onto stage-constant features (φ = 90)
  (6,000 units). A design keeps its seeds at every width, so a unit's reference
  features are those of its ``equal`` unit.

**Profile ``real_noise``** reads the null of two exports in place, under their
parents' contracts and with group labels permuted within stage, so that the
true signed path-length difference, ``angle`` and ``shape`` are zero: SEA-AD's
astrocyte ``cohort_30`` export through ``plasmode_check`` (500 label draws) and
ADNI's metabolomics export through ``adni_anchor_check`` on that run's units at
80, 200 and 500 participants and the full cohort (500 each). A real export has
no population means, so only its null has a known truth. Records hold seeds,
counts and statistics only.

**Decision (rule version 1, fixed before any unit ran; design D9).** In order:

1. *Reproduction.* ``reproduction_failed`` unless the rebuilt pre-check table
   equals the committed one and every profile is complete.
2. *Measurement.* On the eight 45° feature-reweighting cells of ``n200`` and ``seaad`` in
   ``equal``, the ``pooled`` angle must be resolved in at least 95 % of the
   units, have a median error within 4.5°, and beat the uncorrected angle's
   absolute error (median paired difference below zero and a one-sided
   Wilcoxon signed-rank test at 0.05 / 8). Otherwise ``no_measurement``.
3. *Coverage*, per trace and family. A resolved estimate misses when its
   interval excludes the truth. The miss counts of the signed difference,
   ``angle`` and ``shape`` over the family's cells are judged at a nominal 0.05
   by ``stage_span_paper_grade_decision.judge_rates``. A reading with fewer
   than 100 resolved units is set aside and listed. Every trace is judged in
   ``equal``, ``covariates``, ``width`` and ``real_noise``; ``group`` and
   ``cell`` also in ``group_dispersion``, and ``cell`` in ``stage_dispersion``.
   A family in which no reading is left does not hold (``unread``).
4. *Usefulness*, per trace. On ``n200``'s four 45° feature-reweighting cells the median
   width of the ``angle`` interval is at most 1.5 times 2·z·SD of the corrected
   angle's error over the cell's resolved units.
5. *Labels.* A trace is ``validated`` (coverage in all its families, and
   usefulness), ``simulation_only`` (coverage fails in ``real_noise`` alone,
   and usefulness holds), ``uninformative`` (coverage holds in every simulated
   family, usefulness fails) or ``undercoverage``.
6. *Verdict.* ``estimates_validated`` when a trace is ``validated``; else
   ``simulation_only``, ``uninformative`` or ``undercoverage``, the best label
   any trace reached.

Everything else (resolved shares, the three traces side by side, the
uncorrected errors, the covariate family without covariates, the real-noise
readings by export) is written beside the verdict and never changes it.

Usage (the run is sized for the workstation; pin the BLAS threads in the shell)::

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    OUT=results/corrected-estimates-<date>
    python scripts/corrected_estimates_check.py run --profile simulation --family reproduction \\
        --out-dir $OUT --workers 10
    python scripts/corrected_estimates_check.py merge --profile simulation --out-dir $OUT   # reproduction.json
    python scripts/corrected_estimates_check.py run --profile simulation --out-dir $OUT --workers 10
    python scripts/corrected_estimates_check.py merge --profile simulation --out-dir $OUT
    python scripts/corrected_estimates_check.py run --profile real_noise --out-dir $OUT --workers 10 \\
        --sead-export ../sead_sexdiff/results/motco_input/cohort_30 --adni-export ../adni_sexdiff/results/motco_input
    python scripts/corrected_estimates_check.py merge --profile real_noise --out-dir $OUT
    python scripts/corrected_estimates_check.py decide --out-dir $OUT

``run`` writes ``<out-dir>/<profile>/settings.json`` with its hash on first use
and refuses to resume or merge under other settings, naming the keys;
``--reps`` caps the replicates for a smoke (in a directory of its own). Records
(``records/*.jsonl``) are not committed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adni_anchor_check as aac  # noqa: E402  (ADNI's contract, units and seeds)
import bias_corrected_trajectory_precheck as bc  # noqa: E402  (the pre-check's units, table and tolerances)
import candidate_simulation_check as csc  # noqa: E402  (the stage-dispersion patterns)
import covariate_type_i_check as d10  # noqa: E402  (the covariates and their injection)
import latent_space_comparison as lsc  # noqa: E402  (designs, cells, seeds, settings and file helpers)
import plasmode_check as pc  # noqa: E402  (SEA-AD's contract, configuration and label permutation)
import stage_span_paper_grade_decision as grade  # noqa: E402  (the count-plus-ceiling rule)

sys.path.pop(0)

DRIVER = "corrected_estimates_check"
DRIVER_VERSION = 1
RULE_VERSION = 1
BASE_SEED = 2044
PROFILES: tuple[str, ...] = ("simulation", "real_noise")
TRACES: tuple[str, ...] = ("pooled", "group", "cell")
LEVEL = 0.95
RESOLUTION_FLOOR = 2.0

REPO = Path(__file__).resolve().parents[1]
PRECHECK_DIR = REPO / "results" / "bias-corrected-trajectory-precheck-2026-12-03"
COMPARISON_DIR = REPO / "results" / "latent-space-comparison-2026-11-04"
COVARIATE_DIR = REPO / "results" / "covariate-type-i-2026-10-16"
PLASMODE_DIR = REPO / "results" / "plasmode-2026-11-02"
ADNI_ANCHOR_DIR = REPO / "results" / "adni-real-noise-anchor-2026-11-17"
#: The committed files the simulation profile is bound to, with their sha256.
SIMULATION_PARENTS: dict[str, str] = {
    "results/bias-corrected-trajectory-precheck-2026-12-03/cell_table.csv": (
        "9ec58413e3ad7c1dce5dc78c2d37b0327a10e780babd006ab3c33a2a7c09cce0"
    ),
    "results/latent-space-comparison-2026-11-04/settings.json": (
        "754ded6ce781a512e3670c23684235c4bebf7a5f58de7a2463bc24bf0ba17255"
    ),
}

SIMULATION_FAMILIES: tuple[str, ...] = (
    "reproduction", "equal", "group_dispersion", "stage_dispersion", "covariates", "width"
)
REAL_NOISE_FAMILY = "real_noise"
SEAD_DESIGN = "seaad_cohort30"
SEAD_REPLICATES = 500
#: SEA-AD's label draws use ``plasmode_check``'s seed function on this run's base seed and its own stream name
#: (``paper`` is the plasmode run's stream, whose replicates other runs have reserved).
SEAD_STREAM = "corrected_estimates"
ADNI_PREFIX = "adni_"
#: A real export has no population means: under labels permuted within stage every true difference is zero.
NULL_TRUTH: dict[str, Any] = {
    "signed_difference": 0.0, "delta": 0.0, "angle": 0.0, "shape": 0.0, "path_lengths": None, "squared_net": None,
}
#: Simulated families whose intervals are judged (the reproduction block reads no interval).
SIMULATED_JUDGED_FAMILIES: tuple[str, ...] = ("equal", "group_dispersion", "stage_dispersion", "covariates", "width")

EQUAL_REPLICATES: dict[str, int] = {"n200": 500, "seaad": 500, "seaad_weak": 200}
FAMILY_REPLICATES = 500
ANCHOR = "anchor"
MAGNITUDE = "magnitude"
REWEIGHTING_IN_PROGRAM = "orient_e0.5_phi0"
REWEIGHTING_ONTO_CONSTANT = "orient_e0.5_phi90"
GROUP_DISPERSION_SCALES: tuple[float, ...] = (1.5, 2.0)
GROUP_DISPERSION_SHARES: tuple[float, ...] = (0.5, 0.8, 0.2)
GROUP_DISPERSION_CELLS: tuple[str, ...] = (ANCHOR, MAGNITUDE, REWEIGHTING_IN_PROGRAM)
STAGE_DISPERSION_DESIGNS: tuple[str, ...] = ("n200", "seaad")
STAGE_DISPERSION_PATTERNS: tuple[str, ...] = csc.STRONG_PATTERNS
STAGE_DISPERSION_CELLS: tuple[str, ...] = (ANCHOR, REWEIGHTING_IN_PROGRAM)
COVARIATE_DESIGN = "seaad"
COVARIATE_CELLS: tuple[str, ...] = (ANCHOR, REWEIGHTING_IN_PROGRAM)
COVARIATE_MODELS: tuple[str, ...] = ("covariates", "no_covariates")
DESIGN_MODEL = "design"
WIDTH_DESIGNS: tuple[str, ...] = ("n200", "seaad")
WIDTHS: tuple[int, ...] = (4, 16)
WIDTH_CELLS: tuple[str, ...] = (ANCHOR, REWEIGHTING_IN_PROGRAM, REWEIGHTING_ONTO_CONSTANT)
UNITS_EXPECTED: dict[str, int] = {
    "reproduction": 4400,
    "equal": 16800,
    "group_dispersion": 9000,
    "stage_dispersion": 4000,
    "covariates": 1000,
    "width": 6000,
}

# ── Decision rule (version 1) ────────────────────────────────────────────────

#: Statistics whose intervals are judged, and every statistic the tables hold.
JUDGED_STATISTICS: tuple[str, ...] = ("signed_difference", "angle", "shape")
TABLE_STATISTICS: tuple[str, ...] = (
    "signed_difference", "delta", "angle", "shape", "path_length_first", "path_length_second"
)
#: The families each trace's coverage is judged in.
TRACE_FAMILIES: dict[str, tuple[str, ...]] = {
    "pooled": ("equal", "covariates", "width", REAL_NOISE_FAMILY),
    "group": ("equal", "covariates", "width", REAL_NOISE_FAMILY, "group_dispersion"),
    "cell": ("equal", "covariates", "width", REAL_NOISE_FAMILY, "group_dispersion", "stage_dispersion"),
}
#: The model whose readings are judged in a family (``design`` where a family has one model).
JUDGED_MODEL: dict[str, str] = {"covariates": "covariates"}
MIN_RESOLVED = 100
MEASUREMENT_TRACE = "pooled"
MEASUREMENT_DESIGNS: tuple[str, ...] = ("n200", "seaad")
MEASUREMENT_CELLS: tuple[str, ...] = tuple(f"orient_e0.5_phi{phi}" for phi in (0, 30, 60, 90))
MEASUREMENT_RESOLVED_SHARE = 0.95
MEASUREMENT_MARGIN_DEGREES = 4.5
MEASUREMENT_LEVEL = 0.05
USEFULNESS_DESIGN = "n200"
USEFULNESS_CELLS: tuple[str, ...] = MEASUREMENT_CELLS
USEFULNESS_BOUND = 1.5
TRACE_LABELS: tuple[str, ...] = ("validated", "simulation_only", "uninformative", "undercoverage")
VERDICTS: tuple[str, ...] = (
    "reproduction_failed", "no_measurement", "estimates_validated", "simulation_only", "uninformative",
    "undercoverage",
)
CONSEQUENCES: dict[str, str] = {
    "reproduction_failed": (
        "Nothing is read: the package did not rebuild the pre-check's committed table, or a profile is incomplete."
    ),
    "no_measurement": (
        "The pre-check's reading did not hold on fresh units. The roadmap records it under open item 3, and the "
        "estimates are not reported."
    ),
    "estimates_validated": (
        "Open item 3 is done. A case study may report the corrected-estimates block under a validated trace, as "
        "its own change pinning this release."
    ),
    "simulation_only": (
        "The block stays a diagnostic: its intervals are not reported on real data, and the real-noise misses "
        "need their own diagnosis."
    ),
    "uninformative": (
        "The estimates stay available without an interval claim: the intervals cover and are too wide to use. "
        "The interval's repair is its own change."
    ),
    "undercoverage": (
        "The estimates stay available without an interval claim: the intervals miss the truth more often than "
        "their level. The interval's repair is its own change."
    ),
}
DECISION_NAME = "corrected_estimates_decision.json"

#: A truth outside an interval by less than this is not a miss: the pre-check's identity tolerances
#: (relative for the lengths, degrees for the angle, absolute for the shape).
MISS_TOLERANCE: dict[str, float] = {"length": 1e-8, "angle": 1e-4, "shape": 1e-6}

ESTIMATE_COLUMNS: tuple[str, ...] = (
    "profile", "family", "design", "cell", "model", "trace", "statistic", "units", "resolved", "truth_median",
    "uncorrected_error_median", "uncorrected_error_mean", "uncorrected_abs_error_median", "error_median",
    "error_mean", "error_sd", "error_rmse", "abs_error_median", "misses", "miss_rate", "width_median",
)
MEASUREMENT_COLUMNS: tuple[str, ...] = (
    "family", "design", "cell", "trace", "units", "resolved", "error_median", "uncorrected_error_median",
    "paired_abs_error_difference_median", "wilcoxon_p_less",
)
COMPARISON_COLUMNS: tuple[str, ...] = (
    "profile", "family", "design", "cell", "model", "statistic", "units", "common_resolved",
    *(f"{trace}_{column}" for trace in TRACES for column in ("error_mean", "error_sd", "width_median", "misses")),
)


# ── Settings, parents and seeds ──────────────────────────────────────────────


@dataclass(frozen=True)
class Unit:
    family: str
    design: str
    cell: str
    replicate: int

    @property
    def key(self) -> tuple[str, str, str, int]:
        return (self.family, self.design, self.cell, self.replicate)


def sha256_of(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _flatten(value: Any, prefix: str = "") -> dict[str, Any]:
    """``latent_space_comparison``'s flattening, descending into lists of mappings by position."""

    if isinstance(value, Mapping):
        out: dict[str, Any] = {}
        for key in value:
            out.update(_flatten(value[key], f"{prefix}.{key}" if prefix else str(key)))
        return out
    if isinstance(value, list) and value and all(isinstance(item, Mapping) for item in value):
        out = {}
        for index, item in enumerate(value):
            out.update(_flatten(item, f"{prefix}.{index}" if prefix else str(index)))
        return out
    return {prefix: value}


def settings_difference(stored: Mapping[str, Any], current: Mapping[str, Any]) -> list[str]:
    left, right = _flatten(stored), _flatten(current)
    return sorted(key for key in set(left) | set(right) if left.get(key, "<absent>") != right.get(key, "<absent>"))


def ensure_settings(directory: Path, settings: Mapping[str, Any]) -> None:
    """Write the settings header, or refuse a directory written under other settings, naming the keys."""

    path = Path(directory) / "settings.json"
    if path.exists():
        stored = json.loads(path.read_text(encoding="utf-8"))
        if stored.get("hash") != lsc.settings_hash(settings):
            differing = settings_difference(stored.get("settings", {}), settings)
            raise SystemExit(
                f"{path} was written with different settings; differing: {', '.join(differing)}. "
                "Use a fresh --out-dir."
            )
        return
    lsc.ensure_settings(Path(directory), settings)


def profile_dir(out_dir: Path, profile: str) -> Path:
    if profile not in PROFILES:
        raise SystemExit(f"Unknown profile {profile!r}; expected one of {list(PROFILES)}.")
    return Path(out_dir) / profile


def check_parent_files(settings: Mapping[str, Any], *, repo: Path = REPO) -> None:
    """Refuse, by name, a bound file whose sha256 differs from the one the settings record."""

    for relative, expected in settings["parent_files"].items():
        path = Path(relative) if Path(relative).is_absolute() else Path(repo) / relative
        if not path.exists():
            raise SystemExit(f"Bound file {relative} does not exist under {repo}.")
        found = sha256_of(path)
        if found != expected:
            raise SystemExit(
                f"Bound file {relative} has changed: sha256 {found[:12]}…, the settings record {expected[:12]}…."
            )


def _cap(replicates: int, reps: int | None) -> int:
    return int(replicates) if reps is None else min(int(replicates), int(reps))


def _entry(
    name: str,
    seed_design: str,
    generator: Mapping[str, Any],
    cells: Sequence[str],
    replicates: int,
    *,
    models: Sequence[str] = (DESIGN_MODEL,),
    **described: Any,
) -> dict[str, Any]:
    return {
        "name": name,
        "seed_design": seed_design,
        "generator": dict(generator),
        "layers": list(lsc.LAYERS),
        "cells": list(cells),
        "replicates": int(replicates),
        "models": list(models),
        **described,
    }


def group_dispersion_name(share: float, scale: float) -> str:
    return f"n200_r{share:g}_s{scale:g}"


def stage_dispersion_name(design: str, pattern: str) -> str:
    """``<design>_stage_<pattern>``: not the candidate comparison's ``<design>_<pattern>``, which is another design."""

    return f"{design}_stage_{pattern}"


def width_name(design: str, width: int) -> str:
    return f"{design}_w{width}"


def committed_covariate_strengths(covariate_dir: Path = COVARIATE_DIR) -> dict[str, Any]:
    """The covariate validation's committed covariate and injection settings, which its builder must still give."""

    committed = d10.load_settings(Path(covariate_dir))
    current = d10.build_settings(d10.build_parser().parse_args(["run", "--out-dir", "unused"]))
    strengths = {"covariates": committed["covariates"], "injection": committed["injection"]}
    if {"covariates": current["covariates"], "injection": current["injection"]} != strengths:
        raise SystemExit(
            f"{covariate_dir}/settings.json: covariate_type_i_check's defaults are no longer its committed "
            "covariates and injection."
        )
    return strengths


def simulation_settings(
    *,
    reps: int | None = None,
    repo: Path = REPO,
    parents: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """The ``simulation`` profile's settings: the six families with their designs, cells and replicate counts."""

    repo = Path(repo)
    parents = dict(SIMULATION_PARENTS if parents is None else parents)
    covariate_relative = COVARIATE_DIR.relative_to(REPO) / "settings.json"
    parents.setdefault(str(covariate_relative), sha256_of(repo / covariate_relative))
    for relative, expected in parents.items():
        found = sha256_of(repo / relative)
        if found != expected:
            raise SystemExit(f"Bound file {relative} has changed: sha256 {found[:12]}…, expected {expected[:12]}….")
    comparison = lsc.load_settings(repo / COMPARISON_DIR.relative_to(REPO))
    generators = {name: comparison["designs"][name]["generator"] for name in comparison["designs"]}
    all_cells = [cell[0] for cell in comparison["cells"]]

    families: dict[str, Any] = {
        "reproduction": {
            "replicates": _cap(int(comparison["replicates"]), reps),
            "base_seed": int(comparison["base_seed"]),
            "dispersion_scale": bc.DISPERSION_SCALE,
        },
        "equal": {
            "designs": [
                _entry(name, name, generators[name], all_cells, _cap(EQUAL_REPLICATES[name], reps))
                for name in comparison["designs"]
            ]
        },
        "group_dispersion": {
            "designs": [
                _entry(
                    group_dispersion_name(share, scale),
                    group_dispersion_name(share, scale),
                    {**generators["n200"], "group_ratio": float(share), "group_dispersion_scale": float(scale)},
                    GROUP_DISPERSION_CELLS,
                    _cap(FAMILY_REPLICATES, reps),
                    share=float(share),
                    scale=float(scale),
                )
                for share in GROUP_DISPERSION_SHARES
                for scale in GROUP_DISPERSION_SCALES
            ]
        },
        "stage_dispersion": {
            "designs": [
                _entry(
                    stage_dispersion_name(design, pattern),
                    stage_dispersion_name(design, pattern),
                    {**generators[design], "stage_dispersion_scale": list(csc.DISPERSION_PATTERNS[pattern])},
                    STAGE_DISPERSION_CELLS,
                    _cap(FAMILY_REPLICATES, reps),
                    pattern=pattern,
                )
                for design in STAGE_DISPERSION_DESIGNS
                for pattern in STAGE_DISPERSION_PATTERNS
            ]
        },
        "covariates": {
            "designs": [
                _entry(
                    f"{COVARIATE_DESIGN}_covariates",
                    f"{COVARIATE_DESIGN}_covariates",
                    generators[COVARIATE_DESIGN],
                    COVARIATE_CELLS,
                    _cap(FAMILY_REPLICATES, reps),
                    models=COVARIATE_MODELS,
                )
            ],
            **committed_covariate_strengths(repo / COVARIATE_DIR.relative_to(REPO)),
        },
        "width": {
            "designs": [
                _entry(
                    width_name(design, width),
                    design,  # the design's own seeds at every width: the reference features are the equal unit's
                    {**generators[design], "null_feature_copies": int(width) - 1},
                    WIDTH_CELLS,
                    _cap(FAMILY_REPLICATES, reps),
                    width=int(width),
                )
                for design in WIDTH_DESIGNS
                for width in WIDTHS
            ]
        },
    }
    return {
        "driver": DRIVER,
        "driver_version": DRIVER_VERSION,
        "rule_version": RULE_VERSION,
        "profile": "simulation",
        "base_seed": BASE_SEED,
        "level": LEVEL,
        "resolution_floor": RESOLUTION_FLOOR,
        "traces": list(TRACES),
        "replicate_cap": None if reps is None else int(reps),
        "cells": [list(cell) for cell in comparison["cells"]],
        "families": families,
        "parent_files": parents,
        "decision": decision_settings(),
    }


def decision_settings() -> dict[str, Any]:
    """The decision rule's numbers, recorded in every profile's settings."""

    return {
        "judged_statistics": list(JUDGED_STATISTICS),
        "trace_families": {trace: list(families) for trace, families in TRACE_FAMILIES.items()},
        "nominal_miss_rate": grade.ALPHA,
        "min_resolved": MIN_RESOLVED,
        "family_without_readings": "unread: it does not hold",
        "measurement": {
            "trace": MEASUREMENT_TRACE,
            "designs": list(MEASUREMENT_DESIGNS),
            "cells": list(MEASUREMENT_CELLS),
            "resolved_share": MEASUREMENT_RESOLVED_SHARE,
            "margin_degrees": MEASUREMENT_MARGIN_DEGREES,
            "level": MEASUREMENT_LEVEL,
        },
        "usefulness": {"design": USEFULNESS_DESIGN, "cells": list(USEFULNESS_CELLS), "bound": USEFULNESS_BOUND},
        "miss_tolerance": dict(MISS_TOLERANCE),
    }


def _display(path: Path, repo: Path = REPO) -> str:
    resolved = Path(path).resolve()
    try:
        return str(resolved.relative_to(Path(repo).resolve()))
    except ValueError:
        return str(resolved)


def load_sead(directory: Path) -> Any:
    """SEA-AD's export through ``plasmode_check``'s contract."""

    try:
        return pc.load_export(Path(directory))
    except pc.ExportContractError as exc:
        raise pc.contract_exit(exc) from exc


def load_adni(directory: Path, contract: Any = aac.ADNI_CONTRACT) -> Any:
    """ADNI's export through ``adni_anchor_check``'s contract."""

    try:
        return aac.load_cohort(Path(directory), contract)
    except pc.ExportContractError as exc:
        raise pc.contract_exit(exc) from exc


def require_parent_export(found: Mapping[str, str], committed: Mapping[str, str], parent: Path) -> None:
    """Refuse, naming every file, an export whose files are not the ones the parent's committed settings bind."""

    differing = sorted(name for name in set(found) | set(committed) if found.get(name) != committed.get(name))
    if differing:
        raise SystemExit(
            f"The export's file hashes differ from {parent / 'settings.json'} for: {', '.join(differing)}; refusing."
        )


def real_noise_settings(
    *,
    sead_export: Path | None,
    adni_export: Path | None,
    reps: int | None = None,
    plasmode_dir: Path = PLASMODE_DIR,
    adni_dir: Path = ADNI_ANCHOR_DIR,
    adni_contract: Any = aac.ADNI_CONTRACT,
) -> dict[str, Any]:
    """The ``real_noise`` profile's settings: both exports' files as their parents' committed settings bind them."""

    if sead_export is None or adni_export is None:
        raise SystemExit("The real_noise profile needs --sead-export and --adni-export.")
    plasmode, anchor = lsc.load_settings(Path(plasmode_dir)), lsc.load_settings(Path(adni_dir))
    export, cohort = load_sead(sead_export), load_adni(adni_export, adni_contract)
    require_parent_export(export.files, plasmode["export"]["files"], Path(plasmode_dir))
    require_parent_export(cohort.files, anchor["export"]["files"], Path(adni_dir))
    points = anchor["points"]
    if points != aac.design_points(cohort.table(), [p["participants"] for p in points if p["subsampled"]]):
        raise SystemExit(f"{Path(adni_dir) / 'settings.json'}: the design points are not this cohort's.")
    designs = [
        {
            "name": SEAD_DESIGN,
            "export": "sead",
            "cells": [ANCHOR],
            "replicates": _cap(SEAD_REPLICATES, reps),
            "models": [DESIGN_MODEL],
        },
        *(
            {
                "name": f"{ADNI_PREFIX}{point['name']}",
                "export": "adni",
                "point": point["name"],
                "cells": [ANCHOR],
                "replicates": _cap(int(anchor["replicates"]), reps),
                "models": [DESIGN_MODEL],
            }
            for point in points
        ),
    ]
    return {
        "driver": DRIVER,
        "driver_version": DRIVER_VERSION,
        "rule_version": RULE_VERSION,
        "profile": "real_noise",
        "base_seed": BASE_SEED,
        "level": LEVEL,
        "resolution_floor": RESOLUTION_FLOOR,
        "traces": list(TRACES),
        "replicate_cap": None if reps is None else int(reps),
        "cells": [[ANCHOR, "none", 0.0, None, None]],
        "families": {REAL_NOISE_FAMILY: {"designs": designs}},
        "exports": {
            "sead": {
                "files": dict(export.files),
                "cohort": export.manifest.get("cohort"),
                "n_donors": int(export.metadata.shape[0]),
                "blocks": {name: int(export.blocks[name].shape[1]) for name in pc.BLOCKS},
                "group_stage_sizes": export.group_stage_sizes(),
                "covariates": list(pc.COVARIATES),
                "labels": {"base_seed": BASE_SEED, "stream": SEAD_STREAM, "function": "plasmode_check.draw_labels"},
            },
            "adni": {
                "files": dict(cohort.files),
                "contract": cohort.contract.name,
                "participants": int(len(cohort.metadata)),
                "features": {name: int(frame.shape[1]) for name, frame in cohort.blocks.items()},
                "covariates": cohort.contract.covariate_names,
                # What ``adni_anchor_check.build_unit`` reads: the anchor's units at their seeds.
                "anchor": {
                    "base_seed": int(anchor["base_seed"]),
                    "max_attempts": int(anchor["max_attempts"]),
                    "points": points,
                },
            },
        },
        "parent_files": {
            _display(Path(directory) / "settings.json"): sha256_of(Path(directory) / "settings.json")
            for directory in (plasmode_dir, adni_dir)
        },
        "decision": decision_settings(),
    }


def design_entry(settings: Mapping[str, Any], family: str, design: str) -> Mapping[str, Any]:
    for entry in settings["families"][family]["designs"]:
        if entry["name"] == design:
            return entry
    raise KeyError(f"Family {family!r} has no design {design!r}.")


def comparison_settings(settings: Mapping[str, Any], *, repo: Path = REPO) -> dict[str, Any]:
    """The latent-space comparison's committed settings, which the reproduction block's units are built from."""

    del settings  # bound by hash in ``parent_files``; read from the repository
    return lsc.load_settings(Path(repo) / COMPARISON_DIR.relative_to(REPO))


def family_order(settings: Mapping[str, Any]) -> list[str]:
    """The profile's families in their declared order, whatever order the settings were read in."""

    return [family for family in (*SIMULATION_FAMILIES, REAL_NOISE_FAMILY) if family in settings["families"]]


def enumerate_units(settings: Mapping[str, Any], families: Sequence[str] | None = None) -> list[Unit]:
    """Every unit of the profile, in family order; ``families`` keeps a subset without moving the others."""

    units: list[Unit] = []
    for family in family_order(settings):
        block = settings["families"][family]
        if family == "reproduction":
            comparison = comparison_settings(settings)
            units.extend(
                Unit(family, f"{job_block}/{design}", cell, replicate)
                for job_block, design, cell, replicate in bc.enumerate_jobs(comparison, int(block["replicates"]))
            )
            continue
        for entry in block["designs"]:
            units.extend(
                Unit(family, entry["name"], cell, replicate)
                for cell in entry["cells"]
                for replicate in range(int(entry["replicates"]))
            )
    if families is None:
        return units
    unknown = sorted(set(families) - set(settings["families"]))
    if unknown:
        raise SystemExit(f"Unknown family {unknown}; this profile has {list(settings['families'])}.")
    return [unit for unit in units if unit.family in families]


def unit_seed(settings: Mapping[str, Any], unit: Unit) -> int:
    """The dataset seed of a simulated unit outside the reproduction and covariate families."""

    entry = design_entry(settings, unit.family, unit.design)
    return lsc.generator_seed(int(settings["base_seed"]), entry["seed_design"], unit.replicate)


# ── The unit ─────────────────────────────────────────────────────────────────


def _compact(estimate: Any) -> dict[str, Any]:
    """The estimator's mapping without what the settings fix and without the reason texts."""

    payload = estimate.to_dict()
    for key in ("n_samples", "n_features", "level", "resolution_floor"):
        payload.pop(key)
    for statistic in ("signed_difference", "delta", "angle", "shape"):
        payload[statistic].pop("reason")
    for group in payload["groups"]:
        group["path_length"].pop("reason")
    return payload


def harness_statistics(
    features: np.ndarray, model: np.ndarray, ls_means: np.ndarray, contrast: Sequence[Sequence[int]]
) -> dict[str, float]:
    """The harness's ``delta``, ``angle`` and ``shape`` of the features' LS means under net displacement.

    ``estimate_difference`` as the pre-check calls it. Above the harness's
    column threshold it would decompose a features × features matrix, so the
    LS means are measured through ``geometry_from_means``, the harness's own
    route for wide means (their row-space coordinates).
    """

    from motco.simulations.diagnostics import ROW_SPACE_MIN_COLUMNS, geometry_from_means
    from motco.stats.trajectory import estimate_betas, estimate_difference

    groups = [list(rows) for rows in contrast]
    if features.shape[1] <= ROW_SPACE_MIN_COLUMNS:
        deltas, angles, shapes = estimate_difference(
            features, model, ls_means, groups, orientation_estimator=bc.ORIENTATION_ESTIMATOR
        )
        return {"delta": float(deltas[0, 1]), "angle": float(angles[0, 1]), "shape": float(shapes[0, 1])}
    betas = np.asarray(estimate_betas(model, features), dtype=float)
    means = (np.asarray(ls_means, dtype=float) @ betas)[[row for rows in groups for row in rows]]
    checkpoint = geometry_from_means(
        means,
        [str(index) for index in range(len(groups))],
        [str(index) for index in range(len(groups[0]))],
        orientation_estimator=bc.ORIENTATION_ESTIMATOR,
    )
    return {"delta": float(checkpoint.delta), "angle": float(checkpoint.angle), "shape": float(checkpoint.shape)}


def read_traces(
    features: np.ndarray,
    model: np.ndarray,
    ls_means: np.ndarray,
    contrast: Sequence[Sequence[int]],
    groups: Sequence[Any],
    stages: Sequence[Any],
) -> dict[str, dict[str, Any]]:
    """The estimator under each trace, and its uncorrected statistics checked against ``estimate_difference``."""

    from motco.stats.corrected import estimate_corrected_difference

    group_labels = np.asarray([str(group) for group in groups], dtype=object)
    cell_labels = np.asarray([f"{group}:{stage}" for group, stage in zip(groups, stages)], dtype=object)
    strata = {"pooled": None, "group": group_labels, "cell": cell_labels}
    readings: dict[str, dict[str, Any]] = {}
    harness = harness_statistics(features, model, ls_means, contrast)
    for trace in TRACES:
        estimate = estimate_corrected_difference(
            features, model, ls_means, contrast, strata=strata[trace], level=LEVEL, resolution_floor=RESOLUTION_FLOOR
        )
        if trace == TRACES[0]:
            got = {
                "delta": estimate.delta.uncorrected,
                "angle": estimate.angle.uncorrected,
                "shape": estimate.shape.uncorrected,
            }
            bc._identity("uncorrected", got, harness)
        readings[trace] = _compact(estimate)
    return readings


def _truth(ordered: np.ndarray, contrast: Sequence[Sequence[int]]) -> dict[str, Any]:
    """The statistics of the population stage means (rows group-major, stage-minor)."""

    from motco.stats.corrected import gram_statistics

    truth = gram_statistics(ordered @ ordered.T, contrast)
    return {
        "signed_difference": truth.signed_difference,
        "delta": truth.delta,
        "angle": truth.angle,
        "shape": truth.shape,
        "path_lengths": list(truth.path_lengths),
        "squared_net": list(truth.squared_net),
    }


def _cell_sizes(groups: Sequence[Any], stages: Sequence[Any], group_levels: Sequence[Any], stage_levels: Sequence[Any]):
    groups = np.asarray([str(group) for group in groups])
    stages = np.asarray([str(stage) for stage in stages])
    return [
        [int(((groups == str(group)) & (stages == str(stage))).sum()) for stage in stage_levels]
        for group in group_levels
    ]


def _ordered_population(joint: Any, group_levels: Sequence[Any], stage_levels: Sequence[Any]) -> np.ndarray:
    return np.vstack(
        [np.asarray(joint.loc[(group, stage)], dtype=float) for group in group_levels for stage in stage_levels]
    )


def cell_of(settings: Mapping[str, Any], name: str) -> dict[str, Any]:
    return lsc.cell_spec(settings, name)


def simulated_dataset(unit: Unit, settings: Mapping[str, Any], reference: Any = None) -> Any:
    """The unit's dataset: its design's null dataset at the unit's seed plus the cell's plant."""

    from motco.simulations.reference import load_reference
    from motco.simulations.semisynthetic import generate_semisynthetic_trajectory

    entry = design_entry(settings, unit.family, unit.design)
    cell = cell_of(settings, unit.cell)
    params = lsc._generator_params(
        entry["generator"],
        seed=unit_seed(settings, unit),
        trajectory_mode=cell["mode"],
        group_effect_size=float(cell["effect"]),
        span_alignment=cell["phi"],
        span_support=cell["support"],
    )
    return generate_semisynthetic_trajectory(params, reference=reference if reference is not None else load_reference())


def _simulated_unit(unit: Unit, settings: Mapping[str, Any], reference: Any) -> dict[str, Any]:
    from motco.simulations.evaluation import build_simulation_trajectory_design
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor

    entry = design_entry(settings, unit.family, unit.design)
    dataset = simulated_dataset(unit, settings, reference)
    metadata = dataset.metadata
    preprocessor = fit_omics_preprocessor(dataset, entry["layers"])
    features = concatenate_blocks(preprocessor.transform_dataset(dataset))
    if features.index.astype(str).tolist() != metadata["sample_id"].astype(str).tolist():
        raise AssertionError("The concatenated features are not in the metadata's sample order.")
    Y = features.to_numpy(dtype=float)
    design = build_simulation_trajectory_design(metadata)
    population = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    groups, stages = metadata["group"].astype(str).to_numpy(), metadata["stage"].astype(str).to_numpy()
    return {
        "seeds": {"generator": unit_seed(settings, unit)},
        "n_samples": int(Y.shape[0]),
        "n_features": int(Y.shape[1]),
        "cell_sizes": _cell_sizes(groups, stages, design.group_levels, design.stage_levels),
        "truth": _truth(_ordered_population(population, design.group_levels, design.stage_levels), design.contrast),
        "readings": {
            DESIGN_MODEL: read_traces(Y, design.model_full, design.ls_means, design.contrast, groups, stages)
        },
    }


def covariate_build_settings(settings: Mapping[str, Any], unit: Unit) -> dict[str, Any]:
    """``covariate_type_i_check``'s settings at this run's base seed, with the unit's design and cell as generator."""

    entry = design_entry(settings, unit.family, unit.design)
    cell = cell_of(settings, unit.cell)
    arguments = ["run", "--out-dir", "unused", "--base-seed", str(int(settings["base_seed"]))]
    built = d10.build_settings(d10.build_parser().parse_args(arguments))
    block = settings["families"]["covariates"]
    built["covariates"], built["injection"] = block["covariates"], block["injection"]
    built["layers"] = list(entry["layers"])
    built["generator"] = {
        **entry["generator"],
        "trajectory_mode": cell["mode"],
        "group_effect_size": float(cell["effect"]),
        "span_alignment": cell["phi"],
        "span_support": cell["support"],
    }
    return built


def covariate_inputs(unit: Unit, settings: Mapping[str, Any], reference: Any = None) -> dict[str, Any]:
    """The covariate unit's analysis inputs: one feature matrix, and the models with and without the covariates."""

    from motco.analysis import OmicsBlock, TrajectoryAnalysisParams, TrajectoryDataset, _trajectory_inputs
    from motco.simulations.preprocessing import concatenate_blocks, transform_blocks

    built = d10.build_replicate(unit.replicate, covariate_build_settings(settings, unit), reference=reference)
    metadata = built["metadata"]
    layers = design_entry(settings, unit.family, unit.design)["layers"]
    dataset = TrajectoryDataset(
        blocks=[OmicsBlock(name, built["blocks"][name], "identity") for name in layers],
        metadata=metadata,
        sample_col="sample_id",
        group_col="group",
        stage_col="stage",
        stage_order=[str(stage) for stage in sorted(set(metadata["stage"].tolist()))],
        covariate_cols=["z", "category"],
        categorical_covariates=["category"],
    )
    inputs = _trajectory_inputs(dataset, TrajectoryAnalysisParams())
    population = built["dataset"].population_trajectories
    scaled = transform_blocks({name: population.layers[name] for name in layers}, inputs.scalers, {})
    return {
        "built": built,
        "inputs": inputs,
        "population": concatenate_blocks(scaled, layers),
        "models": {
            "covariates": (inputs.model_full, inputs.ls_means),
            "no_covariates": (inputs.design.model_full, inputs.design.ls_means),
        },
    }


def _covariate_unit(unit: Unit, settings: Mapping[str, Any], reference: Any) -> dict[str, Any]:
    prepared = covariate_inputs(unit, settings, reference)
    inputs, metadata = prepared["inputs"], prepared["built"]["metadata"]
    Y = inputs.features.to_numpy(dtype=float)
    contrast = inputs.design.contrast
    groups, stages = metadata["group"].astype(str).to_numpy(), metadata["stage"].astype(str).to_numpy()
    ordered = _ordered_population(prepared["population"], inputs.group_levels, inputs.stage_levels)
    return {
        "seeds": dict(prepared["built"]["seeds"]),
        "n_samples": int(Y.shape[0]),
        "n_features": int(Y.shape[1]),
        "cell_sizes": _cell_sizes(groups, stages, inputs.group_levels, inputs.stage_levels),
        "truth": _truth(ordered, contrast),
        "readings": {
            model: read_traces(Y, matrix, ls_means, contrast, groups, stages)
            for model, (matrix, ls_means) in prepared["models"].items()
        },
    }


def _script_statistics(statistics: Any) -> dict[str, Any]:
    """A package reading in the pre-check script's record layout."""

    return {
        "path_lengths": list(statistics.path_lengths),
        "delta": statistics.delta,
        "signed_delta": statistics.signed_difference,
        "negative_steps": statistics.zeroed_steps,
        "squared_net": list(statistics.squared_net),
        "angle": statistics.angle,
        "cosine": statistics.cosine,
        "cosine_clipped": statistics.cosine_clipped,
        "shape": statistics.shape,
        "shape_projected": statistics.shape_projected,
    }


def precheck_record(
    block: str, design_name: str, cell: str, replicate: int, comparison: Mapping[str, Any], reference: Any = None
) -> dict[str, Any]:
    """The pre-check's unit record, computed through the package's ``ls_mean_gram`` and ``gram_statistics``.

    It follows ``bias_corrected_trajectory_precheck.evaluate_unit`` step by
    step, with that script's dataset, design, population checkpoint and
    identity checks, and only the two estimator functions replaced.
    """

    from motco.simulations.diagnostics import geometry_from_means
    from motco.simulations.evaluation import build_simulation_trajectory_design
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor
    from motco.stats.corrected import gram_statistics, ls_mean_gram
    from motco.stats.trajectory import estimate_difference

    unit = lsc.Unit(design_name, cell, replicate)
    dataset = bc.unit_dataset(block, unit, comparison, reference)
    metadata = dataset.metadata
    preprocessor = fit_omics_preprocessor(dataset, lsc.LAYERS)
    features = concatenate_blocks(preprocessor.transform_dataset(dataset))
    if features.index.astype(str).tolist() != metadata["sample_id"].astype(str).tolist():
        raise AssertionError("The concatenated features are not in the metadata's sample order.")
    Y = features.to_numpy(dtype=float)
    design = build_simulation_trajectory_design(metadata)
    contrast = design.contrast

    deltas, angles, shapes = estimate_difference(
        Y, design.model_full, design.ls_means, contrast, orientation_estimator=bc.ORIENTATION_ESTIMATOR
    )
    harness = {"delta": float(deltas[0, 1]), "angle": float(angles[0, 1]), "shape": float(shapes[0, 1])}
    population_joint = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    ordered = _ordered_population(population_joint, design.group_levels, design.stage_levels)
    checkpoint = geometry_from_means(
        ordered, design.group_levels, design.stage_levels, orientation_estimator=bc.ORIENTATION_ESTIMATOR
    )
    population_harness = {"delta": checkpoint.delta, "angle": checkpoint.angle, "shape": checkpoint.shape}

    population = _script_statistics(gram_statistics(ordered @ ordered.T, contrast))
    pooled = ls_mean_gram(Y, design.model_full, design.ls_means)
    by_group = ls_mean_gram(Y, design.model_full, design.ls_means, strata=metadata["group"].astype(str).to_numpy())
    estimates = {
        "uncorrected": _script_statistics(gram_statistics(pooled.gram, contrast)),
        "corrected": _script_statistics(gram_statistics(pooled.corrected, contrast)),
        "corrected_group": _script_statistics(gram_statistics(by_group.corrected, contrast)),
    }
    identity = {
        "uncorrected": bc._identity(f"{unit.key} uncorrected", estimates["uncorrected"], harness),
        "population": bc._identity(f"{unit.key} population", population, population_harness),
    }
    groups, stages = metadata["group"].astype(str).to_numpy(), metadata["stage"].astype(str).to_numpy()
    return {
        "block": block,
        "design": design_name,
        "cell": cell,
        "replicate": replicate,
        "generator_seed": lsc.generator_seed(comparison["base_seed"], design_name, replicate),
        "n_samples": int(Y.shape[0]),
        "n_features": int(Y.shape[1]),
        "cell_sizes": _cell_sizes(groups, stages, design.group_levels, design.stage_levels),
        "population": population,
        "population_harness": population_harness,
        "traces": {
            "pooled": pooled.traces[0],
            "group": list(by_group.traces),
            "noise_net": [bc._squared_distance(pooled.noise, rows[0], rows[-1]) for rows in contrast],
        },
        "estimates": estimates,
        "identity": identity,
    }


def _reproduction_unit(unit: Unit, settings: Mapping[str, Any], reference: Any) -> dict[str, Any]:
    block, design_name = unit.design.split("/", 1)
    comparison = comparison_settings(settings)
    return {"precheck": precheck_record(block, design_name, unit.cell, unit.replicate, comparison, reference)}


_EXPORT_DIRS: dict[str, Path] = {}
_EXPORTS: dict[str, Any] = {}


def set_export_dirs(*, sead: Path | None = None, adni: Path | None = None, adni_contract: Any = None) -> None:
    """Where this process reads the exports from; the paths are not part of the settings, the file hashes are."""

    _EXPORT_DIRS.clear()
    _EXPORTS.clear()
    if sead is not None:
        _EXPORT_DIRS["sead"] = Path(sead)
    if adni is not None:
        _EXPORT_DIRS["adni"] = Path(adni)
    if adni_contract is not None:
        _EXPORTS["adni_contract"] = adni_contract


def _export(name: str, settings: Mapping[str, Any]) -> Any:
    """The export, loaded once per process and refused when its files are not the settings'."""

    if name not in _EXPORTS:
        if name not in _EXPORT_DIRS:
            raise SystemExit(f"The {name} export's directory was not given.")
        if name == "sead":
            loaded = load_sead(_EXPORT_DIRS[name])
        else:
            loaded = load_adni(_EXPORT_DIRS[name], _EXPORTS.get("adni_contract", aac.ADNI_CONTRACT))
        if dict(loaded.files) != dict(settings["exports"][name]["files"]):
            raise SystemExit(f"{_EXPORT_DIRS[name]} is not the export of the settings (file hashes differ).")
        _EXPORTS[name] = loaded
    return _EXPORTS[name]


def sead_unit_inputs(replicate: int, settings: Mapping[str, Any], export: Any) -> dict[str, Any]:
    """One SEA-AD unit: the case study's dataset under a within-stage label draw, and its analysis inputs."""

    from motco.analysis import OmicsBlock, TrajectoryAnalysisParams, TrajectoryDataset, _trajectory_inputs

    labels_settings = settings["exports"]["sead"]["labels"]
    labels, redraws = pc.draw_labels(
        export.real_labels,
        export.stages,
        export.stage_order,
        int(labels_settings["base_seed"]),
        str(labels_settings["stream"]),
        int(replicate),
    )
    metadata = export.metadata.copy()
    metadata[export.group_col] = np.asarray(labels).astype(str)
    dataset = TrajectoryDataset(
        blocks=[OmicsBlock(name, export.blocks[name], "identity") for name in pc.BLOCKS],
        metadata=metadata,
        sample_col=export.sample_col,
        group_col=export.group_col,
        stage_col=export.stage_col,
        stage_order=list(export.stage_order),
        covariate_cols=list(pc.COVARIATES),
        missing_covariates=pc.MISSING_COVARIATES,
    )
    seed = pc.labels_seed(int(labels_settings["base_seed"]), str(labels_settings["stream"]), int(replicate), 0)
    return {
        "inputs": _trajectory_inputs(dataset, TrajectoryAnalysisParams()),
        "groups": metadata[export.group_col].astype(str).to_numpy(),
        "stages": metadata[export.stage_col].astype(str).to_numpy(),
        "seeds": {"labels": seed},
        "redraws": {"labels": int(redraws)},
        "table": export.group_stage_sizes(np.asarray(labels).astype(str)),
    }


def adni_unit_inputs(point: str, replicate: int, settings: Mapping[str, Any], cohort: Any) -> dict[str, Any]:
    """One ADNI unit: the anchor's participants and labels at this design point and replicate."""

    from motco.analysis import TrajectoryAnalysisParams, _trajectory_inputs

    built = aac.build_unit(cohort, settings["exports"]["adni"]["anchor"], point, int(replicate))
    contract = cohort.contract
    dataset = aac.make_dataset(built["blocks"], built["metadata"], contract)
    return {
        "built": built,
        "inputs": _trajectory_inputs(dataset, TrajectoryAnalysisParams()),
        "groups": built["metadata"][contract.group_col].astype(str).to_numpy(),
        "stages": built["metadata"][contract.stage_col].astype(str).to_numpy(),
        "seeds": {key: int(value) for key, value in built["seeds"].items() if key in ("subsample", "labels")},
        "redraws": {"subsample": int(built["subsample_redraws"]), "labels": int(built["label_redraws"])},
        "table": built["table"],
    }


def _real_noise_unit(unit: Unit, settings: Mapping[str, Any]) -> dict[str, Any]:
    entry = design_entry(settings, unit.family, unit.design)
    if entry["export"] == "sead":
        prepared = sead_unit_inputs(unit.replicate, settings, _export("sead", settings))
    else:
        prepared = adni_unit_inputs(entry["point"], unit.replicate, settings, _export("adni", settings))
    inputs = prepared["inputs"]
    Y = inputs.features.to_numpy(dtype=float)
    readings = read_traces(
        Y, inputs.model_full, inputs.ls_means, inputs.design.contrast, prepared["groups"], prepared["stages"]
    )
    # Seeds, counts and statistics only: no identifier, label vector or sample-level value.
    return {
        "seeds": prepared["seeds"],
        "redraws": prepared["redraws"],
        "n_samples": int(Y.shape[0]),
        "n_features": int(Y.shape[1]),
        "cell_sizes": [[int(value) for value in row] for row in prepared["table"]],
        "truth": dict(NULL_TRUTH),
        "readings": {DESIGN_MODEL: readings},
    }


_REFERENCE: Any = None


def _reference() -> Any:
    global _REFERENCE
    if _REFERENCE is None:
        from motco.simulations.reference import load_reference

        _REFERENCE = load_reference()
    return _REFERENCE


_ROW_INDEX = re.compile(r"\b([Rr])ow \d+")


def error_text(exc_message: str, profile: str) -> str:
    """A failure's message; on real noise without the row position, which points at one sample of the unit."""

    return _ROW_INDEX.sub(r"\1ow <masked>", exc_message) if profile == "real_noise" else exc_message


def evaluate_unit(unit: Unit, settings: Mapping[str, Any]) -> dict[str, Any]:
    """One unit's record; a failure is recorded with its error and does not raise."""

    start = perf_counter()
    base = {
        "profile": settings["profile"],
        "family": unit.family,
        "design": unit.design,
        "cell": unit.cell,
        "replicate": unit.replicate,
        "settings_hash": lsc.settings_hash(settings),
    }
    try:
        if settings["profile"] == "real_noise":
            body = _real_noise_unit(unit, settings)
        elif unit.family == "reproduction":
            body = _reproduction_unit(unit, settings, _reference())
        elif unit.family == "covariates":
            body = _covariate_unit(unit, settings, _reference())
        else:
            body = _simulated_unit(unit, settings, _reference())
    except Exception as exc:  # noqa: BLE001 - a failing unit is recorded and the shard continues
        return {
            **base,
            "status": "failed",
            "error_type": type(exc).__name__,
            "error_message": error_text(str(exc), settings["profile"]),
            "seconds": perf_counter() - start,
        }
    return {**base, "status": "completed", **body, "seconds": perf_counter() - start}


# ── Persistence, resume and the run ──────────────────────────────────────────


def shard_path(directory: Path, index: int, count: int) -> Path:
    return Path(directory) / "records" / f"shard_{index:03d}_of_{count:03d}.jsonl"


def record_key(record: Mapping[str, Any]) -> tuple[str, str, str, int]:
    return (str(record["family"]), str(record["design"]), str(record["cell"]), int(record["replicate"]))


def shard_units(units: Sequence[Unit], index: int, count: int) -> list[Unit]:
    """Round-robin over the profile's whole enumeration, so a unit's shard does not depend on the families run."""

    return [unit for position, unit in enumerate(units) if position % count == index]


_WORKER_SETTINGS: Mapping[str, Any] | None = None


def _init_worker(settings: Mapping[str, Any], export_dirs: Mapping[str, Path], adni_contract: Any) -> None:
    global _WORKER_SETTINGS
    _WORKER_SETTINGS = settings
    set_export_dirs(sead=export_dirs.get("sead"), adni=export_dirs.get("adni"), adni_contract=adni_contract)


def _work(unit: Unit) -> dict[str, Any]:
    assert _WORKER_SETTINGS is not None
    return evaluate_unit(unit, _WORKER_SETTINGS)


def run_shard(
    directory: Path,
    settings: Mapping[str, Any],
    index: int,
    count: int,
    *,
    families: Sequence[str] | None = None,
    limit: int | None = None,
    workers: int = 1,
) -> int:
    """Evaluate this shard's missing units of the selected families; returns how many were evaluated."""

    path = shard_path(directory, index, count)
    path.parent.mkdir(parents=True, exist_ok=True)
    done: dict[tuple[str, str, str, int], Mapping[str, Any]] = {}
    for record in lsc.read_records([path]) if path.exists() else []:
        done[record_key(record)] = record
    # Rewrite the shard with one whole record per unit, so a line torn by an interruption is re-run.
    with path.open("w", encoding="utf-8") as handle:
        for key in sorted(done):
            handle.write(lsc._line(done[key]))
    selected = None if families is None else set(families)
    if selected is not None:
        enumerate_units(settings, sorted(selected))  # refuses an unknown family
    pending = [
        unit
        for unit in shard_units(enumerate_units(settings), index, count)
        if unit.key not in done and (selected is None or unit.family in selected)
    ]
    if limit is not None:
        pending = pending[:limit]

    def write(position: int, record: Mapping[str, Any]) -> None:
        with path.open("a", encoding="utf-8") as handle:
            handle.write(lsc._line(record))
            handle.flush()
        if position % 50 == 0 or position == len(pending):
            done_now = f"{position}/{len(pending)} {record_key(record)}"
            print(f"[shard {index}/{count}] {done_now}", file=sys.stderr, flush=True)

    if workers <= 1:
        for position, unit in enumerate(pending, start=1):
            write(position, evaluate_unit(unit, settings))
    else:
        initargs = (settings, dict(_EXPORT_DIRS), _EXPORTS.get("adni_contract"))
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=initargs) as pool:
            futures = [pool.submit(_work, unit) for unit in pending]
            for position, future in enumerate(as_completed(futures), start=1):
                write(position, future.result())
    return len(pending)


def collect_records(directory: Path) -> tuple[list[dict[str, Any]], int]:
    """One record per unit over every shard file (the last one read wins) and the number of duplicates."""

    paths = sorted((Path(directory) / "records").glob("shard_*_of_*.jsonl"))
    by_key: dict[tuple[str, str, str, int], dict[str, Any]] = {}
    duplicates = 0
    for record in lsc.read_records(paths):
        key = record_key(record)
        duplicates += key in by_key
        by_key[key] = record
    return list(by_key.values()), duplicates


# ── Merge: the tables ────────────────────────────────────────────────────────


def _array(values: Iterable[Any]) -> np.ndarray:
    return np.array([np.nan if value is None else float(value) for value in values], dtype=float)


def _finite(values: np.ndarray) -> np.ndarray:
    return values[np.isfinite(values)]


def _median(values: np.ndarray) -> float | None:
    finite = _finite(values)
    return float(np.median(finite)) if finite.size else None


def _mean(values: np.ndarray) -> float | None:
    finite = _finite(values)
    return float(np.mean(finite)) if finite.size else None


def _sd(values: np.ndarray) -> float | None:
    finite = _finite(values)
    return float(np.std(finite, ddof=1)) if finite.size > 1 else None


def _rmse(values: np.ndarray) -> float | None:
    finite = _finite(values)
    return float(np.sqrt(np.mean(finite**2))) if finite.size else None


def statistic_entry(reading: Mapping[str, Any], statistic: str) -> Mapping[str, Any]:
    """One statistic's mapping (uncorrected, corrected, resolved, interval) in a trace's reading."""

    if statistic == "path_length_first":
        return reading["groups"][0]["path_length"]
    if statistic == "path_length_second":
        return reading["groups"][1]["path_length"]
    return reading[statistic]


def truth_value(truth: Mapping[str, Any], statistic: str) -> float | None:
    if statistic == "path_length_first":
        lengths = truth.get("path_lengths")
        return None if lengths is None else lengths[0]
    if statistic == "path_length_second":
        lengths = truth.get("path_lengths")
        return None if lengths is None else lengths[1]
    return truth.get(statistic)


def miss_tolerance(statistic: str, truth: float) -> float:
    if statistic == "angle":
        return MISS_TOLERANCE["angle"]
    if statistic == "shape":
        return MISS_TOLERANCE["shape"]
    return MISS_TOLERANCE["length"] * max(abs(truth), 1.0)


def _unit_columns(units: Sequence[Mapping[str, Any]], model: str, trace: str, statistic: str) -> dict[str, np.ndarray]:
    """Per-unit arrays of one statistic under one model and trace; unresolved estimates are NaN."""

    entries = [statistic_entry(unit["readings"][model][trace], statistic) for unit in units]
    truth = _array(truth_value(unit["truth"], statistic) for unit in units)
    resolved = np.array([bool(entry["resolved"]) for entry in entries], dtype=bool)
    corrected = _array(entry["corrected"] if entry["resolved"] else None for entry in entries)
    lower = _array(entry["interval"][0] if entry["resolved"] else None for entry in entries)
    upper = _array(entry["interval"][1] if entry["resolved"] else None for entry in entries)
    tolerance = np.array([miss_tolerance(statistic, value) if np.isfinite(value) else np.nan for value in truth])
    with np.errstate(invalid="ignore"):
        miss = resolved & np.isfinite(truth) & ((truth < lower - tolerance) | (truth > upper + tolerance))
    return {
        "truth": truth,
        "uncorrected": _array(entry["uncorrected"] for entry in entries),
        "resolved": resolved,
        "corrected": corrected,
        "width": upper - lower,
        "miss": miss,
    }


def _grouped(records: Iterable[Mapping[str, Any]]) -> dict[tuple[str, str, str], list[Mapping[str, Any]]]:
    """Completed records with readings, by (family, design, cell), each in replicate order."""

    grouped: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for record in records:
        if record.get("status") == "completed" and "readings" in record:
            grouped.setdefault((record["family"], record["design"], record["cell"]), []).append(record)
    for units in grouped.values():
        units.sort(key=lambda record: int(record["replicate"]))
    return grouped


def _designs(settings: Mapping[str, Any]) -> list[tuple[str, Mapping[str, Any]]]:
    return [
        (family, entry)
        for family in family_order(settings)
        if family != "reproduction"
        for entry in settings["families"][family]["designs"]
    ]


def estimate_table(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """One row per family, design, cell, model, trace and statistic, in the settings' order."""

    grouped = _grouped(records)
    rows: list[dict[str, Any]] = []
    for family, entry in _designs(settings):
        for cell in entry["cells"]:
            units = grouped.get((family, entry["name"], cell), [])
            for model in entry["models"]:
                for trace in TRACES:
                    for statistic in TABLE_STATISTICS:
                        columns = _unit_columns(units, model, trace, statistic)
                        error = columns["corrected"] - columns["truth"]
                        uncorrected_error = columns["uncorrected"] - columns["truth"]
                        known = bool(np.isfinite(columns["truth"]).any())
                        resolved = int(columns["resolved"].sum())
                        misses = int(columns["miss"].sum()) if known else None
                        rows.append(
                            {
                                "profile": settings["profile"],
                                "family": family,
                                "design": entry["name"],
                                "cell": cell,
                                "model": model,
                                "trace": trace,
                                "statistic": statistic,
                                "units": len(units),
                                "resolved": resolved,
                                "truth_median": _median(columns["truth"]),
                                "uncorrected_error_median": _median(uncorrected_error),
                                "uncorrected_error_mean": _mean(uncorrected_error),
                                "uncorrected_abs_error_median": _median(np.abs(uncorrected_error)),
                                "error_median": _median(error),
                                "error_mean": _mean(error),
                                "error_sd": _sd(error),
                                "error_rmse": _rmse(error),
                                "abs_error_median": _median(np.abs(error)),
                                "misses": misses,
                                "miss_rate": None if misses is None or not resolved else misses / resolved,
                                "width_median": _median(columns["width"]),
                            }
                        )
    return rows


def measurement_table(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The measurement criterion's readings: the pooled angle against the uncorrected one, per ``equal`` cell."""

    from scipy.stats import wilcoxon

    grouped = _grouped(records)
    rows = []
    for family, entry in _designs(settings):
        if family != "equal":
            continue
        for cell in entry["cells"]:
            units = grouped.get((family, entry["name"], cell), [])
            columns = _unit_columns(units, DESIGN_MODEL, MEASUREMENT_TRACE, "angle")
            error = columns["corrected"] - columns["truth"]
            uncorrected_error = columns["uncorrected"] - columns["truth"]
            available = np.isfinite(error) & np.isfinite(uncorrected_error)
            paired = np.abs(error[available]) - np.abs(uncorrected_error[available])
            p_value = float(wilcoxon(paired, alternative="less").pvalue) if np.any(paired != 0) else 1.0
            rows.append(
                {
                    "family": family,
                    "design": entry["name"],
                    "cell": cell,
                    "trace": MEASUREMENT_TRACE,
                    "units": len(units),
                    "resolved": int(columns["resolved"].sum()),
                    "error_median": _median(error),
                    "uncorrected_error_median": _median(uncorrected_error),
                    "paired_abs_error_difference_median": float(np.median(paired)) if paired.size else None,
                    "wilcoxon_p_less": p_value if paired.size else None,
                }
            )
    return rows


def trace_comparison_table(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Each trace's bias, spread, width and misses on the units where all three traces are resolved."""

    grouped = _grouped(records)
    rows = []
    for family, entry in _designs(settings):
        for cell in entry["cells"]:
            units = grouped.get((family, entry["name"], cell), [])
            for model in entry["models"]:
                for statistic in JUDGED_STATISTICS:
                    by_trace = {trace: _unit_columns(units, model, trace, statistic) for trace in TRACES}
                    common = np.ones(len(units), dtype=bool)
                    for columns in by_trace.values():
                        common &= columns["resolved"]
                    row: dict[str, Any] = {
                        "profile": settings["profile"],
                        "family": family,
                        "design": entry["name"],
                        "cell": cell,
                        "model": model,
                        "statistic": statistic,
                        "units": len(units),
                        "common_resolved": int(common.sum()),
                    }
                    for trace, columns in by_trace.items():
                        error = (columns["corrected"] - columns["truth"])[common]
                        known = bool(np.isfinite(columns["truth"]).any())
                        row[f"{trace}_error_mean"] = _mean(error)
                        row[f"{trace}_error_sd"] = _sd(error)
                        row[f"{trace}_width_median"] = _median(columns["width"][common])
                        row[f"{trace}_misses"] = int(columns["miss"][common].sum()) if known else None
                    rows.append(row)
    return rows


def accounting(
    records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any], *, duplicates: int
) -> dict[str, Any]:
    """Expected, complete, failed and missing units per family, with the recorded time."""

    expected: dict[str, set[tuple[str, str, str, int]]] = {}
    for unit in enumerate_units(settings):
        expected.setdefault(unit.family, set()).add(unit.key)
    recorded: dict[str, dict[tuple[str, str, str, int], Mapping[str, Any]]] = {}
    for record in records:
        recorded.setdefault(str(record["family"]), {})[record_key(record)] = record
    families: dict[str, Any] = {}
    failures: list[dict[str, Any]] = []
    for family, keys in expected.items():
        own = {key: record for key, record in recorded.get(family, {}).items() if key in keys}
        failed = [record for record in own.values() if record.get("status") != "completed"]
        seconds = [float(record.get("seconds") or 0.0) for record in own.values()]
        failures.extend(
            {
                "family": family,
                "design": record["design"],
                "cell": record["cell"],
                "replicate": record["replicate"],
                "error_type": record.get("error_type"),
                "error_message": error_text(str(record.get("error_message")), settings["profile"]),
            }
            for record in failed
        )
        families[family] = {
            "expected_units": len(keys),
            "recorded_units": len(own),
            "completed_units": len(own) - len(failed),
            "failed_units": len(failed),
            "missing_units": len(keys) - len(own),
            "seconds_median": float(np.median(seconds)) if seconds else None,
            "core_hours": sum(seconds) / 3600.0,
        }
    unexpected = sum(
        1 for family, own in recorded.items() for key in own if key not in expected.get(family, set())
    )
    return {
        "settings_hash": lsc.settings_hash(settings),
        "profile": settings["profile"],
        "replicate_cap": settings.get("replicate_cap"),
        "expected_units": sum(len(keys) for keys in expected.values()),
        "recorded_units": sum(block["recorded_units"] for block in families.values()),
        "completed_units": sum(block["completed_units"] for block in families.values()),
        "failed_units": sum(block["failed_units"] for block in families.values()),
        "missing_units": sum(block["missing_units"] for block in families.values()),
        "duplicate_records": int(duplicates),
        "unexpected_records": int(unexpected),
        "core_hours": sum(block["core_hours"] for block in families.values()),
        "families": families,
        "failures": failures,
        "complete": bool(
            not duplicates and not unexpected and all(block["missing_units"] == 0 for block in families.values())
        ),
    }


#: Keys a record may never hold: identifiers, label vectors, memberships or sample-level values.
FORBIDDEN_KEYS: tuple[str, ...] = ("rows", "labels", "sample_ids", "donor_id", "rid", "metadata", "blocks", "features")


def forbidden_keys(payload: Any) -> list[str]:
    """Every forbidden key in a record, at any depth (``seeds.labels`` is a seed, not a label vector)."""

    found: list[str] = []
    if isinstance(payload, Mapping):
        for key, value in payload.items():
            if key in FORBIDDEN_KEYS and not isinstance(value, (int, float, type(None))):
                found.append(str(key))
            found.extend(forbidden_keys(value))
    elif isinstance(payload, list):
        for value in payload:
            found.extend(forbidden_keys(value))
    return found


def rebuilt_precheck_table(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> str:
    """The pre-check's ``cell_table.csv`` rebuilt from the reproduction records, as the script writes it."""

    import io

    by_key = {
        record_key(record): record["precheck"]
        for record in records
        if record["family"] == "reproduction" and record.get("status") == "completed"
    }
    comparison = comparison_settings(settings)
    replicates = int(settings["families"]["reproduction"]["replicates"])
    ordered = []
    for block, design, cell, replicate in bc.enumerate_jobs(comparison, replicates):
        key = ("reproduction", f"{block}/{design}", cell, replicate)
        if key in by_key:
            ordered.append(by_key[key])
    handle = io.StringIO()
    writer = csv.DictWriter(handle, fieldnames=list(bc.TABLE_COLUMNS), lineterminator="\n")
    writer.writeheader()
    for row in bc.cell_table(ordered):
        writer.writerow({column: bc._csv_value(row[column]) for column in bc.TABLE_COLUMNS})
    return handle.getvalue()


def reproduction_record(
    records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any], *, repo: Path = REPO
) -> tuple[dict[str, Any], str]:
    """Whether the rebuilt pre-check table equals the committed one byte for byte, and the rebuilt table."""

    relative = str(PRECHECK_DIR.relative_to(REPO) / "cell_table.csv")
    committed = (Path(repo) / relative).read_bytes()
    rebuilt = rebuilt_precheck_table(records, settings).encode("utf-8")
    committed_lines, rebuilt_lines = committed.decode("utf-8").splitlines(), rebuilt.decode("utf-8").splitlines()
    differing = [
        index for index, (left, right) in enumerate(zip(committed_lines, rebuilt_lines)) if left != right
    ]
    expected = len(
        [1 for unit in enumerate_units(settings, ["reproduction"])]
    )
    completed = sum(
        1 for record in records if record["family"] == "reproduction" and record.get("status") == "completed"
    )
    payload = {
        "committed_file": relative,
        "committed_sha256": hashlib.sha256(committed).hexdigest(),
        "rebuilt_sha256": hashlib.sha256(rebuilt).hexdigest(),
        "reproduced": bool(committed == rebuilt),
        "expected_units": expected,
        "completed_units": completed,
        "committed_rows": len(committed_lines) - 1,
        "rebuilt_rows": len(rebuilt_lines) - 1,
        "differing_lines": differing[:20],
        "replicate_cap": settings.get("replicate_cap"),
    }
    return payload, rebuilt.decode("utf-8")


def merge(out_dir: Path, profile: str, *, repo: Path = REPO) -> dict[str, Any]:
    """Write the profile's accounting, tables and (for ``simulation``) the reproduction record."""

    directory = profile_dir(out_dir, profile)
    settings = lsc.load_settings(directory)
    check_parent_files(settings, repo=repo)
    records, duplicates = collect_records(directory)
    leaked = [key for record in records for key in forbidden_keys(record)]
    if leaked:
        raise SystemExit(f"Records hold sample-level keys {sorted(set(leaked))}; refusing to merge.")
    summary = accounting(records, settings, duplicates=duplicates)
    lsc._write_json(directory / "accounting.json", summary)
    lsc._write_csv(directory / "estimate_table.csv", estimate_table(records, settings), ESTIMATE_COLUMNS)
    lsc._write_csv(
        directory / "trace_comparison.csv", trace_comparison_table(records, settings), COMPARISON_COLUMNS
    )
    if profile == "simulation":
        lsc._write_csv(
            directory / "measurement_table.csv", measurement_table(records, settings), MEASUREMENT_COLUMNS
        )
        reproduction, table = reproduction_record(records, settings, repo=repo)
        lsc._write_json(directory / "reproduction.json", reproduction)
        (directory / "precheck_cell_table.csv").write_text(table, encoding="utf-8")
        summary = {**summary, "reproduced": reproduction["reproduced"]}
    return summary


# ── Decide (pure functions over the merged tables) ───────────────────────────


def _number(value: Any) -> float | None:
    if value is None or value == "":
        return None
    return float(value)


def _count(value: Any) -> int | None:
    number = _number(value)
    return None if number is None else int(number)


def _select(rows: Iterable[Mapping[str, Any]], **where: Any) -> list[Mapping[str, Any]]:
    return [row for row in rows if all(str(row.get(key)) == str(value) for key, value in where.items())]


def reproduction_reading(
    simulation: Mapping[str, Any] | None, real_noise: Mapping[str, Any] | None
) -> dict[str, Any]:
    """Step 1: the pre-check's table rebuilt, and both profiles complete."""

    reproduced = bool(simulation and (simulation.get("reproduction") or {}).get("reproduced"))
    complete = {
        name: bool(profile and (profile.get("accounting") or {}).get("complete"))
        for name, profile in (("simulation", simulation), ("real_noise", real_noise))
    }
    capped = [
        name
        for name, profile in (("simulation", simulation), ("real_noise", real_noise))
        if profile and (profile.get("accounting") or {}).get("replicate_cap") is not None
    ]
    return {
        "reproduced": reproduced,
        "complete": complete,
        "replicate_capped_profiles": capped,
        "holds": bool(reproduced and all(complete.values()) and not capped),
    }


def measurement_reading(rows: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Step 2: the pre-check's rule on the eight 45° feature-reweighting cells of ``n200`` and ``seaad``."""

    level = MEASUREMENT_LEVEL / (len(MEASUREMENT_DESIGNS) * len(MEASUREMENT_CELLS))
    cells: dict[str, dict[str, Any]] = {}
    failures: list[dict[str, str]] = []
    for design in MEASUREMENT_DESIGNS:
        for cell in MEASUREMENT_CELLS:
            found = _select(rows, family="equal", design=design, cell=cell, trace=MEASUREMENT_TRACE)
            name = f"{design}/{cell}"
            if len(found) != 1:
                cells[name] = {"status": "unavailable", "measures": False}
                failures.append({"cell": name, "condition": "unavailable"})
                continue
            row = found[0]
            units, resolved = _count(row["units"]) or 0, _count(row["resolved"]) or 0
            error, paired, p_value = (
                _number(row["error_median"]),
                _number(row["paired_abs_error_difference_median"]),
                _number(row["wilcoxon_p_less"]),
            )
            conditions = {
                "resolved": bool(units and resolved >= MEASUREMENT_RESOLVED_SHARE * units),
                "bias": bool(error is not None and abs(error) <= MEASUREMENT_MARGIN_DEGREES),
                "gain": bool(paired is not None and p_value is not None and paired < 0.0 and p_value < level),
            }
            cells[name] = {
                "units": units,
                "resolved": resolved,
                "error_median": error,
                "uncorrected_error_median": _number(row["uncorrected_error_median"]),
                "paired_abs_error_difference_median": paired,
                "wilcoxon_p_less": p_value,
                "passes": conditions,
                "measures": all(conditions.values()),
            }
            failures.extend({"cell": name, "condition": key} for key, passed in conditions.items() if not passed)
    return {
        "trace": MEASUREMENT_TRACE,
        "level": level,
        "margin_degrees": MEASUREMENT_MARGIN_DEGREES,
        "resolved_share": MEASUREMENT_RESOLVED_SHARE,
        "cells": cells,
        "failures": failures,
        "holds": bool(cells) and all(cell["measures"] for cell in cells.values()),
    }


def coverage_reading(rows: Sequence[Mapping[str, Any]], trace: str, family: str) -> dict[str, Any]:
    """Step 3 for one trace and family: the miss counts under the count-plus-ceiling rule."""

    model = JUDGED_MODEL.get(family, DESIGN_MODEL)
    members = [
        row
        for row in rows
        if row["family"] == family
        and row["trace"] == trace
        and row["statistic"] in JUDGED_STATISTICS
        and row["model"] == model
    ]
    observations, set_aside = [], []
    for row in members:
        resolved, misses = _count(row["resolved"]) or 0, _count(row["misses"])
        reading = {
            "design": row["design"],
            "cell": row["cell"],
            "statistic": row["statistic"],
            "units": _count(row["units"]),
            "n_available": resolved,
            "n_rejected": misses,
        }
        if resolved < MIN_RESOLVED or misses is None:
            set_aside.append(reading)
        else:
            observations.append(reading)
    judgement = grade.judge_rates(observations) if observations else None
    status = "unread" if judgement is None else ("holds" if judgement["holds"] else "fails")
    return {
        "trace": trace,
        "family": family,
        "judged": family in TRACE_FAMILIES[trace],
        "status": status,
        "holds": status == "holds",
        "readings": len(observations),
        "set_aside": set_aside,
        "judgement": judgement,
    }


def usefulness_reading(rows: Sequence[Mapping[str, Any]], trace: str) -> dict[str, Any]:
    """Step 4: the angle interval's median width against the real spread, on ``n200``'s 45° cells."""

    from scipy.stats import norm

    z = float(norm.ppf(0.5 + LEVEL / 2.0))
    cells: dict[str, dict[str, Any]] = {}
    for cell in USEFULNESS_CELLS:
        found = _select(
            rows, family="equal", design=USEFULNESS_DESIGN, cell=cell, model=DESIGN_MODEL, trace=trace,
            statistic="angle",
        )
        width = _number(found[0]["width_median"]) if len(found) == 1 else None
        spread = _number(found[0]["error_sd"]) if len(found) == 1 else None
        reference = None if spread is None else 2.0 * z * spread
        cells[cell] = {
            "width_median": width,
            "error_sd": spread,
            "real_spread_width": reference,
            "ratio": None if width is None or not reference else width / reference,
            "passes": bool(width is not None and reference is not None and width <= USEFULNESS_BOUND * reference),
        }
    holds = all(cell["passes"] for cell in cells.values())
    return {"trace": trace, "bound": USEFULNESS_BOUND, "cells": cells, "holds": holds}


def trace_label(coverage: Mapping[str, Mapping[str, Any]], useful: bool, trace: str) -> str:
    """Step 5: one label per trace, from the families it is judged in."""

    simulated = all(coverage[family]["holds"] for family in TRACE_FAMILIES[trace] if family != REAL_NOISE_FAMILY)
    real = bool(coverage[REAL_NOISE_FAMILY]["holds"])
    if simulated and real and useful:
        return "validated"
    if simulated and not real and useful:
        return "simulation_only"
    if simulated and not useful:
        return "uninformative"
    return "undercoverage"


def descriptive_tables(rows: Sequence[Mapping[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    """Tables written beside the verdict; none of them enters it."""

    def pick(row: Mapping[str, Any], *columns: str) -> dict[str, Any]:
        return {column: row[column] for column in columns}

    identity = ("profile", "family", "design", "cell", "model", "trace", "statistic")
    resolved = []
    for row in rows:
        units, count = _count(row["units"]) or 0, _count(row["resolved"]) or 0
        share = count / units if units else None
        resolved.append({**pick(row, *identity, "units", "resolved"), "resolved_share": share})
    uncorrected = [
        pick(
            row, *identity, "units", "truth_median", "uncorrected_error_median", "uncorrected_error_mean",
            "uncorrected_abs_error_median", "error_median", "abs_error_median",
        )
        for row in rows
        if row["trace"] == TRACES[0]
    ]
    return {
        "resolved_share": resolved,
        "uncorrected_error": uncorrected,
        "covariates_unadjusted": [dict(row) for row in rows if row["model"] == "no_covariates"],
        "real_noise_readings": [dict(row) for row in rows if row["family"] == REAL_NOISE_FAMILY],
    }


def decision(simulation: Mapping[str, Any] | None, real_noise: Mapping[str, Any] | None) -> dict[str, Any]:
    """The predeclared decision from the two profiles' merged tables.

    Each profile is a mapping with ``estimates`` (the estimate table's rows),
    ``accounting`` and ``settings_hash``; ``simulation`` also has
    ``measurement`` (the measurement table's rows) and ``reproduction``.
    """

    result: dict[str, Any] = {
        "driver": DRIVER,
        "rule_version": RULE_VERSION,
        "settings_hashes": {
            "simulation": simulation.get("settings_hash") if simulation else None,
            "real_noise": real_noise.get("settings_hash") if real_noise else None,
        },
    }
    reproduction = reproduction_reading(simulation, real_noise)
    result["reproduction"] = reproduction
    if not reproduction["holds"]:
        return {**result, "verdict": "reproduction_failed", "consequence": CONSEQUENCES["reproduction_failed"]}
    assert simulation is not None and real_noise is not None

    measurement = measurement_reading(simulation.get("measurement") or [])
    result["measurement"] = measurement
    if not measurement["holds"]:
        return {**result, "verdict": "no_measurement", "consequence": CONSEQUENCES["no_measurement"]}

    rows = [*simulation["estimates"], *real_noise["estimates"]]
    families = (*SIMULATED_JUDGED_FAMILIES, REAL_NOISE_FAMILY)
    coverage = {trace: {family: coverage_reading(rows, trace, family) for family in families} for trace in TRACES}
    usefulness = {trace: usefulness_reading(rows, trace) for trace in TRACES}
    labels = {trace: trace_label(coverage[trace], usefulness[trace]["holds"], trace) for trace in TRACES}
    reached = [label for label in TRACE_LABELS if label in labels.values()]
    best = reached[0]
    verdict = "estimates_validated" if best == "validated" else best
    return {
        **result,
        "coverage": coverage,
        "usefulness": usefulness,
        "labels": labels,
        "reportable_traces": [trace for trace in TRACES if labels[trace] == "validated"],
        "set_aside": [
            {"trace": trace, "family": family, **reading}
            for trace in TRACES
            for family in families
            for reading in coverage[trace][family]["set_aside"]
        ],
        "verdict": verdict,
        "consequence": CONSEQUENCES[verdict],
    }


def _read_csv(path: Path) -> list[dict[str, Any]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_profile(out_dir: Path, profile: str) -> dict[str, Any] | None:
    """A merged profile's tables, or ``None`` when it has not been merged."""

    directory = profile_dir(out_dir, profile)
    if not (directory / "accounting.json").exists():
        return None
    settings = lsc.load_settings(directory)
    check_parent_files(settings)
    loaded: dict[str, Any] = {
        "settings_hash": lsc.settings_hash(settings),
        "accounting": json.loads((directory / "accounting.json").read_text(encoding="utf-8")),
        "estimates": _read_csv(directory / "estimate_table.csv"),
    }
    if profile == "simulation":
        loaded["measurement"] = _read_csv(directory / "measurement_table.csv")
        loaded["reproduction"] = json.loads((directory / "reproduction.json").read_text(encoding="utf-8"))
    return loaded


def decide(out_dir: Path) -> dict[str, Any]:
    """Write ``corrected_estimates_decision.json`` and the descriptive tables from the merged profiles."""

    simulation, real_noise = load_profile(out_dir, "simulation"), load_profile(out_dir, "real_noise")
    result = decision(simulation, real_noise)
    lsc._write_json(Path(out_dir) / DECISION_NAME, result)
    rows = [*(simulation or {}).get("estimates", []), *(real_noise or {}).get("estimates", [])]
    for name, table in descriptive_tables(rows).items():
        if table:
            lsc._write_csv(Path(out_dir) / f"{name}.csv", table, list(table[0]))
    return result


# ── Entry point ──────────────────────────────────────────────────────────────


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="Evaluate a profile's units (resumable)")
    run.add_argument("--profile", choices=PROFILES, required=True)
    run.add_argument("--out-dir", type=Path, required=True)
    run.add_argument("--family", action="append", default=None, help="Run only this family (repeatable)")
    run.add_argument("--shard", type=lsc.parse_shard, default=(0, 1), help="Run shard i of N (i/N; default 0/1)")
    run.add_argument("--workers", type=int, default=1, help="Worker processes (not part of the settings)")
    run.add_argument("--reps", type=int, default=None, help="Replicate cap, for a smoke in its own directory")
    run.add_argument("--limit", type=int, default=None, help="Evaluate at most this many pending units")
    run.add_argument("--sead-export", type=Path, default=None, help="SEA-AD cohort_30 export (real_noise)")
    run.add_argument("--adni-export", type=Path, default=None, help="ADNI metabolomics export (real_noise)")
    merge_command = commands.add_parser("merge", help="Write a profile's accounting and tables")
    merge_command.add_argument("--profile", choices=PROFILES, required=True)
    merge_command.add_argument("--out-dir", type=Path, required=True)
    decide_command = commands.add_parser("decide", help="Write the decision from the merged profiles")
    decide_command.add_argument("--out-dir", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "run":
        directory = profile_dir(args.out_dir, args.profile)
        if args.profile == "simulation":
            settings = simulation_settings(reps=args.reps)
        else:
            settings = real_noise_settings(sead_export=args.sead_export, adni_export=args.adni_export, reps=args.reps)
            set_export_dirs(sead=args.sead_export, adni=args.adni_export)
        check_parent_files(settings)
        ensure_settings(directory, settings)
        index, count = args.shard
        evaluated = run_shard(
            directory, settings, index, count, families=args.family, limit=args.limit, workers=args.workers
        )
        print(json.dumps({"profile": args.profile, "shard": f"{index}/{count}", "evaluated": evaluated}))
    elif args.command == "merge":
        print(json.dumps(lsc._jsonable(merge(args.out_dir, args.profile)), indent=1, sort_keys=True))
    else:
        result = decide(args.out_dir)
        print(json.dumps({"verdict": result["verdict"], "labels": result.get("labels")}, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
