#!/usr/bin/env python3
"""Dispersion diagnosis: whether the within-group draws' excess comes from fitting the stage space in sample.

The question is whether the excess that within-group draws leave under unequal group dispersion is produced by
fitting the stage space on the measured samples. The driver behind
``openspec/changes/dispersion-delta-excess-diagnosis/`` (spec ``dispersion-diagnosis-validation``, roadmap open
item 17). The group-dispersion run
(``group_dispersion_check``, ``results/group-dispersion-2026-11-24/``) read ``dispersion_excess``, and its
recorded within-group arm left ``delta``'s excess in place: draws that permute residuals within each group keep
each group's own dispersion and still reject. Its design (D7) guessed that the in-sample stage fit leans toward
the wider group's noise, so that group's path is longer in scores no residual permutation refits. This run tests
the guess on the same units. Every unit is a null unit.

**The designs** (base seed 2043, three stages, three blocks, the anchor cell only, 500 replicates, 999
permutations; s is the second group's noise scale and the share the first group's). Sixteen committed
group-dispersion designs, rerun at their names and seeds, each generator read from its profile's committed
``settings.json``: 8,000 units.

- ``control`` (equal dispersion, m = 15): ``n200``, ``n200_r0.8`` (``core``), ``n500_r0.8``,
  ``n200_delta0.5_r0.8``, ``band_n320_r0.8`` (``columns``).
- ``balanced`` (balanced groups at unequal dispersion, m = 21): ``n200_r0.5_s1.25``, ``n200_r0.5_s1.5``,
  ``n200_r0.5_s2`` (``core``), ``n80_r0.5_s2``, ``n500_r0.5_s2``, ``n200_delta0.5_r0.5_s2``,
  ``band_n320_r0.5_s2`` (``columns``).
- ``unbalanced`` (unequal groups at unequal dispersion, m = 12): ``n200_r0.8_s1.5``, ``n200_r0.8_s2``,
  ``n200_r0.2_s1.5``, ``n200_r0.2_s2`` (``core``).

**The unit** is the group-dispersion run's (``group_dispersion_check.evaluate_unit``, imported unchanged): the
univariate baseline's unit (one dataset, one cross-validated production fit, ``delta``, ``angle`` and ``shape``,
the split test, the interaction scan, the false-discovery reading and ``pca_matched``) and then the within-group
arm on a refit at the recorded rank. A unit's record equals that driver's for the same design, cell and
replicate, apart from the settings hash, the runtime and the ``diagnosis`` block added here.

**The diagnosis arms** (one ``diagnosis`` block per unit; a failure of one arm is recorded for that arm only):

- ``independent_within`` (judged) and ``independent_unrestricted`` (recorded). A second sample of the unit's
  population (``independent_dataset``: the generator's own steps for the unit's parameters and seed, the
  differential indicators, plant and cell sizes from the unit's stream and both groups' noise from a generator
  seeded by ``basis_seed``, the comparison's hash on the base seed, the design, ``"basis"`` and the replicate)
  is fitted by production at the unit's recorded rank with no cross-validation, under its own pooled
  preprocessing. The unit's pooled-standardized features are projected by that fit's ``transform``, and
  ``delta``, ``angle`` and ``shape`` are read under ``RRPP(..., strata=<group positions>)`` and under one
  stratum (unrestricted draws) at the unit's RRPP seed with the parent's reading helper
  (``group_dispersion_check.strata_reading``) and the harness's p-value rule.
- ``refit_within`` (recorded): the production statistics against a null that refits the stage space in every
  draw. The reduced model (group and stage) is fitted to the unit's pooled-standardized features; each draw
  permutes its residuals within group with the indices ``RRPP(..., strata=<group positions>)`` draws at the
  unit's seed, ``motco.stats.pls.fit_plsda_model`` is fitted to the draw's features and the stage labels at the
  recorded rank, and the statistics are read on its training scores. ``same_statistics`` checks that the fit of
  the unpermuted features gives the production record's statistics exactly; a unit where they differ is
  inconsistent for this arm only and leaves its rates.
- Per unit and basis (``own``: the unit's refit at its rank; ``independent``): each group's path length (the
  trajectory statistics' own LS means and size estimator, so their absolute difference is the basis's
  ``delta``) and within-cell dispersion (root mean within-cell variance, summed over coordinates).

**Parents.** ``settings.json``, ``rate_table.csv``, ``cell_table.csv`` and ``within_group_table.csv`` of the
``core`` and ``columns`` profiles under ``results/group-dispersion-2026-11-24/`` are bound by sha256; a changed
file is refused by name in ``run``, ``merge`` and ``decide``.

Subcommands (outputs under ``--out-dir``):

- ``run`` — (a shard of) the units into ``records/shard_<i>_of_<N>.jsonl``; ``settings.json`` holds the
  settings and their hash, a resume or merge under other settings exits naming the differing keys, and a resume
  skips complete units.
- ``merge`` — ``rate_table.csv`` (the parent's rows, the within-group rows and the rows
  ``independent_within_<statistic>``, ``independent_unrestricted_<statistic>`` and ``refit_within_<statistic>``
  under ``p < alpha``), ``cell_table.csv``, ``within_group_table.csv``, ``diagnosis_table.csv`` (per design:
  units, parent completions, the own refit's completions and failures, each new arm's completions and failures,
  inconsistent refits), ``path_table.csv`` (per design and basis: the second group's path length over the
  first's minus one — mean, median and share above zero — the median within-cell dispersion ratio and the mean
  path length), ``accounting.json`` and ``reproduction.json`` (every design against its profile's committed
  ``rate_table.csv`` and ``within_group_table.csv``, exact on available and rejected counts for every parent arm
  on the anchor, every differing row with both counts).
- ``decide`` — ``dispersion_diagnosis_decision.json`` (rule version 1), from the merged aggregates alone: the
  gate ``reproduction_failed``; size of ``independent_within``'s ``delta``, ``angle`` and ``shape`` at p < 0.05
  in three families under the stage-span paper grade's count-plus-ceiling rule (``judge_rates``, imported
  unchanged): ``control`` (m = 15), ``balanced`` (m = 21) and ``unbalanced`` (m = 12); a reading with fewer
  than 450 available units is unavailable and fails its family. The verdict, the first that applies:
  ``reproduction_failed`` | ``reference_failed`` | ``excess_remains`` | ``unbalanced_excess_remains`` |
  ``in_sample_fit``, with its consequence. Beside it, never changing it: the in-sample within-group arm's label
  on the same families, every design's counts on both bases, the path table, a label per family for every
  recorded arm (``production``, ``scan``, ``fdr``, ``total``, ``span``, ``complement``, ``pca_matched``,
  ``independent_unrestricted`` and ``refit_within``), the selected rank and held-out AUROC by design, and every
  arm's rate.

With ``--workers`` above 1, pin BLAS to one thread per process
(``OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1``).

Examples:

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

    # smoke
    python scripts/dispersion_diagnosis_check.py run --reps 2 --out-dir /tmp/dd --workers 8
    python scripts/dispersion_diagnosis_check.py merge --out-dir /tmp/dd
    python scripts/dispersion_diagnosis_check.py decide --out-dir /tmp/dd

    # one SLURM array task (scripts/dispersion_diagnosis_array.sbatch), then merge and decide
"""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from time import perf_counter
from typing import Any, Callable, Iterable, Mapping, Sequence

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import group_dispersion_check as gd  # noqa: E402  (the unit, the within-group arm and its reading, merge helpers)
import interaction_scan_check as isc  # noqa: E402  (the size observation of one rate row)
import latent_space_comparison as lsc  # noqa: E402  (seeds, settings binding, CSV)
import span_split_check as ssc  # noqa: E402  (parent loading, records, paths)
import stage_span_paper_grade_decision as grade  # noqa: E402  (the count-plus-ceiling rule)
import univariate_baseline_check as ubc  # noqa: E402  (the unit's fields and inputs, its tables)

sys.path.pop(0)

DRIVER = "dispersion_diagnosis_check"
DRIVER_VERSION = 1
RULE_VERSION = 1
PROFILE = "diagnosis"

BASE_SEED = gd.BASE_SEED
DEFAULT_PERMUTATIONS = gd.DEFAULT_PERMUTATIONS
DEFAULT_REPLICATES = 500
#: A judged reading with fewer available units is unavailable and fails its family.
MIN_AVAILABLE = 450

REPO = Path(__file__).resolve().parents[1]
PARENT_DIR = REPO / "results" / "group-dispersion-2026-11-24"
PARENT_PROFILES: tuple[str, ...] = gd.PROFILES
PARENT_TABLES: tuple[str, ...] = ("settings.json", "rate_table.csv", "cell_table.csv", "within_group_table.csv")
PARENT_FILE_NAMES: tuple[str, ...] = tuple(f"{profile}/{name}" for profile in PARENT_PROFILES
                                           for name in PARENT_TABLES)
PARENT_SOURCE = "group dispersion 2026-11-24, core and columns profiles"

CELLS = gd.COLUMN_CELLS
CELL = CELLS[0][0]

FAMILIES: tuple[str, ...] = ("control", "balanced", "unbalanced")
FAMILY_M_EXPECTED: dict[str, int] = {"control": 15, "balanced": 21, "unbalanced": 12}
#: design -> (parent profile, column, first-group share, second group's scale or None, family), in run order.
DESIGNS: dict[str, tuple[str, str, float, float | None, str]] = {
    "n200": ("core", "n200", 0.5, None, "control"),
    "n200_r0.8": ("core", "n200", 0.8, None, "control"),
    "n500_r0.8": ("columns", "n500", 0.8, None, "control"),
    "n200_delta0.5_r0.8": ("columns", "n200_delta0.5", 0.8, None, "control"),
    "band_n320_r0.8": ("columns", "band_n320", 0.8, None, "control"),
    "n200_r0.5_s1.25": ("core", "n200", 0.5, 1.25, "balanced"),
    "n200_r0.5_s1.5": ("core", "n200", 0.5, 1.5, "balanced"),
    "n200_r0.5_s2": ("core", "n200", 0.5, 2.0, "balanced"),
    "n80_r0.5_s2": ("columns", "n80", 0.5, 2.0, "balanced"),
    "n500_r0.5_s2": ("columns", "n500", 0.5, 2.0, "balanced"),
    "n200_delta0.5_r0.5_s2": ("columns", "n200_delta0.5", 0.5, 2.0, "balanced"),
    "band_n320_r0.5_s2": ("columns", "band_n320", 0.5, 2.0, "balanced"),
    "n200_r0.8_s1.5": ("core", "n200", 0.8, 1.5, "unbalanced"),
    "n200_r0.8_s2": ("core", "n200", 0.8, 2.0, "unbalanced"),
    "n200_r0.2_s1.5": ("core", "n200", 0.2, 1.5, "unbalanced"),
    "n200_r0.2_s2": ("core", "n200", 0.2, 2.0, "unbalanced"),
}

STATISTICS: tuple[str, ...] = gd.STATISTICS
ARM_RULE = ubc.RULE_STRICT
INDEPENDENT_WITHIN_ARMS: tuple[str, ...] = tuple(f"independent_within_{s}" for s in STATISTICS)
INDEPENDENT_UNRESTRICTED_ARMS: tuple[str, ...] = tuple(f"independent_unrestricted_{s}" for s in STATISTICS)
REFIT_ARMS: tuple[str, ...] = tuple(f"refit_within_{s}" for s in STATISTICS)
NEW_ARMS: tuple[str, ...] = (*INDEPENDENT_WITHIN_ARMS, *INDEPENDENT_UNRESTRICTED_ARMS, *REFIT_ARMS)
RATE_ARMS: tuple[str, ...] = (*gd.RATE_ARMS, *NEW_ARMS)
JUDGED_ARMS: tuple[str, ...] = INDEPENDENT_WITHIN_ARMS
IN_SAMPLE_ARMS: tuple[str, ...] = gd.WITHIN_ARMS
#: recorded arm -> its rate arms (one reading per design and rate arm in each family).
RECORDED_ARMS: dict[str, tuple[str, ...]] = {
    **{arm: (arm,) for arm in ("production", "scan", "fdr", "total", "span", "complement", "pca_matched")},
    "independent_unrestricted": INDEPENDENT_UNRESTRICTED_ARMS,
    "refit_within": REFIT_ARMS,
}
#: The counts reported per design: basis and draws -> its rate arms.
COUNT_ARMS: dict[str, tuple[str, ...]] = {
    "own_unrestricted": STATISTICS,
    "own_within": IN_SAMPLE_ARMS,
    "independent_within": INDEPENDENT_WITHIN_ARMS,
    "independent_unrestricted": INDEPENDENT_UNRESTRICTED_ARMS,
    "refit_within": REFIT_ARMS,
}
BASES: tuple[str, ...] = ("own", "independent")

DIAGNOSIS_COLUMNS: tuple[str, ...] = (
    *ubc.CELL_FIELDS, "units", "parent_completed", "own_completed", "own_failed", "independent_completed",
    "independent_failed", "refit_completed", "refit_failed", "refit_inconsistent",
)
PATH_COLUMNS: tuple[str, ...] = (
    *ubc.CELL_FIELDS, "basis", "units", "path_excess_mean", "path_excess_median", "path_excess_share_above_zero",
    "dispersion_ratio_median", "path_length_mean",
)
WITHIN_COUNT_COLUMNS: tuple[str, ...] = ("units", "parent_completed", "within_completed", "within_failed",
                                         "inconsistent")

VERDICTS: tuple[str, ...] = (
    "reproduction_failed", "reference_failed", "excess_remains", "unbalanced_excess_remains", "in_sample_fit",
)
_LIMIT = (
    " The readings hold for simulated Gaussian noise at 658 features, one scale applied to every feature of one "
    "group, three stages and no covariates, and every unit is a null unit, so no arm's power was read. The "
    "independent basis needs a second sample of the population, which no cohort has: it locates the excess and "
    "repairs nothing. The decision rule was written after a pre-check that saw rejection rates. No verdict changes "
    "what `motco analyze` or the harness runs."
)
CONSEQUENCES: dict[str, str] = {
    "reproduction_failed": (
        "Nothing is read: a design does not reproduce the group-dispersion run's committed counts, so the "
        "generator, the fit or the environment drifted. Find the drift before any rerun; a mismatch is diagnosed, "
        "never waived."
    ),
    "reference_failed": (
        "An independent basis does not hold size at equal dispersion, so it is no reference and nothing is read "
        "about the source of the excess. The roadmap records that an independent basis loses size at equal "
        "dispersion, and a diagnosis of that comes first; open item 17 stays open." + _LIMIT
    ),
    "excess_remains": (
        "The excess survives a basis the measured samples did not fit, so fitting the stage space on them is not "
        "its source, or not its only one. The documentation states that the guess is refuted or incomplete, with "
        "the families that failed on the independent basis and how much of the excess it removed; open item 17 "
        "stays open, narrowed to what the independent basis leaves." + _LIMIT
    ),
    "unbalanced_excess_remains": (
        "With balanced groups the excess is the in-sample fit's; with unequal groups something else remains under "
        "draws within group. The documentation states that the guess is incomplete, with the unbalanced designs "
        "that failed on the independent basis and how much of the excess it removed; open item 17 stays open, "
        "narrowed to what the independent basis leaves where the groups are unequal." + _LIMIT
    ),
    "in_sample_fit": (
        "On the same samples, draws and rank, the statistics hold size once the stage basis is fitted to another "
        "sample of the population: the excess under unequal group dispersion is produced by fitting the stage "
        "space on the measured samples. No permutation of residuals in a fixed fitted basis restores size; a "
        "repair must put the fit inside the null or take it off the measured samples. The documentation states "
        "this with both bases' rates by family and the path-length readings; roadmap open item 17 moves to Done "
        "and a new open item holds that repair, starting from the refit arm's recorded labels, with size, power "
        "and specificity to be read. Open item 3 notes that its full-space estimate has no fitted basis, so this "
        "term does not arise there, and that the per-group trace is still needed. The interpretability statement "
        "keeps its dispersion clause, since production is unchanged." + _LIMIT
    ),
}
DECISION_NAME = "dispersion_diagnosis_decision.json"


# ── Designs and seeds ────────────────────────────────────────────────────────


def design_entries() -> list[dict[str, Any]]:
    """The sixteen designs in run order, family-major."""

    return [{"design": name, "profile": profile, "column": column, "share": share, "scale": scale, "family": family}
            for name, (profile, column, share, scale, family) in DESIGNS.items()]


def basis_seed(base_seed: int, design: str, replicate: int) -> int:
    """The independent sample's noise stream: the comparison's hash on the base seed, the design, ``"basis"`` and
    the replicate, so it differs from every generator and RRPP seed."""

    return lsc._seed(base_seed, design, "basis", replicate)


# ── Parents ──────────────────────────────────────────────────────────────────


def parent_binding(parent_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    """The bound parent files and each profile's committed settings (hash-checked)."""

    directory = Path(parent_dir) if parent_dir is not None else PARENT_DIR
    committed: dict[str, dict[str, Any]] = {}
    hashes: dict[str, str] = {}
    for profile in PARENT_PROFILES:
        stored = ssc.load_parent(directory / profile)
        committed[profile] = stored["settings"]
        hashes[profile] = stored["hash"]
    files = ubc._bind(directory / name for name in PARENT_FILE_NAMES)
    binding = {"dir": ssc._display_path(directory), "files": files, "settings_hashes": hashes,
               "source": PARENT_SOURCE}
    return binding, committed


def _check_parent_units(committed: Mapping[str, Any], directory: Path) -> None:
    """A profile's committed units are the ones ``group_dispersion_check.unit_settings`` writes today.

    Rebuilding the committed unit settings from its own designs and cells must give them back exactly, so the
    units this driver builds with the same function differ from the parent's only in their designs, cells and
    grade.
    """

    units = committed["unit_settings"]
    replicates = {int(value) for value in units["replicates"].values()}
    if len(replicates) != 1:
        raise SystemExit(f"{directory}/settings.json: the parent's units run unequal replicates {sorted(replicates)}.")
    generators = {name: entry["generator"] for name, entry in units["units"]["designs"].items()}
    rebuilt = gd.unit_settings(generators, units["units"]["cells"], replicates=replicates.pop(),
                               permutations=int(units["permutations"]))
    rebuilt["designs"] = list(units["designs"])
    if ubc._canonical(rebuilt) != ubc._canonical(units):
        differing = lsc.settings_difference(ubc._canonical(units), ubc._canonical(rebuilt))
        shown = ", ".join(differing[:8]) + (f" and {len(differing) - 8} more" if len(differing) > 8 else "")
        raise SystemExit(f"{directory}/settings.json differs from the units group_dispersion_check writes in "
                         f"{shown}; its designs would not be read as the parent read them.")
    cells = [cell[0] for cell in units["units"]["cells"]]
    if CELL not in cells or [list(c) for c in units["units"]["cells"] if c[0] == CELL] != [list(CELLS[0])]:
        raise SystemExit(f"{directory}/settings.json: the parent's {CELL!r} cell is not {list(CELLS[0])}.")


def committed_generator(entry: Mapping[str, Any], committed: Mapping[str, Any], directory: Path) -> dict[str, Any]:
    """A design's committed generator, checked to be the declared column, share and scale on three blocks."""

    name = entry["design"]
    designs = committed["unit_settings"]["units"]["designs"]
    index = committed["design_index"]
    if name not in designs or name not in index:
        raise SystemExit(f"{directory}/settings.json has no design {name!r}.")
    meta = index[name]
    generator = dict(designs[name]["generator"])
    scale = generator.get("group_dispersion_scale")
    declared = (entry["column"], float(entry["share"]), entry["scale"])
    found = (meta["column"], float(meta["share"]), meta["scale"])
    if (found != declared or float(generator["group_ratio"]) != float(entry["share"])
            or (None if scale is None else float(scale)) != entry["scale"] or designs[name].get("layers") is not None):
        raise SystemExit(f"{directory}/settings.json: design {name!r} is not the three-block design at column "
                         f"{entry['column']!r}, share {entry['share']:g} and scale {entry['scale']}.")
    return generator


# ── Settings ─────────────────────────────────────────────────────────────────


def _select(entries: Sequence[dict[str, Any]], designs: Sequence[str] | None) -> list[dict[str, Any]]:
    if designs is None:
        return list(entries)
    known = [entry["design"] for entry in entries]
    unknown = sorted(set(designs) - set(known))
    if unknown:
        raise SystemExit(f"Unknown design(s) {unknown}; expected a subset of {known}.")
    return [entry for entry in entries if entry["design"] in designs]


def build_settings(
    *,
    replicates: int = DEFAULT_REPLICATES,
    permutations: int = DEFAULT_PERMUTATIONS,
    designs: Sequence[str] | None = None,
    parent_dir: Path | None = None,
) -> dict[str, Any]:
    """The run's settings: the sixteen committed designs on their committed generators, the parents bound.

    The unit settings are ``group_dispersion_check.unit_settings`` on these designs and the anchor cell, so
    ``evaluate_unit`` treats every unit as the parent's.
    """

    directory = Path(parent_dir) if parent_dir is not None else PARENT_DIR
    binding, committed = parent_binding(directory)
    for profile in PARENT_PROFILES:
        _check_parent_units(committed[profile], directory / profile)
    entries = _select(design_entries(), designs)
    generators = {entry["design"]: committed_generator(entry, committed[entry["profile"]],
                                                       directory / entry["profile"]) for entry in entries}
    units = gd.unit_settings(generators, CELLS, replicates=replicates, permutations=permutations)
    return {
        "driver": DRIVER,
        "driver_version": DRIVER_VERSION,
        "profile": PROFILE,
        "parent": binding,
        "parent_files": dict(binding["files"]),
        "replicates": int(replicates),
        "design_index": {entry["design"]: {key: entry[key] for key in entry if key != "design"} for entry in entries},
        "families": {family: [entry["design"] for entry in entries if entry["family"] == family]
                     for family in FAMILIES},
        "judged_arms": list(JUDGED_ARMS),
        "judged_statistics": list(STATISTICS),
        "min_available": MIN_AVAILABLE,
        "unit": "group_dispersion_check.evaluate_unit on unit_settings (the parent's stage_span settings with the "
                "designs and cells replaced), pca_matched the one recorded space, then the within-group arm",
        "diagnosis": {
            "rule": ARM_RULE,
            "basis_seed": "latent_space_comparison._seed(base_seed, design, 'basis', replicate)",
            "independent": "a second sample of the unit's population (the generator's own steps, both groups' "
                           "noise from basis_seed), production fitted to it at the unit's recorded rank with no "
                           "cross-validation under its own pooled preprocessing, the unit's pooled-standardized "
                           "features projected by its transform; delta, angle and shape under RRPP draws within "
                           "group (judged) and in one stratum (recorded) at the unit's RRPP seed",
            "refit": "Freedman-Lane on the unit's pooled-standardized features: the reduced model's residuals "
                     "permuted within group with RRPP's stratified draws at the unit's RRPP seed, "
                     "motco.stats.pls.fit_plsda_model at the recorded rank refitted to every draw, the statistics "
                     "on its training scores against the production statistics; recorded, never judged",
            "geometry": "each group's path length on the full model's LS means (the size estimator of "
                        "estimate_difference) and root mean within-cell variance summed over coordinates, on the "
                        "unit's own refit and on the independent basis",
        },
        "unit_settings": units,
    }


def check_bound_files(settings: Mapping[str, Any]) -> None:
    """Refuse, by name, a changed parent file."""

    ubc.check_parent_files(settings)


# ── The independent sample ───────────────────────────────────────────────────


def independent_dataset(params: Any, *, noise_rng: np.random.Generator | None = None, reference: Any = None) -> Any:
    """The unit's population with both groups' noise drawn from ``noise_rng``.

    Follows ``generate_semisynthetic_trajectory`` step by step for a ``stage_span`` construction: the cell sizes,
    the differential indicators from the unit's own stream (``params.seed``), the coupled indicators, the plant
    (which draws nothing) and each group's noise scale; only the two groups' noise is drawn from ``noise_rng``.
    With ``noise_rng=None`` the noise is drawn from the unit's stream, and the dataset is the generator's exactly.
    The truth and population trajectories are built from the indicators, so they are the unit's.
    """

    from motco.simulations import semisynthetic as ss
    from motco.simulations.reference import load_reference

    if params.construction != "stage_span":
        raise ValueError(f"The independent sample follows the stage_span construction, not {params.construction!r}.")
    ss._validate_params(params)
    ref = reference if reference is not None else load_reference()
    rng = np.random.default_rng(params.seed)
    if params.group_stage_sizes is not None:
        sizes_a, sizes_b = (list(row) for row in params.group_stage_sizes)
    else:
        sizes_a, sizes_b = ss._group_stage_sizes(ss._stage_sizes(params), params)
    methyl_a = ss._baseline_methyl(rng, ref, params)
    deltas = (params.delta_methyl, params.delta_expr, params.delta_protein)
    methyl_b = methyl_a.copy()
    indicators_a = ss._derive_group(methyl_a, ref)
    indicators_b = ss._derive_group(methyl_b, ref)
    plant = ss._stage_span_plant(ref, params, indicators_a, deltas, sizes_a, sizes_b)
    noise_a, noise_b = ss._group_noise_scales(params)
    draw = rng if noise_rng is None else noise_rng
    gen_a = ss._generate_group(draw, ref, indicators_a, deltas, sizes_a, noise_scale=noise_a)
    gen_b = ss._generate_group(draw, ref, indicators_b, deltas, sizes_b, shifts=plant.shifts, noise_scale=noise_b)
    population = ss._build_population_trajectories(
        ref, params, indicators_a, indicators_b, deltas, deltas, shifts_b=plant.shifts
    )
    methylation, expression, proteomics, metadata = ss._assemble(ref, params, gen_a, gen_b, sizes_a, sizes_b)
    truth = ss._build_truth(params, indicators_a, indicators_b, deltas, deltas, plant.transform)
    if params.group_stage_sizes is not None:
        truth["group_stage_sizes"] = {params.group_labels[0]: list(sizes_a), params.group_labels[1]: list(sizes_b)}
    if params.group_dispersion_scale is not None:
        dispersion = float(params.group_dispersion_scale)
        truth["group_dispersion"] = {"scale": dispersion, "covariance_multiplier": dispersion**2,
                                     "group": params.group_labels[1]}
    if params.stage_dispersion_scale is not None:
        stage_scales = [float(value) for value in params.stage_dispersion_scale]
        truth["stage_dispersion"] = {"scale": stage_scales,
                                     "covariance_multiplier": [value**2 for value in stage_scales]}
    truth.update(plant.truth)
    return ss.SemiSyntheticTrajectoryDataset(
        methylation=methylation, expression=expression, proteomics=proteomics, metadata=metadata, truth=truth,
        population_trajectories=population,
    )


def project(model: Any, features: Any, like: Any) -> Any:
    """``model.transform`` of the unit's pooled-standardized features, indexed and named as ``like``."""

    import pandas as pd

    scores = np.asarray(model.transform(np.asarray(features, dtype=float)))
    return pd.DataFrame(scores, index=like.index, columns=like.columns)


# ── Readings ─────────────────────────────────────────────────────────────────


def path_geometry(matrix: Any, dataset: Any, params: Any) -> dict[str, Any]:
    """Each group's path length and within-cell dispersion in ``matrix``, in the design's group order.

    The path length is ``estimate_difference``'s size on the full model's LS means, so the absolute difference of
    the two is the matrix's ``delta``. The dispersion is the root mean within-cell variance of the coordinates
    (the full model's residuals, summed over coordinates, over the group's rows less its cells).
    """

    import pandas as pd

    from motco.simulations.evaluation import build_simulation_trajectory_design
    from motco.stats.trajectory import _estimate_size, estimate_betas

    design = build_simulation_trajectory_design(dataset.metadata, group_col=params.group_col,
                                                stage_col=params.stage_col)
    values = np.asarray(matrix, dtype=float)
    betas = np.asarray(estimate_betas(design.model_full, values), dtype=float)
    means = pd.DataFrame(np.matmul(np.asarray(design.ls_means, dtype=float), betas))
    residual = values - np.matmul(np.asarray(design.model_full, dtype=float), betas)
    groups = dataset.metadata[params.group_col].astype(str).to_numpy()
    lengths, dispersion = [], []
    for level, rows in zip(design.group_levels, design.contrast, strict=True):
        lengths.append(float(_estimate_size(means, rows)))
        mask = groups == str(level)
        dof = int(mask.sum()) - len(rows)
        dispersion.append(float(np.sqrt(float((residual[mask] ** 2).sum()) / dof)))
    return {"groups": [str(level) for level in design.group_levels], "path_lengths": lengths,
            "within_cell_sd": dispersion}


def _rejects(p_values: Mapping[str, Any]) -> dict[str, bool | None]:
    return {statistic: ubc.rejects(p_values.get(statistic), ARM_RULE) for statistic in STATISTICS}


def basis_readings(dataset: Any, scores: Any, params: Any, *, strata: np.ndarray) -> dict[str, Any]:
    """``delta``, ``angle`` and ``shape`` in ``scores`` under draws within group and in one stratum, and its geometry.

    Both readings are ``group_dispersion_check.strata_reading`` at the unit's RRPP seed: one stratum holding every
    sample draws what RRPP draws without strata.
    """

    within = gd.strata_reading(dataset, scores, params, strata=strata)
    unrestricted = gd.strata_reading(dataset, scores, params, strata=np.zeros(len(strata), dtype=int))
    return {
        "pair_statistics": within["pair_statistics"],
        "within": {"p_values": within["p_values"], "rejects": _rejects(within["p_values"])},
        "unrestricted": {"p_values": unrestricted["p_values"], "rejects": _rejects(unrestricted["p_values"])},
        "geometry": path_geometry(scores, dataset, params),
    }


def refit_reading(
    dataset: Any,
    features: Any,
    params: Any,
    *,
    rank: int,
    strata: np.ndarray,
    observed: Mapping[str, Any],
    refit: Callable[[np.ndarray], np.ndarray] | None = None,
    return_nulls: bool = False,
    return_indices: bool = False,
) -> dict[str, Any]:
    """The production statistics against a null that refits the stage space in every within-group draw.

    Freedman–Lane on the features: the reduced model's fitted values plus its residuals permuted with
    ``RRPP``'s stratified draws (``strata_groups`` and ``_stratified_permutation`` from one generator seeded by
    the unit's RRPP seed), each draw's features refitted by ``refit`` (default: ``fit_plsda_model`` at ``rank``
    on the stage labels, as production fits its final model) and read on its training scores. ``refit`` takes a
    feature matrix and returns the coordinates the statistics are read in. ``same_statistics`` compares the fit of
    the unpermuted features with ``observed`` exactly.
    """

    from motco.simulations.evaluation import (
        _empirical_p_value,
        _extract_pair_statistics,
        build_simulation_trajectory_design,
    )
    from motco.stats.permutation import _stratified_permutation, strata_groups
    from motco.stats.pls import fit_plsda_model
    from motco.stats.trajectory import estimate_betas, estimate_difference

    design = build_simulation_trajectory_design(dataset.metadata, group_col=params.group_col,
                                                stage_col=params.stage_col)
    estimator = params.resolved_orientation_estimator
    shape_available = len(design.stage_levels) >= 3
    x = np.asarray(features, dtype=float)
    n = x.shape[0]
    labels = dataset.metadata[params.stage_col].reset_index(drop=True).astype(str)

    def production_refit(matrix: np.ndarray) -> np.ndarray:
        return np.asarray(fit_plsda_model(matrix, labels, n_components=int(rank), scale=True).x_scores_)

    fit = production_refit if refit is None else refit

    def statistics(matrix: np.ndarray) -> dict[str, float]:
        deltas, angles, shapes = estimate_difference(
            Y=matrix, model_matrix=design.model_full, LS_means=design.ls_means, contrast=design.contrast,
            orientation_estimator=estimator,
        )
        return _extract_pair_statistics(deltas, angles, shapes, shape_available=shape_available)

    reduced = np.asarray(design.model_reduced, dtype=float)
    fitted = np.matmul(reduced, np.asarray(estimate_betas(reduced, x), dtype=float))
    residual = x - fitted
    unpermuted = lsc._finite(statistics(fit(x)))
    groups = strata_groups(strata, n)
    rng = np.random.default_rng(params.seed)
    nulls: dict[str, list[float]] = {statistic: [] for statistic in STATISTICS if shape_available or
                                     statistic != "shape"}
    indices: list[list[int]] = []
    for _ in range(int(params.permutations)):
        idx = _stratified_permutation(rng, groups, n)
        if return_indices:
            indices.append(idx.tolist())
        drawn = statistics(fit(fitted + residual[idx]))
        for statistic in nulls:
            nulls[statistic].append(float(drawn[statistic]))
    p_values = {statistic: _empirical_p_value(nulls[statistic], float(value)) for statistic, value in observed.items()
                if statistic in nulls and value is not None and np.isfinite(float(value))}
    out: dict[str, Any] = {
        "pair_statistics": unpermuted,
        "same_statistics": gd.same_statistics(unpermuted, observed),
        "p_values": lsc._finite(p_values),
        "null_median": {statistic: float(np.median(values)) for statistic, values in nulls.items()},
    }
    if return_nulls:
        out["nulls"] = nulls
    if return_indices:
        out["indices"] = indices
    return out


def _failed(exc: Exception) -> dict[str, Any]:
    return {"status": "failed", "error_type": type(exc).__name__, "error_message": str(exc)}


def diagnosis_arms(
    unit: lsc.Unit, units: Mapping[str, Any], record: Mapping[str, Any]
) -> tuple[dict[str, Any], dict[str, float]]:
    """The diagnosis arms of one completed unit and their timing; a failure is recorded, never raised.

    A failure before the own refit is the block's; a failure of the independent basis or of the refit arm is that
    arm's alone.
    """

    from motco.simulations.evaluation import integrate_semisynthetic_dataset
    from motco.simulations.reference import load_reference

    timing: dict[str, float] = {}
    mark = perf_counter()
    try:
        fields = ubc.unit_fields(unit, units)
        dataset, params = ubc.unit_inputs(unit, units, fields)
        rank = int(record["production"]["rank"])
        own = integrate_semisynthetic_dataset(dataset, gd.forced_rank_params(params, rank))
        if own.artifacts is None:
            raise RuntimeError("The production refit carries no artifacts; the diagnosis needs its features.")
        features = own.artifacts.features
        strata = gd.group_strata(dataset.metadata, params.group_col, params.stage_col)
        own_geometry = path_geometry(own.matrix, dataset, params)
    except Exception as exc:  # recorded for the diagnosis only
        timing["diagnosis_own"] = perf_counter() - mark
        return _failed(exc), timing
    timing["diagnosis_own"] = perf_counter() - mark
    seed = basis_seed(int(units["units"]["base_seed"]), unit.design, unit.replicate)
    out: dict[str, Any] = {"status": "completed", "rank": rank, "basis_seed": seed,
                           "own": {"geometry": own_geometry}}

    mark = perf_counter()
    try:
        generator = ubc.stage_span_generator_params(unit, units)
        sample = independent_dataset(generator, noise_rng=np.random.default_rng(seed), reference=load_reference())
        fit = integrate_semisynthetic_dataset(sample, gd.forced_rank_params(params, rank))
        if fit.artifacts is None:
            raise RuntimeError("The independent fit carries no artifacts; the projection needs its model.")
        scores = project(fit.artifacts.model, features, own.matrix)
        out["independent"] = {"status": "completed", **basis_readings(dataset, scores, params, strata=strata)}
    except Exception as exc:  # recorded for these arms only
        out["independent"] = _failed(exc)
    timing["diagnosis_independent"] = perf_counter() - mark

    mark = perf_counter()
    try:
        reading = refit_reading(dataset, features, params, rank=rank, strata=strata,
                                observed=record["production"]["pair_statistics"])
        out["refit"] = {"status": "completed", **reading, "rejects": _rejects(reading["p_values"])}
    except Exception as exc:  # recorded for this arm only
        out["refit"] = _failed(exc)
    timing["diagnosis_refit"] = perf_counter() - mark
    return out, timing


# ── Units and the run ────────────────────────────────────────────────────────


def run_units(settings: Mapping[str, Any]) -> list[lsc.Unit]:
    """Design-major, then cell, then replicate (the parent's order)."""

    return ubc.profile_units(settings["unit_settings"])


def evaluate_unit(unit: lsc.Unit, units: Mapping[str, Any]) -> dict[str, Any]:
    """The group-dispersion run's unit, unchanged, then the diagnosis arms on the same dataset, rank and seed."""

    start = perf_counter()
    record = dict(gd.evaluate_unit(unit, units))
    mark = perf_counter()
    timing: dict[str, float] = {}
    if record.get("status") == "completed":
        record["diagnosis"], timing = diagnosis_arms(unit, units, record)
    else:
        record["diagnosis"] = {"status": "skipped", "reason": "the parent's unit failed"}
    runtime = dict(record.get("runtime_seconds") or {})
    runtime["group_dispersion_unit"] = runtime.get("unit")
    runtime.update(timing)
    runtime["diagnosis"] = perf_counter() - mark
    runtime["unit"] = perf_counter() - start
    record["runtime_seconds"] = runtime
    return lsc._jsonable(record)


def run_shard(
    out_dir: Path,
    settings: Mapping[str, Any],
    index: int,
    count: int,
    *,
    limit: int | None = None,
    workers: int = 1,
) -> int:
    """Evaluate this shard's missing units into its file; returns how many were evaluated."""

    check_bound_files(settings)
    directory = Path(out_dir)
    lsc.ensure_settings(directory, settings)
    units_settings = settings["unit_settings"]
    path = lsc.shard_path(directory, index, count)
    path.parent.mkdir(parents=True, exist_ok=True)
    done = ssc.read_records([path], ubc.record_key) if path.exists() else {}
    # Rewritten with complete lines only, so an interrupted unit is re-run, not duplicated.
    with path.open("w", encoding="utf-8") as handle:
        for key in sorted(done):
            handle.write(lsc._line(done[key]))
    units = run_units(settings)
    pending = [unit for position, unit in enumerate(units)
               if position % count == index and ubc.unit_key(unit) not in done]
    if limit is not None:
        pending = pending[:limit]

    def append(position: int, record: Mapping[str, Any]) -> None:
        with path.open("a", encoding="utf-8") as handle:
            handle.write(lsc._line(record))
            handle.flush()
        print(f"[{index}/{count}] {position}/{len(pending)} {ubc.record_key(record)} {record['status']}",
              file=sys.stderr, flush=True)

    if workers <= 1:
        for position, unit in enumerate(pending, start=1):
            append(position, evaluate_unit(unit, units_settings))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(evaluate_unit, unit, units_settings) for unit in pending]
            for position, future in enumerate(as_completed(futures), start=1):
                append(position, future.result())
    return len(pending)


# ── Merge ────────────────────────────────────────────────────────────────────


def _diagnosis(record: Mapping[str, Any]) -> Mapping[str, Any]:
    return record.get("diagnosis") or {}


def _arm(record: Mapping[str, Any], name: str) -> Mapping[str, Any]:
    return _diagnosis(record).get(name) or {}


def _read_by_arm(group: Sequence[Mapping[str, Any]]) -> dict[str, list[Mapping[str, Any]]]:
    """The units each new arm reads: parent completed, own refit completed, the arm completed (refit: consistent)."""

    completed = [r for r in group if r.get("status") == "completed"]
    own = [r for r in completed if _diagnosis(r).get("status") == "completed"]
    independent = [r for r in own if _arm(r, "independent").get("status") == "completed"]
    refit = [r for r in own if _arm(r, "refit").get("status") == "completed"]
    return {"completed": completed, "own": own, "independent": independent, "refit": refit,
            "consistent": [r for r in refit if _arm(r, "refit").get("same_statistics") is True]}


def diagnosis_rows(
    records: Sequence[Mapping[str, Any]], units: Mapping[str, Any]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """The new arms' rate rows and their per-design accounting.

    A rate counts the units its arm read (``_read_by_arm``); ``failures`` counts every other unit of the design (a
    failed parent unit, a failed own refit or arm, an inconsistent refit).
    """

    rates, table = [], []
    for fields, group in ubc._cell_groups(records, units):
        read = _read_by_arm(group)
        arms = (("independent", "within", INDEPENDENT_WITHIN_ARMS, read["independent"]),
                ("independent", "unrestricted", INDEPENDENT_UNRESTRICTED_ARMS, read["independent"]),
                ("refit", None, REFIT_ARMS, read["consistent"]))
        for name, draws, arm_names, rows in arms:
            for statistic, arm in zip(STATISTICS, arm_names, strict=True):
                values = [((_arm(r, name).get(draws) if draws else _arm(r, name)) or {}).get("rejects", {})
                          .get(statistic) for r in rows]
                rates.append({**fields, "arm": arm, "rule": ARM_RULE, **ssc._rate_row(values),
                              "failures": len(group) - len(rows)})
        table.append({
            **fields, "units": len(group), "parent_completed": len(read["completed"]),
            "own_completed": len(read["own"]), "own_failed": len(read["completed"]) - len(read["own"]),
            "independent_completed": len(read["independent"]),
            "independent_failed": len(read["own"]) - len(read["independent"]),
            "refit_completed": len(read["refit"]), "refit_failed": len(read["own"]) - len(read["refit"]),
            "refit_inconsistent": len(read["refit"]) - len(read["consistent"]),
        })
    return rates, table


def path_rows(records: Sequence[Mapping[str, Any]], units: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Per design and basis: the second group's path-length excess, the dispersion ratio and the mean path length."""

    rows = []
    for fields, group in ubc._cell_groups(records, units):
        read = _read_by_arm(group)
        for basis in BASES:
            members = read["own"] if basis == "own" else read["independent"]
            geometry = [(_diagnosis(r).get(basis) or {}).get("geometry") or {} for r in members]
            geometry = [g for g in geometry if g.get("path_lengths")]
            excess = [g["path_lengths"][1] / g["path_lengths"][0] - 1.0 for g in geometry]
            ratio = [g["within_cell_sd"][1] / g["within_cell_sd"][0] for g in geometry]
            lengths = [float(np.mean(g["path_lengths"])) for g in geometry]
            rows.append({
                **fields, "basis": basis, "units": len(geometry),
                "path_excess_mean": ubc._mean(excess), "path_excess_median": ubc._median(excess),
                "path_excess_share_above_zero": (sum(1 for value in excess if value > 0) / len(excess)
                                                 if excess else None),
                "dispersion_ratio_median": ubc._median(ratio), "path_length_mean": ubc._mean(lengths),
            })
    return rows


def rate_rows(records: Sequence[Mapping[str, Any]], units: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The group-dispersion run's rate rows with the new arms' rows after each design's within-group rows."""

    parent = gd.rate_rows(records, units)
    new, _ = diagnosis_rows(records, units)
    designs = {design: position for position, design in enumerate(units["designs"])}
    cells = {cell: position for position, cell in enumerate(ubc._cell_names(units))}
    arms = {arm: position for position, arm in enumerate(RATE_ARMS)}
    return sorted([*parent, *new],
                  key=lambda row: (designs[str(row["design"])], cells[str(row["cell"])], arms[str(row["arm"])]))


def diagnosis_accounting(table: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    def by_design(key: str) -> dict[str, int]:
        return {f"{row['design']}/{row['cell']}": int(row[key]) for row in table if int(row[key])}

    return {
        "own_completed": sum(int(row["own_completed"]) for row in table),
        "own_failed": sum(int(row["own_failed"]) for row in table),
        "independent_failed": sum(int(row["independent_failed"]) for row in table),
        "refit_failed": sum(int(row["refit_failed"]) for row in table),
        "refit_inconsistent": sum(int(row["refit_inconsistent"]) for row in table),
        **{f"{key}_by_design": by_design(key) for key in (
            "own_failed", "independent_failed", "refit_failed", "refit_inconsistent")},
    }


def _committed_table(settings: Mapping[str, Any], profile: str, name: str) -> list[dict[str, Any]]:
    return lsc._read_csv(ssc._resolve(settings["parent"]["dir"]) / profile / name)


def reproduction(
    rates: Sequence[Mapping[str, Any]],
    within: Sequence[Mapping[str, Any]],
    committed: Mapping[str, tuple[Sequence[Mapping[str, Any]], Sequence[Mapping[str, Any]]]],
    settings: Mapping[str, Any],
) -> dict[str, Any]:
    """Every design against its profile's committed tables on the anchor, exact on every count, every parent arm.

    ``committed`` maps each parent profile to its (rate table, within-group table) rows. Each rate row is compared
    on its available and rejected counts for every arm the group-dispersion run defines (its parent arms and the
    within-group arms), the within-group table's row on every count column. The new arms have no committed row.
    """

    index = settings["design_index"]
    compared_arms = set(gd.RATE_ARMS)

    def within_counts(row: Mapping[str, Any]) -> dict[str, int]:
        return {column: int(row[column]) for column in WITHIN_COUNT_COLUMNS}

    mine: dict[tuple[str, str, str], Any] = {}
    theirs: dict[tuple[str, str, str], Any] = {}
    for row in rates:
        if str(row["design"]) in index and str(row["cell"]) == CELL and str(row["arm"]) in compared_arms:
            mine[(str(row["design"]), "rate_table", str(row["arm"]))] = ubc._counts(row)
    for row in within:
        if str(row["design"]) in index and str(row["cell"]) == CELL:
            mine[(str(row["design"]), "within_group_table", "within_group")] = within_counts(row)
    for design, meta in index.items():
        committed_rates, committed_within = committed[meta["profile"]]
        for row in committed_rates:
            if str(row["design"]) == design and str(row["cell"]) == CELL:
                theirs[(design, "rate_table", str(row["arm"]))] = ubc._counts(row)
        for row in committed_within:
            if str(row["design"]) == design and str(row["cell"]) == CELL:
                theirs[(design, "within_group_table", "within_group")] = within_counts(row)
    differing, unresolved = [], []
    by_design: dict[str, dict[str, int]] = {design: {"rows_compared": 0, "differing": 0} for design in index}
    for key in [*theirs, *(key for key in mine if key not in theirs)]:
        design, table, arm = key
        if key not in mine or key not in theirs:
            unresolved.append({"design": design, "table": table, "cell": CELL, "arm": arm,
                               "missing_from": "this run" if key not in mine else "the committed table"})
            continue
        by_design[design]["rows_compared"] += 1
        wanted, got = theirs[key], mine[key]
        if got == wanted:
            continue
        by_design[design]["differing"] += 1
        entry: dict[str, Any] = {"design": design, "table": table, "cell": CELL, "arm": arm}
        if table == "rate_table":
            entry.update(committed={"count": wanted[0], "rejections": wanted[1]},
                         reproduced={"count": got[0], "rejections": got[1]})
        else:
            entry.update(committed=wanted, reproduced=got)
        differing.append(entry)
    compared = sum(entry["rows_compared"] for entry in by_design.values())
    return {
        "source": settings["parent"]["source"],
        "files": dict(settings["parent_files"]),
        "designs": list(index),
        "passed": compared > 0 and not differing and not unresolved,
        "rows_compared": compared,
        "by_design": by_design,
        "differing": differing,
        "unresolved_rows": unresolved,
    }


def merge(out_dir: Path) -> dict[str, Any]:
    """Merge the shards and write the tables, the accounting and the reproduction check."""

    directory = Path(out_dir)
    settings = lsc.load_settings(directory)
    check_bound_files(settings)
    units = settings["unit_settings"]
    unit_hash = lsc.settings_hash(units)
    expected_keys = [ubc.unit_key(unit) for unit in run_units(settings)]
    raw: list[dict[str, Any]] = []
    for path in sorted((directory / "records").glob("shard_*.jsonl")):
        raw.extend(ssc.read_records([path], ubc.record_key).values())
    stale = sorted({ubc.record_key(r) for r in raw if r.get("settings_hash") != unit_hash})
    if stale:
        raise SystemExit(f"{len(stale)} record(s) were written under other settings, e.g. {stale[:3]}; refusing.")
    seen: dict[str, int] = {}
    for record in raw:
        seen[ubc.record_key(record)] = seen.get(ubc.record_key(record), 0) + 1
    by_key = {ubc.record_key(r): r for r in raw}
    records = [by_key[key] for key in expected_keys if key in by_key]
    with (directory / "merged.jsonl").open("w", encoding="utf-8") as handle:
        handle.write("".join(lsc._line(record) for record in records))
    _, within_table = gd.within_group_rows(records, units)
    _, diagnosis_table = diagnosis_rows(records, units)
    summary = {
        **ubc.accounting(records, units, expected=len(expected_keys),
                         duplicates=sum(count - 1 for count in seen.values())),
        "profile": PROFILE,
        "settings_hash": lsc.settings_hash(settings),
        "unit_settings_hash": unit_hash,
        "within_group": gd.within_accounting(within_table),
        "diagnosis": diagnosis_accounting(diagnosis_table),
    }
    rates = rate_rows(records, units)
    lsc._write_csv(directory / "rate_table.csv", rates, ubc.RATE_COLUMNS)
    lsc._write_csv(directory / "cell_table.csv", ubc.cell_rows(records, units), ubc.CELL_COLUMNS)
    lsc._write_csv(directory / "within_group_table.csv", within_table, gd.WITHIN_COLUMNS)
    lsc._write_csv(directory / "diagnosis_table.csv", diagnosis_table, DIAGNOSIS_COLUMNS)
    lsc._write_csv(directory / "path_table.csv", path_rows(records, units), PATH_COLUMNS)
    lsc._write_json(directory / "accounting.json", summary)
    committed = {profile: (_committed_table(settings, profile, "rate_table.csv"),
                           _committed_table(settings, profile, "within_group_table.csv"))
                 for profile in PARENT_PROFILES}
    result = reproduction(rates, within_table, committed, settings)
    lsc._write_json(directory / "reproduction.json", result)
    return {
        **{key: summary[key] for key in ("complete_units", "missing_units", "failed_units", "recorded_core_hours")},
        "within_group_inconsistent": summary["within_group"]["inconsistent"],
        "refit_inconsistent": summary["diagnosis"]["refit_inconsistent"],
        "reproduction_passed": result["passed"],
        "reproduction_differing": len(result["differing"]),
    }


# ── Decision (pure functions) ────────────────────────────────────────────────


def size_observation(
    row: Mapping[str, Any] | None, *, min_available: int = MIN_AVAILABLE, **cell: Any
) -> dict[str, Any]:
    """One judged reading; fewer than ``min_available`` available units makes it unavailable."""

    observation = isc._size_observation(row, **cell)
    if observation.get("status") != "unavailable" and int(observation["n_available"]) < min_available:
        return {**cell, "status": "unavailable", "reason": f"fewer than {min_available} available units",
                "n_available_read": observation["n_available"], "n_rejected_read": observation["n_rejected"]}
    return observation


def family_readings(block: Mapping[str, Any], arms: Sequence[str]) -> dict[str, list[dict[str, Any]]]:
    """Every family's observations: each member design's anchor, one per arm."""

    rates = ubc._index(block["rates"], "design", "cell", "arm")
    settings = block["settings"]
    out: dict[str, list[dict[str, Any]]] = {}
    for family in FAMILIES:
        out[family] = []
        for design in settings["families"].get(family, []):
            meta = settings["design_index"][design]
            for arm in arms:
                out[family].append(size_observation(
                    rates.get((design, CELL, arm)), min_available=int(settings["min_available"]),
                    profile=meta["profile"], design=design, column=meta["column"], share=meta["share"],
                    scale=meta["scale"], cell=CELL, arm=arm,
                ))
    return out


def size_reading(block: Mapping[str, Any], arms: Sequence[str] = JUDGED_ARMS) -> dict[str, Any]:
    """``arms`` judged in the three families."""

    readings = family_readings(block, arms)
    return {family: {**grade.judge_rates(readings[family]), "m_expected": FAMILY_M_EXPECTED[family]}
            for family in FAMILIES}


def verdict_of(reproduction: Mapping[str, Any], holds: Mapping[str, bool]) -> str:
    """The first verdict that applies, in the fixed order."""

    if not reproduction.get("passed"):
        return "reproduction_failed"
    if not holds["control"]:
        return "reference_failed"
    if not holds["balanced"]:
        return "excess_remains"
    if not holds["unbalanced"]:
        return "unbalanced_excess_remains"
    return "in_sample_fit"


_FAMILY_KEYS: tuple[str, ...] = (
    "holds", "m", "m_expected", "median_n_available", "allowed_exceedances", "observed_exceedances",
    "ceiling_at_median", "n_above_ceiling", "n_unavailable",
)


def _label(judged: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "label": "holds" if judged["holds"] else "exceeds",
        **{key: judged[key] for key in ("m", "allowed_exceedances", "observed_exceedances", "n_above_ceiling",
                                        "n_unavailable")},
        "above_ceiling": [{key: row.get(key) for key in ("design", "arm", "rate")}
                          for row in judged["observations"] if row.get("status") == "above_ceiling"],
    }


def in_sample_reading(block: Mapping[str, Any]) -> dict[str, Any]:
    """The within-group arm on the unit's own fitted basis, judged on the same families; never the verdict."""

    size = size_reading(block, IN_SAMPLE_ARMS)
    return {
        "arms": list(IN_SAMPLE_ARMS),
        "rule": gd.WITHIN_RULE,
        "families": {family: {**{key: size[family][key] for key in _FAMILY_KEYS}, "label": _label(size[family])}
                     for family in FAMILIES},
        "failing": {family: ssc._failing_observations(size[family]) for family in FAMILIES
                    if not size[family]["holds"]},
    }


def recorded_arm_labels(block: Mapping[str, Any]) -> dict[str, Any]:
    """Each recorded arm's size label per family, under the same rule; never part of the verdict."""

    out: dict[str, Any] = {}
    for name, arms in RECORDED_ARMS.items():
        readings = family_readings(block, arms)
        labels = {family: _label(grade.judge_rates(readings[family])) for family in FAMILIES}
        rule = ARM_RULE if name in ("independent_unrestricted", "refit_within") else ubc.RULES[name]
        out[name] = {"arms": list(arms), "rule": rule, "families": labels}
    return out


def _ordered(block: Mapping[str, Any], rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Rows in the run's design order (stored settings sort their keys)."""

    order = {design: position for position, design in enumerate(block["settings"]["unit_settings"]["designs"])}
    return sorted(rows, key=lambda row: order[row["design"]])


def design_counts(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Every design's counts of ``delta``, ``angle`` and ``shape`` on both bases, under both draws, and the refit's."""

    rates = ubc._index(block["rates"], "design", "cell", "arm")
    out = []
    for design, meta in block["settings"]["design_index"].items():
        counts: dict[str, Any] = {}
        for reading, arms in COUNT_ARMS.items():
            counts[reading] = {}
            for statistic, arm in zip(STATISTICS, arms, strict=True):
                row = rates.get((design, CELL, arm))
                pair = ubc._counts(row)
                counts[reading][statistic] = None if pair is None else {
                    "n_available": pair[0], "n_rejected": pair[1],
                    "rate": ubc._finite(row.get("rate") if row else None)}
        out.append({"design": design, **meta, "counts": counts})
    return _ordered(block, out)


def path_readings(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The path table by design, both bases side by side."""

    paths = ubc._index(block["paths"], "design", "cell", "basis")
    keys = ("units", "path_excess_mean", "path_excess_median", "path_excess_share_above_zero",
            "dispersion_ratio_median", "path_length_mean")
    out = []
    for design, meta in block["settings"]["design_index"].items():
        bases = {}
        for basis in BASES:
            row = paths.get((design, CELL, basis)) or {}
            bases[basis] = {key: ubc._finite(row.get(key)) for key in keys}
        own, independent = bases["own"]["path_length_mean"], bases["independent"]["path_length_mean"]
        kept = independent / own if own and independent is not None else None
        out.append({"design": design, **meta, **bases, "independent_path_share": kept})
    return _ordered(block, out)


def fit_by_design(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The selected rank and held-out AUROC per design."""

    cells = ubc._index(block["cells"], "design", "cell")
    out = []
    for design, meta in block["settings"]["design_index"].items():
        row = cells.get((design, CELL)) or {}
        out.append({"design": design, **meta, **{key: ubc._finite(row.get(key)) for key in (
            "completed", "rank_q10", "rank_median", "rank_q90", "auroc_median")}})
    return _ordered(block, out)


def arm_rates(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Every arm's rate per design."""

    rates = ubc._index(block["rates"], "design", "cell", "arm")
    out = [{"design": design, **meta, "rates": {arm: ubc._rate_of(rates.get((design, CELL, arm)))
                                                for arm in RATE_ARMS}}
           for design, meta in block["settings"]["design_index"].items()]
    return _ordered(block, out)


def decision(block: Mapping[str, Any]) -> dict[str, Any]:
    """Apply rule version 1.

    ``block`` holds ``settings``, ``accounting``, ``rates``, ``cells``, ``paths`` (rows) and ``reproduction``.
    Every family is recorded whatever the verdict.
    """

    size = size_reading(block)
    reproduction_result = block.get("reproduction") or {}
    holds = {family: size[family]["holds"] for family in FAMILIES}
    verdict = verdict_of(reproduction_result, holds)
    failing: dict[str, Any] = {}
    if verdict == "reproduction_failed":
        failing["reproduction"] = {key: reproduction_result.get(key) for key in (
            "differing", "unresolved_rows", "reason") if reproduction_result.get(key)}
    for family in FAMILIES:
        if not holds[family]:
            failing[family] = ssc._failing_observations(size[family])
    accounting = block["accounting"]
    settings = block["settings"]
    return {
        "rule_version": RULE_VERSION,
        "alpha": ubc.ALPHA,
        "judged_arms": list(JUDGED_ARMS),
        "judged_statistics": list(STATISTICS),
        "rule": "stage_span_paper_grade_decision.judge_rates (count plus Bonferroni ceiling) per family; a reading "
                f"with fewer than {settings['min_available']} available units is unavailable",
        "settings_hash": lsc.settings_hash(settings),
        "parent": settings.get("parent"),
        "complete": accounting["missing_units"] == 0,
        "failed_units": accounting["failed_units"],
        "failures_by_cell": accounting.get("failures_by_cell") or {},
        "within_group": accounting.get("within_group") or {},
        "diagnosis": accounting.get("diagnosis") or {},
        "reproduction": {key: reproduction_result.get(key) for key in ("passed", "rows_compared")},
        "verdict": verdict,
        "consequence": CONSEQUENCES[verdict],
        "consequences": dict(CONSEQUENCES),
        "families": {family: {key: size[family][key] for key in _FAMILY_KEYS} for family in FAMILIES},
        "failing": failing,
        "criteria": {"size": size},
        "in_sample": in_sample_reading(block),
        "counts": design_counts(block),
        "paths": path_readings(block),
        "recorded_arms": recorded_arm_labels(block),
        "fit": fit_by_design(block),
        "rates": arm_rates(block),
    }


def _tables(out_dir: Path) -> dict[str, Any]:
    directory = Path(out_dir)
    settings = lsc.load_settings(directory)
    check_bound_files(settings)
    path = directory / "accounting.json"
    if not path.exists():
        raise SystemExit(f"{path} does not exist; run `merge` first.")
    summary = json.loads(path.read_text(encoding="utf-8"))
    if summary.get("settings_hash") != lsc.settings_hash(settings):
        raise SystemExit(f"{path} was merged under other settings; run `merge` again.")
    return {
        "settings": settings,
        "accounting": summary,
        "rates": ubc._read_csv(directory / "rate_table.csv"),
        "cells": ubc._read_csv(directory / "cell_table.csv"),
        "paths": ubc._read_csv(directory / "path_table.csv"),
        "reproduction": json.loads((directory / "reproduction.json").read_text(encoding="utf-8")),
    }


def decide(out_dir: Path) -> dict[str, Any]:
    """Read the merged aggregates; write the decision."""

    result = decision(_tables(out_dir))
    lsc._write_json(Path(out_dir) / DECISION_NAME, result)
    return result


# ── CLI ──────────────────────────────────────────────────────────────────────


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="Evaluate (a shard of) the units")
    run.add_argument("--out-dir", type=Path, required=True)
    run.add_argument("--shard", type=str, default="0/1", help="i/N, round-robin over the units")
    run.add_argument("--limit", type=int, default=None, help="Evaluate at most this many pending units")
    run.add_argument("--workers", type=int, default=1)
    run.add_argument("--perms", type=int, default=DEFAULT_PERMUTATIONS)
    run.add_argument("--reps", type=int, default=DEFAULT_REPLICATES,
                     help=f"Replicates of every design (default {DEFAULT_REPLICATES})")
    run.add_argument("--designs", type=str, default=None, help="Comma-separated designs; default: all")
    merge_parser = sub.add_parser("merge", help="Merge the shards")
    merge_parser.add_argument("--out-dir", type=Path, required=True)
    decide_parser = sub.add_parser("decide", help=f"Write {DECISION_NAME}")
    decide_parser.add_argument("--out-dir", type=Path, required=True)
    return parser


def settings_from_args(args: argparse.Namespace) -> dict[str, Any]:
    chosen = None if args.designs is None else [name for name in args.designs.split(",") if name]
    return build_settings(replicates=args.reps, permutations=args.perms, designs=chosen)


def _summary(result: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "verdict": result["verdict"],
        "reproduction": result["reproduction"],
        "families": {family: {key: entry[key] for key in ("holds", "m", "observed_exceedances", "n_above_ceiling",
                                                           "n_unavailable")}
                     for family, entry in result["families"].items()},
        "in_sample": {family: entry["label"]["label"] for family, entry in result["in_sample"]["families"].items()},
        "complete": result["complete"],
    }


def main(argv: Iterable[str] | None = None) -> int:
    args = build_parser().parse_args(None if argv is None else list(argv))
    if args.command == "run":
        index, count = lsc.parse_shard(args.shard)
        evaluated = run_shard(args.out_dir, settings_from_args(args), index, count, limit=args.limit,
                              workers=args.workers)
        print(f"evaluated {evaluated} unit(s)", file=sys.stderr)
        return 0
    if args.command == "merge":
        print(json.dumps(merge(args.out_dir), indent=1))
        return 0
    print(json.dumps(_summary(decide(args.out_dir)), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
