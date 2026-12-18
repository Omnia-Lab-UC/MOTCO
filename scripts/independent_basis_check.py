#!/usr/bin/env python3
"""Independent basis at a weak stage effect: whether the dispersion diagnosis's excess is the basis's or the null's.

The driver behind ``openspec/changes/independent-basis-weak-stage-diagnosis/`` (spec
``independent-basis-validation``, roadmap open item 18). The dispersion diagnosis
(``dispersion_diagnosis_check``, ``results/dispersion-diagnosis-2026-11-30/``) read ``reference_failed``: on a
stage basis fitted to a second sample of the unit's population, ``angle`` under draws within group read 42 of 500
in the weak-stage band at equal dispersion and 49 with balanced groups at a scale of 2, above their families'
ceilings, while ``delta`` read about half of what an exact test expects. The guess this run tests: Freedman–Lane
draws keep the reduced model's fitted stage means, which carry the pooled means' noise, and add each cell's noise
again, so the trajectory the two groups share is longer in a draw than in the data once the stage program is no
longer large beside that noise. Every unit is a null unit.

**The designs** (base seed 2043, three stages, three blocks, the anchor cell only, 999 permutations; s is the
second group's noise scale, the share the first group's):

- **Gate** (500 replicates, 1,000 units): ``band_n320_r0.8`` and ``band_n320_r0.5_s2``, the diagnosis's two
  failing designs, rerun at their names and seeds on the generators of its committed ``settings.json`` through
  ``dispersion_diagnosis_check.evaluate_unit``, imported unchanged. Every arm that diagnosis defines must reproduce
  its committed counts exactly. The new readings are read on these units too and reported, never judged.
- **Fresh** (1,000 replicates each, 6,000 units), new names and so new seeds (``latent_space_comparison``'s hashes
  on the base seed and the name). Each is the committed band generator (n = 320, δ = 0.05) with only the share and
  scale (``group_dispersion_check.design_generator``) or the three stage-effect keys replaced:
  ``ib_band_r0.8``, ``ib_band_r0.5``, ``ib_band_r0.5_s2`` (δ = 0.05) and the ladder ``ib_delta0.1_r0.8``,
  ``ib_delta0.2_r0.8``, ``ib_delta0.5_r0.8``. The band generator is the diagnosis's committed ``band_n320_r0.8``
  generator at a share of 0.5, which is the stage-effect scaling run's ``band_n320``.

**The unit.** A fresh unit is the dataset, production's cross-validated fit (stage PLS on 658 features, rank floor
2, net displacement) and its evaluation at the unit's RRPP seed, as ``univariate_baseline_check.evaluate_unit``
does for its production arm (same statistics, p-values and rank). A gate unit is the diagnosis's unit, then a
refit of production at the recorded rank (its own scores). Both then read the same block (``independent_basis``):

- **Bases.** ``own``: the production scores. ``independent``: the diagnosis's independent sample
  (``dispersion_diagnosis_check.independent_dataset`` at ``basis_seed``, imported unchanged), fitted by production
  at the unit's recorded rank with no cross-validation, the unit's pooled-standardized features projected by its
  ``transform``. ``independent_r2`` and ``independent_r19``: the same sample fitted at ranks 2 and 19.
- **Nulls**, on one loop of 999 draws per basis at the unit's RRPP seed; the within-group indices are those
  ``RRPP(..., strata=<group>)`` draws, the unrestricted ones RRPP's without strata, the within-stage ones
  ``RRPP(..., strata=<stage>)``'s:

  - ``fl_within`` and ``fl_unrestricted``: the reduced model's fitted values plus its residuals permuted within
    group and with no restriction (RRPP's draws, bit for bit);
  - ``population_means``: the projected population cell means plus the reduced model's residuals within group;
  - ``population_null``: the projected population cell means plus the samples' deviations from them, within group;
  - ``exchange``: the rows of the coordinates permuted within stage (the group labels exchanged within stage).

  ``own`` carries ``fl_within``, ``fl_unrestricted`` and ``exchange``; ``independent`` all five;
  ``independent_r2`` and ``independent_r19`` ``fl_within`` and ``population_null``. Every null on a basis is
  compared with that basis's observed ``delta``, ``angle`` and ``shape`` by the harness's p-value rule. The
  population means are ``dataset.population_trajectories`` under the unit's own fitted preprocessor, one row per
  sample, projected by the basis's model.
- **Geometry**, per basis: the squared length of the net displacement pooled over the two groups (the mean of the
  groups' last-stage minus first-stage LS means) in the observed LS means, in the projected population means and as
  the mean over each null's 999 draws; each group's path length and within-cell dispersion
  (``dispersion_diagnosis_check.path_geometry``).

A failure of the independent sample fails the three independent bases; a failure of one fit, basis or null is
recorded for it alone.

**Parents.** ``settings.json``, ``rate_table.csv``, ``within_group_table.csv`` and ``diagnosis_table.csv`` under
``results/dispersion-diagnosis-2026-11-30/`` are bound by sha256; a changed file is refused by name in ``run``,
``merge`` and ``decide``.

Subcommands (outputs under ``--out-dir``):

- ``run`` — (a shard of) the units into ``records/shard_<i>_of_<N>.jsonl``; ``settings.json`` holds the settings
  and their hash, a resume or merge under other settings exits naming the differing keys, a resume skips complete
  units. ``--reps`` sets the fresh designs' replicates, ``--gate-reps`` the gate's.
- ``merge`` — ``rate_table.csv`` (the diagnosis's rows for the gate designs, then one row per design, basis, null
  and statistic under ``p < alpha``), ``cell_table.csv`` (rank quantiles, held-out AUROC, capture, own-basis
  consistency), ``geometry_table.csv`` (per design and basis: the common-trajectory readings and each null's mean
  over the observed one, and the diagnosis's path readings), ``diagnosis_table.csv`` (per design: units,
  completions and failures of each basis and null), ``accounting.json`` and ``reproduction.json`` (both gate
  designs against the diagnosis's committed ``rate_table.csv``, ``within_group_table.csv`` and
  ``diagnosis_table.csv``, exact on every count of every arm it defines, every differing row with both counts).
- ``decide`` — ``independent_basis_decision.json`` (rule version 1), from the merged aggregates and the bound
  parent tables alone: the gate ``reproduction_failed``; size of ``delta``, ``angle`` and ``shape`` at p < 0.05 on
  the independent basis at the cross-validated rank, on the fresh designs, in two families under the stage-span
  paper grade's count-plus-ceiling rule (``judge_rates``, imported unchanged): ``reference`` (``population_null``
  on the six designs, m = 18) and ``replication`` (``fl_within`` on the three designs at δ = 0.05, m = 9); a reading
  with fewer than 900 available units is unavailable and fails its family. The verdict, the first that applies:
  ``reproduction_failed`` | ``reference_invalid`` | ``not_replicated`` | ``estimated_null``, with its consequence.
  Beside it, never changing it: a label per basis and null on the band designs and on the ladder designs, the
  stage-effect ladder's counts by δ, the fixed-rank readings, the common-trajectory readings, the gate designs'
  counts under every new null beside their committed counts, production's own readings and the rank and held-out
  AUROC by design.

With ``--workers`` above 1, pin BLAS to one thread per process
(``OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1``).

Examples:

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

    # smoke
    python scripts/independent_basis_check.py run --reps 2 --gate-reps 2 --out-dir /tmp/ib --workers 8
    python scripts/independent_basis_check.py merge --out-dir /tmp/ib
    python scripts/independent_basis_check.py decide --out-dir /tmp/ib

    # one SLURM array task (scripts/independent_basis_array.sbatch), then merge and decide
"""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from time import perf_counter
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dispersion_diagnosis_check as ddc  # noqa: E402  (the gate's unit, the independent sample, the path readings)
import group_dispersion_check as gd  # noqa: E402  (design generators, unit settings, the strata, within-group rows)
import latent_space_comparison as lsc  # noqa: E402  (seeds, settings binding, CSV)
import span_split_check as ssc  # noqa: E402  (parent loading, records, paths)
import stage_span_paper_grade_decision as grade  # noqa: E402  (the count-plus-ceiling rule)
import univariate_baseline_check as ubc  # noqa: E402  (the unit's fields and inputs, the production block)

sys.path.pop(0)

DRIVER = "independent_basis_check"
DRIVER_VERSION = 1
RULE_VERSION = 1
PROFILE = "independent_basis"

BASE_SEED = ddc.BASE_SEED
DEFAULT_PERMUTATIONS = ddc.DEFAULT_PERMUTATIONS
GATE_REPLICATES = ddc.DEFAULT_REPLICATES
FRESH_REPLICATES = 1000
#: A judged reading with fewer available units is unavailable and fails its family.
MIN_AVAILABLE = 900

REPO = Path(__file__).resolve().parents[1]
PARENT_DIR = REPO / "results" / "dispersion-diagnosis-2026-11-30"
PARENT_FILE_NAMES: tuple[str, ...] = ("settings.json", "rate_table.csv", "within_group_table.csv",
                                      "diagnosis_table.csv")
PARENT_SOURCE = "dispersion diagnosis 2026-11-30"

CELLS = ddc.CELLS
CELL = ddc.CELL
KINDS: tuple[str, ...] = ("gate", "fresh")

GATE_DESIGNS: tuple[str, ...] = ("band_n320_r0.8", "band_n320_r0.5_s2")
#: The diagnosis's committed band design at equal dispersion: the band generator at a share of 0.8.
BAND_SOURCE_DESIGN = "band_n320_r0.8"
BAND_COLUMN = "band_n320"
BAND_DELTA = gd.BAND_DELTA
BAND_SAMPLES = 320
#: fresh design -> (stage effect, first-group share, second group's scale or None), in run order.
FRESH_DESIGNS: dict[str, tuple[float, float, float | None]] = {
    "ib_band_r0.8": (0.05, 0.8, None),
    "ib_band_r0.5": (0.05, 0.5, None),
    "ib_band_r0.5_s2": (0.05, 0.5, 2.0),
    "ib_delta0.1_r0.8": (0.1, 0.8, None),
    "ib_delta0.2_r0.8": (0.2, 0.8, None),
    "ib_delta0.5_r0.8": (0.5, 0.8, None),
}
BAND_FRESH: tuple[str, ...] = tuple(name for name, (delta, _, _) in FRESH_DESIGNS.items() if delta == BAND_DELTA)
#: The stage-effect ladder: the fresh designs at a share of 0.8 and equal dispersion, by δ.
LADDER: tuple[str, ...] = tuple(name for name, (_, share, scale) in FRESH_DESIGNS.items()
                                if share == 0.8 and scale is None)
LABEL_GROUPS: dict[str, tuple[str, ...]] = {
    "band": BAND_FRESH,
    "ladder": tuple(name for name in FRESH_DESIGNS if name not in BAND_FRESH),
}

STATISTICS: tuple[str, ...] = ddc.STATISTICS
ARM_RULE = ubc.RULE_STRICT
BASES: tuple[str, ...] = ("own", "independent", "independent_r2", "independent_r19")
INDEPENDENT_BASES: tuple[str, ...] = BASES[1:]
#: fixed-rank basis -> its rank; ``independent`` takes the unit's recorded rank.
FIXED_RANKS: dict[str, int] = {"independent_r2": 2, "independent_r19": 19}
NULLS: tuple[str, ...] = ("fl_within", "fl_unrestricted", "population_means", "population_null", "exchange")
BASIS_NULLS: dict[str, tuple[str, ...]] = {
    "own": ("fl_within", "fl_unrestricted", "exchange"),
    "independent": NULLS,
    "independent_r2": ("fl_within", "population_null"),
    "independent_r19": ("fl_within", "population_null"),
}
#: null -> which draws it takes.
NULL_DRAWS: dict[str, str] = {
    "fl_within": "within", "fl_unrestricted": "unrestricted", "population_means": "within",
    "population_null": "within", "exchange": "exchange",
}
JUDGED_BASIS = "independent"
FAMILIES: tuple[str, ...] = ("reference", "replication")
FAMILY_SPEC: dict[str, tuple[str, str, tuple[str, ...]]] = {
    "reference": (JUDGED_BASIS, "population_null", tuple(FRESH_DESIGNS)),
    "replication": (JUDGED_BASIS, "fl_within", BAND_FRESH),
}
FAMILY_M_EXPECTED: dict[str, int] = {"reference": 18, "replication": 9}
#: The ladder's readings: basis -> its nulls.
LADDER_READINGS: dict[str, tuple[str, ...]] = {
    "independent": ("fl_within", "population_means", "population_null"),
    "own": ("fl_unrestricted", "exchange"),
}
#: The diagnosis's arms each new reading on a gate unit repeats: (basis, null) -> its rate arm per statistic.
GATE_COMMITTED_ARMS: dict[tuple[str, str], tuple[str, ...]] = {
    ("own", "fl_unrestricted"): STATISTICS,
    ("own", "fl_within"): gd.WITHIN_ARMS,
    ("independent", "fl_within"): ddc.INDEPENDENT_WITHIN_ARMS,
    ("independent", "fl_unrestricted"): ddc.INDEPENDENT_UNRESTRICTED_ARMS,
}

RATE_COLUMNS: tuple[str, ...] = (*ubc.CELL_FIELDS, "arm", "basis", "null", "statistic", "rule", "rate", "se",
                                 "count", "rejections", "failures")
CELL_COLUMNS: tuple[str, ...] = (
    *ubc.CELL_FIELDS, "completed", "failures", "rank_q10", "rank_median", "rank_q90", "auroc_median",
    "capture_pooled_stage_median", "capture_group_difference_median", "own_consistent",
)
PATH_KEYS: tuple[str, ...] = ("path_excess_mean", "path_excess_median", "path_excess_share_above_zero",
                              "dispersion_ratio_median", "path_length_mean")
GEOMETRY_COLUMNS: tuple[str, ...] = (
    *ubc.CELL_FIELDS, "basis", "units", "common_observed_mean", "common_population_mean", "common_population_ratio",
    *(f"common_{null}_{part}" for null in NULLS for part in ("mean", "ratio")), *PATH_KEYS,
)
DIAGNOSIS_COLUMNS: tuple[str, ...] = (
    *ubc.CELL_FIELDS, "units", "completed", "block_completed", "block_failed",
    *(f"{basis}_{part}" for basis in BASES for part in ("completed", "failed")),
    *(f"{basis}.{null}_{part}" for basis in BASES for null in BASIS_NULLS[basis] for part in ("completed", "failed")),
)

VERDICTS: tuple[str, ...] = ("reproduction_failed", "reference_invalid", "not_replicated", "estimated_null")
_LIMIT = (
    " The readings hold for simulated Gaussian noise at 658 features, three stages and no covariates, and every "
    "unit is a null unit, so no null's power was read. The independent basis and the population means need what no "
    "cohort has, a second sample and the population itself: they locate the excess and repair nothing, and the "
    "exchange within stage tests the absence of any group effect and was recorded only. The decision rule was "
    "written after a pre-check that saw rejection rates. No verdict changes what `motco analyze` or the harness "
    "runs."
)
CONSEQUENCES: dict[str, str] = {
    "reproduction_failed": (
        "Nothing is read: a gate design does not reproduce the dispersion diagnosis's committed counts, so the "
        "bases, the seeds or the environment drifted. Find the drift before any rerun; a mismatch is diagnosed, "
        "never waived."
    ),
    "reference_invalid": (
        "A basis the measured samples did not fit loses size under draws of the data's own distribution, so the "
        "builder, the projection, the selected rank or the statistic is at fault, and nothing is read about the "
        "Freedman-Lane draws. Roadmap open item 18 stays open, narrowed to what the fixed-rank readings and the "
        "exchange show, and open item 17 keeps waiting on it." + _LIMIT
    ),
    "not_replicated": (
        "The dispersion diagnosis's two failing readings did not recur at 1,000 replicates on fresh units: on a "
        "basis the measured samples did not fit, draws within group hold size in the band. The documentation "
        "states this with the counts. Roadmap open item 18 moves to Done, and open item 17's reading uses the "
        "independent basis under draws within group, on fresh units of the unequal-dispersion designs under a "
        "decision written before they run." + _LIMIT
    ),
    "estimated_null": (
        "A stage basis the measured samples did not fit holds size at a weak stage effect under draws about the "
        "population means, and Freedman-Lane draws on it do not: the reduced model's fitted stage means carry "
        "noise that every draw keeps, which lengthens the trajectory common to both groups. The documentation "
        "states this with the stage-effect ladder, the common-trajectory ratios and production's own readings. "
        "Roadmap open item 18 moves to Done. Open item 17 names its reference: the independent basis under the "
        "population null, read on fresh units of the unequal-dispersion designs under a decision written before "
        "they run. If production's own angle exceeds on a fresh band design, the \"Not yet established\" entry on "
        "the stage effect says so with the count, and a new open item holds what a null would need there." + _LIMIT
    ),
}
DECISION_NAME = "independent_basis_decision.json"


# ── Designs and seeds ────────────────────────────────────────────────────────


def basis_seed(base_seed: int, design: str, replicate: int) -> int:
    """The independent sample's noise stream: the diagnosis's ``basis_seed``, imported unchanged."""

    return ddc.basis_seed(base_seed, design, replicate)


def arm_name(basis: str, null: str, statistic: str) -> str:
    return f"{basis}.{null}.{statistic}"


def gate_entries() -> list[dict[str, Any]]:
    """The two gate designs as the diagnosis declares them."""

    return [entry for entry in ddc.design_entries() if entry["design"] in GATE_DESIGNS]


def fresh_entries() -> list[dict[str, Any]]:
    """The six fresh designs in run order."""

    return [{"design": name, "delta": delta, "share": share, "scale": scale,
             "group": "band" if name in BAND_FRESH else "ladder", "n_samples": BAND_SAMPLES}
            for name, (delta, share, scale) in FRESH_DESIGNS.items()]


def band_generator(committed: Mapping[str, Any], directory: Path) -> dict[str, Any]:
    """The committed band generator: the diagnosis's ``band_n320_r0.8`` generator at a share of 0.5.

    ``group_dispersion_check.design_generator`` changes only the share and the scale, so undoing the share gives
    the band column's generator back; it must give both committed band designs again, at the band's stage effect
    on n = 320 samples.
    """

    designs = committed["unit_settings"]["units"]["designs"]
    if any(name not in designs for name in GATE_DESIGNS):
        raise SystemExit(f"{directory}/settings.json lacks a band design {list(GATE_DESIGNS)}.")
    band = gd.design_generator(designs[BAND_SOURCE_DESIGN]["generator"], 0.5, None)
    for name in GATE_DESIGNS:
        meta = committed["design_index"][name]
        if (meta["column"] != BAND_COLUMN
                or gd.design_generator(band, meta["share"], meta["scale"]) != designs[name]["generator"]):
            raise SystemExit(f"{directory}/settings.json: design {name!r} is not the band generator at its share "
                             "and scale.")
    deltas = {float(band[key]) for key in ubc.STAGE_EFFECT_KEYS}
    if (deltas != {BAND_DELTA} or int(band["n_samples"]) != BAND_SAMPLES or band["construction"] != "stage_span"
            or int(band["n_stages"]) != 3):
        raise SystemExit(f"{directory}/settings.json: the band generator is not stage_span at n = {BAND_SAMPLES} "
                         f"and δ = {BAND_DELTA} on three stages.")
    return band


def fresh_generator(band: Mapping[str, Any], delta: float, share: float, scale: float | None) -> dict[str, Any]:
    """The band generator with the share and scale set and the three stage-effect keys at ``delta``."""

    generator = gd.design_generator(band, share, scale)
    generator.update({key: float(delta) for key in ubc.STAGE_EFFECT_KEYS})
    return generator


# ── Parents ──────────────────────────────────────────────────────────────────


def parent_binding(parent_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """The bound parent files and the diagnosis's committed settings (hash-checked)."""

    directory = Path(parent_dir) if parent_dir is not None else PARENT_DIR
    stored = ssc.load_parent(directory)
    files = ubc._bind(directory / name for name in PARENT_FILE_NAMES)
    binding = {"dir": ssc._display_path(directory), "files": files, "settings_hash": stored["hash"],
               "source": PARENT_SOURCE}
    return binding, stored["settings"]


def check_bound_files(settings: Mapping[str, Any]) -> None:
    """Refuse, by name, a changed parent file."""

    ubc.check_parent_files(settings)


# ── Settings ─────────────────────────────────────────────────────────────────


def _select(entries: Sequence[dict[str, Any]], designs: Sequence[str] | None) -> list[dict[str, Any]]:
    if designs is None:
        return list(entries)
    return [entry for entry in entries if entry["design"] in designs]


def build_settings(
    *,
    replicates: int = FRESH_REPLICATES,
    gate_replicates: int = GATE_REPLICATES,
    permutations: int = DEFAULT_PERMUTATIONS,
    designs: Sequence[str] | None = None,
    parent_dir: Path | None = None,
) -> dict[str, Any]:
    """The run's settings: the gate designs on the diagnosis's committed generators, the fresh designs, the parent.

    Both kinds' unit settings are ``group_dispersion_check.unit_settings`` on their designs and the anchor cell, so
    ``univariate_baseline_check``'s unit helpers and the diagnosis's unit read them as their own.
    """

    directory = Path(parent_dir) if parent_dir is not None else PARENT_DIR
    binding, committed = parent_binding(directory)
    if committed.get("driver") != ddc.DRIVER:
        raise SystemExit(f"{directory}/settings.json is not the dispersion diagnosis's settings.")
    ddc._check_parent_units(committed, directory)
    known = [*GATE_DESIGNS, *FRESH_DESIGNS]
    if designs is not None:
        unknown = sorted(set(designs) - set(known))
        if unknown:
            raise SystemExit(f"Unknown design(s) {unknown}; expected a subset of {known}.")
    gate = _select(gate_entries(), designs)
    fresh = _select(fresh_entries(), designs)
    gate_generators = {entry["design"]: ddc.committed_generator(entry, committed, directory) for entry in gate}
    band = band_generator(committed, directory)
    fresh_generators = {entry["design"]: fresh_generator(band, entry["delta"], entry["share"], entry["scale"])
                        for entry in fresh}

    def units(generators: Mapping[str, Any], count: int) -> dict[str, Any] | None:
        if not generators:
            return None
        return gd.unit_settings(generators, CELLS, replicates=count, permutations=permutations)

    return {
        "driver": DRIVER,
        "driver_version": DRIVER_VERSION,
        "profile": PROFILE,
        "parent": binding,
        "parent_files": dict(binding["files"]),
        "base_seed": BASE_SEED,
        "permutations": int(permutations),
        "gate": {
            "designs": [entry["design"] for entry in gate],
            "replicates": int(gate_replicates),
            "design_index": {entry["design"]: {key: entry[key] for key in ("column", "share", "scale", "family")}
                             for entry in gate},
            "unit": "dispersion_diagnosis_check.evaluate_unit, unchanged, then production refitted at the recorded "
                    "rank and the independent-basis block",
            "unit_settings": units(gate_generators, gate_replicates),
        },
        "fresh": {
            "designs": [entry["design"] for entry in fresh],
            "replicates": int(replicates),
            "design_index": {entry["design"]: {key: entry[key] for key in entry if key != "design"}
                             for entry in fresh},
            "band_generator": band,
            "unit": "the dataset, production's cross-validated fit and its evaluation at the unit's RRPP seed "
                    "(univariate_baseline_check's production arm), then the independent-basis block",
            "unit_settings": units(fresh_generators, replicates),
        },
        "bases": {
            "own": "the production scores (a gate unit: production refitted at its recorded rank)",
            "independent": "dispersion_diagnosis_check.independent_dataset at basis_seed, production fitted to it at "
                           "the unit's recorded rank with no cross-validation, the unit's pooled-standardized "
                           "features projected by its transform",
            **{basis: f"the same independent sample fitted at rank {rank} with no cross-validation"
               for basis, rank in FIXED_RANKS.items()},
        },
        "basis_nulls": {basis: list(nulls) for basis, nulls in BASIS_NULLS.items()},
        "nulls": {
            "fl_within": "the reduced model's fitted values plus its residuals, permuted within group",
            "fl_unrestricted": "the reduced model's fitted values plus its residuals, permuted with no restriction",
            "population_means": "the projected population cell means plus the reduced model's residuals, permuted "
                                "within group",
            "population_null": "the projected population cell means plus the samples' deviations from them, "
                               "permuted within group",
            "exchange": "the rows of the coordinates permuted within stage",
        },
        "draws": "one loop of the unit's permutations per basis at its RRPP seed: within group as "
                 "RRPP(..., strata=<group>), unrestricted as RRPP without strata, within stage as "
                 "RRPP(..., strata=<stage>)",
        "population": "dataset.population_trajectories under the unit's own fitted preprocessor, one row per sample, "
                      "projected by the basis's model",
        "geometry": "per basis: the squared length of the net displacement pooled over the two groups in the "
                    "observed LS means, the projected population means and as the mean over each null's draws; "
                    "dispersion_diagnosis_check.path_geometry",
        "families": {family: {"basis": basis, "null": null, "designs": [d for d in members if d in fresh_generators]}
                     for family, (basis, null, members) in FAMILY_SPEC.items()},
        "label_groups": {group: list(members) for group, members in LABEL_GROUPS.items()},
        "ladder": list(LADDER),
        "judged_statistics": list(STATISTICS),
        "rule": ARM_RULE,
        "min_available": MIN_AVAILABLE,
    }


# ── Units ────────────────────────────────────────────────────────────────────


def _units_settings(settings: Mapping[str, Any], kind: str) -> Mapping[str, Any] | None:
    return settings[kind]["unit_settings"]


def run_units(settings: Mapping[str, Any]) -> list[lsc.Unit]:
    """The gate's units, then the fresh units; each design-major, then replicate."""

    out: list[lsc.Unit] = []
    for kind in KINDS:
        units = _units_settings(settings, kind)
        if units is not None:
            out.extend(ubc.profile_units(units))
    return out


def unit_kind(settings: Mapping[str, Any], design: str) -> str:
    for kind in KINDS:
        if design in settings[kind]["designs"]:
            return kind
    raise KeyError(f"Design {design!r} is in neither kind.")


# ── Readings ─────────────────────────────────────────────────────────────────


def _failed(exc: Exception) -> dict[str, Any]:
    return {"status": "failed", "error_type": type(exc).__name__, "error_message": str(exc)}


def _rejects(p_values: Mapping[str, Any]) -> dict[str, bool | None]:
    return {statistic: ubc.rejects(p_values.get(statistic), ARM_RULE) for statistic in STATISTICS}


def draw_indices(n: int, seed: int, permutations: int, *, groups: np.ndarray, stages: np.ndarray
                 ) -> dict[str, list[np.ndarray]]:
    """The unit's three sets of draws, each from its own generator seeded by the unit's RRPP seed.

    ``within`` is what ``RRPP(..., strata=groups)`` draws, ``unrestricted`` what RRPP draws without strata and
    ``exchange`` what ``RRPP(..., strata=stages)`` draws, index for index.
    """

    from motco.stats.permutation import _stratified_permutation, strata_groups

    group_rows, stage_rows = strata_groups(groups, n), strata_groups(stages, n)
    within_rng, unrestricted_rng, exchange_rng = (np.random.default_rng(seed) for _ in range(3))
    out: dict[str, list[np.ndarray]] = {"within": [], "unrestricted": [], "exchange": []}
    for _ in range(int(permutations)):
        out["within"].append(_stratified_permutation(within_rng, group_rows, n))
        out["unrestricted"].append(unrestricted_rng.permutation(n))
        out["exchange"].append(_stratified_permutation(exchange_rng, stage_rows, n))
    return out


def reduced_parts(matrix: Any, model_reduced: Any) -> tuple[np.ndarray, np.ndarray]:
    """The reduced model's fitted values and residuals of ``matrix``, computed as ``RRPP`` computes them."""

    import pandas as pd

    from motco.stats.trajectory import estimate_betas

    frame = pd.DataFrame(matrix)
    betas = estimate_betas(model_reduced, frame)
    fitted = np.matmul(model_reduced, betas)
    fitted.index = frame.index
    residual = frame - fitted
    return np.asarray(fitted), np.asarray(residual)


def ls_mean_map(design: Any) -> np.ndarray:
    """``W`` with ``W @ Y`` the LS means of ``Y`` under the full model (for the geometry readings only)."""

    x = np.asarray(design.model_full, dtype=float)
    return np.asarray(design.ls_means, dtype=float) @ np.linalg.solve(x.T @ x, x.T)


def common_squared_length(ls_means: Any, contrast: Sequence[Sequence[int]]) -> float:
    """The squared length of the mean over the groups of each group's last-stage minus first-stage LS mean."""

    means = np.asarray(ls_means, dtype=float)
    pooled = np.mean([means[rows[-1]] - means[rows[0]] for rows in contrast], axis=0)
    return float(pooled @ pooled)


def null_draw(null: str, fitted: np.ndarray | None, permuted: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """One draw of ``null``: the fitted part plus the permuted part's rows ``idx`` (``exchange`` has no fitted part).

    The addition is ``RRPP``'s own, so a Freedman–Lane draw here is RRPP's bit for bit.
    """

    if null not in NULL_DRAWS:
        raise ValueError(f"Unknown null {null!r}.")
    if fitted is None:
        return permuted[idx, :]
    return fitted + permuted[idx, :]


def null_parts(null: str, values: np.ndarray, fitted: np.ndarray, residual: np.ndarray, population: np.ndarray
               ) -> tuple[np.ndarray | None, np.ndarray]:
    """``null``'s fitted and permuted parts on one basis."""

    if null in ("fl_within", "fl_unrestricted"):
        return fitted, residual
    if null == "population_means":
        return population, residual
    if null == "population_null":
        return population, values - population
    if null == "exchange":
        return None, values
    raise ValueError(f"Unknown null {null!r}.")


def basis_reading(
    matrix: Any,
    population: Any,
    dataset: Any,
    params: Any,
    design: Any,
    draws: Mapping[str, Sequence[np.ndarray]],
    nulls: Sequence[str],
    *,
    keep_draws: bool = False,
) -> dict[str, Any]:
    """``delta``, ``angle`` and ``shape`` on one basis under each of ``nulls``, and the basis's geometry.

    ``matrix`` holds the unit's coordinates in the basis and ``population`` the projected population means, one
    row per sample. The nulls share one loop over the draws; every null is compared with the same observed
    statistics by the harness's p-value rule. A null that raises is recorded as failed and leaves the others.
    ``keep_draws`` adds each null's statistics and common-trajectory lengths draw by draw (tests only).
    """

    from motco.simulations.evaluation import _empirical_p_value, _extract_pair_statistics
    from motco.stats.trajectory import estimate_difference

    estimator = params.resolved_orientation_estimator
    shape_available = len(design.stage_levels) >= 3

    def statistics(values: np.ndarray) -> dict[str, float]:
        deltas, angles, shapes = estimate_difference(
            Y=values, model_matrix=design.model_full, LS_means=design.ls_means, contrast=design.contrast,
            orientation_estimator=estimator,
        )
        return _extract_pair_statistics(deltas, angles, shapes, shape_available=shape_available)

    values = np.asarray(matrix, dtype=float)
    projected = np.asarray(population, dtype=float)
    observed = statistics(values)
    fitted, residual = reduced_parts(matrix, design.model_reduced)
    weights = ls_mean_map(design)
    kept = [statistic for statistic in STATISTICS if shape_available or statistic != "shape"]
    state: dict[str, dict[str, Any]] = {}
    for null in nulls:
        state[null] = {"parts": null_parts(null, values, fitted, residual, projected), "error": None,
                       "nulls": {statistic: [] for statistic in kept}, "common": []}
    for draw in range(len(draws["within"])):
        for null in nulls:
            entry = state[null]
            if entry["error"] is not None:
                continue
            try:
                fitted_part, permuted_part = entry["parts"]
                drawn = null_draw(null, fitted_part, permuted_part, draws[NULL_DRAWS[null]][draw])
                reading = statistics(drawn)
                for statistic in kept:
                    entry["nulls"][statistic].append(float(reading[statistic]))
                entry["common"].append(common_squared_length(weights @ drawn, design.contrast))
            except Exception as exc:  # recorded for this null only
                entry["error"] = exc
    readings: dict[str, Any] = {}
    for null in nulls:
        entry = state[null]
        if entry["error"] is not None:
            readings[null] = _failed(entry["error"])
            continue
        p_values = {statistic: _empirical_p_value(entry["nulls"][statistic], float(value))
                    for statistic, value in observed.items() if statistic in entry["nulls"] and np.isfinite(value)}
        readings[null] = {
            "status": "completed",
            "p_values": lsc._finite(p_values),
            "rejects": _rejects(p_values),
            "null_median": {statistic: float(np.median(values_)) for statistic, values_ in entry["nulls"].items()},
            "common_mean": float(np.mean(entry["common"])),
            "draws": len(entry["common"]),
        }
        if keep_draws:
            readings[null]["null_statistics"] = entry["nulls"]
            readings[null]["common"] = entry["common"]
    geometry = ddc.path_geometry(matrix, dataset, params)
    geometry["common_observed"] = common_squared_length(weights @ values, design.contrast)
    geometry["common_population"] = common_squared_length(weights @ projected, design.contrast)
    return {"pair_statistics": lsc._finite(observed), "nulls": readings, "geometry": geometry}


def population_rows(dataset: Any, params: Any, features: Any) -> Any:
    """The population cell means under the unit's own fitted preprocessor, one row per sample, as ``features``.

    The preprocessor is fitted as production fits it (pooled per-feature scalers on the measured blocks), so the
    columns are the unit's pooled-standardized features in their order.
    """

    import pandas as pd

    from motco.simulations.evaluation import _measured_layers
    from motco.simulations.preprocessing import concatenate_blocks, fit_omics_preprocessor

    if dataset.population_trajectories is None:
        raise ValueError("The dataset carries no population trajectories.")
    preprocessor = fit_omics_preprocessor(dataset, _measured_layers(params.integration_params or {}))
    joint = concatenate_blocks(preprocessor.transform_population(dataset.population_trajectories))
    if list(joint.columns) != [str(column) for column in features.columns]:
        raise ValueError("The population means' columns are not the unit's features in their order.")
    metadata = dataset.metadata
    keys = list(zip(metadata[params.group_col].astype(str), metadata[params.stage_col].astype(str), strict=True))
    rows = np.vstack([np.asarray(joint.loc[key], dtype=float) for key in keys])
    return pd.DataFrame(rows, index=features.index, columns=features.columns)


def _scores(model: Any, features: Any, like: Any) -> Any:
    """``model.transform`` of ``features`` indexed as ``like``; columns named by component."""

    import pandas as pd

    scores = np.asarray(model.transform(np.asarray(features, dtype=float)))
    return pd.DataFrame(scores, index=like.index, columns=[f"LV{index + 1}" for index in range(scores.shape[1])])


def _projected(model: Any, population: Any) -> np.ndarray:
    return np.asarray(model.transform(np.asarray(population, dtype=float)), dtype=float)


def own_check(reading: Mapping[str, Any], production: Mapping[str, Any]) -> dict[str, bool]:
    """Whether the own basis's statistics and unrestricted p-values are the production record's exactly."""

    unrestricted = (reading.get("nulls") or {}).get("fl_unrestricted") or {}
    return {
        "same_statistics": gd.same_statistics(reading["pair_statistics"], production.get("pair_statistics") or {}),
        "same_p_values": unrestricted.get("p_values") == production.get("p_values"),
    }


def basis_block(
    unit: lsc.Unit,
    units: Mapping[str, Any],
    dataset: Any,
    params: Any,
    own: Any,
    production: Mapping[str, Any],
) -> tuple[dict[str, Any], dict[str, float]]:
    """The four bases' readings of one unit and their timing; a failure is recorded, never raised.

    ``own`` is the production fit (its scores, model and pooled-standardized features). A failure before any basis
    is the block's; the independent sample's fails the three independent bases; a fit's or a reading's fails its
    basis alone.
    """

    from motco.simulations.evaluation import (
        build_simulation_trajectory_design,
        integrate_semisynthetic_dataset,
        stage_strata,
    )
    from motco.simulations.reference import load_reference

    timing: dict[str, float] = {}
    mark = perf_counter()
    rank = int(production["rank"])
    seed = basis_seed(int(units["units"]["base_seed"]), unit.design, unit.replicate)
    try:
        if own.artifacts is None:
            raise RuntimeError("The production fit carries no artifacts; the bases need its model and features.")
        features = own.artifacts.features
        design = build_simulation_trajectory_design(dataset.metadata, group_col=params.group_col,
                                                    stage_col=params.stage_col)
        groups = gd.group_strata(dataset.metadata, params.group_col, params.stage_col)
        stages = stage_strata(dataset.metadata, params.stage_col, design.stage_levels)
        draws = draw_indices(len(groups), int(params.seed), int(params.permutations), groups=groups, stages=stages)
        population = population_rows(dataset, params, features)
    except Exception as exc:  # recorded for the block
        timing["setup"] = perf_counter() - mark
        return _failed(exc), timing
    timing["setup"] = perf_counter() - mark
    out: dict[str, Any] = {"status": "completed", "rank": rank, "basis_seed": seed, "bases": {}}
    bases = out["bases"]

    mark = perf_counter()
    try:
        reading = basis_reading(own.matrix, _projected(own.artifacts.model, population), dataset, params, design,
                                draws, BASIS_NULLS["own"])
        bases["own"] = {"status": "completed", "rank": rank, **reading, "check": own_check(reading, production)}
    except Exception as exc:  # recorded for this basis only
        bases["own"] = _failed(exc)
    timing["own_nulls"] = perf_counter() - mark

    mark = perf_counter()
    try:
        generator = ubc.stage_span_generator_params(unit, units)
        sample = ddc.independent_dataset(generator, noise_rng=np.random.default_rng(seed), reference=load_reference())
    except Exception as exc:  # recorded for the independent bases
        timing["independent_sample"] = perf_counter() - mark
        for basis in INDEPENDENT_BASES:
            bases[basis] = _failed(exc)
        return out, timing
    timing["independent_sample"] = perf_counter() - mark
    fits: dict[int, Any] = {}
    for basis in INDEPENDENT_BASES:
        basis_rank = FIXED_RANKS.get(basis, rank)
        mark = perf_counter()
        try:
            if basis_rank not in fits:
                fit = integrate_semisynthetic_dataset(sample, gd.forced_rank_params(params, basis_rank))
                if fit.artifacts is None:
                    raise RuntimeError("The independent fit carries no artifacts; the projection needs its model.")
                fits[basis_rank] = fit.artifacts.model
            model = fits[basis_rank]
            timing[f"{basis}_fit"] = perf_counter() - mark
            mark = perf_counter()
            scores = (ddc.project(model, features, own.matrix) if basis == "independent"
                      else _scores(model, features, own.matrix))
            reading = basis_reading(scores, _projected(model, population), dataset, params, design, draws,
                                    BASIS_NULLS[basis])
            bases[basis] = {"status": "completed", "rank": basis_rank, **reading}
        except Exception as exc:  # recorded for this basis only
            bases[basis] = _failed(exc)
        timing[f"{basis}_nulls"] = perf_counter() - mark
    return out, timing


# ── The unit ─────────────────────────────────────────────────────────────────


def production_block(result: Any) -> dict[str, Any]:
    """The univariate baseline's production block of one evaluation."""

    metadata = result.latent_matrix_metadata
    return {
        "rank": int(metadata["selected_lv"]),
        "cv_mean_auroc": metadata.get("cv_mean_auroc"),
        "pair_statistics": lsc._finite(result.pair_statistics),
        "p_values": lsc._finite(result.p_values),
        "p_min": ubc.omnibus_p(result.p_values),
        "p_minp": ubc.minp_p_value(result.pair_statistics, result.null_distributions or {}),
        "span_capture": ubc._capture(result),
    }


def fresh_unit(unit: lsc.Unit, units: Mapping[str, Any]) -> dict[str, Any]:
    """One dataset, production's cross-validated fit and evaluation, then the four bases' readings."""

    from motco.simulations.evaluation import evaluate_semisynthetic_trajectory, integrate_semisynthetic_dataset

    start = perf_counter()
    timing: dict[str, float] = {}
    base: dict[str, Any] = {}
    try:
        base = {**ubc.unit_fields(unit, units),
                "basis_seed": basis_seed(int(units["units"]["base_seed"]), unit.design, unit.replicate),
                "settings_hash": lsc.settings_hash(units)}
        dataset, params = ubc.unit_inputs(unit, units, base)
        mark = perf_counter()
        latent = integrate_semisynthetic_dataset(dataset, params)
        timing["fit"] = perf_counter() - mark
        mark = perf_counter()
        result = evaluate_semisynthetic_trajectory(dataset, params, latent=latent)
        timing["evaluation"] = perf_counter() - mark
        production = production_block(result)
    except Exception as exc:  # recorded, never aborts the shard
        timing["unit"] = perf_counter() - start
        fallback = {"profile": units["profile"], "design": unit.design, "cell": unit.cell,
                    "replicate": int(unit.replicate)}
        return {**fallback, **base, "status": "failed", "error_type": type(exc).__name__,
                "error_message": str(exc), "independent_basis": {"status": "skipped", "reason": "the unit failed"},
                "runtime_seconds": timing}
    mark = perf_counter()
    block, block_timing = basis_block(unit, units, dataset, params, latent, production)
    timing.update(block_timing)
    timing["independent_basis"] = perf_counter() - mark
    timing["unit"] = perf_counter() - start
    return lsc._jsonable({**base, "status": "completed", "production": production, "independent_basis": block,
                          "runtime_seconds": timing})


def gate_unit(unit: lsc.Unit, units: Mapping[str, Any]) -> dict[str, Any]:
    """The diagnosis's unit, unchanged, then production refitted at its rank and the four bases' readings."""

    from motco.simulations.evaluation import integrate_semisynthetic_dataset

    start = perf_counter()
    record = dict(ddc.evaluate_unit(unit, units))
    mark = perf_counter()
    timing: dict[str, float] = {}
    if record.get("status") == "completed":
        try:
            fields = ubc.unit_fields(unit, units)
            dataset, params = ubc.unit_inputs(unit, units, fields)
            own = integrate_semisynthetic_dataset(
                dataset, gd.forced_rank_params(params, int(record["production"]["rank"])))
            timing["own_refit"] = perf_counter() - mark
        except Exception as exc:  # recorded for the block only
            timing["own_refit"] = perf_counter() - mark
            block: dict[str, Any] = _failed(exc)
        else:
            block, block_timing = basis_block(unit, units, dataset, params, own, record["production"])
            timing.update(block_timing)
    else:
        block = {"status": "skipped", "reason": "the diagnosis's unit failed"}
    record["independent_basis"] = block
    runtime = dict(record.get("runtime_seconds") or {})
    runtime["diagnosis_unit"] = runtime.get("unit")
    runtime.update(timing)
    runtime["independent_basis"] = perf_counter() - mark
    runtime["unit"] = perf_counter() - start
    record["runtime_seconds"] = runtime
    return lsc._jsonable(record)


def evaluate_unit(unit: lsc.Unit, settings: Mapping[str, Any]) -> dict[str, Any]:
    kind = unit_kind(settings, unit.design)
    units = _units_settings(settings, kind)
    assert units is not None
    return gate_unit(unit, units) if kind == "gate" else fresh_unit(unit, units)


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
            append(position, evaluate_unit(unit, settings))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(evaluate_unit, unit, settings) for unit in pending]
            for position, future in enumerate(as_completed(futures), start=1):
                append(position, future.result())
    return len(pending)


# ── Merge ────────────────────────────────────────────────────────────────────


def _block(record: Mapping[str, Any]) -> Mapping[str, Any]:
    return record.get("independent_basis") or {}


def _basis(record: Mapping[str, Any], basis: str) -> Mapping[str, Any]:
    return (_block(record).get("bases") or {}).get(basis) or {}


def _null(record: Mapping[str, Any], basis: str, null: str) -> Mapping[str, Any]:
    return (_basis(record, basis).get("nulls") or {}).get(null) or {}


def _reading_sets(group: Sequence[Mapping[str, Any]]) -> dict[Any, list[Mapping[str, Any]]]:
    """The units each part read: the unit, the block, each basis and each basis's null completed."""

    completed = [r for r in group if r.get("status") == "completed"]
    blocks = [r for r in completed if _block(r).get("status") == "completed"]
    out: dict[Any, list[Mapping[str, Any]]] = {"completed": completed, "block": blocks}
    for basis in BASES:
        members = [r for r in blocks if _basis(r, basis).get("status") == "completed"]
        out[basis] = members
        for null in BASIS_NULLS[basis]:
            out[(basis, null)] = [r for r in members if _null(r, basis, null).get("status") == "completed"]
    return out


def _kind_groups(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]
                 ) -> list[tuple[str, dict[str, Any], list[Mapping[str, Any]]]]:
    """(kind, cell fields, records) per design and cell, gate designs first, in the settings' order."""

    out = []
    for kind in KINDS:
        units = _units_settings(settings, kind)
        if units is None:
            continue
        mine = [r for r in records if str(r["design"]) in settings[kind]["designs"]]
        out.extend((kind, fields, group) for fields, group in ubc._cell_groups(mine, units))
    return out


def reading_rows(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]
                 ) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """One rate row per design, basis, null and statistic, and the per-design accounting of the readings.

    A rate counts the units its null read on its basis; ``failures`` counts every other unit of the design (a
    failed unit, block, basis or null).
    """

    rates, table = [], []
    for _, fields, group in _kind_groups(records, settings):
        read = _reading_sets(group)
        row: dict[str, Any] = {**fields, "units": len(group), "completed": len(read["completed"]),
                               "block_completed": len(read["block"]),
                               "block_failed": len(read["completed"]) - len(read["block"])}
        for basis in BASES:
            row[f"{basis}_completed"] = len(read[basis])
            row[f"{basis}_failed"] = len(read["block"]) - len(read[basis])
            for null in BASIS_NULLS[basis]:
                members = read[(basis, null)]
                row[f"{basis}.{null}_completed"] = len(members)
                row[f"{basis}.{null}_failed"] = len(read[basis]) - len(members)
                for statistic in STATISTICS:
                    values = [(_null(r, basis, null).get("rejects") or {}).get(statistic) for r in members]
                    rates.append({**fields, "arm": arm_name(basis, null, statistic), "basis": basis, "null": null,
                                  "statistic": statistic, "rule": ARM_RULE, **ssc._rate_row(values),
                                  "failures": len(group) - len(members)})
        table.append(row)
    return rates, table


def rate_rows(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The diagnosis's rate rows for each gate design, then every design's new rows."""

    new, _ = reading_rows(records, settings)
    by_design: dict[str, list[dict[str, Any]]] = {}
    for row in new:
        by_design.setdefault(str(row["design"]), []).append(row)
    out: list[dict[str, Any]] = []
    gate_units = _units_settings(settings, "gate")
    gate_records = [r for r in records if str(r["design"]) in settings["gate"]["designs"]]
    parent = ddc.rate_rows(gate_records, gate_units) if gate_units is not None else []
    for kind in KINDS:
        for design in settings[kind]["designs"]:
            out.extend({**row, "basis": None, "null": None, "statistic": None} for row in parent
                       if str(row["design"]) == design)
            out.extend(by_design.get(design, []))
    return out


def cell_rows(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Per design: the fit, its capture shares and how many units' own basis reproduced production exactly."""

    rows = []
    for _, fields, group in _kind_groups(records, settings):
        completed = [r for r in group if r.get("status") == "completed"]
        ranks = [r["production"]["rank"] for r in completed]
        checks = [_basis(r, "own").get("check") or {} for r in completed]
        rows.append({
            **fields,
            "completed": len(completed),
            "failures": len(group) - len(completed),
            "rank_q10": ubc._quantile(ranks, 0.1),
            "rank_median": ubc._quantile(ranks, 0.5),
            "rank_q90": ubc._quantile(ranks, 0.9),
            "auroc_median": ubc._median(r["production"].get("cv_mean_auroc") for r in completed),
            "capture_pooled_stage_median": ubc._median(
                (r["production"].get("span_capture") or {}).get("pooled_stage") for r in completed),
            "capture_group_difference_median": ubc._median(
                (r["production"].get("span_capture") or {}).get("group_difference") for r in completed),
            "own_consistent": sum(1 for check in checks
                                  if check.get("same_statistics") is True and check.get("same_p_values") is True),
        })
    return rows


def _ratio(numerator: float | None, denominator: float | None) -> float | None:
    return numerator / denominator if numerator is not None and denominator else None


def geometry_rows(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Per design and basis: the common-trajectory readings and the diagnosis's path readings.

    Each null's ratio is its mean draw length over the observed length, both averaged over the units that null
    read; the population's over the units the basis read.
    """

    rows = []
    for _, fields, group in _kind_groups(records, settings):
        read = _reading_sets(group)
        for basis in BASES:
            members = read[basis]
            geometry = [_basis(r, basis).get("geometry") or {} for r in members]
            observed = ubc._mean(g.get("common_observed") for g in geometry)
            population = ubc._mean(g.get("common_population") for g in geometry)
            row: dict[str, Any] = {**fields, "basis": basis, "units": len(members),
                                   "common_observed_mean": observed, "common_population_mean": population,
                                   "common_population_ratio": _ratio(population, observed)}
            for null in NULLS:
                if null not in BASIS_NULLS[basis]:
                    row[f"common_{null}_mean"] = row[f"common_{null}_ratio"] = None
                    continue
                users = read[(basis, null)]
                mean = ubc._mean(_null(r, basis, null).get("common_mean") for r in users)
                base = ubc._mean((_basis(r, basis).get("geometry") or {}).get("common_observed") for r in users)
                row[f"common_{null}_mean"] = mean
                row[f"common_{null}_ratio"] = _ratio(mean, base)
            paths = [g for g in geometry if g.get("path_lengths")]
            excess = [g["path_lengths"][1] / g["path_lengths"][0] - 1.0 for g in paths]
            ratio = [g["within_cell_sd"][1] / g["within_cell_sd"][0] for g in paths]
            row.update({
                "path_excess_mean": ubc._mean(excess), "path_excess_median": ubc._median(excess),
                "path_excess_share_above_zero": (sum(1 for value in excess if value > 0) / len(excess)
                                                 if excess else None),
                "dispersion_ratio_median": ubc._median(ratio),
                "path_length_mean": ubc._mean(float(np.mean(g["path_lengths"])) for g in paths),
            })
            rows.append(row)
    return rows


def readings_accounting(table: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    def by_design(key: str) -> dict[str, int]:
        return {f"{row['design']}/{row['cell']}": int(row[key]) for row in table if int(row.get(key) or 0)}

    keys = ["block_failed", *(f"{basis}_failed" for basis in BASES),
            *(f"{basis}.{null}_failed" for basis in BASES for null in BASIS_NULLS[basis])]
    return {
        "block_completed": sum(int(row["block_completed"]) for row in table),
        **{key: sum(int(row[key]) for row in table) for key in keys},
        "failed_by_design": {key: found for key in keys if (found := by_design(key))},
    }


def _kind_core_hours(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for kind in KINDS:
        mine = [r for r in records if str(r["design"]) in settings[kind]["designs"]]
        seconds = [float((r.get("runtime_seconds") or {}).get("unit") or 0.0) for r in mine]
        stages: dict[str, list[float]] = {}
        for record in mine:
            for stage, value in (record.get("runtime_seconds") or {}).items():
                if value is not None:
                    stages.setdefault(stage, []).append(float(value))
        out[kind] = {"units": len(mine), "core_hours": sum(seconds) / 3600.0,
                     "unit_seconds_mean": ubc._mean(seconds),
                     "stage_seconds_mean": {stage: ubc._mean(values) for stage, values in sorted(stages.items())}}
    return out


def committed_tables(settings: Mapping[str, Any]) -> dict[str, list[dict[str, Any]]]:
    directory = ssc._resolve(settings["parent"]["dir"])
    return {name: lsc._read_csv(directory / f"{name}.csv")
            for name in ("rate_table", "within_group_table", "diagnosis_table")}


_COMPARED_COLUMNS: dict[str, tuple[str, ...]] = {
    "within_group_table": ddc.WITHIN_COUNT_COLUMNS,
    "diagnosis_table": ddc.DIAGNOSIS_COLUMNS[len(ubc.CELL_FIELDS):],
}


def reproduction(
    tables: Mapping[str, Sequence[Mapping[str, Any]]],
    committed: Mapping[str, Sequence[Mapping[str, Any]]],
    settings: Mapping[str, Any],
) -> dict[str, Any]:
    """Both gate designs against the diagnosis's committed tables on the anchor, exact on every count.

    ``tables`` and ``committed`` map ``rate_table``, ``within_group_table`` and ``diagnosis_table`` to their rows.
    A rate row is compared on its available and rejected counts for every arm the diagnosis defines; a
    within-group or diagnosis row on every count column.
    """

    designs = list(settings["gate"]["designs"])
    base = {"source": settings["parent"]["source"], "files": dict(settings["parent_files"]), "designs": designs}
    if not designs:
        return {**base, "passed": False, "rows_compared": 0, "by_design": {}, "differing": [], "unresolved_rows": [],
                "reason": "no gate design is in this run"}
    arms = set(ddc.RATE_ARMS)

    def counts(name: str, row: Mapping[str, Any]) -> Any:
        if name == "rate_table":
            return ubc._counts(row)
        return {column: int(row[column]) for column in _COMPARED_COLUMNS[name]}

    def keyed(source: Mapping[str, Sequence[Mapping[str, Any]]]) -> dict[tuple[str, str, str], Any]:
        out: dict[tuple[str, str, str], Any] = {}
        for name, rows in source.items():
            for row in rows:
                if str(row["design"]) not in designs or str(row["cell"]) != CELL:
                    continue
                if name == "rate_table":
                    if row.get("basis") not in (None, "") or str(row["arm"]) not in arms:
                        continue
                    out[(str(row["design"]), name, str(row["arm"]))] = counts(name, row)
                else:
                    out[(str(row["design"]), name, name)] = counts(name, row)
        return out

    mine, theirs = keyed(tables), keyed(committed)
    differing, unresolved = [], []
    by_design = {design: {"rows_compared": 0, "differing": 0} for design in designs}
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
    return {**base, "passed": compared > 0 and not differing and not unresolved, "rows_compared": compared,
            "by_design": by_design, "differing": differing, "unresolved_rows": unresolved}


def merge(out_dir: Path) -> dict[str, Any]:
    """Merge the shards and write the tables, the accounting and the reproduction check."""

    directory = Path(out_dir)
    settings = lsc.load_settings(directory)
    check_bound_files(settings)
    hashes = {kind: lsc.settings_hash(units) for kind in KINDS if (units := _units_settings(settings, kind))}
    expected_keys = [ubc.unit_key(unit) for unit in run_units(settings)]
    raw: list[dict[str, Any]] = []
    for path in sorted((directory / "records").glob("shard_*.jsonl")):
        raw.extend(ssc.read_records([path], ubc.record_key).values())
    stale = sorted({ubc.record_key(r) for r in raw
                    if r.get("settings_hash") != hashes.get(unit_kind(settings, str(r["design"])))})
    if stale:
        raise SystemExit(f"{len(stale)} record(s) were written under other settings, e.g. {stale[:3]}; refusing.")
    seen: dict[str, int] = {}
    for record in raw:
        seen[ubc.record_key(record)] = seen.get(ubc.record_key(record), 0) + 1
    by_key = {ubc.record_key(r): r for r in raw}
    records = [by_key[key] for key in expected_keys if key in by_key]
    with (directory / "merged.jsonl").open("w", encoding="utf-8") as handle:
        handle.write("".join(lsc._line(record) for record in records))
    _, table = reading_rows(records, settings)
    summary = {
        **ubc.accounting(records, settings, expected=len(expected_keys),
                         duplicates=sum(count - 1 for count in seen.values())),
        "unit_settings_hashes": hashes,
        "by_kind": _kind_core_hours(records, settings),
        "readings": readings_accounting(table),
    }
    rates = rate_rows(records, settings)
    lsc._write_csv(directory / "rate_table.csv", rates, RATE_COLUMNS)
    lsc._write_csv(directory / "cell_table.csv", cell_rows(records, settings), CELL_COLUMNS)
    lsc._write_csv(directory / "geometry_table.csv", geometry_rows(records, settings), GEOMETRY_COLUMNS)
    lsc._write_csv(directory / "diagnosis_table.csv", table, DIAGNOSIS_COLUMNS)
    lsc._write_json(directory / "accounting.json", summary)
    gate_units = _units_settings(settings, "gate")
    gate_records = [r for r in records if str(r["design"]) in settings["gate"]["designs"]]
    mine: dict[str, list[dict[str, Any]]] = {"rate_table": rates, "within_group_table": [], "diagnosis_table": []}
    if gate_units is not None:
        mine["within_group_table"] = gd.within_group_rows(gate_records, gate_units)[1]
        mine["diagnosis_table"] = ddc.diagnosis_rows(gate_records, gate_units)[1]
    result = reproduction(mine, committed_tables(settings), settings)
    lsc._write_json(directory / "reproduction.json", result)
    return {
        **{key: summary[key] for key in ("complete_units", "missing_units", "failed_units", "recorded_core_hours")},
        "readings_failed": summary["readings"]["failed_by_design"],
        "reproduction_passed": result["passed"],
        "reproduction_differing": len(result["differing"]),
    }


# ── Decision (pure functions) ────────────────────────────────────────────────


def _rate_index(block: Mapping[str, Any]) -> dict[tuple, Mapping[str, Any]]:
    return ubc._index([row for row in block["rates"] if row.get("basis") not in (None, "")],
                      "design", "cell", "arm")


def _meta(settings: Mapping[str, Any], design: str) -> dict[str, Any]:
    return dict(settings["fresh"]["design_index"].get(design) or settings["gate"]["design_index"].get(design) or {})


def _observation(rates: Mapping[tuple, Mapping[str, Any]], settings: Mapping[str, Any], design: str, basis: str,
                 null: str, statistic: str, *, min_available: int) -> dict[str, Any]:
    meta = _meta(settings, design)
    return ddc.size_observation(
        rates.get((design, CELL, arm_name(basis, null, statistic))), min_available=min_available, design=design,
        **{key: meta.get(key) for key in ("delta", "share", "scale")}, basis=basis, null=null, statistic=statistic,
    )


def family_readings(block: Mapping[str, Any]) -> dict[str, list[dict[str, Any]]]:
    """Every family's observations: each declared fresh design, one per statistic (a missing design unavailable)."""

    rates, settings = _rate_index(block), block["settings"]
    return {family: [_observation(rates, settings, design, basis, null, statistic,
                                  min_available=int(settings["min_available"]))
                     for design in members for statistic in STATISTICS]
            for family, (basis, null, members) in FAMILY_SPEC.items()}


def size_reading(block: Mapping[str, Any]) -> dict[str, Any]:
    readings = family_readings(block)
    return {family: {**grade.judge_rates(readings[family]), "m_expected": FAMILY_M_EXPECTED[family]}
            for family in FAMILIES}


def verdict_of(reproduction_result: Mapping[str, Any], holds: Mapping[str, bool]) -> str:
    """The first verdict that applies, in the fixed order."""

    if not reproduction_result.get("passed"):
        return "reproduction_failed"
    if not holds["reference"]:
        return "reference_invalid"
    if holds["replication"]:
        return "not_replicated"
    return "estimated_null"


_FAMILY_KEYS: tuple[str, ...] = (
    "holds", "m", "m_expected", "median_n_available", "allowed_exceedances", "observed_exceedances",
    "ceiling_at_median", "n_above_ceiling", "n_unavailable",
)


def _label(judged: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "label": "holds" if judged["holds"] else "exceeds",
        **{key: judged[key] for key in ("m", "allowed_exceedances", "observed_exceedances", "n_above_ceiling",
                                        "n_unavailable")},
        "readings": [{key: row.get(key) for key in ("design", "statistic", "n_rejected", "n_available", "status")}
                     for row in judged["observations"]],
    }


def recorded_labels(block: Mapping[str, Any]) -> dict[str, Any]:
    """A size label per basis and null on the band designs and on the ladder designs; never the verdict."""

    rates, settings = _rate_index(block), block["settings"]
    out: dict[str, Any] = {}
    for basis in BASES:
        out[basis] = {}
        for null in BASIS_NULLS[basis]:
            out[basis][null] = {
                group: _label(grade.judge_rates([
                    _observation(rates, settings, design, basis, null, statistic,
                                 min_available=int(settings["min_available"]))
                    for design in members for statistic in STATISTICS]))
                for group, members in LABEL_GROUPS.items()
            }
    return out


def _counts(rates: Mapping[tuple, Mapping[str, Any]], design: str, basis: str, null: str) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for statistic in STATISTICS:
        row = rates.get((design, CELL, arm_name(basis, null, statistic)))
        pair = ubc._counts(row)
        out[statistic] = None if pair is None else {"n_available": pair[0], "n_rejected": pair[1],
                                                    "rate": ubc._finite(row.get("rate") if row else None)}
    return out


def ladder(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """By δ, the ladder's counts on the independent basis and on the own basis."""

    rates, settings = _rate_index(block), block["settings"]
    return [{"design": design, **_meta(settings, design),
             "counts": {basis: {null: _counts(rates, design, basis, null) for null in nulls}
                        for basis, nulls in LADDER_READINGS.items()}}
            for design in LADDER]


def fixed_rank_readings(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Per fresh design, the independent basis at ranks 2 and 19 beside the cross-validated rank."""

    rates, settings = _rate_index(block), block["settings"]
    nulls = ("fl_within", "population_null")
    return [{"design": design, **_meta(settings, design),
             "counts": {basis: {null: _counts(rates, design, basis, null) for null in nulls}
                        for basis in INDEPENDENT_BASES}}
            for design in FRESH_DESIGNS]


def common_trajectory(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The geometry table by design and basis, fresh designs then gate designs."""

    index = ubc._index(block["geometry"], "design", "cell", "basis")
    keys = GEOMETRY_COLUMNS[len(ubc.CELL_FIELDS) + 1:]
    settings = block["settings"]
    return [{"design": design, "basis": basis, **_meta(settings, design),
             **{key: ubc._finite((index.get((design, CELL, basis)) or {}).get(key)) for key in keys}}
            for design in (*FRESH_DESIGNS, *GATE_DESIGNS) for basis in BASES]


def gate_readings(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Each gate design's counts under every new null, beside the diagnosis's committed counts of the same draws."""

    rates, settings = _rate_index(block), block["settings"]
    committed = ubc._index(block["committed_rates"], "design", "cell", "arm")
    out = []
    for design in GATE_DESIGNS:
        new = {basis: {null: _counts(rates, design, basis, null) for null in BASIS_NULLS[basis]} for basis in BASES}
        beside = {}
        for (basis, null), arms in GATE_COMMITTED_ARMS.items():
            pairs = {statistic: ubc._counts(committed.get((design, CELL, arm)))
                     for statistic, arm in zip(STATISTICS, arms, strict=True)}
            read = {statistic: (new[basis][null][statistic] or {}) for statistic in STATISTICS}
            beside[f"{basis}.{null}"] = {
                "arms": list(arms),
                "committed": {statistic: None if pair is None else {"n_available": pair[0], "n_rejected": pair[1]}
                              for statistic, pair in pairs.items()},
                "equal": all(pair is not None and (read[statistic].get("n_available"),
                                                   read[statistic].get("n_rejected")) == pair
                             for statistic, pair in pairs.items()),
            }
        out.append({"design": design, **_meta(settings, design), "counts": new, "committed": beside})
    return out


def fit_by_design(block: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The selected rank, held-out AUROC and pooled-stage capture per design."""

    cells = ubc._index(block["cells"], "design", "cell")
    settings = block["settings"]
    return [{"design": design, **_meta(settings, design),
             **{key: ubc._finite((cells.get((design, CELL)) or {}).get(key)) for key in (
                 "completed", "rank_q10", "rank_median", "rank_q90", "auroc_median",
                 "capture_pooled_stage_median", "own_consistent")}}
            for design in (*FRESH_DESIGNS, *GATE_DESIGNS)]


def production_readings(block: Mapping[str, Any]) -> dict[str, Any]:
    """Production's own readings on every fresh design: its draws and the exchange, with the band's statuses."""

    rates, settings = _rate_index(block), block["settings"]
    band = grade.judge_rates([_observation(rates, settings, design, "own", "fl_unrestricted", statistic,
                                           min_available=int(settings["min_available"]))
                              for design in BAND_FRESH for statistic in STATISTICS])
    return {
        "counts": [{"design": design, **_meta(settings, design),
                    "fl_unrestricted": _counts(rates, design, "own", "fl_unrestricted"),
                    "exchange": _counts(rates, design, "own", "exchange")} for design in FRESH_DESIGNS],
        "band_angle": [{key: row.get(key) for key in ("design", "n_rejected", "n_available", "status")}
                       for row in band["observations"] if row.get("statistic") == "angle"],
        "band_angle_exceeds": any(row.get("status") in ("exceeds", "above_ceiling") for row in band["observations"]
                                  if row.get("statistic") == "angle"),
    }


def decision(block: Mapping[str, Any]) -> dict[str, Any]:
    """Apply rule version 1.

    ``block`` holds ``settings``, ``accounting``, ``rates``, ``cells``, ``geometry`` (rows), ``reproduction`` and
    ``committed_rates`` (the diagnosis's committed rate rows). Both families are recorded whatever the verdict.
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
    settings = block["settings"]
    accounting = block["accounting"]
    return {
        "rule_version": RULE_VERSION,
        "alpha": ubc.ALPHA,
        "judged_statistics": list(STATISTICS),
        "families_definition": {family: {"basis": basis, "null": null, "designs": list(members)}
                                for family, (basis, null, members) in FAMILY_SPEC.items()},
        "rule": "stage_span_paper_grade_decision.judge_rates (count plus Bonferroni ceiling) per family; a reading "
                f"with fewer than {settings['min_available']} available units is unavailable",
        "settings_hash": lsc.settings_hash(settings),
        "parent": settings.get("parent"),
        "complete": accounting["missing_units"] == 0,
        "failed_units": accounting["failed_units"],
        "failures_by_cell": accounting.get("failures_by_cell") or {},
        "readings": accounting.get("readings") or {},
        "reproduction": {key: reproduction_result.get(key) for key in ("passed", "rows_compared")},
        "verdict": verdict,
        "consequence": CONSEQUENCES[verdict],
        "consequences": dict(CONSEQUENCES),
        "families": {family: {key: size[family][key] for key in _FAMILY_KEYS} for family in FAMILIES},
        "failing": failing,
        "criteria": {"size": size},
        "labels": recorded_labels(block),
        "ladder": ladder(block),
        "fixed_ranks": fixed_rank_readings(block),
        "common_trajectory": common_trajectory(block),
        "gate": gate_readings(block),
        "production": production_readings(block),
        "fit": fit_by_design(block),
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
        "geometry": ubc._read_csv(directory / "geometry_table.csv"),
        "reproduction": json.loads((directory / "reproduction.json").read_text(encoding="utf-8")),
        "committed_rates": committed_tables(settings)["rate_table"],
    }


def decide(out_dir: Path) -> dict[str, Any]:
    """Read the merged aggregates and the bound parent tables; write the decision."""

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
    run.add_argument("--reps", type=int, default=FRESH_REPLICATES,
                     help=f"Replicates of every fresh design (default {FRESH_REPLICATES})")
    run.add_argument("--gate-reps", type=int, default=GATE_REPLICATES,
                     help=f"Replicates of every gate design (default {GATE_REPLICATES})")
    run.add_argument("--designs", type=str, default=None, help="Comma-separated designs; default: all")
    merge_parser = sub.add_parser("merge", help="Merge the shards")
    merge_parser.add_argument("--out-dir", type=Path, required=True)
    decide_parser = sub.add_parser("decide", help=f"Write {DECISION_NAME}")
    decide_parser.add_argument("--out-dir", type=Path, required=True)
    return parser


def settings_from_args(args: argparse.Namespace) -> dict[str, Any]:
    chosen = None if args.designs is None else [name for name in args.designs.split(",") if name]
    return build_settings(replicates=args.reps, gate_replicates=args.gate_reps, permutations=args.perms,
                          designs=chosen)


def _summary(result: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "verdict": result["verdict"],
        "reproduction": result["reproduction"],
        "families": {family: {key: entry[key] for key in ("holds", "m", "observed_exceedances", "n_above_ceiling",
                                                           "n_unavailable")}
                     for family, entry in result["families"].items()},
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
