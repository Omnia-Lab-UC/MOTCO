#!/usr/bin/env python3
"""Candidates at feature count: the measurement candidates on the feature-count validation's widened designs (no R).

The driver behind ``openspec/changes/candidates-at-feature-count/`` (spec ``candidate-feature-count-validation``,
roadmap open item 19). The feature-count validation (``feature_count_check``, roadmap item 30, ``baseline_leads``)
read production alone at 658, 2,632 and 10,528 features. This driver reads the three measurement candidates on the
same units, so a candidate, production and the per-feature tests are compared within unit, and says under a rule
fixed before any unit whether a candidate holds size at 4 and 16 times the reference features and leads the
per-feature test on any signal cell at the widest width.

**Arms** (one dataset per unit, the feature-count validation's; every arm at the unit's RRPP seed with serial
draws, net displacement and rank floor 2; records one line per (unit, arm)):

- ``baseline`` — the feature-count validation's unit, imported unchanged (``feature_count_check.evaluate_unit``):
  one cross-validated production fit, its trajectory statistics, the split test, the interaction scan, the
  per-feature ``fdr`` and ``total`` arms and ``pca_matched``. Its record is that driver's record with ``arm``.
- ``predictive_orthonormal`` — production refitted at the rank ``baseline`` recorded
  (``group_dispersion_check.forced_rank_params``; no second cross-validation), measured on its predictive subspace
  (``pls_coordinates_from_pls``) and evaluated once. The refit's score statistics (``same_statistics``) and its
  p-values under the same draws must equal the baseline's production ones; a unit where they differ is
  ``inconsistent``, enters no rate and is counted. A failed baseline leaves the arm ``skipped``.
- ``weighted`` and ``sparse_block`` — their own cross-validated fits through the candidate comparison's unit,
  imported unchanged (``candidate_simulation_check.evaluate_unit``), on settings that wrap the unit's parent-shaped
  block as one stage-span group with that driver's arm catalogue (``equal_variance`` block weighting; the ``block``
  scope over the default ladder 1.0/0.5/0.2/0.1/0.05) and every design listed for the sparse arm. Each record gains
  the omnibus p-value and the rejections.

Every arm's rejections are the univariate baseline's rules: ``delta``, ``angle`` and ``shape`` at p < 0.05, the
omnibus at min p ≤ 0.05 / 3. ``--arms`` takes ``production`` (``baseline`` and ``predictive_orthonormal``, one
call), ``weighted``, ``sparse_block`` or ``all``.

**Profiles and widths** are the feature-count validation's (``feature_count_check.profile_settings``, required
equal to its committed ``settings.json`` for each profile-width at the run's grade, the differing keys named
otherwise): ``core`` (``n80``, ``n200``, ``n500``, ``n200_delta0.5``; thirteen cells, ``n500`` on its controls at
width 16), ``band`` (``band_n320``; eleven cells, controls at width 16) and ``small`` (``band_n80``; controls), at
widths 1, 4 and 16 (658, 2,632 and 10,528 features); controls at 500 replicates, other cells at 200, 999
permutations. 16,600 / 16,600 / 12,600 units per arm, 45,800 in all. Every unit keeps that validation's design name,
dataset seed and RRPP seed.

**Parents** (sha256 in every profile-width's settings; ``run``, ``merge`` and ``decide`` refuse a changed file by
name): under ``results/feature-count-2026-12-01/``, every profile-width's ``settings.json``, ``rate_table.csv`` and
``paired_table.csv``; ``settings.json`` and ``rate_table.csv`` of ``results/candidate-simulation-2026-11-25/
committed/``; and the eight files the feature-count validation bound.

**Gates.** G1, every profile-width: the baseline's rate and paired tables, built by
``feature_count_check.merged_tables``, equal the committed ones in every row. G2, width 1: each candidate's
``delta``, ``angle`` and ``shape`` counts equal the candidate comparison's committed rate table on the designs it
ran there (378 rows for ``predictive_orthonormal`` and ``weighted`` on ``n80``, ``n200``, ``n500``,
``n200_delta0.5`` and ``band_n320``; 111 for ``sparse_block`` on ``n200``, ``n200_delta0.5`` and ``band_n320``);
an arm not yet run is ``pending``, never passed. A wide merge refuses until G1 has passed at width 1 and G2 for every
candidate arm it holds (``--allow-unreproduced`` for a smoke; the accounting records it). A mismatch is diagnosed,
never waived.

Subcommands (outputs under ``--out-dir``/``<profile>``/``width_<w>``/, the decision under ``--out-dir``):

- ``run --profile core|band|small --width 1|4|16 --arms … [--designs …]`` — (a shard of) the units into
  ``records/shard_<i>_of_<N>.jsonl``, round-robin over the profile-width's units. ``settings.json`` holds the
  settings and their hash; a resume or merge under other settings exits naming the differing keys. ``--arms`` and
  ``--designs`` select what runs and are recorded in ``settings.json`` outside the hash; a resume skips complete
  (unit, arm) keys of its own shard file, so a later selection appends. Keep one shard count per selection across
  resubmissions, and give a selection that runs beside another its own count, so no two tasks write one file. A
  failed arm is recorded with its error; the shard continues. Records hold seeds, statistics and counts only.
- ``merge --profile … --width …`` — ``merged.jsonl`` (keep off the repository); the baseline's ``rate_table.csv``,
  ``paired_table.csv``, ``cell_table.csv`` and ``rank_table.csv`` (``feature_count_check.merged_tables``);
  ``candidate_rate_table.csv`` (per design, cell, arm and reading ``omnibus`` | ``delta`` | ``angle`` | ``shape``:
  rule, status ``complete`` | ``partial`` | ``not_run``, counts, failures, inconsistent units);
  ``candidate_paired_table.csv`` (paired and discordant counts: each candidate's omnibus against ``fdr`` and
  ``total``; each candidate against production on the omnibus and the cell's target statistic; at widths 4 and 16
  each candidate against its own width-1 units, read from the width-1 ``merged.jsonl``); ``candidate_cell_table.csv``
  (per design, cell and arm: rank quantiles, AUROC, both captures, the keep-fraction counts, the share at the
  ladder's floor and the support by block); ``accounting.json``; ``reproduction.json`` (G1, and G2 at width 1).
- ``lever --arm sparse_block --take stop|n500_controls|band_n320_controls`` — records, before the tier it spares,
  a lever or the stop of design D9 in ``levers.json`` under ``--out-dir``; ``decide`` reads it.
- ``decide`` — ``candidate_feature_count_decision.json`` (rule version 1) from the nine merged profile-widths'
  tables alone (no record is read, so the committed aggregates regenerate it byte for byte):

  - **Size**, per arm: ``feature_count_check.size_reading``, imported unchanged, on a view of the tables with the
    arm's ``delta``, ``angle`` and ``shape`` in production's rows. ``band_n80`` enters the arm's families
    ``width_4`` and ``width_16`` when the arm's own six width-1 readings of it hold (36 readings: 3 allowed above 34
    of 500, none above 41; 30 without it: 3, 40). A design the arm did not run at a width leaves its families and is
    named with its reason; a reading below 450 available units is unavailable and fails its family. With the stop
    declared, the width-16 family is judged on the readings in hand with every unread reading at its best case (no
    rejection); when even that fails, the arm reads ``size_excess`` without its remaining units.
  - **The map**, per arm and width: each signal cell labelled ``candidate_leads`` | ``baseline_leads`` |
    ``unresolved`` by ``univariate_baseline_check.label_cells``, imported unchanged, with the candidate's omnibus in
    production's place, against the per-feature arms admissible on this run's baseline controls
    (``feature_count_check.arm_admissibility``), at 0.025 / 99 (width 16) and 0.025 / 159 (widths 1 and 4), the
    signal cells times the three candidates, with the 0.10 margin.
  - **Each arm's verdict at width 16**, the first that applies: ``not_run`` | ``size_excess`` | ``restores_leads``
    (a cell ``candidate_leads``) | ``baseline_leads`` | ``unresolved``; the same at widths 1 and 4, recorded.
  - **The run's verdict**: ``reproduction_failed`` | ``candidate_restores`` | ``baseline_leads`` | ``unresolved`` |
    ``size_excess`` (every arm run at width 16 fails size there), with its consequence statement.
  - **Beside it, changing nothing:** each candidate against production per signal cell at widths 4 and 16, and
    against its own width-1 units (``feature_count_check.width_pair_label``'s rule), on the omnibus and the target
    statistic at 0.025 / 258 with the 0.10 margin; the fit by design, width and arm; the characterization grade on
    each arm's view (``univariate_baseline_check.characterization_grade``); the predictive arm's inconsistent units;
    each candidate's width-1 rates on the designs the candidate comparison did not read for it; production's own
    reading.

**Tiers**, each launched on its own approval and cap: (1) ``production`` and ``weighted`` at every width; (2)
``sparse_block`` at widths 1 and 4 and at width 16 on ``n80`` and ``band_n80``; (3) ``sparse_block`` at width 16 on
``n200``, ``n200_delta0.5``, ``n500`` and ``band_n320``, unless the stop is taken. Width 1 is run and merged first.

With ``--workers`` above 1, pin BLAS to one thread per process
(``OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1``).

Examples:

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

    # smoke: every arm, two replicates per cell
    for P in core band small; do for W in 1 4 16; do
      python scripts/candidate_feature_count_check.py run --profile $P --width $W --arms all --reps 2 \\
          --control-reps 2 --out-dir /tmp/cfc --workers 7
    done; done
    for P in core band small; do python scripts/candidate_feature_count_check.py merge --profile $P --width 1 \\
        --out-dir /tmp/cfc; done
    python scripts/candidate_feature_count_check.py merge --profile core --width 4 --out-dir /tmp/cfc \\
        --allow-unreproduced   # each wide profile-width
    python scripts/candidate_feature_count_check.py decide --out-dir /tmp/cfc

    # SLURM: scripts/candidate_feature_count_array.sbatch (a profile, a width, an arms selection), then merge, decide
"""

from __future__ import annotations

import argparse
import copy
import dataclasses
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from time import perf_counter
from typing import Any, Iterable, Mapping, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))
import candidate_simulation_check as csc  # noqa: E402  (the own-fit arms, their records, the arm catalogue)
import feature_count_check as fcc  # noqa: E402  (settings, the unit, the tables, size, map, cost and grade)
import group_dispersion_check as gdc  # noqa: E402  (the refit at a recorded rank and its check)
import latent_space_comparison as lsc  # noqa: E402  (seeds, settings binding, CSV and JSON helpers)
import production_latent_space_check as plsc  # noqa: E402  (the exact paired p-values, the default ladder)
import span_split_check as ssc  # noqa: E402  (parent loading, records, paths)
import stage_effect_scaling_check as ses  # noqa: E402  (plant families, restricted settings)
import univariate_baseline_check as ubc  # noqa: E402  (rules, pairs, labels, grade)

sys.path.pop(0)

DRIVER = "candidate_feature_count_check"
DRIVER_VERSION = 1
RULE_VERSION = 1
PROFILES: tuple[str, ...] = fcc.PROFILES
WIDTHS: tuple[int, ...] = fcc.WIDTHS
WIDE_WIDTHS: tuple[int, ...] = fcc.WIDE_WIDTHS
WIDEST = fcc.WIDEST
REPRODUCED_PROFILES: tuple[str, ...] = fcc.REPRODUCED_PROFILES

BASELINE_ARM = "baseline"
PREDICTIVE_ARM = csc.PREDICTIVE_ARM
WEIGHTED_ARM = csc.WEIGHTED_ARM
SPARSE_ARM = csc.SPARSE_ARM
CANDIDATE_ARMS: tuple[str, ...] = (PREDICTIVE_ARM, WEIGHTED_ARM, SPARSE_ARM)
RECORD_ARMS: tuple[str, ...] = (BASELINE_ARM, *CANDIDATE_ARMS)
OWN_FIT_ARMS: tuple[str, ...] = (WEIGHTED_ARM, SPARSE_ARM)
#: ``--arms`` names a selection; ``production`` is one call: the baseline, then the predictive arm on its rank.
SELECTIONS: dict[str, tuple[str, ...]] = {
    "production": (BASELINE_ARM, PREDICTIVE_ARM),
    WEIGHTED_ARM: (WEIGHTED_ARM,),
    SPARSE_ARM: (SPARSE_ARM,),
}
STATUSES: tuple[str, ...] = ("completed", "failed", "inconsistent", "skipped")

STATISTICS: tuple[str, ...] = ubc.STATISTICS
TARGETS: dict[str, str] = ubc.TARGETS
CONTROL_CELLS: tuple[str, ...] = ubc.CONTROL_CELLS
OMNIBUS = "omnibus"
READINGS: tuple[str, ...] = (OMNIBUS, *STATISTICS)
READING_RULES: dict[str, str] = {OMNIBUS: ubc.RULE_OMNIBUS, **{s: ubc.RULE_STRICT for s in STATISTICS}}
PER_FEATURE_ARMS: tuple[str, ...] = fcc.PER_FEATURE_ARMS
ALPHA = ubc.ALPHA
MARGIN = ubc.MARGIN
LABEL_ALPHA = ubc.LABEL_ALPHA
MIN_AVAILABLE = fcc.MIN_AVAILABLE
_MARGIN_TOLERANCE = 1e-9
#: The map's divisor: the signal cells of the width times the three candidates, fixed whatever ran (design D6).
MAP_DIVISORS: dict[int, int] = {1: 53 * 3, 4: 53 * 3, 16: 33 * 3}
#: The recorded pairs' divisor: 86 pair-cells (53 at width 4, 33 at width 16) times the three candidates.
PAIR_DIVISOR = 86 * 3
PAIR_LEVEL = LABEL_ALPHA / PAIR_DIVISOR
LADDER: tuple[float, ...] = plsc.default_ladder()
LADDER_FLOOR = min(LADDER)
SUPPORT_BLOCKS: tuple[str, ...] = csc.SUPPORT_BLOCKS
MAP_LABELS: tuple[str, ...] = ("candidate_leads", "baseline_leads", "unresolved")
_LABEL_NAMES = {"production_leads": "candidate_leads", "baseline_leads": "baseline_leads", "unresolved": "unresolved"}
PRODUCTION_LABELS: tuple[str, ...] = ("candidate_gains", "candidate_loses", "unresolved")
WIDTH_LABELS: tuple[str, ...] = fcc.PAIR_LABELS

REPO = Path(__file__).resolve().parents[1]
FEATURE_COUNT_DIR = REPO / "results" / "feature-count-2026-12-01"
CANDIDATE_DIR = REPO / "results" / "candidate-simulation-2026-11-25" / "committed"
FEATURE_COUNT_FILES: tuple[str, ...] = ("settings.json", "rate_table.csv", "paired_table.csv")
CANDIDATE_FILES: tuple[str, ...] = ("settings.json", "rate_table.csv")
FEATURE_COUNT_SOURCE = "feature-count validation 2026-12-01 (roadmap item 30)"
CANDIDATE_SOURCE = "simulation-only candidate comparison 2026-11-25, committed profile (roadmap item 28)"
#: The designs each candidate was read on by the candidate comparison's committed profile (gate G2).
G2_DESIGNS: dict[str, tuple[str, ...]] = {
    PREDICTIVE_ARM: ("n80", "n200", "n500", "n200_delta0.5", "band_n320"),
    WEIGHTED_ARM: ("n80", "n200", "n500", "n200_delta0.5", "band_n320"),
    SPARSE_ARM: tuple(csc.SPARSE_DESIGNS),
}
G2_ROWS_EXPECTED: dict[str, int] = {"predictive_and_weighted": 378, SPARSE_ARM: 111}
UNITS_EXPECTED: dict[str, dict[int, int]] = fcc.UNITS_EXPECTED

#: The levers of design D9's Risks section and its stop, all on the sparse arm, recorded in ``levers.json``.
LEVER_ARM = SPARSE_ARM
LEVERS: dict[str, tuple[str, str]] = {
    "n500_controls": ("core", "n500"),
    "band_n320_controls": ("band", "band_n320"),
}
STOP = "stop"
LEVERS_NAME = "levers.json"

ARM_VERDICTS: tuple[str, ...] = ("not_run", "size_excess", "restores_leads", "baseline_leads", "unresolved")
VERDICTS: tuple[str, ...] = ("reproduction_failed", "candidate_restores", "baseline_leads", "unresolved",
                             "size_excess")
_LIMIT = (
    " The added features are independent null copies of the reference with its covariance and no signal; no real "
    "cohort was read, and every candidate stays opt-in with its recorded limits: the sparse fit's size excess on the "
    "SEA-AD plasmode and its specificity at a weak stage effect, and the predictive coordinates' failures at "
    "unbalanced designs, at ADNI's design and under stage-unequal noise. No verdict changes what `motco analyze` or "
    "the harness runs."
)
CONSEQUENCES: dict[str, str] = {
    "reproduction_failed": (
        "Nothing is read: the baseline does not reproduce the feature-count validation's committed tables, or a "
        "candidate does not reproduce the candidate comparison's committed counts at 658 features, so the cost change, "
        "the refit route or the environment drifted. Find the drift before any rerun; a mismatch is diagnosed, never "
        "waived."
    ),
    "candidate_restores": (
        "The documentation names each restoring arm, the cells it leads at 10,528 features by plant family beside "
        "production's, its size readings and its limits. The arm stays opt-in. The roadmap opens a rule that "
        "recommends it from a cohort's features per sample, with real-noise size at that design as its condition."
        + _LIMIT
    ),
    "baseline_leads": (
        "The feature-count validation's guidance stands for every candidate: a cohort above the features per sample "
        "at which production led is read by the per-feature test first, or filtered label-blind upstream. Where the "
        "sparse arm sat at the ladder's floor, the roadmap names a deeper ladder as a possible change." + _LIMIT
    ),
    "unresolved": (
        "The documentation states the labels as read; no candidate separates from the per-feature test by the margin "
        "at 10,528 features, so no candidate changes the guidance." + _LIMIT
    ),
    "size_excess": (
        "The documentation states, per arm, the narrowest failing width, the statistic and the designs. No candidate "
        "is usable at that width without a null that refits its selection, which the roadmap may open." + _LIMIT
    ),
}
CONSEQUENCE_ANY_VERDICT = (
    "Under any verdict the per-arm captures, ranks and keep fractions by features per sample go to the 'Many null "
    "features' section of the measurement-visibility page; roadmap open item 19 moves to Done; open item 1's 'what a "
    "default would now need' is updated with what the candidates read at width."
)
DECISION_NAME = "candidate_feature_count_decision.json"


# ── Shared helpers ───────────────────────────────────────────────────────────


def unit_dir(out_dir: Path, profile: str, width: int) -> Path:
    return fcc.unit_dir(out_dir, profile, width)


def record_key(record: Mapping[str, Any]) -> str:
    return csc.record_key(record)


def unit_arm_key(unit: lsc.Unit, arm: str) -> str:
    return csc.unit_arm_key(unit, arm)


def _canonical(value: Any) -> Any:
    return json.loads(json.dumps(value, sort_keys=True))


def _int(value: Any) -> int:
    return 0 if value in (None, "") else int(float(value))


def parse_arms(text: str) -> tuple[str, ...]:
    """``all`` or a comma list of selections (``production``, ``weighted``, ``sparse_block``), in that order."""

    if text.strip() == "all":
        return tuple(SELECTIONS)
    names = [name.strip() for name in text.split(",") if name.strip()]
    unknown = sorted(set(names) - set(SELECTIONS))
    if unknown or not names:
        raise SystemExit(f"--arms must be 'all' or a comma list of {list(SELECTIONS)}; got {text!r}.")
    return tuple(name for name in SELECTIONS if name in names)


def record_arms(selections: Sequence[str]) -> tuple[str, ...]:
    """The record arms a selection runs, in record order."""

    wanted = {arm for selection in selections for arm in SELECTIONS[selection]}
    return tuple(arm for arm in RECORD_ARMS if arm in wanted)


def parse_designs(text: str | None, settings: Mapping[str, Any]) -> list[str] | None:
    """A comma list of the profile's designs, or ``None`` for every design."""

    if text is None or not text.strip():
        return None
    names = [name.strip() for name in text.split(",") if name.strip()]
    known = list(settings["feature_count"]["designs"])
    unknown = sorted(set(names) - set(known))
    if unknown:
        raise SystemExit(f"Unknown {settings['profile']} design(s) {unknown}; expected a subset of {known}.")
    return [name for name in known if name in names]


# ── Parents and settings ─────────────────────────────────────────────────────


def feature_count_dir(profile: str, width: int, root: Path = FEATURE_COUNT_DIR) -> Path:
    return Path(root) / profile / f"width_{int(width)}"


def committed_feature_count(profile: str, width: int, root: Path = FEATURE_COUNT_DIR) -> dict[str, Any]:
    """The feature-count validation's committed settings for one profile-width, refused when its hash fails."""

    return ssc.load_parent(feature_count_dir(profile, width, root))["settings"]


def at_grade(
    committed: Mapping[str, Any], *, replicates: int, control_replicates: int, permutations: int
) -> dict[str, Any]:
    """The committed settings with the run's grade in every block (equal to them at the default grade)."""

    out = copy.deepcopy(dict(committed))
    out["blocks"] = [fcc._with_grade(block, replicates=replicates, control_replicates=control_replicates,
                                     permutations=permutations) for block in out["blocks"]]
    return out


def require_committed(rebuilt: Mapping[str, Any], committed: Mapping[str, Any], source: Path) -> None:
    """The rebuilt profile-width must be the committed one at the run's grade; the differing keys are named."""

    if _canonical(dict(rebuilt)) != _canonical(dict(committed)):
        differing = fcc.settings_difference(_canonical(dict(committed)), _canonical(dict(rebuilt)))
        raise SystemExit(
            f"{source} differs from the settings feature_count_check rebuilds; differing: {', '.join(differing)}. "
            "The units would not be the feature-count validation's."
        )


def bind_parents(root: Path = FEATURE_COUNT_DIR, candidate_dir: Path = CANDIDATE_DIR) -> dict[str, str]:
    """The sha256 of every committed parent file this driver reads: all nine profile-widths and item 28's."""

    paths = [feature_count_dir(profile, width, root) / name
             for profile in PROFILES for width in WIDTHS for name in FEATURE_COUNT_FILES]
    paths += [Path(candidate_dir) / name for name in CANDIDATE_FILES]
    return ubc._bind(paths)


def candidate_wrapper(profile: str, blocks: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """The candidate comparison's settings around the profile-width's parent-shaped blocks (task 2.3).

    One stage-span group per block, the comparison's arm catalogue (its descriptive list of sparse designs
    replaced by every design here) and every design listed for the sparse arm, so
    ``candidate_simulation_check.evaluate_unit`` builds the unit's dataset and production parameters from the
    block and changes only ``integration_params`` for an own-fit arm.
    """

    designs = [design for block in blocks for design in block["designs"]]
    catalogue = csc.arm_catalogue()
    catalogue[SPARSE_ARM] = {**catalogue[SPARSE_ARM], "designs": list(designs)}
    return {
        "driver": csc.DRIVER,
        "profile": profile,
        "groups": [{"name": f"block_{index}", "kind": "stage_span", "settings": copy.deepcopy(dict(block))}
                   for index, block in enumerate(blocks)],
        "arm_definitions": catalogue,
        "sparse_designs": list(designs),
        "recorded": None,
    }


def profile_settings(
    profile: str,
    width: int,
    *,
    replicates: int = fcc.DEFAULT_REPLICATES["other"],
    control_replicates: int = fcc.DEFAULT_REPLICATES["control"],
    permutations: int = fcc.DEFAULT_PERMUTATIONS,
    feature_count_root: Path = FEATURE_COUNT_DIR,
    candidate_dir: Path = CANDIDATE_DIR,
) -> dict[str, Any]:
    """One profile-width: the feature-count validation's settings (checked), the candidate wrapper, the parents."""

    if profile not in PROFILES:
        raise SystemExit(f"Unknown profile {profile!r}; expected one of {list(PROFILES)}.")
    fcc.copies_for(width)
    grade_args = {"replicates": int(replicates), "control_replicates": int(control_replicates),
                  "permutations": int(permutations)}
    rebuilt = fcc.profile_settings(profile, width, **grade_args)
    committed = at_grade(committed_feature_count(profile, width, feature_count_root), **grade_args)
    require_committed(rebuilt, committed, feature_count_dir(profile, width, feature_count_root) / "settings.json")
    ssc.load_parent(Path(candidate_dir))  # refused when its hash fails
    files = dict(rebuilt["parent_files"])
    files.update(bind_parents(feature_count_root, candidate_dir))
    return {
        "driver": DRIVER,
        "driver_version": DRIVER_VERSION,
        "rule_version": RULE_VERSION,
        "profile": profile,
        "width": int(width),
        "features": dict(rebuilt["features"]),
        "alpha": ALPHA,
        "rules": dict(READING_RULES),
        "arms": list(RECORD_ARMS),
        "selections": {name: list(arms) for name, arms in SELECTIONS.items()},
        "arm_units": {
            BASELINE_ARM: "feature_count_check.evaluate_unit on the design's block, unchanged",
            PREDICTIVE_ARM: "production refitted at the baseline's rank (group_dispersion_check.forced_rank_params), "
                            "latent_coordinates 'predictive_orthonormal' by pls_coordinates_from_pls, one evaluation "
                            "at the unit's RRPP seed; the refit's score statistics and p-values must equal the "
                            "baseline's production ones",
            WEIGHTED_ARM: "candidate_simulation_check.evaluate_unit on the candidate wrapper, unchanged",
            SPARSE_ARM: "candidate_simulation_check.evaluate_unit on the candidate wrapper, unchanged",
        },
        "parents": {
            "feature_count": {"dir": ssc._display_path(feature_count_root), "source": FEATURE_COUNT_SOURCE},
            "candidate_simulation": {"dir": ssc._display_path(candidate_dir), "source": CANDIDATE_SOURCE},
        },
        "parent_files": dict(sorted(files.items())),
        "feature_count": rebuilt,
        "candidates": candidate_wrapper(profile, rebuilt["blocks"]),
    }


def check_parent_files(settings: Mapping[str, Any]) -> None:
    """Refuse, by name, a bound parent file that is missing or whose sha256 differs."""

    csc.check_bound_files(settings)


def block_of(settings: Mapping[str, Any], design: str) -> Mapping[str, Any]:
    return fcc.block_of(settings["feature_count"], design)


def expected_hashes(settings: Mapping[str, Any]) -> dict[tuple[str, str], str]:
    """The ``settings_hash`` each record carries, by (design, arm): the block's, or the candidate wrapper's."""

    blocks = fcc.block_hashes(settings["feature_count"])
    wrapper = lsc.settings_hash(settings["candidates"])
    out = {}
    for design, digest in blocks.items():
        for arm in RECORD_ARMS:
            out[(design, arm)] = wrapper if arm in OWN_FIT_ARMS else digest
    return out


def _write_atomic(path: Path, payload: Mapping[str, Any]) -> None:
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temporary.write_text(json.dumps(lsc._jsonable(payload), indent=1, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def ensure_settings(directory: Path, settings: Mapping[str, Any], selection: Mapping[str, Any]) -> None:
    """Write the settings, or refuse other settings naming the keys; record the selection outside the hash."""

    path = Path(directory) / "settings.json"
    chosen = _canonical(dict(selection))
    if path.exists():
        stored = json.loads(path.read_text(encoding="utf-8"))
        if stored.get("hash") != lsc.settings_hash(settings):
            differing = fcc.settings_difference(stored.get("settings", {}), _canonical(dict(settings)))
            raise SystemExit(f"{path} was written with different settings; differing: {', '.join(differing)}. "
                             "Use a fresh --out-dir.")
        selections = stored.get("selections") or []
        if chosen not in selections:
            _write_atomic(path, {**stored, "selections": [*selections, chosen]})
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    _write_atomic(path, {"hash": lsc.settings_hash(settings), "settings": settings, "selections": [chosen]})


def stored_selections(directory: Path) -> list[dict[str, Any]]:
    path = Path(directory) / "settings.json"
    return json.loads(path.read_text(encoding="utf-8")).get("selections") or [] if path.exists() else []


# ── Units and the arms ───────────────────────────────────────────────────────


def profile_units(settings: Mapping[str, Any]) -> list[lsc.Unit]:
    """The feature-count validation's units, in its order (block by block, design-major, cell, replicate)."""

    return fcc.profile_units(settings["feature_count"])


def rejections(p_values: Mapping[str, Any]) -> dict[str, bool | None]:
    """The omnibus at min p ≤ alpha / 3 and each statistic at p < alpha (the univariate baseline's rules)."""

    return {OMNIBUS: ubc.rejects(ubc.omnibus_p(p_values), READING_RULES[OMNIBUS]),
            **{s: ubc.rejects(p_values.get(s), READING_RULES[s]) for s in STATISTICS}}


def with_rejections(record: Mapping[str, Any]) -> dict[str, Any]:
    """An own-fit record with its omnibus p-value and its rejections added; other statuses unchanged."""

    out = dict(record)
    if out.get("status") == "completed":
        p_values = out.get("p_values") or {}
        out["p_min"] = ubc.omnibus_p(p_values)
        out["rejects"] = rejections(p_values)
    return out


def _skipped(base: Mapping[str, Any], message: str) -> dict[str, Any]:
    return {**base, "status": "skipped", "error_type": "Skipped", "error_message": message, "seconds": {"arm": 0.0}}


def predictive_record(unit: lsc.Unit, block: Mapping[str, Any], baseline: Mapping[str, Any] | None) -> dict[str, Any]:
    """The predictive arm on production refitted at the baseline's rank; a failure is recorded, never raised."""

    from motco.simulations.evaluation import (
        evaluate_semisynthetic_trajectory,
        integrate_semisynthetic_dataset,
        pls_coordinates_from_pls,
    )

    start = perf_counter()
    fallback = {"profile": block["profile"], "design": unit.design, "cell": unit.cell,
                "replicate": int(unit.replicate)}
    base: dict[str, Any] = {**fallback, "arm": PREDICTIVE_ARM}
    seconds: dict[str, float] = {}
    try:
        base = {**ubc.unit_fields(unit, block), "settings_hash": lsc.settings_hash(block), "arm": PREDICTIVE_ARM}
        if baseline is None or baseline.get("status") != "completed":
            return _skipped(base, "the baseline did not complete, so there is no recorded rank to refit at")
        production = baseline["production"]
        rank = int(production["rank"])
        mark = perf_counter()
        dataset, params = ubc.unit_inputs(unit, block, base)
        seconds["generate"] = perf_counter() - mark
        forced = gdc.forced_rank_params(params, rank)
        mark = perf_counter()
        refit = integrate_semisynthetic_dataset(dataset, forced)
        seconds["refit"] = perf_counter() - mark
        mark = perf_counter()
        scores = evaluate_semisynthetic_trajectory(dataset, forced, latent=refit)
        seconds["scores"] = perf_counter() - mark
        statistics, p_values = lsc._finite(scores.pair_statistics), lsc._finite(scores.p_values)
        recorded_p = production.get("p_values") or {}
        consistency = {
            "rank": rank,
            "refit_rank": int(refit.metadata["selected_lv"]),
            "same_statistics": bool(gdc.same_statistics(statistics, production.get("pair_statistics") or {})),
            "same_p_values": all(p_values.get(s) == recorded_p.get(s) for s in STATISTICS),
        }
        consistency["consistent"] = bool(consistency["same_statistics"] and consistency["same_p_values"]
                                         and consistency["refit_rank"] == rank)
        mark = perf_counter()
        predictive_params = dataclasses.replace(forced, latent_coordinates=PREDICTIVE_ARM)
        predictive = pls_coordinates_from_pls(dataset, refit, predictive_params)
        result = evaluate_semisynthetic_trajectory(dataset, predictive_params, latent=predictive)
        seconds["evaluation"] = perf_counter() - mark
        entry = csc.harness_arm_record(result, seconds["evaluation"])
    except Exception as exc:  # recorded for this arm only
        seconds["arm"] = perf_counter() - start
        return {**base, "status": "failed", "error_type": type(exc).__name__, "error_message": str(exc),
                "seconds": seconds}
    seconds["arm"] = perf_counter() - start
    entry.update({
        "status": "completed" if consistency["consistent"] else "inconsistent",
        "rank": rank,
        "cv_mean_auroc": production.get("cv_mean_auroc"),
        "n_features": int(sum(int(v) for v in (refit.metadata.get("layer_feature_counts") or {}).values())),
        "consistency": consistency,
        "p_min": ubc.omnibus_p(entry["p_values"]),
        "rejects": rejections(entry["p_values"]),
        "seconds": seconds,
    })
    return lsc._jsonable({**base, **entry})


def evaluate_production(
    unit: lsc.Unit,
    block: Mapping[str, Any],
    arms: Sequence[str],
    *,
    baseline: Mapping[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """The ``production`` call: the baseline (one cross-validated fit), then the predictive arm on its rank.

    ``baseline`` is the unit's recorded baseline when only the predictive arm is pending.
    """

    out: list[dict[str, Any]] = []
    if BASELINE_ARM in arms:
        record = {**fcc.evaluate_unit(unit, block), "arm": BASELINE_ARM}
        out.append(record)
        baseline = record
    if PREDICTIVE_ARM in arms:
        out.append(predictive_record(unit, block, baseline))
    return out


def evaluate_own_fit(unit: lsc.Unit, wrapper: Mapping[str, Any], arms: Sequence[str]) -> list[dict[str, Any]]:
    """``weighted`` and ``sparse_block`` through the candidate comparison's unit, each record with its rejections."""

    wanted = [arm for arm in OWN_FIT_ARMS if arm in arms]
    if not wanted:
        return []
    return [with_rejections(record) for record in csc.evaluate_unit(unit, wrapper, wanted)]


def evaluate_unit(
    unit: lsc.Unit,
    settings: Mapping[str, Any],
    arms: Sequence[str],
    *,
    baseline: Mapping[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """One unit's records for ``arms`` (record arms), in record order."""

    records = []
    if BASELINE_ARM in arms or PREDICTIVE_ARM in arms:
        records.extend(evaluate_production(unit, block_of(settings, unit.design), arms, baseline=baseline))
    records.extend(evaluate_own_fit(unit, settings["candidates"], arms))
    order = {arm: position for position, arm in enumerate(RECORD_ARMS)}
    return sorted(records, key=lambda record: order[str(record["arm"])])


# ── Shards, resume and the run ───────────────────────────────────────────────


def read_records(paths: Iterable[Path]) -> list[dict[str, Any]]:
    """Every complete line; a line torn by an interrupted write is dropped, so its (unit, arm) is re-run."""

    out = []
    for path in paths:
        with Path(path).open(encoding="utf-8") as handle:
            for line in handle:
                try:
                    record = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if record.get("status") in STATUSES and record.get("arm") in RECORD_ARMS:
                    out.append(record)
    return out


def run_shard(
    out_dir: Path,
    settings: Mapping[str, Any],
    index: int,
    count: int,
    *,
    arms: Sequence[str],
    designs: Sequence[str] | None = None,
    limit: int | None = None,
    workers: int = 1,
) -> int:
    """Evaluate this shard's missing (unit, arm) keys of the selection; returns how many units were evaluated."""

    profile, width = settings["profile"], int(settings["width"])
    check_parent_files(settings)
    directory = unit_dir(out_dir, profile, width)
    ensure_settings(directory, settings, {"arms": list(arms), "designs": None if designs is None else list(designs)})
    path = lsc.shard_path(directory, index, count)
    path.parent.mkdir(parents=True, exist_ok=True)
    done = {record_key(record): record for record in read_records([path])} if path.exists() else {}
    # Rewritten with complete lines only, so an interrupted unit is re-run, not duplicated.
    with path.open("w", encoding="utf-8") as handle:
        for key in sorted(done):
            handle.write(lsc._line(done[key]))
    wanted_arms = record_arms(arms)
    chosen = None if designs is None else set(designs)
    pending: list[tuple[lsc.Unit, tuple[str, ...], Mapping[str, Any] | None]] = []
    for position, unit in enumerate(profile_units(settings)):
        if position % count != index or (chosen is not None and unit.design not in chosen):
            continue
        wanted = tuple(arm for arm in wanted_arms if unit_arm_key(unit, arm) not in done)
        if wanted:
            pending.append((unit, wanted, done.get(unit_arm_key(unit, BASELINE_ARM))))
    if limit is not None:
        pending = pending[:limit]

    def append(position: int, unit: lsc.Unit, records: Sequence[Mapping[str, Any]]) -> None:
        with path.open("a", encoding="utf-8") as handle:
            for record in records:
                handle.write(lsc._line(record))
            handle.flush()
        statuses = ",".join(f"{r['arm']}={r['status']}" for r in records)
        print(f"[{profile} w{width} {index}/{count}] {position}/{len(pending)} {unit.design}/{unit.cell}/"
              f"{unit.replicate} {statuses}", file=sys.stderr, flush=True)

    if workers <= 1:
        for position, (unit, wanted, baseline) in enumerate(pending, start=1):
            append(position, unit, evaluate_unit(unit, settings, wanted, baseline=baseline))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(evaluate_unit, unit, settings, wanted, baseline=baseline): unit
                       for unit, wanted, baseline in pending}
            for position, future in enumerate(as_completed(futures), start=1):
                append(position, futures[future], future.result())
    return len(pending)


# ── Merge ────────────────────────────────────────────────────────────────────

CELL_FIELDS: tuple[str, ...] = ubc.CELL_FIELDS
RATE_COLUMNS: tuple[str, ...] = (
    *CELL_FIELDS, "kind", "arm", "reading", "role", "rule", "status", "expected", "records", "rate", "se", "count",
    "rejections", "failures", "inconsistent",
)
PAIRED_COLUMNS: tuple[str, ...] = (
    *CELL_FIELDS, "kind", "arm", "comparison", "reference", "reading", "status", "expected", "n_paired",
    "failed_pairs", "missing_pairs", "rate_arm", "rate_reference", "difference", "b", "c", "p_gain", "p_loss",
    "p_two_sided",
)
_KEEP_COLUMNS: tuple[str, ...] = tuple(f"keep_{fraction:g}" for fraction in LADDER)
CELL_COLUMNS: tuple[str, ...] = (
    *CELL_FIELDS, "kind", "arm", "completed", "failures", "inconsistent", "rank_q10", "rank_median", "rank_q90",
    "auroc_median", "capture_pooled_stage_median", "capture_group_difference_median", "keep_fraction_units",
    *_KEEP_COLUMNS, "keep_floor_share", *(f"support_{block}_median" for block in SUPPORT_BLOCKS),
    "consistent_share", "seconds_median",
)
#: The comparisons of the candidate paired table, each candidate against a reference on the same units.
COMPARISONS: tuple[str, ...] = ("per_feature", "production", "width_1")


def _kind(fields: Mapping[str, Any], cell: str) -> dict[str, Any]:
    mode, alignment = fields["trajectory_mode"], fields["span_alignment"]
    if cell in CONTROL_CELLS:
        kind = "control"
    elif alignment is not None and float(alignment) > 0:
        kind = "out_of_span"
    else:
        kind = "in_span"
    return {"kind": kind, "target": TARGETS.get(mode) if kind != "control" else None}


def cell_plan(settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Every (design, cell) of the profile-width with its fields, kind, target and expected replicate count."""

    plan = []
    for block in settings["feature_count"]["blocks"]:
        control = set(block["control_cells"])
        counts = block["replicates"]
        for design in block["designs"]:
            for cell in ubc._cell_names(block):
                fields = {key: value for key, value in ubc.unit_fields(lsc.Unit(design, cell, 0), block).items()
                          if key in CELL_FIELDS}
                plan.append({**fields, **_kind(fields, cell),
                             "expected": int(counts["control" if cell in control else "other"])})
    return plan


def reading_rejects(record: Mapping[str, Any] | None, reading: str) -> bool | None:
    """A completed record's rejection on ``reading`` (``omnibus`` or a statistic; ``fdr`` / ``total`` on the
    baseline); ``None`` when the record is absent, not completed or the p-value unavailable."""

    if record is None or record.get("status") != "completed":
        return None
    if record.get("arm") == BASELINE_ARM:
        arm = "production" if reading == OMNIBUS else reading
        return ((record.get("arms") or {}).get(arm) or {}).get("rejects")
    return (record.get("rejects") or {}).get(reading)


def index_records(records: Iterable[Mapping[str, Any]]) -> dict[tuple[str, str, int, str], Mapping[str, Any]]:
    return {(str(r["design"]), str(r["cell"]), int(r["replicate"]), str(r["arm"])): r for r in records}


def _status(n_records: int, expected: int) -> str:
    if n_records == 0:
        return "not_run"
    return "complete" if n_records >= expected else "partial"


def candidate_rate_rows(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Per design, cell, candidate and reading: counts over completed records; the rest counted and left out."""

    grouped: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for record in records:
        grouped.setdefault((str(record["design"]), str(record["cell"]), str(record["arm"])), []).append(record)
    rows = []
    for cell in cell_plan(settings):
        for arm in CANDIDATE_ARMS:
            group = grouped.get((cell["design"], cell["cell"], arm), [])
            completed = [r for r in group if r.get("status") == "completed"]
            for reading in READINGS:
                role = (OMNIBUS if reading == OMNIBUS else "control" if cell["kind"] == "control"
                        else "target" if reading == cell["target"] else "off_target")
                rows.append({
                    **{key: cell[key] for key in (*CELL_FIELDS, "kind")}, "arm": arm, "reading": reading,
                    "role": role, "rule": READING_RULES[reading], "status": _status(len(group), cell["expected"]),
                    "expected": cell["expected"], "records": len(group),
                    **ssc._rate_row([reading_rejects(r, reading) for r in completed]),
                    "failures": sum(1 for r in group if r.get("status") in ("failed", "skipped")),
                    "inconsistent": sum(1 for r in group if r.get("status") == "inconsistent"),
                })
    return rows


def paired_counts(subject: Sequence[Mapping[str, Any] | None], reference: Sequence[Mapping[str, Any] | None],
                  subject_reading: str, reference_reading: str) -> dict[str, Any]:
    """Pairs over replicates: ``b`` units where only the reference rejects, ``c`` where only the subject does.

    A unit absent in either arm is ``missing_pairs``; one failed, skipped or inconsistent in either is
    ``failed_pairs``; both leave the pair, as does a pair with an unavailable p-value.
    """

    pairs, failed, missing = [], 0, 0
    for mine, theirs in zip(subject, reference, strict=True):
        if mine is None or theirs is None:
            missing += 1
            continue
        if mine.get("status") != "completed" or theirs.get("status") != "completed":
            failed += 1
            continue
        first, second = reading_rejects(mine, subject_reading), reading_rejects(theirs, reference_reading)
        if first is None or second is None:
            continue
        pairs.append((bool(first), bool(second)))
    n = len(pairs)
    b = sum(1 for mine, theirs in pairs if theirs and not mine)
    c = sum(1 for mine, theirs in pairs if mine and not theirs)
    return {
        "n_paired": n,
        "failed_pairs": failed,
        "missing_pairs": missing,
        "rate_arm": sum(mine for mine, _ in pairs) / n if n else None,
        "rate_reference": sum(theirs for _, theirs in pairs) / n if n else None,
        "difference": (c - b) / n if n else None,
        "b": b,
        "c": c,
        **plsc.paired_p_values(b, c),
    }


def candidate_paired_rows(
    records: Sequence[Mapping[str, Any]],
    settings: Mapping[str, Any],
    width_one: Sequence[Mapping[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Each candidate against the per-feature arms, against production, and (``width_one``) its own width-1 units."""

    index = index_records(records)
    narrow = index_records(width_one) if width_one is not None else None
    present = {(str(r["design"]), str(r["cell"]), str(r["arm"])) for r in records}
    rows = []
    for cell in cell_plan(settings):
        design, name, replicates = cell["design"], cell["cell"], range(cell["expected"])
        fields = {key: cell[key] for key in (*CELL_FIELDS, "kind")}
        baseline = [index.get((design, name, r, BASELINE_ARM)) for r in replicates]
        readings = [OMNIBUS] + ([cell["target"]] if cell["target"] else [])
        for arm in CANDIDATE_ARMS:
            subject = [index.get((design, name, r, arm)) for r in replicates]
            status = "run" if (design, name, arm) in present else "not_run"
            base = {**fields, "arm": arm, "status": status, "expected": cell["expected"]}
            for reference in PER_FEATURE_ARMS:
                rows.append({**base, "comparison": "per_feature", "reference": reference, "reading": OMNIBUS,
                             **paired_counts(subject, baseline, OMNIBUS, reference)})
            for reading in readings:
                rows.append({**base, "comparison": "production", "reference": "production", "reading": reading,
                             **paired_counts(subject, baseline, reading, reading)})
            if narrow is not None:
                before = [narrow.get((design, name, r, arm)) for r in replicates]
                for reading in readings:
                    rows.append({**base, "comparison": "width_1", "reference": "width_1", "reading": reading,
                                 **paired_counts(subject, before, reading, reading)})
    return rows


def _support(record: Mapping[str, Any], block: str) -> float | None:
    return csc._support(record, block)


def candidate_cell_rows(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Per design, cell and candidate: the fit, the captures, the keep fraction and the support by block."""

    grouped: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for record in records:
        grouped.setdefault((str(record["design"]), str(record["cell"]), str(record["arm"])), []).append(record)
    rows = []
    for cell in cell_plan(settings):
        for arm in CANDIDATE_ARMS:
            group = grouped.get((cell["design"], cell["cell"], arm), [])
            done = [r for r in group if r.get("status") == "completed"]
            fractions = [float(r["keep_fraction"]) for r in done if r.get("keep_fraction") is not None]
            consistency = [(r.get("consistency") or {}).get("consistent")
                           for r in group if r.get("status") in ("completed", "inconsistent")]
            rows.append({
                **{key: cell[key] for key in (*CELL_FIELDS, "kind")}, "arm": arm, "completed": len(done),
                "failures": sum(1 for r in group if r.get("status") in ("failed", "skipped")),
                "inconsistent": sum(1 for r in group if r.get("status") == "inconsistent"),
                "rank_q10": ubc._quantile((r.get("rank") for r in done), 0.1),
                "rank_median": ubc._quantile((r.get("rank") for r in done), 0.5),
                "rank_q90": ubc._quantile((r.get("rank") for r in done), 0.9),
                "auroc_median": ubc._median(r.get("cv_mean_auroc") for r in done),
                "capture_pooled_stage_median": ubc._median((r.get("span_capture") or {}).get("pooled_stage")
                                                           for r in done),
                "capture_group_difference_median": ubc._median(
                    (r.get("span_capture") or {}).get("group_difference") for r in done),
                "keep_fraction_units": len(fractions),
                **{column: sum(1 for value in fractions if value == fraction)
                   for column, fraction in zip(_KEEP_COLUMNS, LADDER, strict=True)},
                "keep_floor_share": (sum(1 for value in fractions if value == LADDER_FLOOR) / len(fractions)
                                     if fractions else None),
                **{f"support_{block}_median": ubc._median(_support(r, block) for r in done)
                   for block in SUPPORT_BLOCKS},
                "consistent_share": csc._share(consistency) if arm == PREDICTIVE_ARM else None,
                "seconds_median": ubc._median(_arm_seconds(r) for r in done),
            })
    return rows


def _arm_seconds(record: Mapping[str, Any]) -> float | None:
    """An arm's cost: the baseline's unit, the predictive arm's own, an own-fit arm's share of its call."""

    if record.get("arm") == BASELINE_ARM:
        return (record.get("runtime_seconds") or {}).get("unit")
    seconds = record.get("seconds") or {}
    return seconds.get("call_share", seconds.get("arm"))


def collect_records(
    raw: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]
) -> tuple[list[Mapping[str, Any]], dict[str, int]]:
    """The expected (unit, arm) records in unit and arm order, and the duplicates per arm.

    A record under other settings is refused; the last line of a key wins.
    """

    hashes = expected_hashes(settings)
    stale = sorted({record_key(r) for r in raw
                    if r.get("settings_hash") != hashes.get((str(r["design"]), str(r["arm"])))})
    if stale:
        raise SystemExit(f"{len(stale)} record(s) were written under other settings, e.g. {stale[:3]}; refusing.")
    seen: dict[str, int] = {}
    by_key: dict[str, Mapping[str, Any]] = {}
    for record in raw:
        key = record_key(record)
        seen[key] = seen.get(key, 0) + 1
        by_key[key] = record
    duplicates = {arm: 0 for arm in RECORD_ARMS}
    for key, count in seen.items():
        duplicates[json.loads(key)[3]] += count - 1
    ordered = [by_key[key] for unit in profile_units(settings) for arm in RECORD_ARMS
               if (key := unit_arm_key(unit, arm)) in by_key]
    return ordered, duplicates


def accounting(
    records: Sequence[Mapping[str, Any]],
    settings: Mapping[str, Any],
    *,
    duplicates: Mapping[str, int],
    selections: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    expected = len(profile_units(settings))
    per_arm: dict[str, dict[str, Any]] = {}
    for arm in RECORD_ARMS:
        mine = [r for r in records if r.get("arm") == arm]
        statuses = {status: sum(1 for r in mine if r.get("status") == status) for status in STATUSES}
        errors: dict[str, int] = {}
        for record in mine:
            if record.get("status") in ("failed", "skipped"):
                errors[str(record.get("error_type"))] = errors.get(str(record.get("error_type")), 0) + 1
        seconds = [value for r in mine if (value := _arm_seconds(r)) is not None]
        per_arm[arm] = {
            "expected_units": expected, "records": len(mine), **statuses, "missing_units": expected - len(mine),
            "failures_by_error": errors, "duplicate_records": int(duplicates.get(arm, 0)),
            "recorded_core_hours": sum(float(value) for value in seconds) / 3600.0,
            "seconds_median": ubc._median(seconds), "seconds_q90": ubc._quantile(seconds, 0.9),
            "seconds_max": max((float(value) for value in seconds), default=None),
        }
    baseline = [r for r in records if r.get("arm") == BASELINE_ARM]
    return {
        "profile": settings["profile"],
        "width": int(settings["width"]),
        "settings_hash": lsc.settings_hash(settings),
        "expected_units": expected,
        "arms": per_arm,
        "baseline": ubc.accounting(baseline, settings["feature_count"], expected=expected,
                                   duplicates=int(duplicates.get(BASELINE_ARM, 0))),
        "selections": [dict(selection) for selection in selections],
        "block_hashes": fcc.block_hashes(settings["feature_count"]),
        "candidate_settings_hash": lsc.settings_hash(settings["candidates"]),
        "recorded_core_hours": sum(entry["recorded_core_hours"] for entry in per_arm.values()),
    }


# ── The reproductions ────────────────────────────────────────────────────────


def g1_reproduction(
    tables: Mapping[str, Sequence[Mapping[str, Any]]],
    committed: Mapping[str, Sequence[Mapping[str, Any]]],
    settings: Mapping[str, Any],
) -> dict[str, Any]:
    """Gate G1: the baseline's rate and paired tables against the committed ones, exact on every row."""

    designs = list(settings["feature_count"]["designs"])
    rates = fcc.table_reproduction(tables["rates"], committed["rates"], designs, keys=("design", "cell", "arm"),
                                   values=("count", "rejections"))
    paired = fcc.table_reproduction(tables["paired"], committed["paired"], designs, keys=("design", "cell", "arm"),
                                    values=("n_paired", "b", "c"))
    return {
        "gate": "G1",
        "profile": settings["profile"],
        "width": int(settings["width"]),
        "source": FEATURE_COUNT_SOURCE,
        "passed": bool(rates["passed"] and paired["passed"]),
        "rates": rates,
        "paired": paired,
    }


def g2_reproduction(
    rates: Sequence[Mapping[str, Any]], committed: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]
) -> dict[str, Any]:
    """Gate G2: each candidate's ``delta``, ``angle`` and ``shape`` counts against the committed comparison.

    Per arm, every committed row the comparison ran on the arm's designs here is compared exactly on available and
    rejected counts. An arm with no such row is ``not_applicable``; one with a row not yet complete here is
    ``pending``; one with a differing row is ``failed``; otherwise ``passed``.
    """

    designs = set(settings["feature_count"]["designs"])
    mine = {(str(r["design"]), str(r["cell"]), str(r["arm"]), str(r["reading"])): r for r in rates}
    arms: dict[str, Any] = {}
    for arm in CANDIDATE_ARMS:
        wanted = [row for row in committed
                  if row["arm"] == arm and row["design"] in designs and row["design"] in G2_DESIGNS[arm]
                  and row["statistic"] in STATISTICS and row["status"] != "not_run"]
        differing, pending = [], []
        for row in wanted:
            key = (row["design"], row["cell"], arm, row["statistic"])
            got = mine.get(key)
            wanted_counts = {"count": _int(row["count"]), "rejections": _int(row["rejections"])}
            if got is None or got["status"] != "complete":
                pending.append({"design": key[0], "cell": key[1], "statistic": key[3],
                                "status": "absent" if got is None else got["status"]})
                continue
            reproduced = {"count": _int(got["count"]), "rejections": _int(got["rejections"])}
            if reproduced != wanted_counts:
                differing.append({"design": key[0], "cell": key[1], "statistic": key[3], "committed": wanted_counts,
                                  "reproduced": reproduced})
        if not wanted:
            status = "not_applicable"
        elif differing:
            status = "failed"
        elif pending:
            status = "pending"
        else:
            status = "passed"
        arms[arm] = {"status": status, "rows": len(wanted), "rows_compared": len(wanted) - len(pending),
                     "differing": differing, "pending": pending}
    return {"gate": "G2", "profile": settings["profile"], "source": CANDIDATE_SOURCE, "arms": arms}


def _reproduction_path(out_dir: Path, profile: str, width: int) -> Path:
    return unit_dir(out_dir, profile, width) / "reproduction.json"


def require_reproduced(out_dir: Path, profile: str, arms: Sequence[str]) -> None:
    """Refuse a wide merge before G1 has passed at width 1 and G2 for every candidate arm it holds (design D4)."""

    path = _reproduction_path(out_dir, profile, 1)
    hint = "(--allow-unreproduced for a smoke)"
    if not path.exists():
        raise SystemExit(f"{path} does not exist; merge --profile {profile} --width 1 first. Widths 4 and 16 are "
                         f"merged only once the width-1 reproductions pass {hint}.")
    stored = json.loads(path.read_text(encoding="utf-8"))
    if not (stored.get("g1") or {}).get("passed"):
        raise SystemExit(f"{path} records G1 as not passed; widths 4 and 16 are not merged until it passes {hint}.")
    g2 = (stored.get("g2") or {}).get("arms") or {}
    blocking = sorted(arm for arm in arms if arm in CANDIDATE_ARMS
                      and (g2.get(arm) or {}).get("status") not in ("passed", "not_applicable"))
    if blocking:
        statuses = {arm: (g2.get(arm) or {}).get("status", "absent") for arm in blocking}
        raise SystemExit(f"{path} records G2 as not passed for {statuses}; their wide records are not merged until "
                         f"it passes {hint}.")


def merge(out_dir: Path, profile: str, width: int, *, allow_unreproduced: bool = False) -> dict[str, Any]:
    """Merge one profile-width's shards and write its tables, accounting and reproductions."""

    directory = unit_dir(out_dir, profile, width)
    settings = lsc.load_settings(directory)
    check_parent_files(settings)
    raw = read_records(sorted((directory / "records").glob("shard_*.jsonl")))
    records, duplicates = collect_records(raw, settings)
    wide = int(width) != 1
    arms_present = sorted({str(r["arm"]) for r in records}, key=RECORD_ARMS.index)
    if wide and not allow_unreproduced:
        require_reproduced(out_dir, profile, arms_present)
    width_one = None
    if wide:
        merged_one = unit_dir(out_dir, profile, 1) / "merged.jsonl"
        if not merged_one.exists():
            raise SystemExit(f"{merged_one} does not exist; merge --profile {profile} --width 1 first (the width-1 "
                             "pairs read it).")
        width_one = read_records([merged_one])
    with (directory / "merged.jsonl").open("w", encoding="utf-8") as handle:
        handle.write("".join(lsc._line(record) for record in records))
    baseline = [r for r in records if r.get("arm") == BASELINE_ARM]
    tables = fcc.merged_tables(baseline, settings["feature_count"])
    candidate_rates = candidate_rate_rows(records, settings)
    summary = accounting(records, settings, duplicates=duplicates, selections=stored_selections(directory))
    if wide and allow_unreproduced:
        summary["merged_without_reproduction"] = True
    lsc._write_csv(directory / "rate_table.csv", tables["rates"], ubc.RATE_COLUMNS)
    lsc._write_csv(directory / "paired_table.csv", tables["paired"], ubc.PAIRED_COLUMNS)
    lsc._write_csv(directory / "cell_table.csv", tables["cells"], ubc.CELL_COLUMNS)
    lsc._write_csv(directory / "rank_table.csv", tables["ranks"], ses.RANK_COLUMNS)
    lsc._write_csv(directory / "candidate_rate_table.csv", candidate_rates, RATE_COLUMNS)
    lsc._write_csv(directory / "candidate_paired_table.csv", candidate_paired_rows(records, settings, width_one),
                   PAIRED_COLUMNS)
    lsc._write_csv(directory / "candidate_cell_table.csv", candidate_cell_rows(records, settings), CELL_COLUMNS)
    lsc._write_json(directory / "accounting.json", summary)
    committed_dir = feature_count_dir(profile, width, ssc._resolve(settings["parents"]["feature_count"]["dir"]))
    committed = {"rates": lsc._read_csv(committed_dir / "rate_table.csv"),
                 "paired": lsc._read_csv(committed_dir / "paired_table.csv")}
    reproduction: dict[str, Any] = {"g1": g1_reproduction(tables, committed, settings)}
    if not wide:
        candidate_dir = ssc._resolve(settings["parents"]["candidate_simulation"]["dir"])
        reproduction["g2"] = g2_reproduction(candidate_rates, lsc._read_csv(candidate_dir / "rate_table.csv"),
                                             settings)
    lsc._write_json(directory / "reproduction.json", reproduction)
    return {
        "profile": profile,
        "width": int(width),
        "arms": {arm: {key: summary["arms"][arm][key] for key in ("records", "completed", "failed", "inconsistent",
                                                                     "skipped", "missing_units")}
                 for arm in RECORD_ARMS},
        "g1_passed": reproduction["g1"]["passed"],
        "g2": None if wide else {arm: entry["status"] for arm, entry in reproduction["g2"]["arms"].items()},
        "recorded_core_hours": summary["recorded_core_hours"],
    }


# ── Levers and the stop ──────────────────────────────────────────────────────


def read_levers(out_dir: Path) -> dict[str, Any]:
    """``levers.json``: the stop and the levers taken on the sparse arm (empty when none was taken)."""

    path = Path(out_dir) / LEVERS_NAME
    if not path.exists():
        return {"stop": [], "levers": {}}
    stored = json.loads(path.read_text(encoding="utf-8"))
    validate_levers(stored)
    return {"stop": list(stored.get("stop") or []), "levers": {k: list(v) for k, v in (stored.get("levers") or {})
                                                                  .items()}}


def validate_levers(levers: Mapping[str, Any]) -> None:
    unknown = sorted(set(levers) - {"stop", "levers"})
    if unknown:
        raise SystemExit(f"{LEVERS_NAME} holds unknown keys {unknown}.")
    stops = list(levers.get("stop") or [])
    if any(arm != LEVER_ARM for arm in stops):
        raise SystemExit(f"Only {LEVER_ARM} may take the stop; got {stops}.")
    for arm, taken in (levers.get("levers") or {}).items():
        if arm != LEVER_ARM or any(name not in LEVERS for name in taken):
            raise SystemExit(f"Only {LEVER_ARM} may take the levers {list(LEVERS)}; got {arm!r}: {list(taken)}.")


def take_lever(out_dir: Path, arm: str, name: str) -> dict[str, Any]:
    """Record the stop or a lever on the sparse arm in ``levers.json`` (before the tier it spares)."""

    current = read_levers(out_dir)
    if name == STOP:
        current["stop"] = sorted({*current["stop"], arm})
    else:
        current["levers"][arm] = [lever for lever in LEVERS if lever in {*current["levers"].get(arm, []), name}]
    validate_levers(current)
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    _write_atomic(Path(out_dir) / LEVERS_NAME, current)
    return current


# ── Decision (pure functions on the merged tables) ───────────────────────────


def _baseline_blocks(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> dict[tuple[str, int], dict[str, Any]]:
    """The feature-count validation's view of each profile-width: its settings and the baseline's tables."""

    return {key: {"settings": block["settings"]["feature_count"], "rates": block["rates"],
                  "paired": block["paired"], "cells": block["cells"]}
            for key, block in blocks.items()}


def ran_designs(block: Mapping[str, Any], arm: str) -> list[str]:
    """The designs the arm ran at this profile-width: any of its control rows recorded."""

    run = {str(row["design"]) for row in block["candidate_rates"]
           if row["arm"] == arm and row["cell"] in CONTROL_CELLS and row["status"] != "not_run"}
    return [design for design in block["settings"]["feature_count"]["designs"] if design in run]


def view_rates(
    baseline_rates: Sequence[Mapping[str, Any]], candidate_rates: Sequence[Mapping[str, Any]], arm: str
) -> list[dict[str, Any]]:
    """The baseline's rate rows with the arm's omnibus in ``production`` and its statistics in theirs."""

    index = {(str(r["design"]), str(r["cell"]), str(r["reading"])): r for r in candidate_rates if r["arm"] == arm}
    out = []
    for row in baseline_rates:
        name = str(row["arm"])
        reading = OMNIBUS if name == "production" else name if name in STATISTICS else None
        if reading is None:
            out.append(dict(row))
            continue
        mine = index.get((str(row["design"]), str(row["cell"]), reading))
        count = 0 if mine is None or mine["status"] == "not_run" else _int(mine["count"])
        rejections = 0 if count == 0 else _int(mine["rejections"]) if mine is not None else 0
        out.append({**row, "count": count, "rejections": rejections, "rate": rejections / count if count else None,
                    "source": arm})
    return out


def arm_view(block: Mapping[str, Any], arm: str) -> dict[str, Any]:
    """The arm's view of a profile-width for the parent's functions: its designs run and its readings."""

    settings = {**block["settings"]["feature_count"], "designs": ran_designs(block, arm)}
    return {"settings": settings, "rates": view_rates(block["rates"], block["candidate_rates"], arm),
            "paired": per_feature_view(block["candidate_paired"], arm), "cells": block["cells"]}


def per_feature_view(paired: Sequence[Mapping[str, Any]], arm: str) -> list[dict[str, Any]]:
    """The arm's omnibus against ``fdr`` and ``total`` as the parent's paired rows (the candidate in production's
    place: ``b`` the per-feature arm's lone rejections, ``c`` the candidate's)."""

    return [
        {"design": row["design"], "cell": row["cell"], "arm": row["reference"], "n_paired": row["n_paired"],
         "b": row["b"], "c": row["c"], "rate_production": row["rate_arm"], "rate_arm": row["rate_reference"]}
        for row in paired
        if row["arm"] == arm and row["comparison"] == "per_feature" and _int(row["n_paired"]) > 0
    ]


def _best_case(view: Mapping[str, Any], block: Mapping[str, Any]) -> dict[str, Any]:
    """The view at width 16 with every design and each unread control reading at its best case (no rejection)."""

    settings = block["settings"]["feature_count"]
    ran = set(view["settings"]["designs"])
    rates = []
    for row in view["rates"]:
        if row["design"] not in ran and row["cell"] in CONTROL_CELLS and row["arm"] in STATISTICS:
            expected = int(fcc.block_of(settings, row["design"])["replicates"]["control"])
            row = {**row, "count": expected, "rejections": 0, "rate": 0.0, "source": "best_case"}
        rates.append(row)
    return {**view, "settings": settings, "rates": rates}


def size_for_arm(
    blocks: Mapping[tuple[str, int], Mapping[str, Any]], views: Mapping[tuple[str, int], Mapping[str, Any]],
    *, stop: bool, levers: Sequence[str] = (),
) -> dict[str, Any]:
    """``feature_count_check.size_reading`` on the arm's view, a recorded width-1 family, and the stop.

    Each design the arm did not run at a profile-width is named with its reason: a lever taken (``levers``), the
    stop at width 16, or ``not run``.
    """

    reading = fcc.size_reading(views)
    include_small = bool(reading["band_n80_in_families"])
    width_one = fcc.judge_controls(fcc.family_members(views, 1, include_small=include_small), STATISTICS,
                                   family="width_1")
    holds = {1: bool(width_one["holds"]),
             **{width: bool(reading["families"][name]["holds"]) for width, name in fcc.WIDTH_FAMILIES.items()}}
    lever_of = {(LEVERS[name][0], LEVERS[name][1]): name for name in levers}
    left_out = []
    for (profile, width), block in sorted(blocks.items()):
        run = set(views[(profile, width)]["settings"]["designs"])
        for design in block["settings"]["feature_count"]["designs"]:
            if design in run:
                continue
            if width == WIDEST and (profile, design) in lever_of:
                reason = f"lever {lever_of[(profile, design)]}"
            elif width == WIDEST and stop:
                reason = "stop"
            else:
                reason = "not run"
            left_out.append({"profile": profile, "width": width, "design": design, "reason": reason})
    stop_entry: dict[str, Any] = {"declared": bool(stop)}
    unread_widest = [entry for entry in left_out if entry["width"] == WIDEST]
    if stop and unread_widest:
        best = {key: (_best_case(view, blocks[key]) if key[1] == WIDEST else view) for key, view in views.items()}
        judged = fcc.judge_controls(fcc.family_members(best, WIDEST, include_small=include_small), STATISTICS,
                                    family="width_16_best_case")
        valid = not judged["holds"]
        stop_entry.update({"applies": True, "valid": valid, "best_case": judged,
                           "unread": [f"{entry['profile']}/{entry['design']}" for entry in unread_widest]})
        if valid:
            holds[WIDEST] = False
    elif stop:
        stop_entry.update({"applies": False, "reason": "every design ran at width 16"})
    failing = [width for width in WIDTHS if not holds[width]]
    return {
        **reading,
        "width_1_family": width_one,
        "holds_by_width": {f"width_{width}": value for width, value in holds.items()},
        "narrowest_failing_width": min((w for w in failing if w in WIDE_WIDTHS), default=None),
        "left_out": left_out,
        "stop": stop_entry,
    }


def map_for_arm(
    views: Mapping[tuple[str, int], Mapping[str, Any]],
    width: int,
    admissible: Sequence[str],
    *,
    m: int,
    run_cells: set[tuple[str, str]] | None = None,
) -> dict[str, Any]:
    """Every signal cell at ``width`` labelled by ``univariate_baseline_check.label_cells`` at the fixed ``m``.

    The views hold the candidate's omnibus in production's place; ``production_leads`` is renamed
    ``candidate_leads``. A cell the arm did not run is ``unresolved`` with the reason.
    """

    parent = {"stage_span": fcc._signal_block(views[("core", width)]),
              "surgery": fcc._signal_block(views[("band", width)])}
    profile_of = {"stage_span": "core", "surgery": "band"}
    labels = ubc.label_cells(parent, list(admissible), m=int(m))
    tally: dict[tuple[str, str, str], dict[str, int]] = {}
    for entry in labels:
        entry["profile"] = profile_of[entry["profile"]]
        entry["label"] = _LABEL_NAMES[entry["label"]]
        entry["family"] = ses.family_of(entry["trajectory_mode"], entry["span_alignment"])
        if run_cells is not None and (entry["design"], entry["cell"]) not in run_cells:
            entry["reason"] = "the arm did not run this cell"
        counts = tally.setdefault((entry["profile"], entry["family"], entry["design"]),
                                  {label: 0 for label in MAP_LABELS})
        counts[entry["label"]] += 1
    return {
        "width": int(width),
        "m": int(m),
        "m_cells": len(labels),
        "admissible_arms": list(admissible),
        "levels": {
            "candidate_leads": LABEL_ALPHA / m,
            "baseline_leads": LABEL_ALPHA / (m * len(admissible)) if admissible else None,
        },
        "table": [{"profile": p, "family": f, "design": d, **counts} for (p, f, d), counts in tally.items()],
        "led_cells": [{key: entry[key] for key in ("profile", "design", "cell", "family", "trajectory_mode",
                                                    "effect_size")}
                      for entry in labels if entry["label"] == "candidate_leads"],
        "labels": labels,
    }


def arm_verdict(ran_any: bool, size_holds: bool, labels: Sequence[Mapping[str, Any]]) -> str:
    """The first that applies: not_run | size_excess | restores_leads | baseline_leads | unresolved (design D7)."""

    if not ran_any:
        return "not_run"
    if not size_holds:
        return "size_excess"
    if any(entry["label"] == "candidate_leads" for entry in labels):
        return "restores_leads"
    if any(entry["label"] == "baseline_leads" for entry in labels):
        return "baseline_leads"
    return "unresolved"


def run_verdict(arm_verdicts: Mapping[str, str], reproduced: bool) -> str:
    """The first that applies: reproduction_failed | candidate_restores | baseline_leads | unresolved | size_excess."""

    if not reproduced:
        return "reproduction_failed"
    run = [verdict for verdict in arm_verdicts.values() if verdict != "not_run"]
    if not run:
        raise SystemExit("No candidate arm ran at width 16; there is nothing to decide.")
    if "restores_leads" in run:
        return "candidate_restores"
    if "baseline_leads" in run:
        return "baseline_leads"
    if "unresolved" in run:
        return "unresolved"
    return "size_excess"


def count_pair_label(n: int, b: int, c: int, *, level: float, labels: tuple[str, str]) -> dict[str, Any]:
    """``feature_count_check.width_pair_label``'s rule on counts: a loss (``labels[0]``) or a gain (``labels[1]``)
    needs its one-sided exact p-value at ``level`` and a difference of at least the margin; else unresolved."""

    p = plsc.paired_p_values(b, c)
    difference = (c - b) / n if n else None
    loss = n > 0 and p["p_loss"] <= level and -(difference or 0.0) >= MARGIN - _MARGIN_TOLERANCE
    gain = n > 0 and p["p_gain"] <= level and (difference or 0.0) >= MARGIN - _MARGIN_TOLERANCE
    return {"n_paired": n, "b": b, "c": c, "difference": difference, "p_gain": p["p_gain"], "p_loss": p["p_loss"],
            "label": labels[0] if loss else (labels[1] if gain else "unresolved")}


def recorded_pairs(
    blocks: Mapping[tuple[str, int], Mapping[str, Any]], comparison: str, labels: tuple[str, str]
) -> dict[str, Any]:
    """Each candidate against ``comparison`` per signal cell at widths 4 and 16, omnibus and target, at 0.025 / 258."""

    entries = []
    for width in WIDE_WIDTHS:
        for profile in REPRODUCED_PROFILES:
            block = blocks[(profile, width)]
            rows = {(str(r["design"]), str(r["cell"]), str(r["arm"]), str(r["reading"])): r
                    for r in block["candidate_paired"] if r["comparison"] == comparison}
            for cell in cell_plan(block["settings"]):
                if cell["kind"] == "control":
                    continue
                for arm in CANDIDATE_ARMS:
                    readings = {}
                    for name, reading in ((OMNIBUS, OMNIBUS), ("target", cell["target"])):
                        row = rows.get((cell["design"], cell["cell"], arm, reading))
                        n, b, c = ((0, 0, 0) if row is None else
                                   (_int(row["n_paired"]), _int(row["b"]), _int(row["c"])))
                        readings[name] = {"statistic": reading, "failed_pairs": None if row is None else
                                          _int(row["failed_pairs"]) + _int(row["missing_pairs"]),
                                          **count_pair_label(n, b, c, level=PAIR_LEVEL, labels=labels)}
                    entries.append({"width": width, "profile": profile, "design": cell["design"],
                                    "cell": cell["cell"], "arm": arm, "trajectory_mode": cell["trajectory_mode"],
                                    "family": ses.family_of(cell["trajectory_mode"], cell["span_alignment"]),
                                    "readings": readings})
    tally: dict[tuple[int, str, str, str], dict[str, int]] = {}
    for entry in entries:
        for name, reading in entry["readings"].items():
            counts = tally.setdefault((entry["width"], entry["arm"], entry["family"], name),
                                      {label: 0 for label in (*labels, "unresolved")})
            counts[reading["label"]] += 1
    return {
        "level": PAIR_LEVEL,
        "divisor": PAIR_DIVISOR,
        "margin": MARGIN,
        "pair_cells": len(entries),
        "tally": [{"width": w, "arm": a, "family": f, "reading": r, **counts}
                  for (w, a, f, r), counts in tally.items()],
        "entries": entries,
    }


def fit_by_design(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> list[dict[str, Any]]:
    """By design, width and arm at the anchor: rank, AUROC, captures; for the sparse arm the keep fraction."""

    rows = []
    for profile in PROFILES:
        for width in WIDTHS:
            block = blocks[(profile, width)]
            settings = block["settings"]["feature_count"]
            production = {(str(r["design"]), str(r["cell"])): r for r in block["cells"]}
            candidates = {(str(r["design"]), str(r["cell"]), str(r["arm"])): r for r in block["candidate_cells"]}
            for design in settings["designs"]:
                generator = fcc.block_of(settings, design)["units"]["designs"][design]["generator"]
                n_samples = int(generator["n_samples"])
                common = {"profile": profile, "design": design, "width": width, "n_samples": n_samples,
                          "features": fcc.REFERENCE_FEATURES * width,
                          "features_per_sample": fcc.REFERENCE_FEATURES * width / n_samples}
                anchor = production.get((design, "anchor")) or {}
                rows.append({**common, "arm": "production",
                             **{key: ubc._finite(anchor.get(key)) for key in (
                                 "rank_q10", "rank_median", "rank_q90", "auroc_median",
                                 "capture_pooled_stage_median", "capture_group_difference_median", "completed")}})
                for arm in CANDIDATE_ARMS:
                    row = candidates.get((design, "anchor", arm)) or {}
                    every = [r for (d, _, a), r in candidates.items() if d == design and a == arm]
                    fractions = {column: sum(_int(r.get(column)) for r in every) for column in _KEEP_COLUMNS}
                    units = sum(fractions.values())
                    rows.append({**common, "arm": arm,
                                 **{key: ubc._finite(row.get(key)) for key in (
                                     "rank_q10", "rank_median", "rank_q90", "auroc_median",
                                     "capture_pooled_stage_median", "capture_group_difference_median",
                                     "completed", "keep_floor_share")},
                                 "keep_fraction_counts": fractions if arm == SPARSE_ARM else None,
                                 "keep_floor_share_all_cells": (fractions[_KEEP_COLUMNS[-1]] / units
                                                                if arm == SPARSE_ARM and units else None)})
    return rows


def grades(views: Mapping[str, Mapping[tuple[str, int], Mapping[str, Any]]]) -> list[dict[str, Any]]:
    """The univariate baseline's characterization grade on each arm's view, per design and width."""

    out = []
    for arm, by_key in views.items():
        for width in WIDTHS:
            for profile in REPRODUCED_PROFILES:
                view = by_key[(profile, width)]
                run = set(view["settings"]["designs"])
                for settings in view["settings"]["blocks"]:
                    for design in settings["designs"]:
                        if design not in run:
                            continue
                        graded = ubc.characterization_grade({"settings": ses.restricted(settings, [design]),
                                                             "rates": view["rates"]})
                        out.append({"arm": arm, "profile": profile, "design": design, "width": width, **graded})
    return out


def inconsistent_units(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> list[dict[str, Any]]:
    """The predictive arm's inconsistent units by design and width."""

    rows = []
    for (profile, width), block in sorted(blocks.items()):
        counts: dict[str, int] = {}
        for row in block["candidate_rates"]:
            if row["arm"] == PREDICTIVE_ARM and row["reading"] == OMNIBUS:
                counts[str(row["design"])] = counts.get(str(row["design"]), 0) + _int(row["inconsistent"])
        rows.extend({"profile": profile, "width": width, "design": design, "inconsistent": count}
                    for design, count in counts.items())
    return rows


def new_width_one_rates(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Each candidate's width-1 rates on the designs the candidate comparison did not read for it."""

    rows = []
    for profile in PROFILES:
        block = blocks[(profile, 1)]
        for row in block["candidate_rates"]:
            if row["design"] in G2_DESIGNS[str(row["arm"])] or row["status"] == "not_run":
                continue
            count = _int(row["count"])
            rows.append({"profile": profile, "design": row["design"], "cell": row["cell"], "arm": row["arm"],
                         "reading": row["reading"], "count": count, "rejections": _int(row["rejections"]),
                         "rate": _int(row["rejections"]) / count if count else None})
    return rows


def reproduction_status(blocks: Mapping[tuple[str, int], Mapping[str, Any]], verdicts16: Mapping[str, str]) -> dict:
    """G1 at every profile-width and G2 per arm at width 1; passed when G1 holds everywhere, no G2 arm failed and
    every arm read at width 16 passed G2 wherever it applies."""

    g1 = {f"{profile}/width_{width}": bool((block["reproduction"].get("g1") or {}).get("passed"))
          for (profile, width), block in sorted(blocks.items())}
    g2: dict[str, dict[str, str]] = {}
    for profile in PROFILES:
        arms = ((blocks[(profile, 1)]["reproduction"].get("g2") or {}).get("arms") or {})
        g2[profile] = {arm: str((arms.get(arm) or {}).get("status", "absent")) for arm in CANDIDATE_ARMS}
    failed_g2 = sorted({arm for by_arm in g2.values() for arm, status in by_arm.items() if status == "failed"})
    unconfirmed = sorted({arm for by_arm in g2.values() for arm, status in by_arm.items()
                          if status not in ("passed", "not_applicable", "failed")
                          and verdicts16.get(arm, "not_run") != "not_run"})
    passed = all(g1.values()) and not failed_g2 and not unconfirmed
    return {"passed": passed, "g1": g1, "g2": g2, "g2_failed_arms": failed_g2,
            "g2_unconfirmed_arms_read_at_width_16": unconfirmed}


def decision(blocks: Mapping[tuple[str, int], Mapping[str, Any]], levers: Mapping[str, Any]) -> dict[str, Any]:
    """Apply rule version 1.

    ``blocks`` maps every (profile, width) to its ``settings``, ``accounting``, ``reproduction`` and the rows of
    ``rates``, ``paired``, ``cells`` (the baseline's) and ``candidate_rates``, ``candidate_paired``,
    ``candidate_cells``; ``levers`` is ``levers.json``. Every criterion is recorded whatever the verdict.
    """

    baseline = _baseline_blocks(blocks)
    production_size = fcc.size_reading(baseline)
    include_small = bool(production_size["band_n80_in_families"])
    admissibility = {width: fcc.arm_admissibility(baseline, width, include_small=include_small,
                                                  arms=PER_FEATURE_ARMS)
                     for width in WIDTHS}
    admissible = {width: [arm for arm in PER_FEATURE_ARMS if admissibility[width][arm]["holds"]] for width in WIDTHS}

    views: dict[str, dict[tuple[str, int], dict[str, Any]]] = {}
    arms: dict[str, Any] = {}
    for arm in CANDIDATE_ARMS:
        views[arm] = {key: arm_view(block, arm) for key, block in blocks.items()}
        size = size_for_arm(blocks, views[arm], stop=arm in levers.get("stop", []),
                            levers=levers.get("levers", {}).get(arm, []))
        maps, verdicts = {}, {}
        for width in WIDTHS:
            run_cells = {(str(r["design"]), str(r["cell"]))
                         for profile in REPRODUCED_PROFILES
                         for r in blocks[(profile, width)]["candidate_rates"]
                         if r["arm"] == arm and r["status"] != "not_run"}
            maps[width] = map_for_arm(views[arm], width, admissible[width], m=MAP_DIVISORS[width],
                                      run_cells=run_cells)
            ran_any = any(views[arm][(profile, width)]["settings"]["designs"] for profile in PROFILES)
            verdicts[width] = arm_verdict(ran_any, size["holds_by_width"][f"width_{width}"],
                                          maps[width]["labels"])
        arms[arm] = {
            "verdict": verdicts[WIDEST],
            "verdicts": {f"width_{width}": verdict for width, verdict in verdicts.items()},
            "size": size,
            "maps": {f"width_{width}": reading for width, reading in maps.items()},
            "led_cells_width_16": maps[WIDEST]["led_cells"],
            "levers": list(levers.get("levers", {}).get(arm, [])),
            "stop_declared": arm in levers.get("stop", []),
        }
    reproduction = reproduction_status(blocks, {arm: entry["verdict"] for arm, entry in arms.items()})
    verdict = run_verdict({arm: entry["verdict"] for arm, entry in arms.items()}, reproduction["passed"])
    production_maps = {width: fcc.map_reading(baseline, width, admissible[width]) for width in WIDTHS}
    return {
        "rule_version": RULE_VERSION,
        "alpha": ALPHA,
        "omnibus_level": ALPHA / ubc.OMNIBUS_DIVISOR,
        "margin": MARGIN,
        "min_available": MIN_AVAILABLE,
        "map_divisors": {f"width_{width}": m for width, m in MAP_DIVISORS.items()},
        "pair_level": PAIR_LEVEL,
        "settings_hashes": {f"{profile}/width_{width}": lsc.settings_hash(block["settings"])
                            for (profile, width), block in sorted(blocks.items())},
        "parents": blocks[("core", 1)]["settings"]["parents"],
        "complete": all(block["accounting"]["arms"][arm]["missing_units"] == 0
                        for block in blocks.values() for arm in RECORD_ARMS),
        "missing_units": {f"{profile}/width_{width}": {arm: block["accounting"]["arms"][arm]["missing_units"]
                                                        for arm in RECORD_ARMS}
                          for (profile, width), block in sorted(blocks.items())},
        "failed_units": {f"{profile}/width_{width}": {arm: block["accounting"]["arms"][arm]["failed"]
                                                       + block["accounting"]["arms"][arm]["skipped"]
                                                       for arm in RECORD_ARMS}
                         for (profile, width), block in sorted(blocks.items())},
        "reproduction": reproduction,
        "levers": {"stop": list(levers.get("stop", [])), "levers": dict(levers.get("levers", {}))},
        "verdict": verdict,
        "consequence": CONSEQUENCES[verdict],
        "consequence_any_verdict": CONSEQUENCE_ANY_VERDICT,
        "consequences": dict(CONSEQUENCES),
        "arm_verdicts": {arm: entry["verdict"] for arm, entry in arms.items()},
        "admissibility": {f"width_{width}": {arm: reading["holds"] for arm, reading in by_arm.items()}
                          for width, by_arm in admissibility.items()},
        "arms": arms,
        "production": {
            "size": production_size,
            "map_verdicts": {f"width_{width}": reading["verdict"] for width, reading in production_maps.items()},
            "led_cells": {f"width_{width}": [{key: entry[key] for key in ("profile", "design", "cell", "family")}
                                             for entry in reading["labels"] if entry["label"] == "production_leads"]
                          for width, reading in production_maps.items()},
        },
        "recorded": {
            "versus_production": recorded_pairs(blocks, "production", ("candidate_loses", "candidate_gains")),
            "versus_width_1": recorded_pairs(blocks, "width_1", ("width_costs", "width_gains")),
            "fit": fit_by_design(blocks),
            "grades": grades(views),
            "inconsistent": inconsistent_units(blocks),
            "new_width_1_rates": new_width_one_rates(blocks),
        },
    }


def _profile_tables(out_dir: Path, profile: str, width: int) -> dict[str, Any]:
    directory = unit_dir(out_dir, profile, width)
    settings = lsc.load_settings(directory)
    check_parent_files(settings)
    path = directory / "accounting.json"
    if not path.exists():
        raise SystemExit(f"{path} does not exist; run `merge --profile {profile} --width {width}` first.")
    summary = json.loads(path.read_text(encoding="utf-8"))
    if summary.get("settings_hash") != lsc.settings_hash(settings):
        raise SystemExit(f"{path} was merged under other settings; run `merge` again.")
    return {
        "settings": settings,
        "accounting": summary,
        "reproduction": json.loads((directory / "reproduction.json").read_text(encoding="utf-8")),
        "rates": ubc._read_csv(directory / "rate_table.csv"),
        "paired": ubc._read_csv(directory / "paired_table.csv"),
        "cells": ubc._read_csv(directory / "cell_table.csv"),
        "candidate_rates": ubc._read_csv(directory / "candidate_rate_table.csv"),
        "candidate_paired": ubc._read_csv(directory / "candidate_paired_table.csv"),
        "candidate_cells": ubc._read_csv(directory / "candidate_cell_table.csv"),
    }


def decide(out_dir: Path) -> dict[str, Any]:
    """Read the nine merged profile-widths' tables (no record) and ``levers.json``; write the decision."""

    blocks = {(profile, width): _profile_tables(out_dir, profile, width) for profile in PROFILES for width in WIDTHS}
    bound = {json.dumps(block["settings"]["parent_files"], sort_keys=True) for block in blocks.values()}
    if len(bound) != 1:
        raise SystemExit("The profile-widths were written against different parent files; refusing.")
    result = decision(blocks, read_levers(out_dir))
    lsc._write_json(Path(out_dir) / DECISION_NAME, result)
    return result


# ── CLI ──────────────────────────────────────────────────────────────────────


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="Evaluate (a shard of) one profile-width's units for an arms selection")
    run.add_argument("--profile", choices=PROFILES, required=True)
    run.add_argument("--width", type=int, choices=WIDTHS, required=True)
    run.add_argument("--arms", type=str, required=True,
                     help=f"'all' or a comma list of {list(SELECTIONS)} (production = baseline + "
                          f"{PREDICTIVE_ARM})")
    run.add_argument("--designs", type=str, default=None, help="Comma-separated designs to run; default: all")
    run.add_argument("--out-dir", type=Path, required=True)
    run.add_argument("--shard", type=str, default="0/1", help="i/N, round-robin over the units")
    run.add_argument("--limit", type=int, default=None, help="Evaluate at most this many pending units")
    run.add_argument("--workers", type=int, default=1)
    run.add_argument("--perms", type=int, default=fcc.DEFAULT_PERMUTATIONS)
    run.add_argument("--reps", type=int, default=fcc.DEFAULT_REPLICATES["other"],
                     help=f"Replicates of every non-control cell (default {fcc.DEFAULT_REPLICATES['other']})")
    run.add_argument("--control-reps", type=int, default=fcc.DEFAULT_REPLICATES["control"],
                     help=f"Replicates of the anchor and translation (default {fcc.DEFAULT_REPLICATES['control']})")
    merge_parser = sub.add_parser("merge", help="Merge one profile-width's shards")
    merge_parser.add_argument("--profile", choices=PROFILES, required=True)
    merge_parser.add_argument("--width", type=int, choices=WIDTHS, required=True)
    merge_parser.add_argument("--out-dir", type=Path, required=True)
    merge_parser.add_argument("--allow-unreproduced", action="store_true",
                              help="Merge width 4 or 16 before the width-1 reproductions pass (a smoke only)")
    lever_parser = sub.add_parser("lever", help=f"Record the stop or a lever on {LEVER_ARM} in {LEVERS_NAME}")
    lever_parser.add_argument("--arm", choices=(LEVER_ARM,), required=True)
    lever_parser.add_argument("--take", choices=(STOP, *LEVERS), required=True)
    lever_parser.add_argument("--out-dir", type=Path, required=True)
    decide_parser = sub.add_parser("decide", help=f"Write {DECISION_NAME} from the nine profile-widths' tables")
    decide_parser.add_argument("--out-dir", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "run":
        index, count = lsc.parse_shard(args.shard)
        settings = profile_settings(args.profile, args.width, replicates=args.reps,
                                    control_replicates=args.control_reps, permutations=args.perms)
        evaluated = run_shard(args.out_dir, settings, index, count, arms=parse_arms(args.arms),
                              designs=parse_designs(args.designs, settings), limit=args.limit, workers=args.workers)
        print(f"evaluated {evaluated} {args.profile} width-{args.width} unit(s)", file=sys.stderr)
        return 0
    if args.command == "merge":
        print(json.dumps(merge(args.out_dir, args.profile, args.width, allow_unreproduced=args.allow_unreproduced),
                         indent=1))
        return 0
    if args.command == "lever":
        print(json.dumps(take_lever(args.out_dir, args.arm, args.take), indent=1))
        return 0
    result = decide(args.out_dir)
    print(json.dumps({
        "verdict": result["verdict"],
        "arm_verdicts": result["arm_verdicts"],
        "reproduction": {key: result["reproduction"][key] for key in ("passed", "g2_failed_arms")},
        "complete": result["complete"],
    }, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
