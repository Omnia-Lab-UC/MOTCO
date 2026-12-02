#!/usr/bin/env python3
"""Feature count: the trajectory test and the per-feature tests as null features are added (no R).

The driver behind ``openspec/changes/feature-count-axis/`` (spec ``feature-count-validation``, roadmap open
item 15). Every committed simulated reading sits at the generator's 658 features. This driver appends null
copies of the reference to committed designs (``SemiSyntheticTrajectoryParams.null_feature_copies``) and reads,
under a rule fixed before any unit, whether the trajectory test holds its size at 4 and 16 times the reference
features and which analysis leads at the widest width, beside what every plant lost or gained against its own
658-feature dataset.

**The unit** is the univariate baseline's (``univariate_baseline_check.evaluate_unit``, imported unchanged): one
dataset, one cross-validated production fit (stage PLS on methylation, expression and proteomics, rank floor 2,
net displacement, span capture), the trajectory statistics with their null distributions, then the split test,
the interaction scan and the false-discovery reading on the fit's standardized features at the unit's RRPP seed,
and ``pca_matched`` as the one recorded space. The unit is handed parent-shaped ``stage_span`` settings blocks
(``blocks`` in the settings): the committed parents' own blocks, with ``null_feature_copies`` set to w − 1 in
each design's generator at width w and nothing else changed.

**Widths** 1 (658 features), 4 (2,632) and 16 (10,528). A design keeps its name at every width, so a unit's
dataset seed and RRPP seed are those of the same design, cell and replicate at width 1: its dataset is the
width-1 dataset with null features appended (the copies at width 4 are the first three at width 16), and the
draws permute the same rows.

**Profiles** (base seed 2043; three stages, equal groups; controls at 500 replicates, other cells at 200;
999 permutations):

- ``core`` — the univariate baseline's four stage-span designs (``n80``, ``n200``, ``n500`` at δ = 2.0 and
  ``n200_delta0.5``) with its thirteen cells, rebuilt by ``univariate_baseline_check.stage_span_settings`` and
  required equal to its committed ``stage_span/settings.json``. Every cell at widths 1 and 4; at width 16 every
  cell of ``n80``, ``n200`` and ``n200_delta0.5`` and the two controls of ``n500`` (one block per cell list).
  12,800 / 12,800 / 10,600 units.
- ``band`` — the stage-effect scaling run's ``band_n320`` (δ = 0.05 from its committed calibration) with its
  eleven cells, rebuilt by ``stage_effect_scaling_check.unit_settings`` and required equal to its committed
  ``band/settings.json`` restricted to that design. Every cell at widths 1 and 4, the two controls at width 16.
  2,800 / 2,800 / 1,000 units.
- ``small`` — ``band_n80``, the band's generator at n = 80, the anchor and the translation at every width.
  Its name is no committed design's, so its seeds are new. 1,000 units per width.

**Parents.** ``settings.json``, ``rate_table.csv``, ``paired_table.csv`` and ``cell_table.csv`` under
``results/univariate-baseline-2026-11-23/stage_span/`` and ``results/stage-effect-scaling-2026-11-24/band/``
are bound by sha256 in every profile's settings; a changed file is refused by name in ``run``, ``merge`` and
``decide``.

Subcommands (outputs under ``--out-dir``/``<profile>``/``width_<w>``/, the decision under ``--out-dir``):

- ``run --profile core|band|small --width 1|4|16`` — (a shard of) the units into
  ``records/shard_<i>_of_<N>.jsonl``; ``settings.json`` holds the settings and their hash, a resume or merge
  under other settings exits naming the differing keys, and a resume skips complete units. A unit that raises is
  recorded as failed with its error; the shard continues. Records hold seeds, statistics and counts only.
- ``merge --profile … --width …`` — the parent's tables per block, concatenated (``rate_table.csv``,
  ``paired_table.csv``, ``cell_table.csv``), the stage-effect scaling run's ``rank_table.csv`` (each strata arm's
  counts per design, cell and selected rank; descriptive), ``accounting.json`` and ``merged.jsonl`` (per unit;
  keep off the repository). At width 1, ``core`` and ``band`` write ``reproduction.json``: every design, cell and
  arm against the parent's committed rate table, exact on available and rejected counts (the gate), every
  differing row with both counts, and the paired table against the parent's committed one beside it. Widths 4
  and 16 of ``core`` and ``band`` are merged only once their width-1 reproduction passes
  (``--allow-unreproduced`` for a smoke; the accounting records it).
- ``decide`` — ``feature_count_decision.json`` (rule version 1) and ``width_pairs.csv`` from the nine merged
  profile-widths:

  - **Size.** ``delta``, ``angle`` and ``shape`` (p < 0.05) on the anchor and translation of every design, under
    the stage-span paper grade's count-plus-ceiling rule (``judge_rates``, imported unchanged), a reading below
    450 available units unavailable and failing its family. ``band_n80``'s six width-1 readings are its own
    reference family; the families ``width_4`` and ``width_16`` hold the designs of ``core`` and ``band`` and
    ``band_n80`` when its reference holds (36 readings, 3 allowed above 34 of 500, none above 41; or 30, 3, 40).
  - **The map.** At each width, ``fdr`` and ``total`` are admissible when their controls hold under the same rule
    over the same designs, and every signal cell run there (53, 53 and 33) is labelled ``production_leads`` |
    ``baseline_leads`` | ``unresolved`` by ``univariate_baseline_check.label_cells``, imported unchanged.
  - **Verdict**, the first that applies: ``reproduction_failed`` | ``size_excess`` (naming the narrowest failing
    width) | ``no_admissible_baseline`` (at width 16) | from the width-16 labels ``complementary`` |
    ``production_leads`` | ``baseline_leads`` | ``unresolved``. Every criterion is recorded whatever the verdict,
    with the map and the same rule's verdict at widths 1 and 4.
  - **Beside it, changing nothing:** every signal cell's cost or gain at widths 4 and 16 against the same units
    at width 1 (86 pair-cells) for the production omnibus, the cell's target statistic, ``fdr`` and ``total``,
    labelled ``width_costs`` | ``width_gains`` | ``unresolved`` by the exact paired test on discordant units
    (``production_latent_space_check.paired_p_values``) at 0.025 / 86 with a 0.10 margin, a unit failed at
    either width leaving its pair and counted; by design and width the rank quantiles, the median held-out AUROC,
    the median captures and the parent's characterization grade; each recorded arm's size label per family; the
    ``small`` profile's rates; every arm's rate per cell.

With ``--workers`` above 1, pin BLAS to one thread per process
(``OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1``).

Examples:

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

    # smoke
    for P in core band small; do for W in 1 4 16; do
      python scripts/feature_count_check.py run --profile $P --width $W --reps 2 --control-reps 2 \\
          --out-dir /tmp/fcc --workers 7
    done; done
    python scripts/feature_count_check.py merge --profile core --width 1 --out-dir /tmp/fcc   # each profile-width
    python scripts/feature_count_check.py merge --profile core --width 4 --out-dir /tmp/fcc --allow-unreproduced
    python scripts/feature_count_check.py decide --out-dir /tmp/fcc

    # one SLURM array task (scripts/feature_count_array.sbatch), then merge and decide
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))
import interaction_scan_check as isc  # noqa: E402  (the size observation of one rate row)
import latent_space_comparison as lsc  # noqa: E402  (seeds, settings binding, CSV and JSON helpers)
import production_latent_space_check as plsc  # noqa: E402  (the exact paired p-values)
import span_split_check as ssc  # noqa: E402  (parent loading, records, paths)
import stage_effect_scaling_check as ses  # noqa: E402  (the band's unit settings)
import stage_span_paper_grade_decision as grade  # noqa: E402  (the count-plus-ceiling rule)
import univariate_baseline_check as ubc  # noqa: E402  (the unit, its arms, its tables, the labels and the grade)

sys.path.pop(0)

DRIVER = "feature_count_check"
DRIVER_VERSION = 1
RULE_VERSION = 1
PROFILES: tuple[str, ...] = ("core", "band", "small")
WIDTHS: tuple[int, ...] = (1, 4, 16)
WIDE_WIDTHS: tuple[int, ...] = (4, 16)
REPRODUCED_PROFILES: tuple[str, ...] = ("core", "band")
REFERENCE_FEATURES = 658

DEFAULT_PERMUTATIONS = ubc.DEFAULT_PERMUTATIONS
DEFAULT_REPLICATES: dict[str, int] = {"control": 500, "other": 200}
MIN_AVAILABLE = 450
LABEL_ALPHA = 0.025
MARGIN = ubc.MARGIN
_MARGIN_TOLERANCE = 1e-9

REPO = Path(__file__).resolve().parents[1]
UNIVARIATE_DIR = REPO / "results" / "univariate-baseline-2026-11-23" / "stage_span"
BAND_DIR = REPO / "results" / "stage-effect-scaling-2026-11-24" / "band"
PARENT_FILE_NAMES: tuple[str, ...] = ("settings.json", "rate_table.csv", "paired_table.csv", "cell_table.csv")
UNIVARIATE_SOURCE = "univariate baseline 2026-11-23, stage_span profile"
BAND_SOURCE = "stage-effect scaling 2026-11-24, band profile"

CORE_DESIGNS: tuple[str, ...] = tuple(ubc.STAGE_SPAN_DESIGNS)
BAND_DESIGN = "band_n320"
SMALL_DESIGN = "band_n80"
SMALL_N = 80
#: Designs that keep only their two controls at width 16 (design D8).
CONTROLS_ONLY_AT_WIDEST: tuple[str, ...] = ("n500", BAND_DESIGN)
WIDEST = 16
CONTROL_CELLS: tuple[str, ...] = ubc.CONTROL_CELLS
STATISTICS: tuple[str, ...] = ubc.STATISTICS
PER_FEATURE_ARMS: tuple[str, ...] = ("fdr", "total")
#: The arms a width's cost or gain is read for; ``target`` is the cell's target statistic.
COST_ARMS: tuple[str, ...] = ("production", "target", "fdr", "total")
#: The arms whose size is recorded per family, deciding nothing.
RECORDED_ARMS: tuple[str, ...] = ("production", "scan", "fdr", "total", "span", "complement", "pca_matched")
SIGNAL_CELLS_EXPECTED: dict[int, int] = {1: 53, 4: 53, 16: 33}
PAIR_CELLS_EXPECTED = 86
UNITS_EXPECTED: dict[str, dict[int, int]] = {
    "core": {1: 12800, 4: 12800, 16: 10600},
    "band": {1: 2800, 4: 2800, 16: 1000},
    "small": {1: 1000, 4: 1000, 16: 1000},
}
REFERENCE_FAMILY = "band_n80_width_1"
WIDTH_FAMILIES: dict[int, str] = {4: "width_4", 16: "width_16"}
PAIR_LABELS: tuple[str, ...] = ("width_costs", "width_gains", "unresolved")

VERDICTS: tuple[str, ...] = (
    "reproduction_failed", "size_excess", "no_admissible_baseline",
    "complementary", "production_leads", "baseline_leads", "unresolved",
)
_LIMIT = (
    " The added features are independent null copies of the reference with its covariance and no signal; noise "
    "shared across copies, a weak signal spread over many features and blocks widened unequally were not "
    "simulated, and no real cohort was read (roadmap open item 2). No verdict changes what `motco analyze` runs."
)
CONSEQUENCES: dict[str, str] = {
    "reproduction_failed": (
        "Nothing is read: the width-1 units do not reproduce the committed univariate-baseline and band rate "
        "tables, so no width is compared with the committed reading. Find the drift (the three cost changes, the "
        "generator, the cluster's environment) before any rerun; a mismatch is diagnosed, never waived."
    ),
    "size_excess": (
        "The documentation states the narrowest width and the features per sample at which size was lost, for "
        "which statistic and design, and the interpretability statement of that statistic gains a dimension "
        "clause; the roadmap opens a diagnosis as its own change. The map at a width whose family holds is stated "
        "with that scope." + _LIMIT
    ),
    "no_admissible_baseline": (
        "The documentation states that no per-feature combination held size at width 16, and the comparison with "
        "the default analysis stops at width 4." + _LIMIT
    ),
    "complementary": (
        "The documentation states that the map holds up to 10,528 features, with the cells each side keeps and the "
        "costs by width, and the roadmap's dimension entry is rewritten with the features per sample read." + _LIMIT
    ),
    "production_leads": (
        "The documentation states the labels as read: the trajectory test leads where it led, and the per-feature "
        "test led in no cell at width 16." + _LIMIT
    ),
    "baseline_leads": (
        "The documentation states that the trajectory test keeps no detection advantage at 16 times the features, "
        "with the width-4 reading beside it, and that a cohort above the features per sample at which production "
        "still led is read by the per-feature test first or filtered label-blind upstream; the roadmap opens the "
        "candidates at width (sparse stage-PLS first) on these seeds." + _LIMIT
    ),
    "unresolved": (
        "The documentation states the labels as read; no width-16 cell separates the two analyses by the margin, "
        "so the width-4 map is the widest claim." + _LIMIT
    ),
}
DECISION_NAME = "feature_count_decision.json"
WIDTH_PAIRS_NAME = "width_pairs.csv"
WIDTH_PAIR_COLUMNS: tuple[str, ...] = (
    "width", "profile", "design", "cell", "trajectory_mode", "effect_size", "span_alignment", "span_support", "arm",
    "statistic", "n_paired", "failed_pairs", "rate_width_1", "rate_width", "difference", "b", "c", "p_gain",
    "p_loss", "label",
)


# ── Shared helpers ───────────────────────────────────────────────────────────


def copies_for(width: int) -> int | None:
    """The null copies of a width: ``None`` at width 1 (the setting absent), else ``width − 1``."""

    if int(width) not in WIDTHS:
        raise SystemExit(f"Unknown width {width!r}; expected one of {list(WIDTHS)}.")
    return None if int(width) == 1 else int(width) - 1


def unit_dir(out_dir: Path, profile: str, width: int) -> Path:
    return Path(out_dir) / profile / f"width_{int(width)}"


def _restrict(block: Mapping[str, Any], designs: Sequence[str], cells: Sequence[str] | None = None) -> dict:
    """A parent-shaped block read over ``designs`` (and ``cells``) only."""

    out = copy.deepcopy(dict(block))
    out["designs"] = list(designs)
    out["units"]["designs"] = {name: out["units"]["designs"][name] for name in designs}
    if cells is not None:
        out["units"]["cells"] = [cell for cell in out["units"]["cells"] if cell[0] in cells]
    return out


def widen(block: Mapping[str, Any], width: int) -> dict[str, Any]:
    """The block with ``null_feature_copies`` set to ``width − 1`` in every design's generator, nothing else."""

    out = copy.deepcopy(dict(block))
    copies = copies_for(width)
    if copies is not None:
        for design in out["units"]["designs"].values():
            design["generator"]["null_feature_copies"] = copies
    return out


def _with_grade(block: Mapping[str, Any], *, replicates: int, control_replicates: int, permutations: int) -> dict:
    out = copy.deepcopy(dict(block))
    out["replicates"] = {"control": int(control_replicates), "other": int(replicates)}
    out["permutations"] = int(permutations)
    return out


def _require_parent_shape(rebuilt: Mapping[str, Any], expected: Mapping[str, Any], source: Path) -> None:
    if ubc._canonical(dict(rebuilt)) != ubc._canonical(dict(expected)):
        differing = settings_difference(ubc._canonical(dict(expected)), ubc._canonical(dict(rebuilt)))
        raise SystemExit(
            f"{source} differs from the unit settings its driver rebuilds; differing: {', '.join(differing)}. "
            "The width-1 units would not be the committed ones."
        )


def _parents(univariate_dir: Path, band_dir: Path) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """The binding of both parents (files by sha256, settings hashes) and their committed settings."""

    univariate, band = ssc.load_parent(univariate_dir), ssc.load_parent(band_dir)
    binding = {
        "parents": {
            "univariate": {"dir": ssc._display_path(univariate_dir), "settings_hash": univariate["hash"],
                           "source": UNIVARIATE_SOURCE},
            "band": {"dir": ssc._display_path(band_dir), "settings_hash": band["hash"], "source": BAND_SOURCE},
        },
        "parent_files": ubc._bind([*(Path(univariate_dir) / name for name in PARENT_FILE_NAMES),
                                   *(Path(band_dir) / name for name in PARENT_FILE_NAMES)]),
    }
    return binding, univariate["settings"], band["settings"]


def _flatten(value: Any, prefix: str = "") -> dict[str, Any]:
    """``latent_space_comparison``'s flattening, descending into lists of mappings (the blocks) by position."""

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
    """Write the settings header, or refuse a directory written with other settings, naming the keys in the blocks."""

    path = Path(directory) / "settings.json"
    if path.exists():
        stored = json.loads(path.read_text(encoding="utf-8"))
        if stored.get("hash") != lsc.settings_hash(settings):
            differing = settings_difference(stored.get("settings", {}), settings)
            raise SystemExit(f"{path} was written with different settings; differing: {', '.join(differing)}. "
                             "Use a fresh --out-dir.")
        return
    lsc.ensure_settings(Path(directory), settings)


def check_parent_files(settings: Mapping[str, Any]) -> None:
    """Refuse, by name, a bound parent file whose sha256 differs from the one the settings record."""

    ubc.check_parent_files(settings)


# ── Settings ─────────────────────────────────────────────────────────────────


def _check_designs(designs: Sequence[str] | None, known: Sequence[str], profile: str) -> list[str]:
    if designs is None:
        return list(known)
    unknown = sorted(set(designs) - set(known))
    if unknown:
        raise SystemExit(f"Unknown {profile} design(s) {unknown}; expected a subset of {list(known)}.")
    return [name for name in known if name in designs]


def _split_widest(block: Mapping[str, Any], width: int) -> list[dict[str, Any]]:
    """One block per cell list: at width 16 the controls-only designs leave the full block for their own."""

    if int(width) != WIDEST:
        return [dict(block)]
    designs = list(block["designs"])
    full = [design for design in designs if design not in CONTROLS_ONLY_AT_WIDEST]
    controls = [design for design in designs if design in CONTROLS_ONLY_AT_WIDEST]
    out = []
    if full:
        out.append(_restrict(block, full))
    if controls:
        out.append(_restrict(block, controls, CONTROL_CELLS))
    return out


def core_blocks(
    width: int,
    committed: Mapping[str, Any],
    *,
    replicates: int,
    control_replicates: int,
    permutations: int,
    designs: Sequence[str] | None = None,
    source: Path = UNIVARIATE_DIR,
) -> list[dict[str, Any]]:
    """The univariate baseline's ``stage_span`` block, checked against its committed settings, at ``width``."""

    ordered = _check_designs(designs, CORE_DESIGNS, "core")
    rebuilt = ubc.stage_span_settings(
        replicates=replicates, control_replicates=control_replicates, permutations=permutations, designs=ordered,
        base_seed=ubc.STAGE_SPAN_BASE_SEED, recorded_spaces=ubc.DEFAULT_RECORDED_SPACES,
    )
    expected = _with_grade(_restrict(committed, ordered), replicates=replicates,
                           control_replicates=control_replicates, permutations=permutations)
    _require_parent_shape(rebuilt, expected, Path(source) / "settings.json")
    return [widen(block, width) for block in _split_widest(rebuilt, width)]


def _band_parameters(committed: Mapping[str, Any]) -> tuple[int, float, list[list[Any]]]:
    units = committed["unit_settings"]
    if BAND_DESIGN not in units["units"]["designs"]:
        raise SystemExit(f"The band's committed settings have no design {BAND_DESIGN!r}.")
    generator = units["units"]["designs"][BAND_DESIGN]["generator"]
    delta = float(committed["calibration"]["delta"])
    if any(float(generator[key]) != delta for key in ubc.STAGE_EFFECT_KEYS):
        raise SystemExit(f"The band's committed {BAND_DESIGN} generator is not at its calibrated δ = {delta}.")
    return int(generator["n_samples"]), delta, [list(cell) for cell in units["units"]["cells"]]


def band_blocks(
    width: int,
    committed: Mapping[str, Any],
    *,
    replicates: int,
    control_replicates: int,
    permutations: int,
    source: Path = BAND_DIR,
) -> list[dict[str, Any]]:
    """The band's ``band_n320`` block, checked against its committed unit settings, at ``width``."""

    n_samples, delta, cells = _band_parameters(committed)
    rebuilt = ses.unit_settings({BAND_DESIGN: (n_samples, delta)}, cells, replicates=replicates,
                                control_replicates=control_replicates, permutations=permutations)
    expected = _with_grade(_restrict(committed["unit_settings"], [BAND_DESIGN]), replicates=replicates,
                           control_replicates=control_replicates, permutations=permutations)
    _require_parent_shape(rebuilt, expected, Path(source) / "settings.json")
    return [widen(block, width) for block in _split_widest(rebuilt, width)]


def small_blocks(
    width: int,
    committed: Mapping[str, Any],
    *,
    replicates: int,
    control_replicates: int,
    permutations: int,
) -> list[dict[str, Any]]:
    """``band_n80``: the band's generator at n = 80, the anchor and the translation, at ``width``."""

    _, delta, cells = _band_parameters(committed)
    controls = [cell for cell in cells if cell[0] in CONTROL_CELLS]
    block = ses.unit_settings({SMALL_DESIGN: (SMALL_N, delta)}, controls, replicates=replicates,
                              control_replicates=control_replicates, permutations=permutations)
    return [widen(block, width)]


def profile_settings(
    profile: str,
    width: int,
    *,
    replicates: int = DEFAULT_REPLICATES["other"],
    control_replicates: int = DEFAULT_REPLICATES["control"],
    permutations: int = DEFAULT_PERMUTATIONS,
    designs: Sequence[str] | None = None,
    univariate_dir: Path = UNIVARIATE_DIR,
    band_dir: Path = BAND_DIR,
) -> dict[str, Any]:
    """One profile at one width: the parents bound, one parent-shaped block per cell list."""

    if profile not in PROFILES:
        raise SystemExit(f"Unknown profile {profile!r}; expected one of {list(PROFILES)}.")
    copies = copies_for(width)
    binding, univariate, band = _parents(univariate_dir, band_dir)
    grade_args = {"replicates": replicates, "control_replicates": control_replicates, "permutations": permutations}
    if profile == "core":
        blocks = core_blocks(width, univariate, designs=designs, source=univariate_dir, **grade_args)
    elif profile == "band":
        _check_designs(designs, (BAND_DESIGN,), "band")
        blocks = band_blocks(width, band, source=band_dir, **grade_args)
    else:
        _check_designs(designs, (SMALL_DESIGN,), "small")
        blocks = small_blocks(width, band, **grade_args)
    return {
        "driver": DRIVER,
        "driver_version": DRIVER_VERSION,
        "rule_version": RULE_VERSION,
        "profile": profile,
        "width": int(width),
        "null_feature_copies": copies,
        "features": {"reference": REFERENCE_FEATURES, "total": REFERENCE_FEATURES * int(width)},
        **binding,
        "unit": "univariate_baseline_check.evaluate_unit on each block (the parents' stage_span-shaped settings "
                "with null_feature_copies set to width - 1 in every design's generator), pca_matched the one "
                "recorded space",
        "blocks": blocks,
        "designs": [design for block in blocks for design in block["designs"]],
    }


def block_of(settings: Mapping[str, Any], design: str) -> Mapping[str, Any]:
    for block in settings["blocks"]:
        if design in block["designs"]:
            return block
    raise KeyError(f"No block holds design {design!r}.")


def block_hashes(settings: Mapping[str, Any]) -> dict[str, str]:
    """Each design's block hash: the ``settings_hash`` its records carry."""

    return {design: lsc.settings_hash(block) for block in settings["blocks"] for design in block["designs"]}


# ── Units and the run ────────────────────────────────────────────────────────


def profile_units(settings: Mapping[str, Any]) -> list[lsc.Unit]:
    """Block by block, each in the parent's order (design-major, then cell, then replicate)."""

    return [unit for block in settings["blocks"] for unit in ubc.profile_units(block)]


def evaluate_unit(unit: lsc.Unit, block: Mapping[str, Any]) -> dict[str, Any]:
    """The univariate baseline's unit, unchanged, on its parent-shaped block."""

    return ubc.evaluate_unit(unit, block)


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

    profile, width = settings["profile"], int(settings["width"])
    check_parent_files(settings)
    directory = unit_dir(out_dir, profile, width)
    ensure_settings(directory, settings)
    path = lsc.shard_path(directory, index, count)
    path.parent.mkdir(parents=True, exist_ok=True)
    done = ssc.read_records([path], ubc.record_key) if path.exists() else {}
    # Rewritten with complete lines only, so an interrupted unit is re-run, not duplicated.
    with path.open("w", encoding="utf-8") as handle:
        for key in sorted(done):
            handle.write(lsc._line(done[key]))
    units = profile_units(settings)
    pending = [unit for position, unit in enumerate(units)
               if position % count == index and ubc.unit_key(unit) not in done]
    if limit is not None:
        pending = pending[:limit]

    def append(position: int, record: Mapping[str, Any]) -> None:
        with path.open("a", encoding="utf-8") as handle:
            handle.write(lsc._line(record))
            handle.flush()
        print(f"[{profile} w{width} {index}/{count}] {position}/{len(pending)} {ubc.record_key(record)} "
              f"{record['status']}", file=sys.stderr, flush=True)

    if workers <= 1:
        for position, unit in enumerate(pending, start=1):
            append(position, evaluate_unit(unit, block_of(settings, unit.design)))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(evaluate_unit, unit, block_of(settings, unit.design)) for unit in pending]
            for position, future in enumerate(as_completed(futures), start=1):
                append(position, future.result())
    return len(pending)


# ── Merge ────────────────────────────────────────────────────────────────────


def _block_records(records: Sequence[Mapping[str, Any]], block: Mapping[str, Any]) -> list[Mapping[str, Any]]:
    designs = set(block["designs"])
    return [record for record in records if str(record["design"]) in designs]


def merged_tables(records: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]) -> dict[str, list[dict]]:
    """The parent's rate, paired and cell tables per block, concatenated in block order, and the rank strata.

    ``ranks`` is the stage-effect scaling run's rank table (``stage_effect_scaling_check.rank_rows``, imported
    unchanged): per design, cell and selected rank, each strata arm's available and rejected counts. It is
    descriptive and enters no decision.
    """

    tables: dict[str, list[dict]] = {"rates": [], "paired": [], "cells": [], "ranks": []}
    for block in settings["blocks"]:
        members = _block_records(records, block)
        tables["rates"].extend(ubc.rate_rows(members, block))
        tables["paired"].extend(ubc.paired_rows(members, block))
        tables["cells"].extend(ubc.cell_rows(members, block))
        tables["ranks"].extend(ses.rank_rows(members, block))
    return tables


def collect_records(
    raw: Sequence[Mapping[str, Any]], settings: Mapping[str, Any]
) -> tuple[list[Mapping[str, Any]], int]:
    """The expected units' records in unit order, and the duplicate count; a record under other settings refused."""

    hashes = block_hashes(settings)
    stale = sorted({ubc.record_key(r) for r in raw if r.get("settings_hash") != hashes.get(str(r["design"]))})
    if stale:
        raise SystemExit(f"{len(stale)} record(s) were written under other settings, e.g. {stale[:3]}; refusing.")
    seen: dict[str, int] = {}
    for record in raw:
        seen[ubc.record_key(record)] = seen.get(ubc.record_key(record), 0) + 1
    by_key = {ubc.record_key(r): r for r in raw}
    expected = [ubc.unit_key(unit) for unit in profile_units(settings)]
    return [by_key[key] for key in expected if key in by_key], sum(count - 1 for count in seen.values())


def _committed_dir(settings: Mapping[str, Any], profile: str) -> Path:
    parent = "univariate" if profile == "core" else "band"
    return ssc._resolve(settings["parents"][parent]["dir"])


def table_reproduction(
    mine: Sequence[Mapping[str, Any]],
    committed: Sequence[Mapping[str, Any]],
    designs: Sequence[str],
    *,
    keys: Sequence[str],
    values: Sequence[str],
) -> dict[str, Any]:
    """Every (design, …) row of ``designs`` in both tables, exact on ``values``; every differing row with both."""

    chosen = set(designs)
    index_mine = {tuple(str(r[k]) for k in keys): r for r in mine if str(r["design"]) in chosen}
    index_theirs = {tuple(str(r[k]) for k in keys): r for r in committed if str(r["design"]) in chosen}
    differing, unresolved = [], []
    compared = 0
    for key in [*index_mine, *(key for key in index_theirs if key not in index_mine)]:
        if key not in index_mine or key not in index_theirs:
            unresolved.append({**dict(zip(keys, key)),
                               "missing_from": "this run" if key not in index_mine else "the committed table"})
            continue
        compared += 1
        wanted = {name: int(index_theirs[key][name]) for name in values}
        got = {name: int(index_mine[key][name]) for name in values}
        if got != wanted:
            differing.append({**dict(zip(keys, key)), "committed": wanted, "reproduced": got})
    return {"passed": compared > 0 and not differing and not unresolved, "rows_compared": compared,
            "differing": differing, "unresolved_rows": unresolved}


def width_one_reproduction(
    tables: Mapping[str, Sequence[Mapping[str, Any]]],
    committed: Mapping[str, Sequence[Mapping[str, Any]]],
    settings: Mapping[str, Any],
) -> dict[str, Any]:
    """The gate (design D9): the rate table against the parent's, exact; the paired table beside it."""

    profile = settings["profile"]
    designs = list(settings["designs"])
    parent = "univariate" if profile == "core" else "band"
    rates = table_reproduction(tables["rates"], committed["rates"], designs, keys=("design", "cell", "arm"),
                               values=("count", "rejections"))
    paired = table_reproduction(tables["paired"], committed["paired"], designs, keys=("design", "cell", "arm"),
                                values=("n_paired", "b", "c"))
    return {
        "profile": profile,
        "designs": designs,
        "source": settings["parents"][parent]["source"],
        "files": {path: digest for path, digest in settings["parent_files"].items()
                  if Path(path).parent == Path(settings["parents"][parent]["dir"])},
        **rates,
        "paired": paired,
    }


def _reproduction_path(out_dir: Path, profile: str) -> Path:
    return unit_dir(out_dir, profile, 1) / "reproduction.json"


def require_reproduced(out_dir: Path, profile: str) -> None:
    """Refuse to merge a wide width of ``core`` or ``band`` before its width-1 reproduction passes (design D13)."""

    path = _reproduction_path(out_dir, profile)
    if not path.exists():
        raise SystemExit(f"{path} does not exist; merge --profile {profile} --width 1 first. Widths 4 and 16 are "
                         "merged only once the width-1 reproduction passes (--allow-unreproduced for a smoke).")
    if not json.loads(path.read_text(encoding="utf-8")).get("passed"):
        raise SystemExit(f"{path} records a failed reproduction; widths 4 and 16 are not merged until it passes "
                         "(--allow-unreproduced for a smoke).")


def merge(out_dir: Path, profile: str, width: int, *, allow_unreproduced: bool = False) -> dict[str, Any]:
    """Merge one profile-width's shards and write its tables, accounting and (width 1) reproduction check."""

    directory = unit_dir(out_dir, profile, width)
    settings = lsc.load_settings(directory)
    check_parent_files(settings)
    wide_reproduced = int(width) != 1 and profile in REPRODUCED_PROFILES
    if wide_reproduced and not allow_unreproduced:
        require_reproduced(out_dir, profile)
    raw: list[dict[str, Any]] = []
    for path in sorted((directory / "records").glob("shard_*.jsonl")):
        raw.extend(ssc.read_records([path], ubc.record_key).values())
    records, duplicates = collect_records(raw, settings)
    expected = len(profile_units(settings))
    with (directory / "merged.jsonl").open("w", encoding="utf-8") as handle:
        handle.write("".join(lsc._line(record) for record in records))
    tables = merged_tables(records, settings)
    summary = {
        **ubc.accounting(records, settings, expected=expected, duplicates=duplicates),
        "width": int(width),
        "block_hashes": block_hashes(settings),
    }
    if wide_reproduced and allow_unreproduced:
        summary["merged_without_reproduction"] = True
    lsc._write_csv(directory / "rate_table.csv", tables["rates"], ubc.RATE_COLUMNS)
    lsc._write_csv(directory / "paired_table.csv", tables["paired"], ubc.PAIRED_COLUMNS)
    lsc._write_csv(directory / "cell_table.csv", tables["cells"], ubc.CELL_COLUMNS)
    lsc._write_csv(directory / "rank_table.csv", tables["ranks"], ses.RANK_COLUMNS)
    lsc._write_json(directory / "accounting.json", summary)
    result = None
    if int(width) == 1 and profile in REPRODUCED_PROFILES:
        parent = _committed_dir(settings, profile)
        committed = {"rates": lsc._read_csv(parent / "rate_table.csv"),
                     "paired": lsc._read_csv(parent / "paired_table.csv")}
        result = width_one_reproduction(tables, committed, settings)
        lsc._write_json(directory / "reproduction.json", result)
    return {
        "profile": profile,
        "width": int(width),
        **{key: summary[key] for key in ("complete_units", "missing_units", "failed_units", "recorded_core_hours")},
        "reproduction_passed": None if result is None else result["passed"],
        "reproduction_differing": None if result is None else len(result["differing"]),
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


def _rates(block: Mapping[str, Any]) -> dict[tuple, Mapping[str, Any]]:
    return ubc._index(block["rates"], "design", "cell", "arm")


def _designs(block: Mapping[str, Any]) -> list[str]:
    return list(block["settings"]["designs"])


def judge_controls(
    members: Sequence[tuple[Mapping[str, Any], str]], arms: Sequence[str], *, family: str
) -> dict[str, Any]:
    """``judge_rates`` over the anchor and translation of every (block, design) for every arm in ``arms``."""

    observations = []
    for block, design in members:
        rates = _rates(block)
        for cell in CONTROL_CELLS:
            for arm in arms:
                observations.append(size_observation(rates.get((design, cell, arm)), family=family, design=design,
                                                     cell=cell, arm=arm))
    return grade.judge_rates(observations)


def family_members(
    blocks: Mapping[tuple[str, int], Mapping[str, Any]], width: int, *, include_small: bool
) -> list[tuple[Mapping[str, Any], str]]:
    """The (block, design) members of a width's families: ``core`` and ``band``, and ``band_n80`` when admitted."""

    profiles = ("core", "band", "small") if include_small else ("core", "band")
    return [(blocks[(profile, width)], design) for profile in profiles for design in _designs(blocks[(profile, width)])]


def size_reading(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> dict[str, Any]:
    """``band_n80``'s reference family, then the families ``width_4`` and ``width_16`` (design D10)."""

    small = blocks[("small", 1)]
    reference = judge_controls([(small, design) for design in _designs(small)], STATISTICS, family=REFERENCE_FAMILY)
    include_small = bool(reference["holds"])
    families = {
        name: judge_controls(family_members(blocks, width, include_small=include_small), STATISTICS, family=name)
        for width, name in WIDTH_FAMILIES.items()
    }
    failing = [name for width, name in WIDTH_FAMILIES.items() if not families[name]["holds"]]
    return {
        "reference": {"family": REFERENCE_FAMILY, "design": SMALL_DESIGN, "holds": include_small,
                      "judged": reference},
        "band_n80_in_families": include_small,
        "families": families,
        "holds": not failing,
        "failing_families": failing,
        "narrowest_failing_width": min((w for w, name in WIDTH_FAMILIES.items() if name in failing), default=None),
    }


def arm_admissibility(
    blocks: Mapping[tuple[str, int], Mapping[str, Any]], width: int, *, include_small: bool, arms: Sequence[str]
) -> dict[str, Any]:
    """Each arm's controls at ``width`` in one family over the width families' designs."""

    members = family_members(blocks, width, include_small=include_small)
    out = {}
    for arm in arms:
        judged = judge_controls(members, (arm,), family=f"width_{width}_{arm}")
        out[arm] = {"holds": bool(judged["holds"]), "judged": judged}
    return out


def _signal_block(block: Mapping[str, Any]) -> dict[str, Any]:
    """A profile-width's view for the parent's labels: its one settings block with signal cells, and its pairs."""

    holding = [b for b in block["settings"]["blocks"] if ubc.signal_cells(b)]
    if len(holding) > 1:
        raise ValueError("A profile-width holds more than one block with signal cells.")
    settings = holding[0] if holding else {**block["settings"]["blocks"][0], "designs": []}
    return {"settings": settings, "paired": block["paired"]}


def signal_cells_at(blocks: Mapping[tuple[str, int], Mapping[str, Any]], width: int) -> list[tuple[str, str, str]]:
    """(profile, design, cell) of every signal cell run at ``width``: ``core``'s then ``band``'s."""

    out = []
    for profile in REPRODUCED_PROFILES:
        view = _signal_block(blocks[(profile, width)])
        out.extend((profile, design, cell) for design, cell in ubc.signal_cells(view["settings"]))
    return out


def map_verdict(labels: Sequence[Mapping[str, Any]], admissible: Sequence[str]) -> str:
    """The parent's verdict from a width's labels: who leads where, given the admissible per-feature arms."""

    if not admissible:
        return "no_admissible_baseline"
    production = any(entry["label"] == "production_leads" for entry in labels)
    baseline = any(entry["label"] == "baseline_leads" for entry in labels)
    if production and baseline:
        return "complementary"
    if production:
        return "production_leads"
    if baseline:
        return "baseline_leads"
    return "unresolved"


def map_reading(blocks: Mapping[tuple[str, int], Mapping[str, Any]], width: int, admissible: Sequence[str]) -> dict:
    """Every signal cell at ``width`` labelled by ``univariate_baseline_check.label_cells`` against ``admissible``."""

    views = {"stage_span": _signal_block(blocks[("core", width)]), "surgery": _signal_block(blocks[("band", width)])}
    profile_of = {"stage_span": "core", "surgery": "band"}
    m = sum(len(ubc.signal_cells(view["settings"])) for view in views.values())
    # The parent's rule reads its two profiles under their names; core and band stand in for them.
    labels = ubc.label_cells(views, list(admissible), m=m) if m else []
    tally: dict[tuple[str, str, str], dict[str, int]] = {}
    for entry in labels:
        entry["profile"] = profile_of[entry["profile"]]
        entry["family"] = ses.family_of(entry["trajectory_mode"], entry["span_alignment"])
        counts = tally.setdefault((entry["profile"], entry["family"], entry["design"]),
                                  {label: 0 for label in ubc.LABELS})
        counts[entry["label"]] += 1
    return {
        "width": int(width),
        "m_cells": m,
        "m_cells_expected": SIGNAL_CELLS_EXPECTED[int(width)],
        "admissible_arms": list(admissible),
        "levels": {
            "production_leads": ubc.LABEL_ALPHA / m if m else None,
            "baseline_leads": ubc.LABEL_ALPHA / (m * len(admissible)) if m and admissible else None,
        },
        "verdict": map_verdict(labels, admissible),
        "table": [{"profile": profile, "family": family, "design": design, **counts}
                  for (profile, family, design), counts in tally.items()],
        "labels": labels,
    }


def _arm_for(arm: str, mode: str) -> str:
    """The rate-table arm a cost arm reads: the cell's target statistic for ``target``."""

    return ubc.TARGETS[mode] if arm == "target" else arm


def unit_rejections(records: Iterable[Mapping[str, Any]]) -> dict[tuple[str, str, int], dict[str, Any]]:
    """Per (design, cell, replicate): the unit's status and each arm's rejection (``None`` when unavailable)."""

    out: dict[tuple[str, str, int], dict[str, Any]] = {}
    for record in records:
        arms = record.get("arms") or {}
        out[(str(record["design"]), str(record["cell"]), int(record["replicate"]))] = {
            "status": record.get("status"),
            "arms": {arm: (arms.get(arm) or {}).get("rejects") for arm in ("production", *STATISTICS,
                                                                            *PER_FEATURE_ARMS)},
        }
    return out


def width_pair_label(
    narrow: Mapping[tuple[str, str, int], Mapping[str, Any]],
    wide: Mapping[tuple[str, str, int], Mapping[str, Any]],
    design: str,
    cell: str,
    arm: str,
    *,
    level: float,
) -> dict[str, Any]:
    """One arm of one pair-cell: the units of (design, cell) read at width 1 and at the wider width.

    ``c`` counts units that reject only at the wider width (its gain), ``b`` those that reject only at width 1
    (its cost); a unit failed at either width leaves the pair and is counted.
    """

    replicates = sorted({key[2] for key in (*narrow, *wide) if key[:2] == (design, cell)})
    pairs, failed = [], 0
    for replicate in replicates:
        one, many = narrow.get((design, cell, replicate)), wide.get((design, cell, replicate))
        if one is None or many is None or one["status"] != "completed" or many["status"] != "completed":
            failed += 1
            continue
        first, second = one["arms"].get(arm), many["arms"].get(arm)
        if first is None or second is None:
            continue
        pairs.append((bool(first), bool(second)))
    n = len(pairs)
    b = sum(1 for first, second in pairs if first and not second)
    c = sum(1 for first, second in pairs if second and not first)
    p = plsc.paired_p_values(b, c)
    difference = (c - b) / n if n else None
    costs = n > 0 and p["p_loss"] <= level and -(difference or 0.0) >= MARGIN - _MARGIN_TOLERANCE
    gains = n > 0 and p["p_gain"] <= level and (difference or 0.0) >= MARGIN - _MARGIN_TOLERANCE
    return {
        "n_paired": n,
        "failed_pairs": failed,
        "rate_width_1": sum(first for first, _ in pairs) / n if n else None,
        "rate_width": sum(second for _, second in pairs) / n if n else None,
        "difference": difference,
        "b": b,
        "c": c,
        "p_gain": p["p_gain"],
        "p_loss": p["p_loss"],
        "label": "width_costs" if costs else ("width_gains" if gains else "unresolved"),
    }


def width_costs(
    blocks: Mapping[tuple[str, int], Mapping[str, Any]],
    units: Mapping[tuple[str, int], Mapping[tuple[str, str, int], Mapping[str, Any]]],
) -> tuple[list[dict[str, Any]], float | None]:
    """Every signal cell's cost or gain at widths 4 and 16 against its own units at width 1 (design D12)."""

    plan = [(width, profile, design, cell)
            for width in WIDE_WIDTHS for profile, design, cell in signal_cells_at(blocks, width)]
    m = len(plan)
    level = LABEL_ALPHA / m if m else None
    entries = []
    for width, profile, design, cell in plan:
        meta = ubc._cell_meta({"settings": _signal_block(blocks[(profile, width)])["settings"]}, design, cell)
        arms = {}
        for arm in COST_ARMS:
            assert level is not None
            arms[arm] = {"statistic": _arm_for(arm, meta["trajectory_mode"]),
                         **width_pair_label(units[(profile, 1)], units[(profile, width)], design, cell,
                                            _arm_for(arm, meta["trajectory_mode"]), level=level)}
        entries.append({"width": width, "profile": profile, "design": design, "cell": cell, **meta,
                        "family": ses.family_of(meta["trajectory_mode"], meta["span_alignment"]), "arms": arms})
    return entries, level


def width_pair_rows(entries: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    return [
        {**{key: entry[key] for key in ("width", "profile", "design", "cell", "trajectory_mode", "effect_size",
                                         "span_alignment", "span_support")},
         "arm": arm, **reading}
        for entry in entries for arm, reading in entry["arms"].items()
    ]


def fit_by_design(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> list[dict[str, Any]]:
    """By design and width: the anchor's rank quantiles, median AUROC and captures, and features per sample."""

    rows = []
    for profile in PROFILES:
        for width in WIDTHS:
            block = blocks[(profile, width)]
            cells = ubc._index(block["cells"], "design", "cell")
            for design in _designs(block):
                generator = block_of(block["settings"], design)["units"]["designs"][design]["generator"]
                n_samples = int(generator["n_samples"])
                anchor = cells.get((design, "anchor")) or {}
                rows.append({
                    "profile": profile, "design": design, "width": width, "n_samples": n_samples,
                    "delta": float(generator["delta_methyl"]), "features": REFERENCE_FEATURES * width,
                    "features_per_sample": REFERENCE_FEATURES * width / n_samples,
                    **{key: ubc._finite(anchor.get(key)) for key in (
                        "rank_q10", "rank_median", "rank_q90", "auroc_median", "capture_pooled_stage_median",
                        "capture_group_difference_median", "completed")},
                })
    return rows


def grades(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> list[dict[str, Any]]:
    """The parent's characterization grade per design and width, one ``judge_rates`` family each."""

    out = []
    for width in WIDTHS:
        for profile in REPRODUCED_PROFILES:
            block = blocks[(profile, width)]
            for settings in block["settings"]["blocks"]:
                for design in settings["designs"]:
                    graded = ubc.characterization_grade({"settings": ses.restricted(settings, [design]),
                                                         "rates": block["rates"]})
                    out.append({"profile": profile, "design": design, "width": width, **graded})
    return out


def recorded_arm_labels(
    blocks: Mapping[tuple[str, int], Mapping[str, Any]], *, include_small: bool
) -> dict[str, Any]:
    """Each recorded arm's size label in every family (``band_n80``'s reference and each width), deciding nothing."""

    small = blocks[("small", 1)]
    out: dict[str, Any] = {REFERENCE_FAMILY: arm_admissibility_members(
        [(small, design) for design in _designs(small)], RECORDED_ARMS, family=REFERENCE_FAMILY)}
    for width in WIDTHS:
        out[f"width_{width}"] = arm_admissibility_members(
            family_members(blocks, width, include_small=include_small), RECORDED_ARMS, family=f"width_{width}")
    return out


def arm_admissibility_members(
    members: Sequence[tuple[Mapping[str, Any], str]], arms: Sequence[str], *, family: str
) -> dict[str, Any]:
    out = {}
    for arm in arms:
        judged = judge_controls(members, (arm,), family=f"{family}_{arm}")
        out[arm] = {"holds": bool(judged["holds"]), "observed_exceedances": judged["observed_exceedances"],
                    "n_above_ceiling": judged["n_above_ceiling"], "n_unavailable": judged["n_unavailable"]}
    return out


def cell_rates(blocks: Mapping[tuple[str, int], Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Every arm's rate per profile, width, design and cell."""

    rows = []
    for profile in PROFILES:
        for width in WIDTHS:
            block = blocks[(profile, width)]
            rates = _rates(block)
            for settings in block["settings"]["blocks"]:
                for design in settings["designs"]:
                    for cell in ubc._cell_names(settings):
                        rows.append({
                            "profile": profile, "width": width, "design": design, "cell": cell,
                            **ubc._cell_meta({"settings": settings}, design, cell),
                            "rates": {arm: ubc._rate_of(rates.get((design, cell, arm))) for arm in ubc.ARMS},
                        })
    return rows


def decision(
    blocks: Mapping[tuple[str, int], Mapping[str, Any]],
    units: Mapping[tuple[str, int], Mapping[tuple[str, str, int], Mapping[str, Any]]],
) -> dict[str, Any]:
    """Apply rule version 1.

    ``blocks`` maps every (profile, width) to its ``settings``, ``accounting``, ``rates``, ``paired`` and
    ``cells`` (rows), and ``core`` and ``band`` at width 1 also to their ``reproduction``; ``units`` maps every
    (profile, width) to :func:`unit_rejections` of its merged records. Every criterion is recorded whatever the
    verdict.
    """

    reproduction = {profile: blocks[(profile, 1)].get("reproduction") or {} for profile in REPRODUCED_PROFILES}
    size = size_reading(blocks)
    include_small = size["band_n80_in_families"]
    admissibility = {width: arm_admissibility(blocks, width, include_small=include_small, arms=PER_FEATURE_ARMS)
                     for width in WIDTHS}
    admissible = {width: [arm for arm in PER_FEATURE_ARMS if admissibility[width][arm]["holds"]] for width in WIDTHS}
    maps = {width: map_reading(blocks, width, admissible[width]) for width in WIDTHS}
    costs, cost_level = width_costs(blocks, units)

    failing: dict[str, Any] = {}
    if not all(entry.get("passed") for entry in reproduction.values()):
        verdict = "reproduction_failed"
        failing["reproduction"] = {
            profile: {key: entry.get(key) for key in ("differing", "unresolved_rows") if entry.get(key)}
            or {"passed": entry.get("passed")}
            for profile, entry in reproduction.items() if not entry.get("passed")
        }
    elif not size["holds"]:
        verdict = "size_excess"
        failing["size"] = {
            "narrowest_failing_width": size["narrowest_failing_width"],
            "families": {name: ssc._failing_observations(size["families"][name])
                         for name in size["failing_families"]},
        }
    elif not admissible[WIDEST]:
        verdict = "no_admissible_baseline"
        failing["admissibility"] = {arm: ssc._failing_observations(admissibility[WIDEST][arm]["judged"])
                                    for arm in PER_FEATURE_ARMS}
    else:
        verdict = maps[WIDEST]["verdict"]

    blocks_settings = {f"{profile}/width_{width}": lsc.settings_hash(block["settings"])
                       for (profile, width), block in sorted(blocks.items())}
    return {
        "rule_version": RULE_VERSION,
        "alpha": ubc.ALPHA,
        "omnibus_level": ubc.ALPHA / ubc.OMNIBUS_DIVISOR,
        "margin": MARGIN,
        "min_available": MIN_AVAILABLE,
        "settings_hashes": blocks_settings,
        "parents": blocks[("core", 1)]["settings"]["parents"],
        "complete": all(block["accounting"]["missing_units"] == 0 for block in blocks.values()),
        "failed_units": {f"{profile}/width_{width}": block["accounting"]["failed_units"]
                         for (profile, width), block in sorted(blocks.items())},
        "reproduction": {profile: {key: entry.get(key) for key in ("passed", "rows_compared")}
                         | {"paired_passed": (entry.get("paired") or {}).get("passed")}
                         for profile, entry in reproduction.items()},
        "verdict": verdict,
        "consequence": CONSEQUENCES[verdict],
        "consequences": dict(CONSEQUENCES),
        "failing": failing,
        "criteria": {
            "size": size,
            "admissibility": {f"width_{width}": {arm: reading["holds"] for arm, reading in by_arm.items()}
                              for width, by_arm in admissibility.items()},
            "admissibility_families": {f"width_{width}": by_arm for width, by_arm in admissibility.items()},
            "maps": {f"width_{width}": reading for width, reading in maps.items()},
            "width_verdicts": {f"width_{width}": reading["verdict"] for width, reading in maps.items()},
        },
        "width_costs": {
            "level": cost_level,
            "m_pair_cells": len(costs),
            "m_pair_cells_expected": PAIR_CELLS_EXPECTED,
            "arms": list(COST_ARMS),
            "tally": _cost_tally(costs),
            "pair_cells": costs,
        },
        "fit": fit_by_design(blocks),
        "grades": grades(blocks),
        "recorded_arms": recorded_arm_labels(blocks, include_small=include_small),
        "small": [row for row in cell_rates(blocks) if row["profile"] == "small"],
        "cell_rates": cell_rates(blocks),
    }


def _cost_tally(entries: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    tally: dict[tuple[int, str, str, str], dict[str, int]] = {}
    for entry in entries:
        for arm, reading in entry["arms"].items():
            counts = tally.setdefault((entry["width"], entry["family"], entry["design"], arm),
                                      {label: 0 for label in PAIR_LABELS})
            counts[reading["label"]] += 1
    return [{"width": width, "family": family, "design": design, "arm": arm, **counts}
            for (width, family, design, arm), counts in tally.items()]


def _profile_tables(out_dir: Path, profile: str, width: int) -> tuple[dict[str, Any], dict]:
    directory = unit_dir(out_dir, profile, width)
    settings = lsc.load_settings(directory)
    check_parent_files(settings)
    path = directory / "accounting.json"
    if not path.exists():
        raise SystemExit(f"{path} does not exist; run `merge --profile {profile} --width {width}` first.")
    summary = json.loads(path.read_text(encoding="utf-8"))
    if summary.get("settings_hash") != lsc.settings_hash(settings):
        raise SystemExit(f"{path} was merged under other settings; run `merge` again.")
    block: dict[str, Any] = {
        "settings": settings,
        "accounting": summary,
        "rates": ubc._read_csv(directory / "rate_table.csv"),
        "paired": ubc._read_csv(directory / "paired_table.csv"),
        "cells": ubc._read_csv(directory / "cell_table.csv"),
    }
    if int(width) == 1 and profile in REPRODUCED_PROFILES:
        block["reproduction"] = json.loads((directory / "reproduction.json").read_text(encoding="utf-8"))
    merged = directory / "merged.jsonl"
    if not merged.exists():
        raise SystemExit(f"{merged} does not exist; the width pairs need every merged unit.")
    units = unit_rejections(ssc.read_records([merged], ubc.record_key).values())
    return block, units


def decide(out_dir: Path) -> dict[str, Any]:
    """Read the nine merged profile-widths; write the decision and the width pairs."""

    blocks: dict[tuple[str, int], dict[str, Any]] = {}
    units: dict[tuple[str, int], dict] = {}
    for profile in PROFILES:
        for width in WIDTHS:
            blocks[(profile, width)], units[(profile, width)] = _profile_tables(out_dir, profile, width)
    bound = {json.dumps(block["settings"]["parent_files"], sort_keys=True) for block in blocks.values()}
    if len(bound) != 1:
        raise SystemExit("The profile-widths were written against different parent files; refusing.")
    result = decision(blocks, units)
    lsc._write_json(Path(out_dir) / DECISION_NAME, result)
    lsc._write_csv(Path(out_dir) / WIDTH_PAIRS_NAME, width_pair_rows(result["width_costs"]["pair_cells"]),
                   WIDTH_PAIR_COLUMNS)
    return result


# ── CLI ──────────────────────────────────────────────────────────────────────


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="Evaluate (a shard of) one profile's units at one width")
    run.add_argument("--profile", choices=PROFILES, required=True)
    run.add_argument("--width", type=int, choices=WIDTHS, required=True)
    run.add_argument("--out-dir", type=Path, required=True)
    run.add_argument("--shard", type=str, default="0/1", help="i/N, round-robin over the units")
    run.add_argument("--limit", type=int, default=None, help="Evaluate at most this many pending units")
    run.add_argument("--workers", type=int, default=1)
    run.add_argument("--perms", type=int, default=DEFAULT_PERMUTATIONS)
    run.add_argument("--reps", type=int, default=DEFAULT_REPLICATES["other"],
                     help=f"Replicates of every non-control cell (default {DEFAULT_REPLICATES['other']})")
    run.add_argument("--control-reps", type=int, default=DEFAULT_REPLICATES["control"],
                     help=f"Replicates of the anchor and translation (default {DEFAULT_REPLICATES['control']})")
    run.add_argument("--designs", type=str, default=None, help="Comma-separated designs; default: all")
    merge_parser = sub.add_parser("merge", help="Merge one profile-width's shards")
    merge_parser.add_argument("--profile", choices=PROFILES, required=True)
    merge_parser.add_argument("--width", type=int, choices=WIDTHS, required=True)
    merge_parser.add_argument("--out-dir", type=Path, required=True)
    merge_parser.add_argument("--allow-unreproduced", action="store_true",
                              help="Merge width 4 or 16 before the width-1 reproduction passes (a smoke only)")
    decide_parser = sub.add_parser("decide", help=f"Write {DECISION_NAME} from the nine profile-widths")
    decide_parser.add_argument("--out-dir", type=Path, required=True)
    return parser


def settings_from_args(args: argparse.Namespace) -> dict[str, Any]:
    chosen = None if args.designs is None else [name for name in args.designs.split(",") if name]
    return profile_settings(args.profile, args.width, replicates=args.reps, control_replicates=args.control_reps,
                            permutations=args.perms, designs=chosen)


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "run":
        index, count = lsc.parse_shard(args.shard)
        evaluated = run_shard(args.out_dir, settings_from_args(args), index, count, limit=args.limit,
                              workers=args.workers)
        print(f"evaluated {evaluated} {args.profile} width-{args.width} unit(s)", file=sys.stderr)
        return 0
    if args.command == "merge":
        print(json.dumps(merge(args.out_dir, args.profile, args.width, allow_unreproduced=args.allow_unreproduced),
                         indent=1))
        return 0
    result = decide(args.out_dir)
    print(json.dumps({
        "verdict": result["verdict"],
        "reproduction": result["reproduction"],
        "size_holds": result["criteria"]["size"]["holds"],
        "admissibility": result["criteria"]["admissibility"],
        "width_verdicts": result["criteria"]["width_verdicts"],
        "complete": result["complete"],
    }, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
