# Notes

## Exploratory probes (2026-12-02; not results)

Run on the office workstation from `main` at `eea6ed7` (MOTCO 0.28.0) before the proposal was written, with BLAS pinned to one thread and 12 workers on 24 threads. The scripts were scratch files outside the repository and are not committed.

- **Seeds.** Datasets were built by `feature_count_check.profile_settings` and `univariate_baseline_check.unit_inputs` on the run's design names with the base seed replaced by 990019, so `latent_space_comparison.generator_seed(990019, design, replicate)`. Replicates 0–5 carried the fits, 10 the exactness checks and 20 the evaluation timing. These seeds are spent: no unit of this change may reuse them (the driver derives its seeds from base seed 2043). 990019 stands beside the spent 990008, 990009, 990017 and 990018.
- **No test was read.** Every fit ran with `permutations = 0`. The one step that drew permutations (probe 3) kept seconds only.
- **Cell.** The anchor of each design, so every dataset is null in the group.

### 1. One fit per inner fold and keep fraction

**Question.** Can the sparse cross-validation avoid fitting every (rank, keep fraction) candidate from scratch without changing any output?

**Construction.** From the script, `motco.stats.pls._candidate_auroc` was replaced for the inner loop's array folds: one `SparsePLSDA` fit per inner fold and keep fraction at rank 19, each candidate rank scored by `roc_auc_score` on `_leading_components(model, rank).predict`. The outer scores and the refits went through the package unchanged. Each unit was fitted both ways with `integration_params["sparsity"] = {"scope": "block", "keep_fractions": [1.0, 0.5, 0.2, 0.1, 0.05]}` and the study configs' cross-validation (3 inner and 4 outer folds, 5 repeats, at most 20 components, rank floor 2).

**Checks.** The latent matrix (`np.array_equal`) and the metadata (rank, AUROC, selected keep fraction, support; compared as sorted JSON) of the two routes:

| design | features | selected rank, keep fraction | as packaged | one fit per keep fraction | identical |
|---|---|---|---|---|---|
| `n80` | 658 | 2, 1.0 | 31.2 s | 7.8 s | yes |
| `n80` | 2,632 | 2, 0.5 | 101.0 s | 16.6 s | yes |
| `n80` | 10,528 | 2, 0.2 | 376.9 s | 54.0 s | yes |
| `n200` | 2,632 | 2, 0.5 | 168.6 s | 25.6 s | yes |
| `n200_delta0.5` | 658 | 2, 1.0 | 61.6 s | 12.1 s | yes |
| `band_n320` | 658 | 19, 1.0 | 86.5 s | 15.5 s | yes |

The patched route made 300 inner fits per unit (60 inner folds × 5 fractions) where the package makes 5,400.

### 2. The three fits on null datasets at three widths

**Question.** What does each candidate's fit keep of the stage program as null features are added, and what does the sparse fit cost?

**Construction.** Production, `weighted` (`block_weighting = "equal_variance"`) and `sparse_block` (probe 1's patched route) on the same dataset; `evaluate_semisynthetic_trajectory` with `span_capture` and no permutation for the capture. Six replicates of `n80`, `n200` and `n200_delta0.5`, two of `n500` and `band_n320`, at widths 1, 4 and 16.

**The fit** (ranks as selected in each unit; median held-out AUROC; median share of the pooled stage program inside the span; for the sparse fit the selected keep fractions; fit seconds, median):

| design | width | arm | ranks | AUROC | capture | keep fraction | seconds |
|---|---|---|---|---|---|---|---|
| `n80` | 1 | production | 2 2 2 3 2 2 | 1.000 | 0.931 | | 1.8 |
| | | `weighted` | 2 ×6 | 1.000 | 0.933 | | 1.8 |
| | | `sparse_block` | 2 ×6 | 1.000 | 0.931 | 1.0 ×5, 0.5 | 10.1 |
| `n80` | 4 | production | 4 3 3 4 3 3 | 1.000 | 0.768 | | 2.7 |
| | | `weighted` | 2 ×6 | 1.000 | 0.750 | | 2.6 |
| | | `sparse_block` | 2 ×6 | 1.000 | 0.883 | 0.5 ×6 | 17.4 |
| `n80` | 16 | production | 6 7 6 6 9 6 | 0.985 | 0.424 | | 7.9 |
| | | `weighted` | 4 5 4 4 4 4 | 0.997 | 0.432 | | 7.4 |
| | | `sparse_block` | 2 ×6 | 1.000 | 0.877 | 0.2 ×3, 0.1 ×3 | 60.5 |
| `n200` | 1 | production | 2 ×6 | 1.000 | 0.971 | | 2.2 |
| | | `weighted` | 2 ×6 | 1.000 | 0.975 | | 2.2 |
| | | `sparse_block` | 2 ×6 | 1.000 | 0.971 | 1.0 ×6 | 12.5 |
| `n200` | 4 | production | 2 3 3 2 2 3 | 1.000 | 0.889 | | 4.5 |
| | | `weighted` | 2 ×6 | 1.000 | 0.886 | | 4.5 |
| | | `sparse_block` | 2 ×6 | 1.000 | 0.927 | 1.0 ×3, 0.5 ×3 | 27.3 |
| `n200` | 16 | production | 4 5 5 4 5 4 | 1.000 | 0.669 | | 37.8 |
| | | `weighted` | 3 3 4 3 4 3 | 1.000 | 0.665 | | 32.6 |
| | | `sparse_block` | 2 ×6 | 1.000 | 0.937 | 0.2 ×6 | 228.7 |
| `n200_delta0.5` | 1 | production | 3 ×6 | 1.000 | 0.905 | | 2.3 |
| | | `weighted` | 3 ×6 | 1.000 | 0.912 | | 2.2 |
| | | `sparse_block` | 3 2 3 2 2 2 | 1.000 | 0.903 | 1.0 ×4, 0.5, 0.2 | 12.9 |
| `n200_delta0.5` | 4 | production | 8 7 4 9 5 7 | 1.000 | 0.716 | | 4.8 |
| | | `weighted` | 7 5 4 10 7 5 | 1.000 | 0.730 | | 4.9 |
| | | `sparse_block` | 2 2 3 2 2 2 | 1.000 | 0.864 | 0.1 ×5, 0.2 | 27.7 |
| `n200_delta0.5` | 16 | production | 8 7 7 7 8 8 | 0.930 | 0.364 | | 36.5 |
| | | `weighted` | 6 7 6 6 7 6 | 0.951 | 0.377 | | 39.2 |
| | | `sparse_block` | 4 3 3 3 3 3 | 1.000 | 0.838 | 0.05 ×5, 0.1 | 248.6 |
| `n500` | 1 | production | 2 2 | 1.000 | 0.992 | | 4.4 |
| | | `sparse_block` | 2 2 | 1.000 | 0.992 | 1.0 ×2 | 20.0 |
| `n500` | 4 | production | 2 2 | 1.000 | 0.954 | | 14.5 |
| | | `sparse_block` | 2 2 | 1.000 | 0.954 | 1.0 ×2 | 73.5 |
| `n500` | 16 | production | 3 3 | 1.000 | 0.844 | | 183.0 |
| | | `weighted` | 2 2 | 1.000 | 0.839 | | 89.0 |
| | | `sparse_block` | 2 2 | 1.000 | 0.938 | 0.5 ×2 | 332.0 |
| `band_n320` | 1 | production | 4 15 | 0.650 | 0.257 | | 3.2 |
| | | `sparse_block` | 5 19 | 0.648 | 0.227 | 0.1, 0.5 | 16.2 |
| `band_n320` | 4 | production | 2 2 | 0.526 | 0.029 | | 7.6 |
| | | `sparse_block` | 2 2 | 0.536 | 0.040 | 0.05, 1.0 | 39.0 |
| `band_n320` | 16 | production | 8 2 | 0.508 | 0.010 | | 99.5 |
| | | `weighted` | 5 2 | 0.515 | 0.014 | | 56.2 |
| | | `sparse_block` | 5 2 | 0.523 | 0.007 | 0.2, 0.05 | 250.8 |

`weighted` on `n500` and `band_n320` at widths 1 and 4 equalled production to within 0.005 in the capture and is left out of the table. The production timings at width 16 spread widely under the load (13.6–54.6 s at n = 200). At `n500` and `band_n320` the production fit took about twice the `weighted` fit on the same datasets; the smoke times each arm on its own.

**Where the fit's weights sit** (share of the summed squared X weights on the reference features, median): at width 16, production 0.17 (`n80`), 0.34 (`n200`), 0.14 (`n200_delta0.5`) and 0.58 (`n500`); `sparse_block` 0.90, 0.95, 0.65 and 0.94. The reference features are 1 in 16 of the columns.

**Warnings.** In 21 of the 71 processes at least one sparse component reached the estimator's 1,000 iterations (`ConvergenceWarning`, shown once per process).

**What it suggests.**
- The sparse fit keeps 0.84–0.94 of the stage program at 10,528 features where production keeps 0.36–0.84, and selects rank 2 to 4.
- `weighted` leaves the capture where production's is and selects a lower rank.
- At δ = 0.05 nothing is recovered once null features are added: every fit's AUROC is at chance.
- At δ = 0.5 and width 16 the sparse selection sits at the ladder's floor.
- None of this says the sparse arm holds size or gains power. No permutation was drawn.

### 3. What an arm's evaluation costs

**Question.** Is the fit the whole cost of a candidate arm?

**Construction.** One anchor dataset (replicate 20), the production fit, then `evaluate_semisynthetic_trajectory` at 999 permutations with `span_capture`, timed; nothing but seconds and peak memory was kept.

| design | width | generate | fit | evaluate, 999 permutations | peak memory |
|---|---|---|---|---|---|
| `n80` | 1 | 0.2 s | 1.6 s | 0.4 s | 216 MB |
| `n200` | 4 | 0.7 s | 3.6 s | 0.6 s | 236 MB |
| `n80` | 16 | 2.2 s | 7.2 s | 0.3 s | 253 MB |
| `n200` | 16 | 2.3 s | 22.3 s | 0.3 s | 346 MB |

An arm's cost is its fit plus one to three seconds.

### Projection before the smoke

Per unit, the probe's median fit plus generation and evaluation; `band_n80` taken as `n80`; units as in design D3 (3,200 per `core` design, 1,000 for `n500` at width 16; `band_n320` 2,800, 1,000 at width 16; `band_n80` 1,000).

| arm | width 1 | width 4 | width 16 | workstation core-hours |
|---|---|---|---|---|
| `sparse_block` | 69 | 172 | 668 | 910 |
| `weighted` | 17 | 37 | 123 | 177 |
| `predictive_orthonormal` (refit, check, evaluation) | 5 | 8 | 14 | 27 |
| `baseline` | | | | 301 recorded on `ing` by item 30 |

- **By tier**, at 1.8 times the workstation for `ing` (item 28's three tiers ran 2.3, 2.0 and 1.5 times their workstation projection): tier 1 (`baseline`, `predictive_orthonormal`, `weighted`) 301 + 204 × 1.8 ≈ 670; tier 2 (`sparse_block` at widths 1 and 4 and at width 16 on `n80` and `band_n80`) 316 × 1.8 ≈ 570; tier 3 (`sparse_block` at width 16 on `n200`, `n200_delta0.5`, `n500` and `band_n320`) 594 × 1.8 ≈ 1,070. About 2,300 in all.
- **The largest pieces of tier 3** (workstation core-hours): `n200` 206, `n200_delta0.5` 224, `n500`'s controls 93, `band_n320`'s controls 71.
- The local smoke (task 5.1) replaces this.

## Implementation log

### The sparse cost change (tasks 1.1–1.3, 2026-12-02)

- `plsda_doubleCV` scores a sparse inner fold in `_sparse_fold_aurocs`: one `_fraction_aurocs` call per keep fraction (one fit at the largest rank, every rank from `_leading_components`), laid out rank-major and fraction-minor; the pool under `n_jobs` maps over the fractions. `_leading_components` also cuts a `SparsePLSDA`'s `keep_` and `support_`, so the leading model is the rank-k sparse fit attribute for attribute (tested), not only in its predictions.
- The reference route in `tests/test_plsda_single_fit.py` replaces `_sparse_fold_aurocs` wholesale with the replaced per-candidate loop, so it does not share the new layout code it checks; the scripted tests in `tests/test_plsda_sparsity.py` script the new seam (`_single_fit_aurocs`) and still check the selected pair, both tie rules and, through an in-process pool, the parallel layout.
- Pre-commit gate after tasks 1.1–1.3: 4,041 passed (ruff, mypy clean).

### The driver (tasks 2.1–4.5, 2026-12-02)

Amendments made while implementing (recorded here; the artifacts' intent is unchanged):

- **`--designs` is a run filter, not a setting.** It is recorded with `--arms` outside the hash (`settings.json` → `selections`), so tiers 2 and 3 append `sparse_block` at width 16 to the same profile-width directory; the settings are always the full profile-width.
- **`lever` subcommand.** The stop and the levers of D9 reach the decision through `levers.json` under the run root (`lever --arm sparse_block --take stop|n500_controls|band_n320_controls`, validated). `decide` records it verbatim, names every design an arm left unrun with its reason (`lever …`, `stop`, `not run`), and judges a declared stop on the readings in hand with every unread width-16 reading at its best case (no rejection of its 500 units): when even that family fails the stop is valid and the arm reads `size_excess`; otherwise the stop is recorded as invalid and changes nothing.
- **G2 per arm.** `reproduction.json` at width 1 gives each candidate `passed` | `failed` | `pending` (a committed row not yet complete here) | `not_applicable` (`small`). A wide merge refuses while G1 at width 1 has not passed or any candidate arm present in its records has a G2 status other than `passed` / `not_applicable`; `decide` reads `reproduction_failed` when G1 fails anywhere, an arm's G2 failed, or an arm read at width 16 never passed G2.
- **The candidate wrapper** carries `candidate_simulation_check.arm_catalogue()` with only the sparse arm's descriptive `designs` list replaced by every design (the `integration_params` are the catalogue's, tested).
- **Tests:** `tests/test_candidate_feature_count_check.py`, 67 tests in about 6 s with fast CV knobs. On real units the baseline record equals `feature_count_check.evaluate_unit`'s, the predictive record equals `candidate_simulation_check`'s (built there on the cross-validated fit) on `n200` and `n200_delta0.5`, and `weighted` / `sparse_block` equal that driver's committed-profile records on `n200`. Pre-commit gate: 4,108 passed.

### Local smoke (task 5.1, 2026-12-02)

Branch `feat/candidates-at-feature-count` (uncommitted, on `main` at `eea6ed7`, MOTCO 0.29.0) on the office workstation (`nixos-office`, Ryzen 9 7900X, 24 threads), Python 3.11.15, numpy 2.3.5, scipy 1.16.3, scikit-learn 1.8.0, pandas 2.3.3, BLAS pinned to one thread, 12 workers. Every profile at every width, every selection run on its own (`production`, then `weighted`, then `sparse_block`, as the tiers will), 2 replicates of every cell, 999 permutations: 350 units per arm, 59 min of wall time (3,526 s), 9.6 recorded core-hours. A scratch wrapper around `evaluate_unit` (not committed) recorded each unit's peak RSS (VmHWM after resetting it through `/proc/self/clear_refs`) and counted sparse fits with a component at the iteration cap. Widths 1 and 4 and `core`'s width-16 `production` and `weighted` ran beside a system build (load up to about 16); `core`'s width-16 `sparse_block` and the rest on an otherwise quiet machine.

**Outcome.** Every unit of every arm completed: no failed, skipped or inconsistent unit (the predictive arm's refit reproduced the baseline's statistics and p-values in all 350 units at every width). All nine merges ran (the six wide ones refused without `--allow-unreproduced`, as designed), and `decide` ran twice with byte-identical output. The reproductions mismatch only because of the smoke's size:
- **G1**, every profile-width: every differing rate and paired row holds the smoke's 2 units against the committed 200 or 500, no row is unresolved (core 936 / 936 / 738 rate rows compared at widths 1 / 4 / 16, band 198 / 198 / 36, small 36 each), and the agreeing rows are the unavailable `concat` arms.
- **G2**, width 1: 189 rows for each of `predictive_orthonormal` and `weighted` (378) and 111 for `sparse_block`, every one compared and differing only by the smoke's 2 units; `small` not applicable.
- The decision reads `reproduction_failed` (and every arm `size_excess`, its readings having 2 available units), as a smoke must.

**The width-1 units are the parents'.** Every width-1 unit was evaluated again by the unchanged parent drivers at the smoke's grade (a scratch script, not committed): all 130 baseline records equal `feature_count_check.evaluate_unit`'s field by field apart from the timings and the `arm` key; on the 126 units of the designs the candidate comparison holds (`band_n80` is new), all 252 `weighted` and `sparse_block` records equal `candidate_simulation_check.evaluate_unit`'s (its sparse arm widened to every design) in p-values, statistics, rank, AUROC, keep fraction, support, captures, measured dimension and population statistics; all 126 `predictive_orthonormal` records built on the refit equal that driver's, built on the cross-validated fit; and its `pls_cv` p-values equal the baseline's in all 126. So the gates' mismatches are the smoke's size, and on the cluster G1 and G2 test the environment, not the route.

**Seconds per unit** (mean over the smoke's units; the predictive arm includes its own generation, refit and two evaluations; an own-fit arm its generation, fit and evaluation) and workstation core-hours at the run's units:

| design | width | units | `baseline` | `predictive_orthonormal` | `weighted` | `sparse_block` |
|---|---|---|---|---|---|---|
| `n80` | 1 / 4 / 16 | 3,200 each | 2.5 / 4.1 / 13.0 | 1.0 / 1.7 / 2.7 | 2.2 / 3.4 / 10.6 | 9.2 / 17.0 / 59.0 |
| `n200` | 1 / 4 / 16 | 3,200 each | 3.0 / 5.8 / 58.7 | 1.0 / 1.7 / 3.9 | 2.5 / 4.8 / 50.7 | 11.6 / 37.8 / 242.7 |
| `n500` | 1 / 4 / 16 | 3,200 / 3,200 / 1,000 | 4.7 / 18.4 / 92.5 | 1.1 / 2.0 / 3.0 | 3.6 / 14.6 / 82.6 | 16.3 / 75.6 / 339.2 |
| `n200_delta0.5` | 1 / 4 / 16 | 3,200 each | 3.1 / 12.1 / 60.9 | 1.0 / 2.3 / 4.1 | 2.5 / 11.4 / 51.4 | 11.4 / 31.0 / 233.0 |
| `band_n320` | 1 / 4 / 16 | 2,800 / 2,800 / 1,000 | 3.9 / 9.0 / 52.1 | 1.0 / 1.7 / 2.8 | 3.2 / 17.0 / 42.1 | 14.4 / 44.2 / 216.4 |
| `band_n80` | 1 / 4 / 16 | 1,000 each | 2.4 / 3.9 / 8.4 | 0.9 / 1.5 / 2.4 | 2.0 / 3.2 / 7.3 | 8.7 / 15.9 / 48.7 |
| **core-hours** | 1 / 4 / 16 | | 15.5 / 44.0 / 160.3 = **219.8** | 4.7 / 8.6 / 11.8 = **25.1** | 12.6 / 44.5 / 136.9 = **194.0** | 56.7 / 182.2 / 643.1 = **882.1** |

**Peak memory** per unit (VmHWM of a worker process during the unit): at most 194 MB at width 1, 293 MB at width 4, and at width 16 239–244 MB (`n80`, `band_n80`), 313–381 MB (`n200`, `n200_delta0.5`), 376–488 MB (`band_n320`) and 556–677 MB (`n500`; 677 MB the production call, 565 MB `weighted`, 556 MB `sparse_block`).

**The iteration cap.** Counted directly, 4 of 89,820 sparse fits had a component reach the 1,000 iterations (two in `n500` and one in `n200_delta0.5` at width 1, one in `n200` at width 4, none at width 16). The probe's "21 of 71 processes" counted `ConvergenceWarning`s per process, whose message the full-budget fits (plain `PLSRegression`, the ladder's 1.0) share, so it was not a count of sparse fits. The 89,820 sparse fits are about 257 per unit (60 inner folds × 4 sparse fractions, the outer folds and the refits), where the replaced route made about 4,300 inner sparse fits per unit.

**The ing factor.** The user's reading (2026-12-02): the runs on `ing` were slower because of stuck or low-memory nodes, and switching away from them helped; per core `ing` runs at about workstation speed. The one like-for-like measurement agrees within reason: item 30's baseline recorded 301.3 core-hours on `ing` (with `n1` and `n11` excluded) for the units this smoke projects at 219.8, a ratio of 1.37. The design's 1.8 (item 28's 1.5–2.3, made with nodes that stalled) is replaced by that measured 1.37, rounded to 1.4, as the conservative bound, with 1.0 as the expected case.

**Projection per tier** (core-hours):

| tier | what runs | workstation | `ing` at 1.0 | `ing` at 1.4 |
|---|---|---|---|---|
| 1 | `production` (baseline + predictive) and `weighted`, every width | 438.9 | 439 | 608 (the baseline at item 30's recorded 301, the rest × 1.4) |
| 2 | `sparse_block` at widths 1 and 4, and at width 16 on `n80` and `band_n80` | 304.9 | 305 | 427 |
| 3 | `sparse_block` at width 16 on `n200`, `n200_delta0.5`, `n500` (controls) and `band_n320` (controls) | 577.2 | 577 | 808 |
| **all** | | **1,321** | **1,321** | **1,843** |

Tier 3's pieces (workstation): `n200` 215.8, `n200_delta0.5` 207.1, `n500`'s controls 94.2 (lever 2), `band_n320`'s controls 60.1 (lever 3). The proposal's estimate before the smoke was about 2,300.

**Proposed for the cluster** (each tier on its own approval):
- **Caps** (1.5 × the projection at 1.4, rounded): **tier 1: 900 core-hours; tier 2: 650; tier 3: 1,200.** Within tier 1, width 1 is projected at about 50 core-hours (item 30's recorded 25.7 for the baseline and 24 for the candidates at 1.4); if the width-1 arrays' recorded core-hours run above 75, the wide arrays wait for a new projection. Likewise tier 2's width-1 arrays (projected 79) before its wide arrays.
- **Memory: 2G per task** (`scripts/candidate_feature_count_array.sbatch`), about three times the largest peak.
- **Nodes:** `--exclude=n1,n11` as in item 30, and any node that stalls or runs short of memory excluded and its shard indices resubmitted (a resume skips complete (unit, arm) keys).
- **Order:** tier 1 width 1 for `core`, `band` and `small`; merge each and check `reproduction.json` (G1 everywhere, G2 for `predictive_orthonormal` and `weighted`); only then widths 4 and 16. Tier 2 width 1 first, its G2 for `sparse_block` before its wide arrays are merged; read the width-16 size readings of `n80` and `band_n80` against the stop before tier 3.
- **Shards** sized for about 1–2 h per task at 1.4: tier 1 `core` 50 / 100 / 200 shards at widths 1 / 4 / 16, `band` 10 / 25 / 25, `small` 5 / 5 / 10; tier 2 `sparse_block` `core` 50 / 100 and 50 at width 16 (`--designs n80`), `band` 10 / 25, `small` 5 / 5 / 10; tier 3 `core` 300 (`--designs n200,n200_delta0.5,n500`) and `band` 50. Each selection keeps its own `N_SHARDS` across resubmissions.
- **No lever is proposed now**: every tier fits its cap. The stop stays available at the tier-2/3 gate.

### Cluster run, tier 1 (task 5.2, launched 2026-12-02)

Approved by the user on 2026-12-02: commit, push and launch tier 1 (`production` and `weighted` at every width) with the projection, cap and memory above (cap 900 core-hours, 2G per task, width 1 first). The user also read the ing factor (above) and asked that the run continue on `ing` unattended.

- **Revision.** Branch `feat/candidates-at-feature-count` pushed at `e69926b` (MOTCO 0.29.0). On `ing` a clean worktree `/home1/tgonza/MOTCO-candidates-feature-count` at that commit, the main checkout's `.venv` symlinked, `PYTHONPATH` on the worktree's `src`, run root `run/` inside it (`run/submissions.txt` lists every array).
- **Login node.** SSH sessions took 4–5 min to start a command on 2026-12-02 (NFS on `/home1`; authentication was fast), and the worktree checked out at about 2 files per second. Both steps below therefore run detached on the login node (`setsid nohup`) and need no session.
- **`~/cfc_tier1_setup.sh`** (log `~/cfc_tier1_setup.log`), started 13:45: the worktree; the versions; the change's three test modules on a compute node (`srun`, `--exclude=n1,n11`); the nine `settings.json` written with the selection `production,weighted` after checking each settings hash against the workstation's (`core` `af6d2231…` / `203b5212…` / `80964d5e…`, `band` `eed3a041…` / `3706cfb7…` / `2cc036fd…`, `small` `2ec5d530…` / `fd8c9ea8…` / `a97c3acb…` at widths 1 / 4 / 16); a check that no tracked file differs; then the width-1 arrays (`core` 50 shards, `band` 10, `small` 5; `%40`, `--exclude=n1,n11`, `CFC_ARMS` in the environment). Any failed step stops it before submission.
- **`~/cfc_tier1_wide.sh`** (log `~/cfc_tier1_wide.log`), started 13:52: waits for the setup and the width-1 arrays; writes `run/sacct_width1.txt`; merges width 1 of the three profiles; and submits widths 4 and 16 (`core` 100 / 200 shards at `%60`, `band` 25 / 25, `small` 5 / 10, `--exclude=n1,n11`) only when every width-1 task COMPLETED, G1 passed for `core`, `band` and `small`, G2 passed for `predictive_orthonormal` and `weighted` on `core` and `band`, no baseline, predictive or weighted unit is missing, failed, skipped or inconsistent, and width 1 recorded at most 75 core-hours (1.5 × its projection of 50). It then waits for the wide arrays, writes `run/sacct_wide.txt` and merges widths 4 and 16 (the merge enforces both gates itself). A failed check prints `STOP: …` and submits nothing further; the last line on success is `TIER 1 DONE`.

**To pick up** (from any machine with the `ing` key):
1. `ssh ing 'tail -40 ~/cfc_tier1_setup.log; tail -40 ~/cfc_tier1_wide.log; cat /home1/tgonza/MOTCO-candidates-feature-count/run/submissions.txt; squeue -u tgonza | head'`.
2. On a `STOP`: a task that did not complete is resubmitted by its array ids with the same `N_SHARDS` (`CFC_ARMS=production,weighted` in the environment, never inside `--export`), excluding any node that stalled or ran short of memory; then the merges and the remaining steps of `cfc_tier1_wide.sh` are run by hand. A failed gate is diagnosed, never waived.
3. On `TIER 1 DONE`: record the job ids, `sacct` and recorded core-hours here; tier 2 (`sparse_block`) waits for the user's approval (cap 650).

**Progress, 2026-12-02 18:48** (read from the workstation at home; `cfc_tier1_wide.sh` still waiting, nothing intervened):
- **Width 1 passed its gate.** Arrays 962687 (`core`, 50), 962688 (`band`, 10), 962689 (`small`, 5): 65 tasks COMPLETED. G1 passed for `core` (936 rate / 156 paired rows, none differing), `band` (198 / 33) and `small` (36 / 6); G2 passed for `predictive_orthonormal` and `weighted` on `core` (156 rows each) and `band` (33), not applicable on `small`. 41.58 recorded core-hours (sacct CPU time 45.8), under the 75 limit; the wide arrays were submitted at 15:38.
- **Wide arrays.** 962754 (`core` w4, 100), 962755 (`core` w16, 200), 962756 (`band` w4, 25), 962757 (`band` w16, 25), 962758 (`small` w4, 5), 962759 (`small` w16, 10). Width 4 and `small` width 16 are complete; `core` width 16 had 28 / 200 complete (61 running on `n2`, the rest throttled at `%60`) and `band` width 16 11 / 25 (14 running on `n3`).
- **Width 16 runs at about twice the workstation; width 4 did not.** Width 4 (93 of `core`'s 100 tasks on `n4`) took 103.2 core-hours against 97.1 projected (1.06×). `core` width-16 tasks on `n2` (2 × 48 cores, 72 allocated, load 69, 96 GB free: not oversubscribed) averaged 2.90 h over the 28 complete, against 1.39 h projected per shard (about 2.1×), and the first wave's other tasks were past 3.2 h. So tier 1 is heading for about 840–900 core-hours against its cap of 900 (width 1 46, width 4 103, `small` w16 8, `band` w16 about 65, `core` w16 about 620–680), and tier 2/3's width-16 projection should use the factor measured here, not 1.4.

**Tier 1 complete, 2026-12-03 03:19** (`TIER 1 DONE` in `~/cfc_tier1_wide.log`; nothing intervened).
- **Jobs.** Width 1: 962687 (`core`, 50), 962688 (`band`, 10), 962689 (`small`, 5). Widths 4 and 16: 962754–962759 as above. All 430 tasks COMPLETED (`run/sacct_width1.txt`, `run/sacct_wide.txt`); nodes `n4` (width 1 and 93 of `core` width 4's tasks), `n2` (all 200 of `core` width 16, 18 of `band` width 4, 6 of `core` width 4), `n3` (`band` width 16, `small` widths 4 and 16).
- **Versions** (`~/cfc_tier1_setup.log`): MOTCO 0.29.0 at `e69926b`, numpy 2.3.5, scipy 1.16.3, scikit-learn 1.8.0, pandas 2.3.3, Python 3.11.16; the change's three test modules passed on `n4` (132 tests).
- **Gates and units.** G1 passed at all nine profile-widths (at width 1: `core` 936 rate / 156 paired rows, `band` 198 / 33, `small` 36 / 6, none differing); G2 passed for `predictive_orthonormal` and `weighted` at width 1 (`core` 156 rows each, `band` 33; `small` not applicable). Every one of the 30,200 + 30,200 + 23,600 (unit, arm) records of `baseline`, `predictive_orthonormal` and `weighted` completed (widths 1 / 4 / 16: `core` 12,800 / 12,800 / 10,600, `band` 2,800 / 2,800 / 1,000, `small` 1,000 each): no failed, skipped, missing, duplicate or inconsistent unit, so the refit reproduced the baseline's statistics and p-values in every unit, as in the smoke.
- **Cost.** 827.8 recorded core-hours (sacct elapsed 846.6) against the cap of 900: width 1 41.6, width 4 95.9, width 16 690.4 (`core` 611.0, `band` 72.1, `small` 7.2); by arm `baseline` 432.3, `predictive_orthonormal` 41.4, `weighted` 354.2. The projection at 1.4 was 608.
- **Width 16 is what ran slow, and it follows the node's load.** `weighted`'s recorded hours over its smoke projection, per profile-width: widths 1 and 4 at 0.83–1.55 (`core` 1.23 / 0.83, `band` 1.28 / 0.87, `small` 1.51 / 1.55), width 16 at 2.15 (`core`, `n2`), 2.77 (`band`, `n3`) and 1.42 (`small`). The baseline is the same unit as item 30's: at widths 1 and 4 it recorded less than item 30 (`core` 14.9 / 31.2 against 20.8 / 40.5), at width 16 1.9 times as much (`core` 324.4 against 170.1). Item 30's `core` width-16 tasks took 0.76 h on `n4`, 1.05 h on `n2` and 1.40 h on `n3`, at most 113 to a node; this run put 60 concurrent tasks on `n2` (72 of its 96 cores allocated with other users' jobs). `core` width 4's six tasks on `n2` took 1.4 h against 0.65 h on `n4`. So the width-16 fits are bound by the node's shared memory bandwidth, not by its cores.
- **Tiers 2 and 3 re-projected** from `sparse_block`'s smoke seconds times `weighted`'s measured ratio at the same profile-width (the nearest own-fit arm): tier 2 about 360 core-hours (`core` 52.9 / 119.3 at widths 1 / 4 and 112.8 for `n80` at width 16; `band` 14.3 / 30.0; `small` 3.6 / 6.8 / 19.2), 845 at the worst measured ratio (2.77) everywhere; tier 3 about 1,280 (`n200` 464, `n200_delta0.5` 446, `n500`'s controls 203, `band_n320`'s controls 167), 1,600 at 2.77. Tier 3 at the measured ratios exceeds its cap of 1,200; with lever 2 it is about 1,080, with levers 2 and 3 about 910.
- **Interim reading, shown to the user before tier 2's approval (2026-12-03).** `decide` was run on a scratch copy of tier 1's merged tables (not committed; `complete: false`; rule version 1 unchanged). `predictive_orthonormal` reads `restores_leads` at widths 1, 4 and 16: size holds in `width_4` (0 of 3 allowed above the bound) and `width_16` (2 of 3: `n80`'s `delta` 0.076 and `shape` 0.074, ceiling 0.082), and at width 16 it leads both admissible per-feature arms on 7 cells (labels 7 / 9 / 17 led / baseline / unresolved), all in `core`: `n200` `magnitude_e0.05`, `magnitude_e0.1`, `shape_e0.1`; `n200_delta0.5` `magnitude_e0.25`, `orient_e0.1_phi0`, `shape_e0.25`, `shape_e0.5`. `weighted` holds size (width 16: 2 of 3, both `n80`'s `angle`, 0.074 and 0.076) and reads `baseline_leads` at width 16 (0 / 17 / 16), `restores_leads` at widths 1 and 4. Production's map reads `baseline_leads` at width 16, as item 30. So the run reads `candidate_restores` already, and tiers 2 and 3 can change it only to `reproduction_failed` (a G2 failure of `sparse_block`); what they add is `sparse_block`'s own verdict. With this reading and the re-projection above, the user approved tier 2 as planned (cap 650) on 2026-12-03; tier 3 waits for the stop's reading and its own approval.

### Cluster run, tier 2 (task 5.3, launched 2026-12-03)

Approved by the user on 2026-12-03 after the interim reading and the re-projection above: tier 2 as planned (cap 650 core-hours, 2G per task, width 1 first).

- **Revision and worktree.** Tier 1's: `/home1/tgonza/MOTCO-candidates-feature-count` at `e69926b`, run root `run/`; the selection `{"arms": ["sparse_block"]}` (`"designs": ["n80"]` on `core` at width 16) added to the eight profile-widths' `settings.json` before any submission, every settings hash checked again.
- **Shard counts differ from tier 1's** at every profile-width, because `run` rewrites its own shard file (`shard_<i>_of_<N>`) when it starts: tier 2's never opens one of tier 1's. Width 1: `core` 48, `band` 12, `small` 6; width 4: `core` 96, `band` 24, `small` 6; width 16: `core` 64 (`--designs n80`), `small` 12 — about 1–2 h per task at the measured ratios.
- **`~/cfc_tier2.sh`** (log `~/cfc_tier2.log`), started 09:54 detached: writes the selections; submits width 1 (`%40` / `%12` / `%6`, `--exclude=n1,n11`); merges it; submits the wide arrays (`core` w4 `%60`, `band` w4 `%24`, `small` w4 `%6`, `core` w16 `%40`, `small` w16 `%12`) only when every width-1 task COMPLETED, G1 still passes for `core`, `band` and `small`, G2 passed for `sparse_block` on `core` and `band`, no `sparse_block` unit is missing, failed or skipped, and width 1 recorded at most 106 core-hours (1.5 × its re-projection of 71); then merges widths 4 (all three profiles) and 16 (`core`, `small`) into `merge_<profile>_<width>_tier2.json`. While any tier-2 array runs, it holds the pending tasks once tier 2's sacct CPU time passes 600 core-hours (the cap's margin for the running tasks), logging `HOLD`. A failed check prints `STOP: …`; the last line on success is `TIER 2 DONE`.
- **Width 1 submitted** 09:55: 963171 (`core`, 48), 963172 (`band`, 12), 963173 (`small`, 6).

**To pick up:** `ssh ing 'tail -40 ~/cfc_tier2.log; squeue -u tgonza | head'`. On `TIER 2 DONE`: read the stop (`lever --arm sparse_block --take stop` and `decide` on a scratch copy of the merged tables: a valid stop means the arm's `width_16` family fails on `n80` and `band_n80` whatever tier 3 reads), record the jobs, sacct and core-hours here, and put tier 3 (re-projected ≈1,280, ≈1,080 with lever 2, ≈910 with levers 2 and 3; cap 1,200) to the user.

**Tier 2 complete, 2026-12-03 15:09** (`TIER 2 DONE` in `~/cfc_tier2.log`; nothing intervened).
- **Jobs.** Width 1: 963171 (`core`, 48), 963172 (`band`, 12), 963173 (`small`, 6). Widths 4 and 16: 963255 (`core` w4, 96), 963256 (`band` w4, 24), 963257 (`small` w4, 6), 963258 (`core` w16 on `n80`, 64), 963259 (`small` w16, 12). All 268 tasks COMPLETED (`run/sacct_tier2_width1.txt`, `run/sacct_tier2_wide.txt`); nodes `n4` (42 of `core` width 1's tasks, all of `band` width 1's, 87 of `core` width 4's), `n2` (all of `band` w4, `small` w4, `core` w16 and `small` w16; 6 of `core` w1, 6 of `core` w4, 4 of `small` w1), `n3` (3 of `core` w4).
- **Revision.** Tier 1's: MOTCO 0.29.0 at `e69926b`, the same worktree and environment.
- **Gates and units.** At width 1 G1 still passes (`core` 936 rate / 156 paired rows, `band` 198 / 33, `small` 36 / 6, none differing), G2 passed for `sparse_block` (`core` 78 rows, `band` 33; `small` not applicable) and still passes for `predictive_orthonormal` and `weighted` (156 / 33). G1 passed again at each wide merge (`core` and `band` width 4, `small` widths 4 and 16, `core` width 16). Every `sparse_block` record completed (widths 1 and 4: `core` 12,800, `band` 2,800, `small` 1,000; width 16: `core` 3,200 on `n80`, `small` 1,000): no failed, skipped, duplicate or inconsistent unit. `core` width 16's 7,400 missing units are tier 3's designs.
- **Cost.** 385.6 recorded core-hours (sacct elapsed 399.4) against the cap of 650 and the re-projection of about 360; width 1 recorded 74.2 (limit 106). Per profile-width, recorded hours and their ratio to the smoke's workstation projection: `core` 55.6 / 122.5 / 92.1 at widths 1 / 4 / 16 (1.29 / 0.85 / 1.76), `band` 14.3 / 55.5 (1.27 / 1.62), `small` 4.3 / 10.3 / 31.0 (1.79 / 2.32 / 2.29). The arrays on `n4` ran near workstation speed (`core` width 4 at 0.85) and those on `n2` at 1.6–2.3, as tier 1 read.
- **The stop's reading (task 5.3).** `lever --arm sparse_block --take stop` and `decide` on a scratch copy of the merged tables on the workstation (not committed; `complete: false`; rule version 1). **The stop is not valid:** with every unread width-16 reading (`n200`, `n200_delta0.5`, `n500`, `band_n320`) at its best case, the arm's `width_16` family holds (m = 36, 1 of 3 allowed above the bound, none above the ceiling of 0.082), so tier 3 can still change the arm's size verdict. On the readings in hand (`n80` and `band_n80`; m = 12, 1 allowed, ceiling 0.078) it holds with one exceedance, `band_n80`'s anchor `angle` at 0.070 (35 / 500, bound 0.0695). `width_1` and `width_4` hold with one exceedance each (`n200`'s anchor `delta` at 0.070; `n500`'s translation `angle` at 0.072).
- **Interim reading** (the same scratch `decide` without the stop, which reads the same). `sparse_block` reads `restores_leads` at widths 1, 4 and 16; its maps are 13 / 6 / 34 and 15 / 7 / 31 (led / baseline / unresolved) at widths 1 and 4, and 4 / 2 / 27 at width 16, where 22 of the unresolved cells are `n200` and `n200_delta0.5`, not yet run. At width 16 it leads both admissible per-feature arms on `n80`'s `magnitude_e0.05`, `magnitude_e0.1`, `shape_e0.1` and `shape_e0.25`: production led on the first three at width 1 and on no `n80` cell at widths 4 and 16, and `predictive_orthonormal` leads on none of `n80`'s cells. The baseline leads on `n80`'s `orient_e0.5_phi90` and `orient_e0.5_phi90_k20`. `predictive_orthonormal` and `weighted` read as in tier 1's interim (7 / 9 / 17 and 0 / 17 / 16 at width 16). The run reads `candidate_restores`; with G2 passed for `sparse_block` tier 3 cannot change it, and decides only `sparse_block`'s own verdict at width 16.
- **Tier 3 re-projected** from the smoke's seconds (577.2 workstation core-hours) times tier 2's width-16 ratios (1.76 on `core`'s `n80`, 2.29 on `small`, both on `n2`): about 1,020–1,320 recorded core-hours (1,050–1,360 in sacct time), against its cap of 1,200.

### Cluster run, tier 3 (task 5.4, launched 2026-12-03)

Approved by the user on 2026-12-03 after the stop's reading and the re-projection above: the full tier 3 with no lever, the cap raised from 1,200 to 1,400 core-hours (the re-projection straddles 1,200, and a hold part-way through would leave units unrun), 2G per task.

- **Revision and worktree.** Tiers 1 and 2's: `/home1/tgonza/MOTCO-candidates-feature-count` at `e69926b`, run root `run/`, no `levers.json`. The selections `{"arms": ["sparse_block"], "designs": ["n200", "n200_delta0.5", "n500"]}` on `core` and `{"arms": ["sparse_block"], "designs": ["band_n320"]}` on `band` at width 16 were added before any submission, both settings hashes checked again (`core` `80964d5e…`, `band` `2cc036fd…`).
- **Shards** as planned before the smoke's approval: `core` 300 and `band` 50 at width 16, distinct from every earlier selection's there (`core` 200 and 64, `band` 25).
- **`~/cfc_tier3.sh`** (log `~/cfc_tier3.log`), started 15:19 detached: writes the selections; submits both arrays (`core` `%80`, `band` `%25`, `--exclude=n1,n11`); every 5 minutes while tasks are pending, projects the total as the sacct CPU time so far plus each running task's expected remainder (its array's mean completed-task time, 3.6 h before one completes) plus one more task, and holds the pending tasks when that passes 1,400 (`HOLD`; the running tasks finish, then `STOP`, nothing merged); logs the used and projected hours every hour; when every task has COMPLETED, merges `core` and `band` width 16 into `merge_<profile>_16_tier3.json`, writes `run/sacct_tier3.txt` and runs `decide` into `run/candidate_feature_count_decision.json` (log `run/decide_tier3.log`). The last line on success is `TIER 3 DONE`.
- **Submitted** 15:20: 963468 (`core` width 16, 300 shards, `%80`) and 963469 (`band` width 16, 50 shards, `%25`); the first wave of 105 tasks on `n4` (54) and `n2` (51).

**To pick up:** `ssh ing 'tail -20 ~/cfc_tier3.log; squeue -u tgonza | head'`. On `TIER 3 DONE`: record the jobs, sacct and core-hours here; check both merges (G1 at `core` and `band` width 16, no failed or skipped `sparse_block` unit) and that `decide` reads `complete: true`; then task 5.5. On `HOLD` or `STOP`: the pending tasks stay held for the user, released (`scontrol release <job>`) only on approval. A task that did not complete is resubmitted by its array ids with the same `N_SHARDS`, `CFC_ARMS=sparse_block` and `CFC_DESIGNS` in the environment, never inside `--export`.

**Tier 3 complete, 2026-12-03 23:29** (`TIER 3 DONE` in `~/cfc_tier3.log`, read 2026-12-04; nothing intervened, no `HOLD`).
- **Jobs.** 963468 (`core` width 16, 300 shards) and 963469 (`band` width 16, 50): all 350 tasks COMPLETED (`run/sacct_tier3.txt`), the last at 23:24, about 8 h after submission. Nodes: `core` 264 tasks on `n4` (mean 1.30 h) and 36 on `n2` (4.72 h); `band` 45 on `n2` (4.00 h) and 5 on `n4` (1.20 h).
- **Revision.** Tiers 1 and 2's: MOTCO 0.29.0 at `e69926b`, the same worktree and environment, no `levers.json`.
- **Gates and units.** G1 passed at both width-16 merges (`run/merge_core_16_tier3.json`, `run/merge_band_16_tier3.json`). Every (unit, arm) record of the four arms completed at width 16 (`core` 10,600, `band` 1,000 each): no failed, skipped, missing or inconsistent unit, so every arm is now complete at every profile-width.
- **Cost.** 684.6 recorded core-hours (`core` 500.1, `band` 184.5; sacct elapsed 698.9) against the cap of 1,400 and the re-projection of 1,020–1,320. Against the smoke's workstation projection, `core` ran at 0.97 (517.1 projected; 88 % of its tasks on `n4`) and `band` at 3.07 (60.1 projected; 90 % on `n2`). A width-16 task took 3.6 times as long on `n2` as on `n4`, so the re-projection's factor of 1.76 (tier 2's `n80`, all on `n2`) overstated `core`. The run's recorded total over the three tiers: 1,898.0 core-hours (827.8 + 385.6 + 684.6).
- **`decide`** (`run/candidate_feature_count_decision.json`, rule version 1): `complete: true`, G1 at all nine profile-widths, G2 passed for the three candidates on `core` and `band` (not applicable on `small`). **Verdict `candidate_restores`**: `predictive_orthonormal` `restores_leads`, `sparse_block` `restores_leads`, `weighted` `baseline_leads` (`restores_leads` at widths 1 and 4, not at 16). Production leads no cell at width 16.
- **`sparse_block` at width 16** (what tier 3 decided). The size family holds (m = 36, 3 allowed, none above the ceiling of 0.082) with tier 2's one exceedance, `band_n80`'s anchor `angle` at 0.070; tier 3's designs added none. Its map is 11 / 6 / 16 (led / baseline / unresolved): it leads both admissible per-feature arms on `n80`'s `magnitude_e0.05`, `magnitude_e0.1`, `shape_e0.1` and `shape_e0.25` (as in tier 2's interim), `n200`'s `magnitude_e0.05`, `magnitude_e0.1` and `shape_e0.1`, and `n200_delta0.5`'s `magnitude_e0.1`, `magnitude_e0.25`, `shape_e0.25` and `shape_e0.5`; the baseline leads on `n80`'s `orient_e0.5_phi90` and `orient_e0.5_phi90_k20` and on `n200_delta0.5`'s `orient_e0.25_phi0`, `orient_e0.5_phi0`, `orient_e0.5_phi90` and `orient_e0.5_phi90_k20`. Widths 1 and 4 read as in tier 2's interim (13 / 6 / 34 and 15 / 7 / 31).
- **The other arms at width 16**, unchanged from tier 1's interim: `predictive_orthonormal` 7 / 9 / 17 (exceedances `n80`'s anchor `shape` 0.074 and translation `delta` 0.076), `weighted` 0 / 17 / 16 (`n80`'s anchor and translation `angle`, 0.074 and 0.076); both size families hold.

### Aggregates and report (task 5.5, 2026-12-04)

- **Fetched** from `ing` to the workstation: every profile-width's tables, settings, accounting, reproductions and `merged.jsonl` (sha256 equal on both machines; listed in `PROVENANCE.txt`), the decision and the five sacct files; `sacct.txt` re-queried on `ing` for all 19 arrays in one table (1,048 tasks, all COMPLETED).
- **Regenerated.** Each `merged.jsonl` merged again on the workstation as its profile-width's only shard (width 1 first): every table, `accounting.json` and `reproduction.json` of the nine profile-widths equals `ing`'s byte for byte.
- **Committed** under `results/candidate-feature-count-2026-12-02/` (named, as earlier runs, by the date the run was launched): per profile-width `settings.json`, the baseline's `rate_table.csv`, `paired_table.csv`, `cell_table.csv`, `rank_table.csv`, the three `candidate_*_table.csv`, `accounting.json`, `reproduction.json`; the decision, `PROVENANCE.txt`, `sacct.txt`. `decide --out-dir results/candidate-feature-count-2026-12-02` reproduces the committed decision byte for byte (sha256 `19180b04…`).
- **Report** `docs/reports/candidate-feature-count-2026-12-02.md`; every number it quotes was read from the committed aggregates (the production rows from the feature-count validation's committed decision, the probe's from this file). Not yet in the `mkdocs.yml` navigation (task 5.6).

### Documentation (task 5.6, 2026-12-04)

- `docs/measurement-visibility.md`: a subsection "The candidates at many null features" under "Many null features" (verdict, each candidate's size by design and width with features per sample, the map by width and plant family beside production's, power against production and against width 1, the fit with the sparse keep fraction and floor share, placing a cohort by candidate, the limits); the section's Limits paragraph and the candidate comparison's "What is unread" line point to it.
- `docs/roadmap.md`: open item 19 → Done item 31 (`candidate_restores`); open item 20 added (a rule recommending `sparse_block` from a cohort's features per sample, conditioned on real-noise size at that design; also unread there: a thinly spread stage program, shared noise, unequal block widths, and δ = 0.5 at the ladder's floor); open item 1 gains the predictive arm's reading at width beside "What a default would now need"; item 30's rank-3 question moved to open item 12; the Established and Not yet established bullets, the On hold sparsity entry and Done item 5 (block weighting) updated.
- `mkdocs.yml`: the report under Study Reports → Measurement visibility. `AGENTS.md`: the driver row's report column filled.
- **Checks.** Pre-commit gate: ruff and mypy clean, 4,108 passed, 3 skipped. `mkdocs build --strict` raises the same two warnings as `main` at `c05b6e9` (the frozen Phase 5 report's links to `results/phase5-2026-09-10/PROVENANCE.txt`), none new.

**Next:** the workflow follow-up (sync the delta specs and archive the change once the report is reviewed).
