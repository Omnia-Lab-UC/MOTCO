# Notes

## Exploratory probes (2026-12-01; not results)

Run on the workstation from `main` at `cf5bde4` (MOTCO 0.27.0) before the proposal was written, with BLAS pinned to one thread. The scripts were scratch files outside the repository and are not committed. Their seeds are spent: no unit of this change may reuse them (the driver derives its seeds from base seed 2043 through `latent_space_comparison.generator_seed` and `rrpp_seed`). The hash base is 990018 (`["feature-count-probe", 990018, design, "generator" | "rrpp", …, replicate]`), beside the spent 990008, 990009 and 990017.

The generator has no width setting yet, so each probe widened a dataset after generation, as design D1 and D2 propose: for copy j, one `generate_omics` call per group at zero indicators with the dataset's effect sizes and cell sizes, on `np.random.default_rng([seed, 0xFC0F, j])`, appended to every block with the copies' base means added to the population trajectories and zero rows to the truth indicators. A width of 1, 4 or 16 is 0, 3 or 15 copies: 658, 2,632 or 10,528 features on three blocks.

### 1. Where a unit's time goes

**Question.** Why does a unit that takes about 15 s at 658 features take over an hour at 10,528?

**Construction.** One unit at n = 80, δ = 2.0 and 2,632 features under `cProfile` (the anchor, 49 permutations): the production fit with the study configs' cross-validation (3 inner and 4 outer folds, 5 repeats, at most 20 components, `random_state` 1203), rank floor 2, net displacement, span capture.

**Reading** (103 s for the unit).
- 69.5 s in `plsda_doubleCV`: 1,100 candidate fits. `sklearn.utils.validation.check_array` accounts for 51.7 s of it, through 5.8 million calls of the per-column pandas dtype check (2,211 fits and predictions × 2,632 columns).
- 30.9 s in `calculate_realized_geometry`: 292 calls of `numpy.linalg.svd` on features × features matrices from `_proper_procrustes_distance`, 0.1 s each at 2,632 features.
- At 10,528 features two workers each held 2 GB and had not finished one task of six evaluations after 10 minutes.

### 2. Three cost changes that keep every number

**Question.** Can the cost be removed without changing any output?

**Construction.** Three patches applied from the scratch script, none to the package:
- the candidate fits of the inner loop receive `np.asarray` of the fold's frames;
- a Procrustes distance in more than 1,000 dimensions is solved on the two configurations' coordinates in an orthonormal basis of their joint row space (the proposal applies the same idea one level up, to the checkpoint's means);
- one fit per fold at rank 19, each candidate's predictions rebuilt from the leading components with the estimator's own post-fit algebra.

**Checks.**
- **Leading components.** On three synthetic folds (54 × 658, 133 × 2,632 and 213 × 658, one-hot response), for every rank from 2 to 19: the weights, loadings and scores of a separate fit equalled the leading columns of the rank-19 fit by `np.array_equal`, and so did the rebuilt predictions (18 of 18 ranks, three folds). Eighteen separate fits took 0.14–0.51 s against 0.01–0.03 s for the one fit.
- **Against the unchanged code.** 16 units (`n80` and `n200_delta0.5`, the anchor and a rotation at e = 0.5, replicates 900 and 901, widths 1 and 4, 49 permutations), each run with no patch, with the first two patches and with all three. Every recorded field other than the timings was identical in the three runs: the rank, the AUROC, the three statistics and their p-values, the span capture, the split test's parts and the scan's and `fdr`'s p-values.
- **At 10,528 features.** 9 units of `n80` (three cells × three widths at replicate 0), with the per-rank fits and with the one fit: identical in every recorded field.

**Timing** per unit, four workers:

| design | features | unchanged | arrays and row space | all three |
|---|---|---|---|---|
| `n80` | 658 | 13.7–14.9 s | 8.2–9.1 s | 3.5 s |
| `n80` | 2,632 | 52.2–72.5 s | 16.5–17.4 s | 4.7–4.8 s |
| `n200_delta0.5` | 658 | 15.2–17.8 s | 12.7–15.1 s | 4.1–4.2 s |
| `n200_delta0.5` | 2,632 | 59.2–84.3 s | 29.7–38.5 s | 6.2–6.7 s |

At 10,528 features and n = 80 a unit took 144–184 s with the per-rank fits and 26–55 s with the one fit, on a workstation running 10 to 12 workers on 8 cores.

### 3. Null copies through the production fit

**Question.** What do null features do to the fit and to the tests, and to the per-feature test on the same units?

**Construction.**
- Stage-span datasets under the planted scale on three blocks, three stages, balanced groups, `p_dmp` 0.1: `n80` (δ = 2.0) and `n200_delta0.5`, the parents' designs at other seeds.
- Cells: the anchor, a stretch at e = 0.1, an in-span rotation at e = 0.5 and a bend at e = 0.25. The cells of one design and replicate share their null dataset.
- Production as in probe 1 with the three patches, 199 permutations, p < 0.05. `fdr` is the smallest Benjamini–Hochberg adjusted p-value of the per-feature interaction F at 0.05, on the fit's standardized features.
- The run was stopped at 11 replicates of `n80` and 10 of `n200_delta0.5` (planned 40) for time. A count of 10 has a Monte Carlo SE of about 0.07 at a rate of 0.05 and 0.16 at 0.5.

**The fit** (anchor cell; rank q25 / median / q75, mean AUROC, mean share of the pooled stage program inside the span):

| design | width | features per sample | rank | AUROC | capture |
|---|---|---|---|---|---|
| `n80` | 1 | 8.2 | 2 / 2 / 2 | 1.000 | 0.938 |
| `n80` | 4 | 32.9 | 3 / 3 / 3 | 1.000 | 0.767 |
| `n80` | 16 | 131.6 | 6 / 6 / 6 | 0.987 | 0.429 |
| `n200_delta0.5` | 1 | 3.3 | 3 / 3 / 3 | 1.000 | 0.906 |
| `n200_delta0.5` | 4 | 13.2 | 5 / 7 / 8 | 1.000 | 0.713 |
| `n200_delta0.5` | 16 | 52.6 | 8 / 8 / 8 | 0.929 | 0.355 |

**Rejections** (target statistic of the cell, then `fdr`; counts out of 11 for `n80` and 10 for `n200_delta0.5`):

| design | cell | statistic | width 1 | width 4 | width 16 | `fdr` 1 / 4 / 16 |
|---|---|---|---|---|---|---|
| `n80` | stretch e = 0.1 | `delta` | 10 | 4 | 0 | 5 / 4 / 1 |
| `n80` | rotation e = 0.5 | `angle` | 11 | 9 | 8 | 11 / 11 / 11 |
| `n80` | bend e = 0.25 | `shape` | 10 | 4 | 0 | 11 / 8 / 6 |
| `n200_delta0.5` | stretch e = 0.1 | `delta` | 2 | 0 | 0 | 2 / 0 / 0 |
| `n200_delta0.5` | rotation e = 0.5 | `angle` | 10 | 10 | 5 | 10 / 10 / 10 |
| `n200_delta0.5` | bend e = 0.25 | `shape` | 3 | 0 | 0 | 2 / 0 / 0 |

**The anchor** (`delta` / `angle` / `shape`):

| design | width 1 | width 4 | width 16 |
|---|---|---|---|
| `n80` | 0 / 0 / 1 | 0 / 1 / 0 | 0 / 0 / 0 |
| `n200_delta0.5` | 1 / 1 / 1 | 0 / 0 / 0 | 0 / 3 / 0 |

At `n200_delta0.5` and width 16, `angle` also rejected in 3 of 10 units of the stretch and of the bend, whose intended angle is zero and which share the anchor's datasets.

**Single units of the other designs** (one anchor unit per width, replicate 970; widths 1 / 4 / 16):

| design | rank | AUROC | capture | seconds per unit |
|---|---|---|---|---|
| `n200` (δ = 2.0) | 2 / 3 / 5 | 1.000 / 1.000 / 1.000 | 0.967 / 0.884 / 0.675 | 11 / 29 / 232 |
| `n500` (δ = 2.0) | 2 / 2 / 4 | 1.000 / 1.000 / 1.000 | 0.985 / 0.936 / 0.823 | 16 / 98 / 506 |
| `band_n320` (δ = 0.05) | 8 / 2 / 2 | 0.627 / 0.468 / 0.463 | 0.191 / 0.018 / 0.004 | 15 / 53 / 432 |
| δ = 0.05 at n = 80 | 2 / 2 / 2 | 0.540 / 0.556 / 0.544 | 0.026 / 0.011 / 0.004 | 9 / 15 / 63 |

The probe's own units took 6 / 8 / 30 s for `n80` and 6 / 15 / 200 s for `n200_delta0.5` (medians, 10 workers on 8 cores).

**What it suggests.**
- The share of the stage program inside the span falls as null features are added, and at δ = 2.0 it follows the features per sample across sample sizes: 0.985 at 1.3, 0.936 at 5.3, 0.884 at 13, 0.823 at 21, 0.767 at 33, 0.675 at 53 and 0.429 at 132.
- A weaker stage effect falls faster: 0.713 at 13 features per sample and 0.355 at 53 for δ = 0.5. At the band's δ = 0.05 the held-out AUROC is at chance by width 4.
- The selected rank rises with the width, from 2 to 6 at `n80` and from 3 to 8 at `n200_delta0.5`.
- Production's stretch and bend lose most of their power by width 4 and all of it by width 16. The rotation holds better.
- The per-feature test loses less on the rotation and the bend. At `n80` the stretch goes from 10 against 5 at width 1 to 4 against 4 at width 4.
- `angle` on null data at `n200_delta0.5` and width 16 (3 of 10) is above what a rate of 0.05 gives in about 1 run in 90. Probe 4 reads that cell alone.

### 4. The `angle` reading on null data at width 16

**Question.** Is the 3 of 10 of probe 3 an excess?

**Construction.** `n200_delta0.5`, the anchor only, at widths 1 and 16 on 48 fresh null datasets (replicates 100 to 147 of the same hash base), production as in probe 3 with the three patches, 199 permutations.

**Rejections** of 48 (`delta` / `angle` / `shape`): width 1, 1 / 1 / 1; width 16, 0 / 1 / 1. `fdr` read 2 and 3, the max-T scan 5 and 3, and the split test's total 3 and 1.

**The fit** at width 16: rank 7 / 8 / 8 (q25 / median / q75), mean held-out AUROC 0.932, mean capture 0.347. The observed null angle ran from 11° to 33° on the first 24 units, against 1° to 15° at width 1.

**What it suggests.** No excess: with probe 3, `angle` rejected 4 of 58 null datasets at this cell. The 3 of 10 is read as chance. The observed null angle is about twice as large at width 16 (median near 20° against 8°), which is the lost capture seen from the statistic's side.

### Feasibility of the fidelity fixture

`nix develop --command Rscript src/motco/simulations/fidelity_intersim.R --output-dir <scratch> --deltas 2 --p-dmps 0 --n-intersim 3` ran to completion on 2026-12-01 and wrote three replicates with a methylation differential rate of 0 and η² of 0.002–0.004. InterSIM accepts `p.DMP` = 0, so design D5's fixture can be generated from the committed script.

## Implementation log

### Cost changes (tasks 1.1–1.4, 2026-12-01)

- **Returned models never had feature names.** The per-repeat refits are fitted on `np.asarray(X)` (`pls.py`, before this change too), so `feature_names_in_` was never set on a returned model. Task 1.1, design D6a and the `plsda-nested-cv` delta were corrected to say the refits keep the full-input array; `tests/test_plsda_single_fit.py` compares every returned model with the replaced route's, `feature_names_in_` presence included.
- **Equal rows in the row space.** On 1,316 columns a constant group's path came out at 1.7e-15 after the QR, above `_PATH_TOLERANCE` (1e-15), so `angle` was available where the full columns mark it unavailable. `row_space_coordinates` gives rows equal in the input equal coordinates (design D6c amended); a closed trajectory and a constant group now match the full columns' availability.
- **Fast suite wall time** (`MOTCO_TEST_PERMS=99 pytest tests/ -m "not slow" -n 12`, BLAS pinned, quiet workstation): 142 s on `main` at `cf5bde4` (3,851 passed), 113 s after tasks 1.1–1.3 (3,893 passed, the 42 new tests included).

### The fidelity fixture (tasks 3.1–3.2, 2026-12-01)

- `nix develop --command Rscript src/motco/simulations/fidelity_intersim.R --output-dir <dir> --deltas 2 --p-dmps 0 --n-sample 500 --n-intersim 30 --seed 20260604` ran in 9 s (InterSIM 2.3.0, R 4.5.3) and was packed into `tests/data/intersim_null_copy_fixture.npz`. `diff_rate` is 0 in all 30 replicates of every block; η² averages 0.004. The swept fixture's sha256 is unchanged (`ef3d2c5b…`). The dev shell's hook created a `.venv` in the worktree on entry; it was removed.
- **A single copy is one draw.** Copy 1 of a widened dataset at n = 500 fell outside InterSIM's 2.5–97.5 % interval on `methylation_mean` (0.2136 against 0.2123–0.2145), as one of 24 statistics is expected to by chance. The replicate mean over the 15 copies of the dataset passes every statistic, so task 3.2 applies the committed criterion over the copies of one widened dataset instead of to one copy (wording amended). The direct sampler at zero indicators passes all 24 statistics at the committed 30 replicates.

### Local smoke (task 6.1, 2026-12-01)

Worktree `feat/feature-count-axis` (uncommitted, MOTCO 0.28.0) on the workstation, BLAS pinned to one thread, 10 workers beside a load of about 5. Every profile at every width, 2 replicates of every cell, 999 permutations: 350 units, 29 min wall for the runs (1,715 s). Then the nine merges (widths 4 and 16 with `--allow-unreproduced`) and `decide`.

**Outcome.** All 350 units completed: no failure and no failed planted fixed point in any design. All nine merges and `decide` ran. The decision reads `reproduction_failed`, as a smoke must: every one of the 728 differing core rows and 154 differing band rows is a count of 2 against the committed 200 or 500, no row is unresolved (936 and 198 compared), and the rows that agree are the unavailable `concat` arms.

**The width-1 units are the committed ones.** Two stronger checks on the same 2-replicate units:
- The unchanged parent drivers run with the changed package (`univariate_baseline_check.py run --profile stage_span`, `stage_effect_scaling_check.py run --profile band --designs band_n320`) wrote rate, paired and cell tables identical to the smoke's width-1 tables.
- The same parent drivers run from `main` at `cf5bde4` (MOTCO 0.27.0, before the three cost changes) wrote identical rate and paired tables and identical fit columns, and all 104 core records were identical field by field apart from the timings. The cost changes leave every number as it was on real units at 999 permutations; the old code took 369 s for what the new code ran in 101 s.

**Peak memory** (one anchor unit per design and width in its own process, `ru_maxrss`): 219–234 MB at width 1, 228–326 MB at width 4, and at width 16 275 MB (`n80`), 281 MB (`band_n80`), 397–401 MB (`n200`, `n200_delta0.5`), 510 MB (`band_n320`) and 691 MB (`n500`). The array requests 2G per task.

**Per-unit seconds** (median of the smoke's units; the fit is most of each unit, the scan at most 9 s) and the projection at the run's units:

| profile | design | width 1 | width 4 | width 16 | core-hours 1 / 4 / 16 |
|---|---|---|---|---|---|
| `core` | `n80` | 4.9 | 7.9 | 32.1 | 5.0 / 7.8 / 31.7 |
| `core` | `n200` | 5.8 | 15.5 | 158.0 | 5.8 / 13.7 / 144.9 |
| `core` | `n500` | 9.1 | 61.2 | 213.8 (controls) | 8.9 / 57.9 / 57.8 |
| `core` | `n200_delta0.5` | 5.9 | 16.7 | 170.1 | 5.8 / 14.9 / 148.5 |
| `band` | `band_n320` | 7.8 | 30.4 | 92.7 (controls) | 6.3 / 23.6 / 25.7 |
| `small` | `band_n80` | 4.2 | 6.2 | 14.3 | 1.2 / 1.7 / 4.0 |
| **all** | | | | | **33.1 / 119.7 / 412.5 = 565** |

The projection uses the smoke's mean seconds per design and width times the run's units, on a workstation at a load of about 15 during the runs. It replaces the proposal's estimate of about 900 core-hours made before the cost changes were measured at 999 permutations (the probe's 500 s for an `n500` unit at width 16 is 208 s here).

**Proposed for the cluster.**
- **Cap: 850 core-hours** (the projection × 1.5 for node speed and saturated nodes). If the width-1 arrays' recorded core-hours run above 1.5 × their 33-hour projection, the width-16 arrays wait for a new projection.
- **Memory: 2G per task** (`scripts/feature_count_array.sbatch`), about three times the largest peak.
- **Order:** width 1 of `core`, `band` and `small`; merge `core` and `band` at width 1 and check `reproduction.json`; only then widths 4 and 16. Shards sized so a task stays under 24 h (for example 200 shards for `core` at width 16, about 2 h each).
- **No lever needed:** every designed cell fits the cap, so D8's compute levers (fewer planted replicates at width 16, dropping `n500`'s width-16 controls) are not used.

**Amendments made during implementation** (all recorded above and in the artifacts): the returned models of `plsda_doubleCV` never carried feature names (task 1.1, D6a, the `plsda-nested-cv` delta); equal rows keep equal row-space coordinates (D6c); the copies of one widened dataset are the fidelity replicates (task 3.2); `merge --allow-unreproduced` lets a smoke merge widths 4 and 16 before a passing reproduction, and the accounting records it (D13's order otherwise enforced in code).

### Cluster run (task 6.2, 2026-12-01)

Approved by the user on 2026-12-01 (cap 850 core-hours, 2G per task, width 1 first). Branch `feat/feature-count-axis` pushed at `7d181e5`; on `ing` a clean worktree `/home1/tgonza/MOTCO-feature-count-run` at that commit, the main checkout's `.venv` symlinked (numpy 2.3.5, scipy 1.16.3, scikit-learn 1.8.0, pandas 2.3.3, Python 3.11.16), `PYTHONPATH` on the worktree's `src`, run root `run/` inside it. The change's test modules passed there serially on a compute node (278 passed; the venv has no pytest-xdist). The width-1 settings were written by `run --limit 0` on ing; the wide ones were written on the workstation and copied, their sha256 equal on both sides and their hashes equal to the workstation's builder.

- **Width 1.** Arrays 961981 (`core`, 100 shards), 962072 (`band`, 25), 962073 (`small`, 10), submitted 13:46. The 28 `core` tasks on `n2`–`n4` completed in about 42 min each; every task on `n1` (107: `core` 28–99 and all of `band` and `small`) hung in an NFS wait (`rpc_wait_bit_killable`, 9 s of CPU in 46 min, node load 113) and wrote nothing. They were cancelled and the same shard indices resubmitted with `--exclude=n1,n11` as 962117 (`core` 28–99), 962189 (`band`) and 962190 (`small`), all COMPLETED by 15:24. 16,600 units, no failed unit.
- **The gate passed.** `core`: 936 rate rows compared, 0 differing, 0 unresolved; paired 156 rows, 0 differing. `band`: 198 rate rows, 0 differing; paired 33, 0 differing. Recorded core-hours at width 1: 20.8 (`core`), 4.0 (`band`), 0.9 (`small`), 25.7 in all against the 33.1 projected, inside the 1.5× rule, so the wide arrays went ahead.
- **Widths 4 and 16.** Submitted after the gate with `--exclude=n1,n11`: 962224 (`core` w4, 100 shards, %80), 962225 (`band` w4, 25), 962226 (`small` w4, 5), 962227 (`core` w16, 200 shards, %100), 962228 (`band` w16, 25), 962229 (`small` w16, 10).
- **Completion.** Every wide array completed by 20:00 (500 tasks COMPLETED in all; the first 30 min of the 156 concurrent wide tasks were Python imports from the NFS venv, then every task computed). 45,800 units, none failed, 301.3 recorded core-hours (25.7 / 51.4 / 224.2 by width). Merges and `decide` on the ing login node: **`baseline_leads`**.
- **After the run.** `merge` gained `rank_table.csv` (`stage_effect_scaling_check.rank_rows`, descriptive) when the report needed the rotation's rank strata. The nine `merged.jsonl` files were copied to the workstation (sha256 equal); from them every committed rate, paired and cell table and the decision regenerate byte for byte, and the rank tables were written by the same code path. The records stay on ing in `/home1/tgonza/MOTCO-feature-count-run/run/`.
