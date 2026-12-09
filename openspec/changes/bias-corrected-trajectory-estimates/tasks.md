# Tasks

## 1. The estimator (`motco.stats.corrected`)

- [x] 1.1 Add `src/motco/stats/corrected.py` with `ls_mean_gram` and its result type (design D1, D2): the Gram of the LS means, the noise excess, and the traces in sorted label order, for no strata or any labels. Validate before any estimate: finite inputs, matching rows, a full-rank model, the number of labels, and a solvable trace system. Verify in `tests/test_corrected_estimates.py` that:
  - the Gram, the pooled trace and the excess match direct computation (1e-10), and noise-free data give a zero excess;
  - one stratum reproduces the pooled result (1e-12), and the group and cell systems match their defining equations;
  - the functions equal `scripts/bias_corrected_trajectory_precheck.py`'s on a generated dataset, with and without group strata (1e-12);
  - at a fixed seed the corrected Gram's mean over 2,000 Gaussian datasets is within 4 standard errors of the population Gram's, under one covariance and, with group strata, under a second group's SD doubled;
  - every validation error raises with its message.
- [x] 1.2 Add `gram_statistics` and its result type (design D3): both path lengths, their signed difference, `delta`, the unclipped cosine, `angle` and `shape`, with the counts of zeroed steps, the clipped flag and the projected flag. Verify in the same file that:
  - on the uncorrected Gram, `delta`, `angle` and `shape` equal `estimate_difference(..., orientation_estimator="net_displacement")` within 1e-8 relative, 1e-4° and 1e-6, on a three-stage and a four-stage design;
  - the statistics are unchanged under one orthogonal transform and one shift of the features;
  - a negative step, a cosine above 1, a non-positive net displacement, an indefinite configuration and a configuration without energy each take the stated reading and set its count or flag;
  - a contrast of three groups raises.
- [x] 1.3 Add the closed-form delete-one jackknife (design D4): every delete-one corrected Gram under no strata, group strata and cell strata, and the stratified standard error. Raise for a cell under three samples and for a row of leverage 1. Verify that:
  - the delete-one corrected Gram matrices equal brute-force refits (1e-10) on the saturated model and on a model with a numeric and a categorical covariate, under each of the three strata;
  - the standard error equals the stratified formula applied to the brute-force values;
  - both errors raise with their messages, before any estimate.
- [x] 1.4 Add the noise's effective degrees of freedom (design D5): from the squared inner products of distinct residual rows, each row scaled by its stratum's trace, with the residual-maker's entries accounted for, kept between 1 and the residual degrees of freedom. Verify that:
  - at a fixed seed its mean over 200 datasets is within 10 % of 8 for a covariance of effective rank 8, and within 15 % of 50 for an identity covariance on 50 features, on the saturated model and with two covariates;
  - it equals the residual degrees of freedom for 80 rows on 5,000 isotropic features;
  - it is unchanged when the outcome is multiplied by a constant (1e-10), and with group strata when the second group's rows are multiplied by 2 (within 2 %).
- [x] 1.5 Add `estimate_corrected_difference` and its result type with `to_dict()` (design D1, D5, D6): the uncorrected and corrected statistics, the resolution of every squared net displacement and squared step against the floor, the unresolved reasons, the symmetric intervals and the angle's split interval. Verify that:
  - each symmetric interval equals its definition from the jackknife standard error, at levels 0.95 and 0.90, with the clamps at zero and `delta`'s absolute-value interval;
  - the angle's interval equals its definition from the corrected and uncorrected cosines, the standard error and ν̂, on a worked case (0.70, 0.64, 0.05, 8) and on a generated dataset;
  - it tends to the symmetric interval as ν̂ grows, and equals it when the correction does not raise the cosine;
  - a corrected cosine above 1 gives an angle of 0° with a lower bound of 0° and a positive upper bound;
  - an unresolved net displacement leaves the angle without a corrected value or interval and names the group; an unresolved step does the same for the path lengths, their difference, `delta` and `shape` and leaves a resolved angle reported;
  - the squared lengths, their standard errors and ratios, the floor and the uncorrected statistics are present whatever is resolved;
  - two runs on the same inputs return identical numbers, the mapping serializes to JSON with nulls for unresolved values, and it has no p-value key;
  - an invalid level raises.
- [x] 1.6 Export the three functions and their result types from `motco.stats` and document them in `docs/api/sd.md` under a new "Bias-corrected estimates in the full feature space" heading, with the formula, the three traces, the resolution rule and the statement that they measure and do not test. Verify in `tests/test_corrected_estimates.py` that each symbol imported from `motco.stats` is the object imported from `motco.stats.corrected` (as `tests/test_interaction_scan.py` does for the scan), and with `uv run mkdocs build --strict`.

## 2. The analysis option and the CLI

- [x] 2.1 Add `TrajectoryAnalysisParams.corrected_estimates` (`None` | `pooled` | `group` | `cell`), omitted from `to_dict()` while `None` (design D7). Reject before any fitting: an unknown value, the setting with `orientation_estimator="pc1"`, and a group × stage cell of fewer than three samples. Verify in `tests/test_analysis_corrected_estimates.py` that each rejection raises `TrajectoryAnalysisError` with a message naming the setting, and that `to_dict()` carries the key only when set.
- [x] 2.2 Compute the block from `_trajectory_inputs`' features, full model, LS-mean rows and contrast, with the strata of the setting, and write it into the record after `measurement`, `span_split` and `interaction_scan` (design D7). Verify in the same file that:
  - the block equals `estimate_corrected_difference(...).to_dict()` on those inputs, with six covariates and under each of the three settings;
  - with the setting on, the latent scores, loadings, rank, statistics, p-values, null summary, stage means and any split-test, scan and attribution output equal those of the analysis without it;
  - the block is complete with zero permutations and carries no p-value;
  - with `block_weighting="equal_variance"` the block is computed on the weighted features and names the metric;
  - with latent adjustment `stage` the block equals the one without it;
  - an analysis whose weakest stage step is unresolved records the unresolved statistics with their reasons.
- [x] 2.3 Verify that the committed identity fixtures pass unchanged without the setting: `tests/test_analysis_identity.py`, `tests/test_latent_adjustment.py`, `tests/test_analysis.py::test_matches_harness_*` and `tests/test_committed_config_identity.py`.
- [x] 2.4 Add `motco analyze --corrected-estimates {pooled,group,cell}` with its two summary lines, and regenerate `docs/api/cli.md` from `--help`. Verify in `tests/test_analysis_cli.py` that the flag writes the block, that its absence leaves every written file equal to the output without it, that a rejected combination exits with the analysis's message, and that the help text states that the estimates measure and do not test.
- [x] 2.5 Document the option and the record block in `docs/api/analysis.md`, add its row to the opt-in options table and the module's bullet under "Trajectory statistics" in `AGENTS.md`, bump `__version__` to the next minor version and add the `CHANGELOG.md` entry (package changes only). Verify with `uv run mkdocs build --strict` and `tests/test_release_notes.py`.

## 3. The validation driver

- [x] 3.1 Add `scripts/corrected_estimates_check.py` with its settings (design D8): rule version 1, base seed 2044, the families and their designs, cells and replicate counts, and the sha256 of the pre-check's `cell_table.csv`, of the latent-space comparison's settings and, for `real_noise`, of each export file as its parent's committed settings bind them. `settings.json` is written with its hash, and a resume or merge under other settings exits naming the keys. Verify in `tests/test_corrected_estimates_check.py` that the unit counts are 4,400, 16,800, 9,000, 4,000, 1,000 and 6,000 for `simulation` and 500 and 2,000 for `real_noise`, that no fresh unit's seed equals a seed of the comparison or the pre-check, and that a changed bound file is refused by name.
- [x] 3.2 Implement the simulated unit (design D8): the dataset of its family, `concat` features through its scalers, the truth from the population stage means through the same scalers, and the three traces through `estimate_corrected_difference`, with the uncorrected statistics checked against the harness's within the pre-check's identity tolerances. In `covariates`, build the unit with `covariate_type_i_check`'s functions and read it with and without the covariate columns. In `width`, keep the design's name and seeds. Verify on small units that a record holds seeds, truth and statistics only; that a `width` unit's reference features are its `equal` unit's byte for byte; that a `covariates` unit's two readings share one feature matrix; and that a failing unit is recorded and the shard continues.
- [x] 3.3 Implement the real-noise unit (design D8): SEA-AD through `plasmode_check`'s loader, configuration and within-stage label permutation, and ADNI through `adni_anchor_check`'s contract and units at their seeds, with the null as truth. Verify with the parents' synthetic test exports that the unit's participants and labels equal the ADNI anchor's unit of the same design point and replicate, that a changed export file is refused by name, and that no record or table holds a donor identifier, a label vector or a donor-level value.
- [x] 3.4 Implement `run` (shards, resume of complete units, `--reps` for a smoke) and `merge` (accounting, the estimate table with one row per family, design, cell, trace and statistic, and for `simulation` the rebuilt pre-check table with `reproduction.json`). Verify that a resumed run skips recorded units, that a missing or duplicated unit appears in the accounting, and that the rebuilt table equals the committed one on the pre-check's own records.
- [x] 3.5 Implement `decide` (design D9) as pure functions over the merged tables: reproduction, measurement, coverage per trace and family through `judge_rates`, usefulness, the labels, the verdict with its consequence, and the descriptive tables. Verify with constructed tables every path: `reproduction_failed`, an incomplete profile, `no_measurement` naming the cell and condition, each of the four trace labels, each verdict, a reading set aside below 100 resolved units, and a trace tabulated outside its families without entering its label.
- [x] 3.6 Add the driver's row to the validation drivers table in `AGENTS.md`. Verify with the pre-commit gate (`ruff`, `mypy`, the fast tests).

## 4. Runs and report

- [x] 4.1 Run a local smoke of every family and both exports (`--reps` small) with the BLAS threads pinned in the shell. Record in `notes.md` the seconds per unit by family, the projected core-hours, and the worker count for the full run, leaving threads free for other sessions.
- [x] 4.2 Run the `simulation` profile's `reproduction` block and merge it. Verify that `reproduction.json` reports the committed table rebuilt byte for byte before any other family is run.
- [x] 4.3 Run the other five `simulation` families and merge. Verify that the accounting reports every unit complete, and record any failed unit with its error in `notes.md`.
- [x] 4.4 Run the `real_noise` profile on this workstation's copies of both exports and merge. Verify that every export file's sha256 matched and that the accounting is complete.
- [x] 4.5 Run `decide`, then commit aggregates only under `results/corrected-estimates-<date>/`: the settings, the estimate tables, the accounting, `reproduction.json`, the decision and `PROVENANCE.txt`. Write `docs/reports/corrected-estimates-<date>.md` with the verdict and its consequence, each trace's label, each criterion's readings, the resolved shares by family and width, the three traces' widths side by side, and the limits of the real-noise reading. Verify that the report's numbers equal the committed tables'.
- [x] 4.6 Write the "Measuring in the full feature space" section of `docs/measurement-visibility.md` (spec `latent-space-metric-compatibility`), apply the verdict's consequence in `docs/roadmap.md` (open item 3, and open items 5 and 17 where they cite it), and add the report to the navigation in `mkdocs.yml`. Verify with the pre-commit gate and `uv run mkdocs build --strict`.

## Workflow follow-up

- Archive the change and sync its specs after the report is merged.
- A case study that reports the block does so in its own repository, pinning this release, and only under a trace the decision labels `validated`.
