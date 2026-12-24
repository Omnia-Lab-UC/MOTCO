# Proposal

## Why

The grant proposal behind MOTCO declares feature filtering as a benchmarked pipeline variant (Fondecyt Iniciación 2026, D.2.4): no filtering against keeping each modality's features with a significant association with the phenotype of interest at p < α, α = 0.001, 0.01, 0.05, with the result setting the pipeline for the real cohorts. It is neither implemented nor benchmarked.

- **The real cohorts need a narrower space.** ADNI's three-block design has 191 participants on about 850,000 CpGs, 49,386 expression probe sets and 7,008 aptamers. Production led the per-feature test on no signal cell at 33 or more features per sample (item 30, `baseline_leads`). The only route the roadmap permits today is a label-blind cut upstream.
- **The roadmap forbids every supervised filter** (scope boundary of 2026-10-16: it "would bias the null unless repeated inside every permutation"). That is stricter than the argument supports. The Freedman–Lane null holds the reduced model's fitted values fixed and permutes its residuals, so a filter computed from the reduced fit (stage, group, covariates) and the residual variance is on the side the null conditions on. A filter that reads the group × stage interaction is not.
- **A probe agrees** (2026-12-23, design.md; plain Gaussian features, not the generator, and not a result). On null data a stage filter at each of the grant's three levels left `delta`, `angle` and `shape` at 0.030–0.074 where no filter read 0.038–0.072, with a stage program and without one. A filter on the interaction read 0.38–0.62. On a 25 % stage-effect scaling at 42 features per sample the stage filter took `delta` from 0.43 to 0.98–1.00.
- **The overfitting is in the cross-validation, not in the test.** With no stage effect anywhere, filtering once and then cross-validating gave a held-out stage AUROC of 0.971; filtering inside each training fold gave 0.494. The roadmap places a cohort by that AUROC, so the filter has to be refitted in every fit of the cross-validation. By the scope boundary's own criterion (a step belongs in MOTCO when it touches the model) that puts it in the package, not upstream.
- **Sparse stage-PLS already occupies this place.** `sparse_block` restores leads at 16 times the reference features (item 31, `candidate_restores`) and waits on a rule (open item 20). A filter followed by the dense fit is production at a smaller width; the sparse fit changes the estimator. This change reads the two on the same cells and says which one the documentation recommends.

## What Changes

- **An opt-in stage-association filter** (MOTCO 0.31.0; `motco.stats.feature_filter`). Each feature is tested for association with stage, adjusted for the other terms of the reduced trajectory model (group and covariates), on the rows being fitted. Two cut rules, applied per block:
  - `p_value`: keep p below the level (the grant's rule, at any level);
  - `fdr`: keep the features a Benjamini–Hochberg cut at the level keeps within the block.
- **The filter is refitted in every fit.** A `PLSRegression` subclass tests the features on its own training rows, fits scikit-learn's PLS on the kept columns and exposes the fitted surface at full width, zero at dropped features. Every fit of `plsda_doubleCV` (inner folds, outer folds, per-repeat refits) and the final fit therefore filters on its own rows, and every consumer of a fitted PLS model accepts it.
- **A floor instead of a stop.** A fit whose cut keeps fewer features than the largest rank the cross-validation may fit keeps the strongest associations up to that number, and says so. Every fit of one analysis shares the floor, so the kept features never depend on the rank being scored.
- **Harness and real-data settings.** `integration_params["feature_filter"]` (`{"rule", "level"}`, `pls` only); `TrajectoryAnalysisParams.feature_filter`; `motco analyze --feature-filter {p_value,fdr} --feature-filter-level L`. Byte-identical when absent.
- **What it records.** Per block: the features tested, kept and, under `p_value`, expected by chance; whether the cut was relaxed; and π̂0, Storey's estimate of the share of features with no stage association at λ = 0.5, as a description that decides nothing. `motco analyze` also writes each feature's statistic, p-value and whether it was kept.
- **What it leaves alone.** The interaction scan and the corrected estimates do not use the latent fit and are unchanged. Attribution and the split test still read every feature; the span they read it against is the filtered fit's, as under `sparsity`. No default changes.
- **A validation driver** (`scripts/stage_filter_check.py`; `run` | `merge` | `decide`; sbatch array beside it). Every simulated unit is a unit of the feature-count validation at widths 1, 4 and 16, at its design name, dataset seed and RRPP seed.
  - **Judged arms:** `filter_p0.05`, `filter_p0.01`, `filter_p0.001` and `filter_fdr` (level 0.05), each its own cross-validated fit.
  - **`baseline`** is that validation's unit, imported unchanged, and must reproduce its committed tables at every width (gate G1).
  - **A reference arm, recorded:** `independent_p0.01` filters on a second sample of the unit's population and analyses the unit on the kept features, so what selecting on the analysed sample changes is read within unit.
  - **A real-noise anchor:** the SEA-AD astrocyte anchor of the within-stage validation (item 20; 1,000 label draws at 125 features per donor), where production's arm must reproduce its committed counts (gate G2).
- **A predeclared decision** (`stage_filter_decision.json`, rule version 1):
  - **Size** per arm and width on the controls, by the rule item 31 used.
  - **The map** per arm and width against the per-feature test, by the rule item 31 used, at a level divided over the four judged arms; each arm's verdict at width 16 is `not_run` | `size_excess` | `restores_leads` | `baseline_leads` | `unresolved`.
  - **The run's verdict:** `reproduction_failed` | `filter_restores` | `baseline_leads` | `unresolved` | `size_excess`.
  - **The named risk:** each arm against production on the same units at 658 features, labelled `costs` or `no_cost`.
  - **The preference against `sparse_block`:** `filter_preferred` | `sparse_preferred` | `no_preference` | `not_compared`, from the cells each leads at width 16 under one level, on the designs where the sparse ladder's floor did not bind. At parity the filter is preferred, as the simpler fit.
  - **The anchor:** `anchor_holds` | `anchor_excess` per arm, a recorded limit and not a veto (the decision of 2026-11-25).
- **Documentation and records.** A dated report `docs/reports/stage-filter-<date>.md`; aggregates under `results/stage-filter-<date>/`; the roadmap's scope boundary, open item 20 and the "supervised feature screening" entry under On hold; `docs/measurement-visibility.md` ("Many null features"); the API pages; `AGENTS.md`; `CHANGELOG.md`.

**Non-goals.**
- **Filters on the tested term.** The interaction, stage within group, and any-effect tests are circular unless the selection is repeated and the space refitted in every draw (open item 5's requirement).
- **A group filter.** It is valid and aimed at a constant offset between the groups, which the statistics ignore.
- **Composition with `sparsity`, `block_weighting`, latent adjustment and the non-score latent coordinates.** Each is rejected with the filter before any fit.
- **A cross-validated level, moderated statistics, Storey's q-value as a cut, a trend test across stages, multivariate selectors** (lasso, elastic net, random forests) **and cross-block partner rules.**
- **A caller-supplied feature list in the package.** The reference arm restricts the joint features in the driver.
- **A deeper ladder for `sparse_block`.** Its committed readings are compared where its floor did not bind.
- **Label-blind filtering and aggregation.** They stay upstream, and the generator cannot judge them: its null copies differ from the reference features only by the planted signal.
- **The intended cohorts.** No ADNI or ROSMAP block is read, and nothing changes in `adni_multiomics`.

## Capabilities

### New Capabilities
- `stage-association-feature-filter`: the per-feature stage-association test, the two cut rules and their per-block application, the estimator that refits the filter in every fit and exposes the PLS surface at full width, what it records per block, and its rejections.
- `stage-filter-validation`: the judged reading of the filter on the feature-count validation's units and on the SEA-AD anchor. It covers the arms and how each is built, the shared datasets and seeds, the two reproductions, size and the map per arm, the verdicts, the cost at the reference width, the preference against the sparse fit, the reference arms and the dated report.

### Modified Capabilities
- `plsda-nested-cv`: with a filter design, every fit of the double cross-validation filters on its own training rows. Outputs are byte-identical without one.
- `simulation-evaluation-harness`: the PLS space accepts the filter setting, records it only when set and rejects it with other methods and with the settings it does not compose with.
- `real-data-trajectory-analysis`: the analysis offers the setting, records it only when set, and `motco analyze` exposes it.
- `module-contracts`: `motco.stats.feature_filter` exposes its public symbols, also from the flat `motco.stats` namespace.
- `latent-space-metric-compatibility`: the measurement-visibility documentation states what the filter reads at many null features, its limits, and where supervised filtering is permitted.

## Impact

- **Code:** `src/motco/stats/feature_filter.py` (new) and `src/motco/stats/__init__.py`; `src/motco/stats/pls.py` (the `feature_filter` keyword and its fits); `src/motco/simulations/evaluation.py` (reading and validating the key, the adjustment columns, metadata, rejections); `src/motco/analysis.py` (the setting, `to_dict`, the record block); `src/motco/cli.py`; `src/motco/__init__.py` and `CHANGELOG.md` (0.31.0).
- **Scripts:** `scripts/stage_filter_check.py` and `scripts/stage_filter_array.sbatch`. They import unchanged `feature_count_check` (settings, the unit, the tables, the size and width rules), `candidate_feature_count_check` (the per-arm views), `univariate_baseline_check` (rules, pairs, labels), `dispersion_diagnosis_check` (the second sample and its seed), `within_stage_permutation_check`, `production_latent_space_check`, `predictive_subspace_check` and `plasmode_check` (the SEA-AD units, their parameters and the export contract) and `stage_span_paper_grade_decision` (`judge_rates`).
- **Committed parents bound by sha256:** under `results/feature-count-2026-12-01/`, each profile-width's `settings.json`, `rate_table.csv` and `paired_table.csv`; under `results/candidate-feature-count-2026-12-02/`, the decision and the width-16 `candidate_paired_table.csv` and `candidate_cell_table.csv`; under `results/within-stage-permutation-2026-11-16/plasmode/`, `settings.json`, `preflight.json` and `rate_table.csv`; and the files those runs bound.
- **Tests:** `tests/test_feature_filter.py`, `tests/test_plsda_feature_filter.py`, `tests/test_filtered_latent_space.py`, `tests/test_analysis_feature_filter.py`, `tests/test_stage_filter_check.py`. Every committed identity fixture must pass unchanged.
- **Dependencies:** none added. The cut rules are scikit-learn's `SelectFpr` and `SelectFdr`.
- **Compute:** not measured. A filter arm tests every feature once per fit and fits PLS on the kept columns, so it should cost less than a production fit at the same width, but no timing exists. The baseline alone took about 300 core-hours on `ing` in item 31. A local smoke gives the projection, and each tier launches on the user's approval with a cap. The SEA-AD anchor runs on the workstation that holds the export.
- **Compatibility:** every committed configuration, fixture, record and report is unchanged; the setting is absent everywhere. The parents' committed files are read, hashed and refused by name if changed.
