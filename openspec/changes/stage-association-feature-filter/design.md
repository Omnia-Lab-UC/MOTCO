# Design

## Context

See proposal.md for the motivation. The facts the design rests on:

- **The test.** `RRPP` permutes the residuals of the reduced model (group + stage + covariates) and re-estimates `delta`, `angle` and `shape` per draw in a latent space that is fitted once, on the observed data, and held fixed across draws. The space is a stage-supervised PLS-DA whose rank is chosen by `plsda_doubleCV` with a floor of 2.
- **The cross-validation already nests two per-fit steps.** `nuisance` (each training set estimates its own covariate coefficients) and `sparsity` (every fit is a `SparsePLSDA`). Since 0.29.0 each inner fold is fitted once at the largest candidate rank and every lower rank is scored from its leading components.
- **The cores are shared.** `fit_pls_latent_space` serves the harness and `motco analyze`; it receives the joint features and the stage labels and, today, no group labels.
- **The units to read on exist.** The feature-count validation (item 30) ran production and the per-feature tests on 45,800 units at widths 1, 4 and 16 (16,600 / 16,600 / 12,600). Item 31 read three candidates on the same units; its committed tables hold `sparse_block`'s paired counts against the per-feature arms and, per cell, the share of units at the ladder's smallest keep fraction.
- **Where the sparse ladder's floor bound.** At width 16 that share is 0.77–1.00 on the eleven signal cells of `n200_delta0.5` and below 0.5 on the 22 signal cells of `n80` and `n200`.
- **The real-noise anchor exists.** The within-stage validation (item 20) read production on the SEA-AD astrocyte export (80 donors, two blocks of 5,000 features) at 1,000 label draws, with committed counts (`anchor`: 21 / 24 / 13 of 500).

**The probe** (2026-12-23; throwaway, in memory, plain Gaussian features, no MOTCO generator; not a result). n = 96 in two groups × three stages, 4,000 independent features of which 100 carry a stage program, stage-PLS at a fixed rank of 2 with no cross-validation, 199 draws, 500 null replicates (Monte Carlo band about 0.03–0.07).

| Filter | Null rates of `delta` / `angle` / `shape`, with and without a stage program |
|---|---|
| none | 0.058 / 0.042 / 0.068 and 0.038 / 0.052 / 0.072 |
| stage, adjusted for group, p < 0.05 | 0.052 / 0.074 / 0.052 and 0.030 / 0.050 / 0.058 |
| stage, adjusted for group, p < 0.01 | 0.048 / 0.052 / 0.048 and 0.040 / 0.062 / 0.044 |
| stage, adjusted for group, p < 0.001 | 0.044 / 0.068 / 0.048 and 0.051 / 0.042 / 0.060 |
| one-way stage, p < 0.01 | 0.042 / 0.056 / 0.042 and 0.040 / 0.066 / 0.052 |
| interaction, p < 0.01 | 0.378 / 0.492 / 0.622 and 0.384 / 0.502 / 0.542 |

- On a 25 % stage-effect scaling, `delta` read 0.43 unfiltered and 0.98 / 1.00 / 1.00 at the three levels.
- With no stage effect, the p < 0.001 cut kept four features on average and fewer than two in 50 of 500 datasets.
- With no stage effect, filtering once at p < 0.01 and then cross-validating gave a held-out stage AUROC of 0.971; filtering inside each training fold gave 0.494.

## Goals / Non-Goals

**Goals:**

- A filter that cannot be applied outside the fit: it lives in the estimator, so the cross-validation nests it without the caller doing anything.
- Outputs byte-identical when the option is absent, in the primitive, the harness and `motco analyze`.
- A validation that reuses the committed units, rules and readings, adds no new statistical rule, and decides from tables alone.
- A decision that answers four questions separately: size, leads at width, the cost at the reference width, and the preference against the sparse fit.

**Non-Goals:**

- Refitting the filter or the space inside permutation draws. Production does not refit the space per draw, and the size readings measure what that leaves.
- A proof that the filter is valid for the multivariate statistics. D1's argument is per feature; the validation reads the rest.
- A paired comparison with `sparse_block`. Its per-unit records are not committed, and it is not rerun.
- A recommendation for a cohort. The documentation states what was read at which features per sample.

## Decisions

### D1. The test is the reduced model's stage F test

Each feature is tested by the F test of the stage indicators in `feature ~ 1 + stage + adjustment`, where the adjustment columns are the group indicator and the covariates: the reduced trajectory model. Numerator degrees of freedom are the rank the stage indicators add, so repeated adjustment columns are harmless and a fold that holds one group loses only that column.

- **Why.** For one feature with Gaussian errors and no interaction, the reduced model's coefficients and residual sum of squares are complete and sufficient, and the interaction's share of that residual sum of squares is ancillary, so the two are independent (Basu). The stage F is a function of the first; the interaction F of the second. Freedman–Lane draws hold the reduced fit fixed and permute its residuals, so a selection that reads only the reduced fit and its residual variance is on the side the null conditions on.
- **What the argument does not cover.** Correlated features, non-Gaussian noise, and the fact that the PLS basis is fitted on the selected features and held fixed across draws. The validation reads these.
- **Alternative: the one-way stage test** (no adjustment). It is also a function of the reduced fit and held size in the probe. It was not chosen because with covariates it keeps features whose stage association is a covariate's.
- **Alternative: the interaction, stage within group, or any effect.** Each reads the tested term. The probe read 0.34–0.62 (interaction), 0.09–0.27 (any effect) and 0.16–0.23 (stage within group) on null data.
- **Alternative: a group filter.** Valid, and aimed at a constant offset, which `delta`, `angle` and `shape` ignore.
- **Alternative: moderated statistics or a trend test across stages.** Each is a different test with its own tuning; the grant names a p-value from a regression.

### D2. The filter is an estimator, and the estimator is a `PLSRegression`

`motco.stats.feature_filter.StageFilteredPLSDA(n_components, rule, level, *, groups=None, min_features=None, scale=True, …)` subclasses `PLSRegression` and overrides only `fit(X, y, adjustment=None)`:

1. test every feature on the rows given (`stage_association_test`, with `y`'s indicator columns as the stage indicators);
2. cut within each block with scikit-learn's `SelectFpr` (`p_value`) or `SelectFdr` (`fdr`), handed the computed statistics and p-values of the block's tested features;
3. apply the floor (D4);
4. call `PLSRegression.fit` on the kept columns;
5. write the fitted attributes at full width, zero at dropped features (`x_weights_`, `x_loadings_`, `x_rotations_`, `coef_`; the centring and scaling vectors take the training values at kept features and 0 and 1 elsewhere).

It adds `support_`, `statistics_`, `pvalues_`, `relaxed_` and `block_summary(groups)`. When every feature is kept, step 4 is the whole fit and the attributes are scikit-learn's own.

- **Why.** `transform`, `predict`, `x_rotations_` and the rest are inherited, so `LinearLatentMap.from_pls`, `calculate_vips`, `_leading_components`, attribution, the split test and span capture accept the model as they accept `SparsePLSDA`. No caller can filter once and cross-validate afterwards, because there is nothing to call but the fit.
- **Alternative: a scikit-learn `Pipeline` of a selector and a PLS.** It nests correctly but has no `x_rotations_` at full width; every consumer would need a branch.
- **Alternative: filter in `fit_pls_latent_space` before the cross-validation.** That is the optimistic AUROC of the probe.
- **Alternative: restrict the dataset's columns.** The record, the loadings and attribution would change width, and the per-fold refit would move to every caller.
- **Reuse.** The cut rules are scikit-learn's; the Benjamini–Hochberg step-up is not rewritten. `SparsePLSDA` is the model for the subclass and its tests.

### D3. The cut is per block, under two rules

`p_value` keeps p below the level; `fdr` keeps what Benjamini–Hochberg rejects at the level among the block's tested features. Block membership comes from the measured blocks, as for `sparsity`.

- **Why per block.** The grant filters "in each modality". Blocks differ a hundredfold in size and in signal density, and a joint step-up lets the largest block's nulls set every block's threshold.
- **Why both rules.** A raw p-value cut keeps `level × features` nulls by construction: at 850,000 CpGs and p < 0.05 that is 42,500. The `fdr` rule's kept set scales with the signal and not with the width. The grant names the first; the second is the form expected to matter at width.
- **Alternative: Storey's q-value as the cut.** It is Benjamini–Hochberg divided by π̂0, with a tuning parameter, and differs only where π̂0 is far below 1. π̂0 is recorded instead (D7).
- **Alternative: a level chosen by cross-validation.** It turns the level into a second tuning axis beside the rank; that is the sparse fit's design, already measured.

### D4. A floor on the kept features, not a stop

The estimator takes `min_features`. When the cut keeps fewer, it keeps the cut's features plus the tested features with the next smallest p-values, across blocks, up to the floor, and sets `relaxed_`. In `plsda_doubleCV` the floor is the largest candidate rank for every fit; `fit_pls_latent_space` passes the same floor to the final fit, or the forced rank when one is forced.

- **Why a floor.** The cross-validation fits every training fold at its largest candidate rank, so each fold needs that many features. In the probe the p < 0.001 cut kept fewer than two features in a tenth of the datasets without a stage effect.
- **Why one floor per analysis.** The kept set must not depend on the rank being scored, or one fit per inner fold (0.29.0) would no longer equal a separate fit at each rank.
- **This replaces the default stated during exploration** (stop when fewer than two features pass). A stop would drop exactly the weak-stage units from every size reading, which conditions the reading on the filter's outcome.
- **Alternative: clamp the candidate ranks to the kept count.** The candidates would differ between folds, and the modal-rank rule would compare unlike sets.
- **Consequence.** At a weak stage effect an arm can be relaxed in most units and then measures on about nineteen features. The share of relaxed units is recorded by design, width and arm.

### D5. Nesting in the cross-validation, and what the draws do

`plsda_doubleCV(..., feature_filter: FeatureFilterDesign | None = None)`, with `FeatureFilterDesign(rule, level, adjustment=None, feature_groups=None)` in the style of `NuisanceDesign` and `SparsityDesign`. Every fit builds a `StageFilteredPLSDA` and passes the training rows of `adjustment`. The inner loop keeps one fit per fold. `fit_plsda_model(..., feature_filter=)` fits the same estimator. The design is rejected with `nuisance` and with `sparsity`.

`fit_pls_latent_space` gains the adjustment rows as a keyword and builds the design from `integration_params["feature_filter"]`. The harness passes the group indicator; `motco analyze` passes the group indicator and the coded covariates (`build_covariate_matrix`).

- **The permutation draws refit nothing**, as in production. The observed data select the features and fit the basis; every draw is measured in that basis.
- **Alternative: refit the filter and the space per draw.** That is open item 5's requirement for a space that reads the group, at the cost of one cross-validation per draw. The filter reads no interaction, so the question is whether size holds without it, which is what the run reads.

### D6. What composes, what is rejected, what the other analyses read

- **Allowed with:** the rank floor, a forced rank, block selection (`layers`), covariates, the residual correction, within-stage draws, span capture, attribution, the split test, the interaction scan and the corrected estimates.
- **Rejected before any fit with:**
  - `sparsity`: two selections in one fit;
  - `block_weighting`: both weightings read a block's feature count or leading singular value, which the filter changes per fit;
  - latent adjustment: the order of residualizing and filtering is a choice nobody has measured;
  - `latent_coordinates` other than the scores: not adopted, and outside the run;
  - any integration method other than `pls`.
- **Attribution and the split test** take the fitted estimator, so their span is the filtered fit's, while they read every feature (the observed contrast, the total and the complement). This is `sparsity`'s behaviour. Neither has been validated on a filtered fit, and the API page says so.
- **The interaction scan and the corrected estimates** do not use the latent fit and are unchanged.

### D7. The record, and π̂0

The latent metadata gains `feature_filter`: the rule, the level, the floor, `relaxed`, and per block `tested`, `kept_by_cut`, `kept`, `expected_by_chance` (`p_value` only) and `pi0`. `motco analyze` writes that block after `latent` and `feature_filter.csv` (block, feature, statistic, p-value, kept).

- **π̂0** is `min(1, 2 × share of tested p-values above 0.5)`: Storey's estimator at λ = 0.5, fixed, with no smoothing and no bootstrap. It is a description of the block and decides nothing. At a weak stage signal it reads near 1 and says, before the test is run, that the block has little to select on.
- **Alternative: the smoothed or bootstrap π̂0.** Each adds a tuning choice to a number that decides nothing.

### D8. The simulated units and the judged arms

`scripts/stage_filter_check.py` builds, per profile and width, `feature_count_check.profile_settings(profile, width)`, required equal to the committed settings, and records one line per (unit, arm).

- **`baseline`** is `feature_count_check.evaluate_unit`, imported unchanged: production and the per-feature arms on the unit. Gate G1 compares its merged tables (`feature_count_check.merged_tables`) with the committed ones on every row.
- **The judged arms** (`filter_p0.05`, `filter_p0.01`, `filter_p0.001`, `filter_fdr`) are one evaluation each: the unit's dataset, production's evaluation parameters with `integration_params["feature_filter"]` added, span capture on, the unit's RRPP seed. Rejections follow the univariate baseline's rules (singles at p < 0.05; omnibus at minimum p ≤ 0.05 / 3).
- **The evaluation path is pinned.** `candidate_simulation_check.evaluate_unit` loops over its own arm names, so the filter arms cannot pass through it. The driver has its own evaluation function, and a test requires that with `weighted`'s integration settings it reproduces that driver's `weighted` record on a unit.
- **Alternative: read the baseline's kept records on `ing`.** They are not committed, and every earlier child reran its parent; the rerun costs about 300 core-hours by item 30's accounting.
- **Alternative: fewer arms.** The three levels are the grant's declared grid. They cost one fit each on a narrower matrix.

### D9. The reference arm and its second sample

`independent_p0.01` separates what the filter selects from the fact that it selects on the analysed sample.

- **The second sample.** Its reference features are `dispersion_diagnosis_check.independent_dataset(params, noise_rng=…)` on the unit's parameters without null copies: the unit's population, fresh noise. That function predates null copies and does not draw them. The copies' population does not depend on the dataset's drawn indicators (zero indicators, the reference's base means, the groups' noise scales), so the second sample's copies are the null-copy columns of `generate_semisynthetic_trajectory` at the unit's parameters with the seed replaced by the second sample's. The driver checks that the cell sizes equal the unit's.
- **The seed** is `dispersion_diagnosis_check.basis_seed(2045, design, replicate)`: base seed 2045 is used by no committed driver (2031–2044 are).
- **The arm.** The filter's test, cut and floor run once on the second sample (no PLS). The unit's pooled-standardized joint features are restricted to the kept columns, `fit_pls_latent_space` cross-validates and fits on them with no filter, and the result is handed to the evaluation as a prebuilt `latent=`, so the design, the statistics and the draws are the evaluator's own.
- **What it reads.** On control cells, whether selecting on the analysed sample moves size. On signal cells, what it buys or costs. And the nested AUROC of `filter_p0.01` beside an AUROC that involved no selection on the scored data.
- **One level.** The reference is a diagnostic; p < 0.01 is the grant's middle level.
- **Alternative: a caller-supplied kept set in the package.** It would add public surface for one diagnostic.

### D10. The real-noise anchor

The anchor reuses the within-stage validation's plasmode units through its builders, imported unchanged: `production_latent_space_check.build_plasmode_unit` on the anchor cell and `predictive_subspace_check.plasmode_production_params`, at replicates 0–999 of the `paper` stream, with the export read in place through `plasmode_check`'s contract and its files' sha256 in the settings.

- **Production's arm** is that run's `pls_cv` (rank 5, six covariates, `df`, unrestricted draws). Gate G2 compares its six counts with the committed `rate_table.csv`.
- **The filter arms** set `TrajectoryAnalysisParams.feature_filter` with the cross-validation on, at the plasmode's CV knobs. The filter is adjusted for the permuted sex label and the six covariates, so each draw has its own fit.
- **Judged by `judge_rates`** on six readings of 500 per arm: at most one above 34, none above 37.
- **A limit, not a veto**, by the decision of 2026-11-25. The reading decides whether open item 20's real-noise condition is met for the named arm on this export (D11, Migration Plan).
- **Where it runs.** The workstation, which holds the export; no sbatch array.
- **Alternative: the ADNI metabolomics anchor.** Its two blocks hold 298 features on 1,501 participants: more participants than features, which is not a wide-data reading.

### D11. The decision rule (rule version 1)

Every rule is an earlier run's, imported unchanged, on a per-arm view of the merged tables (`candidate_feature_count_check.arm_view`, `view_rates` and `per_feature_view`).

- **Gates.** G1 per profile-width before any arm is read there. G2 before any anchor reading.
- **Size.** `feature_count_check.size_reading` per arm and width: 36 readings of 500 (three statistics on two control cells of six designs), at most 3 above 34, none above 41; fewer than 450 available units fails the family.
- **The map.** `univariate_baseline_check.label_cells` against the admissible per-feature arms (`feature_count_check.arm_admissibility` on this run's baseline tables), at 0.025 / m with the 0.10 margin, m = signal cells × 4 judged arms: 132 at width 16 (33 cells), 212 at widths 1 and 4 (53 cells). Labels `filter_leads` | `baseline_leads` | `unresolved`.
- **Arm verdicts** per width: `not_run` | `size_excess` | `restores_leads` | `baseline_leads` | `unresolved`.
- **Run verdict** at width 16, in order: `reproduction_failed`, `filter_restores`, `size_excess` (every judged arm run), `baseline_leads` (every size-holding arm), `unresolved`.
- **The cost at 658 features.** Each arm against production, paired within unit on the omnibus, per signal cell at width 1, at 0.025 / 212 with the 0.10 margin (`production_latent_space_check.paired_p_values`). `costs` when production leads on any cell, else `no_cost`. A label, not a verdict.
- **The preference against `sparse_block`** at width 16:
  - comparable cells: signal cells with `keep_floor_share` below 0.5 in item 31's committed `candidate_cell_table.csv` (22 cells: `n80` and `n200`; `n200_delta0.5`'s eleven are left out);
  - `sparse_block`'s labels are rebuilt by `label_cells` from the committed `candidate_paired_table.csv` (its discordant counts) at 0.025 / 132, and the committed labels (at 0.025 / 99) are recorded beside them;
  - eligible arms: those reading `restores_leads` at width 16;
  - `filter_preferred` when an eligible arm leads at least one comparable cell and at least as many as `sparse_block`; `sparse_preferred` when `sparse_block` leads at least one and more than every eligible arm; `no_preference` otherwise; `not_compared` with no comparable cell;
  - the named arm leads the most comparable cells; ties go to the higher mean omnibus rate there, then to the order `filter_fdr`, `filter_p0.01`, `filter_p0.001`, `filter_p0.05`.
- **Why counts of led cells.** Each led cell is a paired, margin-qualified, Bonferroni-level lead over the per-feature test, so a count is not inflated by reading four arms. Parity goes to the filter because it is production at a smaller width: one fit, no ladder, no iteration cap.
- **Alternative: a per-cell test of the filter against `sparse_block`.** Without joint records it would be unpaired. The unpaired rate differences are recorded per comparable cell and judged by nothing.
- **Recorded, deciding nothing:** each arm against production at widths 4 and 16; `filter_p0.01` against `independent_p0.01`; each arm against its own width-1 units (`feature_count_check.width_pair_label`); the fit table; the anchor's labels.

### D12. Execution

- **Layout.** `run --profile core|band|small --width 1|4|16 --arms …`, `run --anchor`, `merge`, `decide`. Settings per profile-width and for the anchor, bound by hash, with the sha256 of each bound parent file. `--arms` and `--designs` are recorded outside the hash, so a later selection appends.
- **Tier 0, local.** A smoke of every profile, width and arm at 2 replicates per cell and 999 permutations, and 4 anchor draws per arm, with BLAS pinned in the shell. It records seconds per unit and peak memory per arm, design and width, and projects each tier.
- **Tier 1, `ing`.** Width 1: `baseline` and the four judged arms (16,600 units). G1 at width 1; the cost reading is complete.
- **Tier 2, `ing`.** Widths 4 and 16: `baseline` and the judged arms (29,200 units). G1 at each; size, map, verdicts and preference.
- **Tier 3, `ing`.** `independent_p0.01` at the three widths.
- **The anchor, workstation.** `preflight` (on replicates 0 and 500, production's cross-validated and forced calls reproduce the parent's committed `preflight.json`: rank 5, AUROC 0.635556, the statistics and the p-values), then 1,000 draws of five arms, then G2.
- **Approval.** Each tier launches on the user's approval of its projection and cap. The cluster runs from a clean worktree at a pushed revision, with `PYTHONPATH` on its `src`.

## Risks / Trade-offs

- **The size argument is per feature; the statistic is multivariate and the basis is estimated.** → The run reads size at three widths, on a weak stage effect (`band`, `small`) and on real noise, before any reading of power.
- **At a weak stage effect the cut is relaxed in most units.** → The share is recorded; an arm that restores nothing there is read as such, and the report names the stage signal below which the filter has nothing to select on.
- **Four judged arms invite picking the best.** → Every level is divided by the four arms, whatever was run, and the preference counts only margin-qualified leads.
- **The comparison with `sparse_block` is unpaired and covers 22 of 33 cells.** → The decision lists the eleven cells left out with their shares, and the report states that the preference says nothing at a stage effect of 0.5.
- **Null copies are independent of everything.** Real null features are correlated with real signal features. → The SEA-AD anchor is the one real-noise reading; the report states that it is two blocks at 125 features per donor and not the intended cohorts.
- **Attribution and the split test accept a filtered fit that no run has validated.** → The API page states it; neither is part of this run.
- **G1 needs the cluster's numerics.** → The baseline reruns on `ing`, where item 31 reproduced it; the anchor runs on the workstation, where item 20 ran.
- **Compute is unmeasured.** → Nothing launches before the smoke's projection is approved, and each tier has a cap.
- **`independent_dataset` was written for null designs without copies.** → The smoke runs the reference arm on a control and a signal cell of every design at every width before tier 3 is projected.

## Migration Plan

Nothing migrates: the option is absent everywhere, and every committed output regenerates byte for byte. What the documentation says after the run depends on the verdict.

- **In every case.** The report, the aggregates, a Done row and the run's account in `docs/history.md`; the option's definition, row and status line in `docs/api/analysis.md`; "Many null features" in `docs/measurement-visibility.md`; the "supervised feature screening" entry leaves On hold.
- **Whenever a judged arm holds size at every width.** The scope boundary of 2026-10-16 is narrowed: a stage filter inside the fit is permitted and opt-in; a filter on the tested term stays forbidden.
- **`filter_restores` with `filter_preferred`.** The documentation names the arm first for cohorts beyond the width production leads at. Open item 20 is shortened to what remains: the sparse fit at a weak stage effect, where its ladder bound, and real-noise size on the intended cohorts' blocks. With `anchor_excess` for the named arm, the real-noise condition stays open on SEA-AD as well.
- **`filter_restores` with `sparse_preferred` or `no_preference`.** Open item 20 keeps `sparse_block` as its candidate, with the filter's map beside it.
- **`baseline_leads` or `unresolved`.** The filter is documented as holding size and restoring nothing at width; open item 20 is unchanged.
- **`size_excess`.** The scope boundary keeps its sentence with the measured excess cited, and the option's status line reads not adopted.
- **`reproduction_failed`.** Nothing is read; the mismatch is reported.
- **No default changes under any verdict.**

Rollback is deleting the option's use: no stored record depends on it.

## Open Questions

- **The caps.** Each tier's cap is set from the smoke's projection.
- **Whether tier 3 runs at every width.** The reference arm is recorded; if its projection is large the user may limit it to widths 1 and 16.
- **The report's date** is the date `decide` runs.
