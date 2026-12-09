# Real-Data Trajectory Analysis

`motco.analysis` runs the production measurement on your
own data: pooled per-feature standardization, a stage-supervised PLS-DA latent
space with the double-CV rank rule, `delta` / `angle` / `shape` between two
groups in that space with the net-displacement orientation estimator, and RRPP
p-values. `analyze_trajectories` is the Python entry point and `motco analyze`
the command-line one; both write the same analysis artifact.

Use this entry point rather than assembling `motco plsr` + `motco de` by hand.
Those commands are a different pipeline: they skip the M-value contract, choose
the rank without the parsimony tie-break, measure `angle` with PC1 by default,
and record neither the selected rank, the null summary nor the spectrum.

## Input contract

- **Blocks.** One or more named omic blocks, each a samples × features table
  with string feature names. Blocks are concatenated in the order you declare
  them, and every joint feature is named `"{block}__{feature}"`. Rows must equal
  the metadata's sample ids in the same order; every block needs at least one
  feature and only finite values.
- **Units.** Each block declares a unit transform: `identity` (the default) or
  `beta_to_mvalue` (the logit of methylation beta values; values must lie in
  the open interval (0, 1)). **MOTCO does not normalize counts, filter features
  or impute values.** Supply blocks in the continuous units you want measured,
  for example log-normalized pseudobulk expression. The record states each
  block's declared units.
- **Metadata.** A sample-id column, a group column with exactly two labels and
  a stage column, all named by you. Every group × stage cell must be observed.
- **Stage order.** Required and explicit. Net displacement runs from the first
  to the last declared stage, and `shape`, the spectrum and every table follow
  this order. Stage order is never inferred by sorting labels, because
  `High` < `Intermediate` < `Low` alphabetically. Group order is optional and
  defaults to the labels sorted as strings.
- **Covariates (optional).** `covariate_cols` names metadata columns, in model
  order; see [Covariates](#covariates).

Violations raise `TrajectoryAnalysisError` (a `ValueError`) naming the block,
labels or cell at fault.

## What is measured and recorded

The latent space is fitted once on all samples, with the rank chosen by double
cross-validation (the modal rank across outer repeats, the smaller rank winning
ties) from the candidate ranks at or above the **rank floor**, `min_components=2`
by default (CLI `--min-components`), so `angle` and `shape` are measured in a
space of at least two dimensions. `min_components=1` restores the unfloored
0.9.0 rule and reproduces every 0.9.0 record and table byte for byte; a floor
below 1 is rejected before anything is fitted. The CV defaults are the ones the
operating studies ran: `cv2_splits=4`, `cv1_splits=3`, `n_repeats=5`,
`max_components=20`, `random_state=1203`, each clamped to what the smallest
stage can support (`max_components` to at least the floor plus one; a sample
that cannot satisfy the floor is an error naming the counts). `forced_components`
fixes the rank and skips cross-validation for the dimensionality sensitivity
analysis, ignoring the floor; the record then says `component_selection: "forced"`.

`record` (written as `result.json`) holds:

| Key | Contents |
| --- | --- |
| `statistics`, `p_values` | `delta`, `angle`, `shape` and their RRPP p-values (`shape` is `null` with two stages) |
| `null_summary` | per statistic: retained draws, mean, sd, 50/90/95/99 % quantiles of the permutation null |
| `config_spectrum` | eigenspectrum of the latent stage-mean configuration, pooled and per group, plus the permutation eigengap summary |
| `latent` | `selected_lv`, `component_selection`, CV settings (`min_components` beside them when the floor is above 1, `block_weighting` when set, `sparsity` and `selected_keep_fraction` when set), `cv_mean_auroc`, feature counts, `feature_order_signature` |
| `sparsity` | only with [sparse stage-PLS](#sparse-stage-pls): the scope, the ladder, the selected keep fraction and, per component, the support size per block |
| `design` | group and ordered stage levels, cell sizes per group × stage, contrast, analysed sample count |
| `covariates` | only when covariates are declared: names, kinds, factor levels and reference levels, design columns, the LS-mean reference row, missing policy, dropped samples, coefficients per latent component |
| `latent_adjustment` | only with a [latent adjustment](#latent-adjustment): the conditioning, the covariates and design columns, the residual degrees of freedom and the per-feature partial R² summary |
| `blocks` | each block's name, feature count, transform and units |
| `block_weighting` | only with a [block weighting](#block-weighting): the kind and each block's name, fitted weight and feature count |
| `measurement` | orientation estimator, selected rank, the [predictive-subspace coordinates](#predictive-subspace-coordinates) and their measured dimension when set, permutations, seed, the [residual correction](#residual-correction) when one was applied, the [permutation strata](#within-stage-permutation) when set, runtime |
| `span_split` | only with the [split interaction test](#split-interaction-test): per part (`total`, `span`, `complement`) the dimension, interaction and residual sums of squares, degrees of freedom, pseudo-F and, with permutations, the pseudo-F and interaction-SS p-values; the in-span share, the residual correction, permutations, seed and `draws_match_rrpp` |
| `interaction_scan` | only with the [per-feature interaction scan](#per-feature-interaction-scan): feature and degenerate counts, df, the maximum F with its feature and block and, with permutations, the global p-value, the hits at adjusted p ≤ 0.05 (block, feature, F, adjusted p, by F), per block the hit count and the share of null maxima, and `draws_match_rrpp`; permutations, seed and residual correction. [By block](#by-block) it also gives `combination`, `n_blocks_tested` and per block the maximum F with its feature and the block's own p-value |
| `corrected_estimates` | only with the [bias-corrected estimates](#bias-corrected-full-space-estimates): the trace setting, the metric, the groups in the contrast's order, feature and sample counts, each trace with its stratum and sample count, the noise's effective degrees of freedom, the level and the resolution floor; per group the path length, the squared net displacement (with its noise term) and the squared stage steps, each with its standard error and resolution ratio; for the signed path-length difference, `delta`, `angle` and `shape` the uncorrected value, the corrected value, `resolved`, the reason when not, and the interval; the counts of zeroed, clipped and projected readings. No p-value |
| `params`, `software` | resolved parameters; MOTCO, numpy, scipy, scikit-learn, pandas and Python versions |
| `attribution` | the compact attribution record, or a `not_requested` marker |

The selected rank sits beside the `angle` result because orientation is only
interpretable relative to the space it was measured in. The null summary shows
how wide the observed statistic's own null was, and the relative eigengap in the
spectrum indicates whether a group's orientation is resolvable at all. The space
sees a group difference only through its component inside the fitted span, so a
non-rejection of `angle` or `shape` means no detectable difference inside the
stage-supervised span, not the same direction or shape in feature space; see
[Measurement visibility](../measurement-visibility.md).

**The floor guarantees two dimensions, not a second axis with signal.** Under
the unfloored rule a weak stage signal makes every candidate rank tie near an
AUROC of 0.5 and parsimony selects rank 1, where the two groups' orientations
are parallel or antiparallel by construction, `angle` is 0° or 180°, its RRPP
null is a two-point distribution, and collinear stage means carry no bend for
`shape`; both SEA-AD cohorts selected rank 1. With the floor, when the stage
signal supports one component the second is the best of the remaining
candidates, and `angle`'s null widens accordingly. Read the record's
`config_spectrum` relative eigengap and `null_summary.angle` together: they say
how resolvable orientation is in each analysis. The floor holds size and
defines `angle` and `shape`; it does not make them powerful
([report](../reports/rank-floor-2026-10-23.md), `adopt_floor`).

## Options at a glance

Every option below is off by default. An invalid value is rejected before
anything is fitted, an unset option is omitted from the record, and without it
every output is identical to the release before the option existed
(`tests/test_analysis_identity.py` and each option's own test file pin that).

| Option | CLI | Since | Status |
| --- | --- | --- | --- |
| [Covariates](#covariates) | `--covariate`, `--categorical-covariate`, `--missing-covariates` | 0.8.0 | validated for size; with many covariates at small n add `df` |
| [Latent adjustment](#latent-adjustment) | `--latent-adjustment` | 0.9.0 | `stage` only, as a sensitivity analysis |
| [Residual correction](#residual-correction) | `--residual-correction` | 0.13.0 | `df` validated |
| [Attribution](#attribution) with covariates | `--attribution` | 0.14.0 | validated on semi-synthetic data |
| [Split interaction test](#split-interaction-test) | `--span-split-test` | 0.18.0 | validated |
| [Per-feature interaction scan](#per-feature-interaction-scan) | `--interaction-scan` | 0.20.0 | validated |
| [Scan by block](#by-block) | `--interaction-scan-by-block` | 0.23.0 | validated at two blocks |
| [Block weighting](#block-weighting) | `--block-weighting` | 0.21.0 | measured, not adopted; a sensitivity analysis |
| [Sparse stage-PLS](#sparse-stage-pls) | `--sparsity`, `--sparsity-ladder` | 0.22.0 | measured, not adopted; a sensitivity analysis |
| [Predictive-subspace coordinates](#predictive-subspace-coordinates) | none | 0.24.0 | diagnostic only |
| [Within-stage permutation](#within-stage-permutation) | `--permutation-strata` | 0.25.0 | opt-in null, not a reported test |
| [Bias-corrected estimates](#bias-corrected-full-space-estimates) | `--corrected-estimates` | 0.30.0 | a measurement without an interval claim (`undercoverage`) |

What each validation measured, and at which designs, is on the
[measurement visibility](../measurement-visibility.md) page and in the
[roadmap](../roadmap.md).

## Equivalence to the simulation harness

`analyze_trajectories` and `evaluate_semisynthetic_trajectory(...,
integration_method="pls")` call the same block-scaling cores and the same
`fit_pls_latent_space`. On identical data, stage order and settings, the rank
floor included, they return
the same latent matrix, statistics, p-values, selected rank, null summary and
spectrum. `tests/test_analysis.py` checks this for the default estimator, PC1
and a two-block layer selection, and `tests/test_analysis_predictive_coordinates.py`
under each [predictive-subspace coordinate system](#predictive-subspace-coordinates).

## Attribution

With `attribution=AttributionDiagnosticSettings(enabled=True, ...)` (CLI:
`--attribution`), frozen-model orientation attribution runs on the fitted
pooled estimator and the standardized joint matrix it was fitted to, with your
stage order and group labels. The latent space is not refitted. Real data carry
no generator truth, so the truth-recovery block is reported unavailable rather
than invented. The full tables are written under `attribution/`.

**With covariates**, attribution uses covariate-adjusted cell means: the
least-squares means of the cell-means model with the declared covariate design
columns (`record["covariates"]["design_columns"]`), evaluated at the record's
`covariates.reference_row`. They are the feature-space counterpart of the
latent LS-means, so the attribution's observed means, projected through the
fitted estimator, equal `stage_means.csv`. Its bootstrap resamples within
cells exactly as without covariates and refits the covariate coefficients in
every replicate; a resample whose covariates are collinear within cells (for
example, one that omits the only donor at a rare factor level) is an invalid
replicate and is counted. The record's attribution block then gains an
`adjustment` block: `mean_source` (`covariate_adjusted`), `design_columns`,
`reference_row`, `rank_deficient_replicates` and `bootstrap_replicates`. The
CLI prints `Attribution: covariate-adjusted means at the reference row; <k> of
<B> bootstrap replicates rank-deficient`. See [covariate-adjusted
means](attribution.md#covariate-adjusted-means) for the definition and its
interpretation boundary.

**Status.** Covariate-adjusted attribution is validated on semi-synthetic data
at the case study's configuration (`adjusted_attribution_validated`;
[report](../reports/adjusted-attribution-2026-11-02.md)): against an oracle that
removes an injected confounder exactly, its top-20 contamination is within
0.005. The PLS-captured and residual views keep 3–15 % of the confounding, so
read drivers from the observed component. On SEA-AD's real blocks an orientation
difference planted on 20 of 10,000 features was not detected at up to 3
within-stage SDs, because it lies almost entirely outside the stage-PLS span
(`attribution_leg_failed`; [report](../reports/plasmode-2026-11-02.md)). A
difference confined to a few features is not something this analysis can detect
or trace at n = 80; the [per-feature interaction scan](#per-feature-interaction-scan)
is the test for it.

**Not with latent adjustment.** Attribution together with
`covariate_latent_adjustment` raises an error before any fitting: that basis
is fitted on covariate-residualized features, and attribution on it is not
defined.

**The frozen measurement in memory.** `result.latent_artifacts` holds the
fitted estimator, the standardized joint feature matrix the latent scores are
the projection of (`latent_artifacts.model.transform(latent_artifacts.features)`
reproduces `latent_scores` to rounding) and the per-feature original scales. It
exists for callers that attribute or probe in exactly the analysed coordinates.
It is in memory only: it is not part of the record, and
`write_analysis_outputs` never writes or pickles it.

## Analysis artifact

`write_analysis_outputs(result, out_dir)` writes:

- `result.json`: the record above.
- `latent_scores.csv`: samples × `pls_*`, indexed by sample id.
- `pls_loadings.csv`: `block`, `feature`, `pls_*` (the PLS `x_rotations_`, in joint order).
- `stage_means.csv`: `group`, `stage`, `pls_*`, the fitted latent LS-mean vectors
  in declared stage order. Pass these to `motco.viz.plot_trajectories`.
- `attribution/*.csv`, when attribution ran.
- `interaction_scan.csv`, when the [per-feature interaction scan](#per-feature-interaction-scan)
  ran: one row per joint feature.

It refuses to replace an existing `result.json` unless `overwrite=True`
(CLI: `--overwrite`). The fitted scikit-learn estimator is not pickled, because
pickles are version-fragile. The scores, loadings and recorded feature order
signature are enough to audit and re-project the fit.

## Covariates

Donor covariates such as age at death, PMI or RIN enter the trajectory
regression in the latent space, so the stage means, the RRPP reduced model and
therefore what is permuted all account for them. Declare them on the dataset:

```python
dataset = TrajectoryDataset(
    ...,
    covariate_cols=["age_at_death", "pmi", "education_level"],
    categorical_covariates=["education_level"],   # optional; non-numeric columns are categorical anyway
    missing_covariates="complete_case",           # default "error"
)
```

CLI: `--covariate age_at_death --covariate pmi --categorical-covariate
education_level --missing-covariates complete_case`.

- **Coding.** A numeric (non-boolean) column enters as one design column holding
  its values. Any other column, or one listed in `categorical_covariates`
  (for numeric-coded factors), enters as drop-first indicators `name[level]`,
  with levels ordered as strings (numerically when every label is an integer);
  the first level is the reference.
- **Model.** The full model is `group × stage + covariates` and the reduced
  model `group + stage + covariates`. Covariates are additive: no interaction
  with group or stage. RRPP permutes the reduced model's residuals as before, so
  every permuted dataset keeps the fitted covariate effects.
- **LS-means.** Every group × stage mean is evaluated at the pooled mean of each
  covariate design column (for a factor, its observed level proportions). The
  covariate term then adds the same vector to every stage mean, and `delta`,
  `angle` and `shape` are translation-invariant, so **the statistics do not
  depend on the reference**. Only `stage_means.csv` does, and the record states
  the reference row.
- **Missing values.** `missing_covariates="error"` (the default) rejects any
  missing covariate value, naming the column and up to ten samples.
  `"complete_case"` drops those samples from the metadata and every block before
  standardization, the latent fit and the design, and records the dropped ids.
  A deletion that empties a group × stage cell is an error. Covariates are never
  imputed; blocks must still be complete.
- **Guards.** A covariate that is also the sample, group or stage column, a
  constant numeric covariate, a factor with one observed level, a non-finite
  numeric value, and a model with covariates that is not of full column rank
  (for example a covariate collinear with group × stage) are rejected with an
  error naming the covariate(s).

**By default the latent space is covariate-blind, and the adjustment is still exact.**
PLS-DA is fitted on the standardized features against stage alone, exactly as
without covariates, so the latent scores, loadings and selected rank do not
change. OLS commutes with a fixed linear map: regressing the scores `T = XW` on
`[design, covariates]` gives the coefficients of regressing `X` on the same
design, projected by `W`. The stage means are therefore adjusted exactly as in
feature space; only the basis `W` was chosen without the covariates. If a
covariate effect is large and aligned with stage, PLS may spend a component on
it; [latent adjustment](#latent-adjustment) chooses the basis with the
covariates instead.

**Attribution with covariates** uses covariate-adjusted cell means at the
same reference row; see [Attribution](#attribution).

**Keep the covariate set parsimonious.** Small cells (the SEA-AD MTG design
has 9–28 donors per cell) and many covariate columns can make the model
near-singular or the null unstable. The record's `design_columns` states the
degrees of freedom used.

**Status: validated for size (`covariates_validated`).** At the Phase 6 design,
with covariates confounded with group, stage and their interaction, the
adjusted analysis holds size where the unadjusted one does not
([report](../reports/covariate-type-i-2026-10-16.md)). Two limits apply:

- **Many covariates at small n.** With six covariate columns at n = 80 the
  uncorrected null is liberal for `delta` (about 0.066), because RRPP's permuted
  residuals shrink with the reduced model's column count
  ([diagnosis](../reports/case-study-diagnosis-2026-10-30.md)). Use the opt-in
  [residual correction](#residual-correction) `df` there.
- **Large n with a weak stage signal.** At a design like ADNI's (n = 1,501,
  held-out AUROC about 0.60) size holds and no statistic reaches the 0.80 power
  floor, so a non-rejection is uninformative
  ([report](../reports/adni-design-2026-11-02.md)).

## Latent adjustment

With covariates declared, the PLS-DA basis is still fitted on the features
alone. A large technical axis aligned with stage (library quality, for example)
can then take a whole component, and at a selected rank of 1 or 2 that leaves
little room for the biology. `covariate_latent_adjustment` (CLI:
`--latent-adjustment`) fits the basis on features residualized on the declared
covariates instead:

```python
params = TrajectoryAnalysisParams(permutations=999, seed=1, covariate_latent_adjustment="stage")
```

```bash
motco analyze ... --covariate age_at_death --covariate pmi --latent-adjustment stage
```

- **Conditional residualization.** Every pooled-standardized joint feature is
  regressed on `[1, D, C]`, where `C` holds the declared covariate design columns
  and `D` the conditioning design, and only the fitted covariate part `C γ` is
  subtracted. Under `stage`, `D` is the drop-first stage indicators; under
  `group_stage`, the group, stage and group × stage indicators. By
  Frisch–Waugh–Lovell, `γ` is the covariates' within-design effect, so stage
  signal that is merely correlated with a covariate stays in the features.
  Residualizing on the covariates alone would remove it: label-blind
  residualization upstream of MOTCO dropped the case study's held-out CV AUROC
  from 0.63 to 0.41. `stage` keeps the group label out of the basis; under
  `group_stage` the group enters only through the pooled within-cell slope.
  Use `stage`: it is the conditioning the Type I check admitted (see below).
- **Leak-free cross-validation.** Inside the double CV, every outer rest set and
  inner training set estimates its own `γ` and residualizes its held-out samples
  as `X_held_out − C_held_out γ`, so held-out labels never enter the
  residualization. Both CV levels stratify their folds on the conditioning cells
  (stages under `stage`, group × stage cells under `group_stage`), so every
  training set can estimate the conditioning design. Under `stage` the folds
  equal those of the unadjusted analysis. The final basis uses `γ` estimated on
  all samples.
- **The pooled scale is kept.** The residualized features are not
  re-standardized: every PLS fit on this path uses `scale=False`. A feature whose
  variance was mostly covariate is down-weighted, not inflated back to unit
  variance, and when the covariate effects are weak the basis approaches the
  unadjusted one.
- **The raw features are measured in the new basis.** The latent scores are the
  pooled-standardized features (not the residuals), centered at the residuals'
  mean and projected onto the basis. The trajectory model, the LS-means, the
  RRPP reduced model and the permutations are exactly those of the
  covariate-adjusted analysis above. With the covariates in both RRPP models,
  projecting the raw or the residualized features gives identical statistics,
  p-values and null draws, because the difference `(C − C̄) γ W` lies in the
  models' column space. So **only the choice of basis (and of CV rank)
  changes**. Measuring the raw features keeps the `covariates` block's
  coefficients and `stage_means.csv` on the same footing as without the
  setting.
- **The same covariates in both places.** The residualization covariates are
  exactly `covariate_cols`, which also enter the trajectory model; that equality
  is what makes the projection choice immaterial. To residualize on technical
  variables, declare them as covariates.
- **Guards.** The setting without covariates is an error before any fitting.
  The full-sample residualization design must have full column rank, otherwise
  the error names the covariates and the conditioning. Every CV training design
  must too, otherwise the error names the repeat and fold; this happens when a
  rare factor level drops out of a training set, and depends on
  `random_state`. Merge rare levels upstream rather than relying on a
  minimum-norm fit, whose held-out shift would be arbitrary. Attribution is
  rejected with latent adjustment, before any fitting.
- **Record.** `result.json` gains a `latent_adjustment` block after
  `covariates`, and `latent.integration_params.latent_adjustment` names the
  conditioning. The block holds `conditioning`, `covariates`, `design_columns`
  (conditioning then covariate columns, beyond the intercept), `n_samples`,
  `residual_df` (`n − 1 − k − q`), `cv_min_training_df` (the smallest
  training-set residual df seen in CV; `null` with `forced_components`),
  `feature_scale` (`pooled_standardized`) and `feature_r2`. That last field
  summarizes each feature's partial R² of the covariates given the intercept and
  conditioning (5/25/50/75/95 % quantiles, mean, fraction above 0.5), the share
  of variance the residualization removes. `params.covariate_latent_adjustment`
  is recorded only when set.

**Mediator limitation.** Residualizing a variable that mediates the stage
effect removes real signal, and no simulation can tell a confounder from a
mediator. Choosing and justifying the covariate set is the analysis's job, not
MOTCO's: a technical variable that is itself downstream of disease stage (a
cell-quality metric that worsens with pathology, say) is a mediator candidate.

**Status: `stage` only, as a sensitivity analysis.**

- **Size.** `stage` held size at the Phase 6 design under a covariate-aligned
  nuisance axis; `group_stage` exceeded the bound on `angle` (0.082) and is not
  admissible ([report](../reports/latent-adjustment-type-i-2026-10-20.md),
  `adopt_stage`).
- **Power.** Neither conditioning beats the unadjusted basis
  ([report](../reports/latent-adjustment-power-2026-10-20.md),
  `candidate_fails`). `stage` raised orientation power but lost `shape` power
  when the nuisance axis was present, and small-magnitude power without it.
  Residualizing on covariates confounded with the design removes signal even
  when they have no effect.
- **At the SEA-AD case study's configuration** (rank floor 2, six covariate
  columns, a weak stage signal) the `stage` adjustment exceeded size on anchor
  `angle` and `shape`, and still did at a fixed rank of 2
  ([check](../reports/case-study-type-i-2026-10-29.md),
  [diagnosis](../reports/case-study-diagnosis-2026-10-30.md),
  `residualized_basis`). Do not interpret `stage`-adjusted `angle` or `shape`
  rejections there.

Report latent-adjusted results only with `stage` conditioning, beside the
covariate-adjusted analysis and not as a replacement, under the conditions of
those reports.

## Residual correction

RRPP permutes the reduced model's residuals (Freedman–Lane). Their mean square
is RSS/n, not the unbiased RSS/(n − r), where r is the reduced model's rank, so
the permuted noise is narrower than the real noise by a factor of
√((n − r)/n). With many covariate columns at small n that factor matters: at
n = 80 and r = 10 (intercept, group, two stage columns and six covariates) the
permuted noise is about 6 % narrower in SD, the null of a scale-dependent
statistic is too narrow, and `delta` rejects at about 0.066 at α = 0.05 (the
[diagnosis](../reports/case-study-diagnosis-2026-10-30.md)). The opt-in
`residual_correction` rescales the residuals once before they are permuted:

```python
params = TrajectoryAnalysisParams(permutations=999, seed=1, residual_correction="df")
```

```bash
motco analyze ... --covariate age_at_death --covariate pmi --residual-correction df
```

- **`df`** multiplies every residual by κ = √(n / (n − r)): one scalar per
  analysis (κ = 1.069 at n = 80, r = 10). It is the correction the diagnosis
  measured.
- **`leverage`** divides residual i by √(1 − h_ii), with h the reduced model's
  hat matrix, so samples in small cells or with extreme covariate values are
  inflated more. In a balanced one-factor design every sample has leverage r/n
  and the two corrections coincide.

r is the numerical rank of the reduced model with its covariates, so a
rank-deficient model uses its rank, not its column count. The permutation draws
(the same seed gives the same sample orders), the reduced fitted values, the
full-model estimation and the observed statistics are unchanged: **only the
p-values and the null summary move**. The latent scores, selected rank, stage
means and every other block are identical with and without the setting. The
correction does not need covariates: without them r = 4 (intercept, group, two
stage columns at three stages), so κ = 1.026 at n = 80.

- **Errors.** An unknown value is rejected before any fitting. `df` with
  n − r ≤ 0, and `leverage` with a sample of leverage 1 (the only member of a
  reduced-model category), raise an error naming the counts or the sample's row
  before any permutation.
- **Record.** When the correction is set and permutations run,
  `measurement.residual_correction` states `kind`, `n` and `reduced_rank`, plus
  `kappa` for `df`, or `leverage_min`/`leverage_max` and `scale_min`/`scale_max`
  for `leverage`; the CLI prints it as `RRPP null: residual correction …`.
  `params.residual_correction` is recorded only when set. With
  `permutations=0` the parameter is recorded but no correction entry is
  written, since nothing was applied.
- **The primitive.** `motco.stats.permutation.RRPP(..., residual_correction=)`
  applies the same rescaling for any caller, and
  `residual_correction_scale(model_reduced, correction)` returns the per-sample
  multipliers.

**Status: `df` validated (`adopt_df`).** The corrected-permutation check
([report](../reports/corrected-permutation-2026-10-30.md)) measured both
corrections at the case study's configuration (six covariate columns, the rank
floor of 2 and a weak stage signal, on both cohort tables, n = 80 and 76). Both
hold size where the uncorrected null was liberal. `df` gives up 0.024–0.034 of
`angle` and `shape` power and up to 0.054 of `delta` power; `leverage` showed no
paired power advantage, so `df` is the validated choice. Smaller tables and
other covariate sets are inferred, not measured. The correction stays opt-in,
and the default is the uncorrected null.

## Within-stage permutation

RRPP permutes the reduced model's residuals across all samples, which assumes
they are exchangeable across stages. When the residual spread differs by stage,
that assumption fails and the null is mis-sized, in a direction the design sets.
The opt-in `permutation_strata` restricts every draw to exchange residuals among
samples of the same stage:

```python
params = TrajectoryAnalysisParams(permutations=999, seed=1, permutation_strata="stage")
```

```bash
motco analyze ... --permutation-strata stage
```

- **What it assumes.** The residuals are exchangeable within each stage, not
  across all samples, which is a weaker assumption. Each draw keeps every
  stage's pooled mean at its fitted value.
- **What moves.** Only the p-values and the null summary. The latent fit, the
  selected rank, the observed statistics, the latent scores, the loadings and
  the stage means are identical with and without the setting. It combines with
  covariates (the covariate-adjusted models are used), the residual correction
  (applied with its usual definition), the latent adjustment, attribution,
  block weighting, sparsity and the predictive coordinates.
- **The draws.** The strata are the stages in the declared `stage_order`. Each
  draw visits them in that order and permutes each stage's rows among
  themselves from the one seeded generator, so a seed gives reproducible draws.
  With `df` the residual correction keeps its definition, which over-corrects
  slightly under strata (by √(n/(n − K)) for K stages, 1.9 % at n = 80 and three
  stages), in the conservative direction.
- **Errors.** An unknown value is rejected before any fitting. The setting is
  rejected with `span_split_test` and with `interaction_scan`: both draw their
  own nulls, which were validated unrestricted.
- **Record.** When the setting is set and permutations run,
  `measurement.permutation_strata` states `value` and the stage `sizes` in the
  declared order; the CLI prints it as `RRPP null: draws restricted within
  stage …`. `params.permutation_strata` is recorded only when set.
- **The primitive.** `motco.stats.permutation.RRPP(..., strata=)` takes one
  label per sample for any caller and visits the strata in ascending label
  order; the simulation harness takes the same setting as
  `SimulationEvaluationParams.permutation_strata`.

**Status: opt-in, not a reported test (`specificity_excess`).** The within-stage
null holds size, including under stage-unequal dispersion, but on feature
reweightings within the stage program at a weak stage effect it adds off-target `delta` and `shape`
rejections ([report](../reports/within-stage-permutation-2026-11-16.md);
[measurement visibility](../measurement-visibility.md#the-permutation-null-unrestricted-or-within-stage)).
The default is the unrestricted null, and a case study does not report
within-stage p-values as its test. Read beside an `angle` difference, a
within-stage `delta` or `shape` rejection is not evidence of a size or shape
change.

## Split interaction test

`delta`, `angle` and `shape` see a group difference only through its component
inside the fitted stage-PLS span. The opt-in split interaction test asks the
question the span cannot: do the groups differ by stage anywhere in the measured
features, and is that difference inside the fitted span or outside it?

```python
params = TrajectoryAnalysisParams(permutations=999, seed=1, residual_correction="df", span_split_test=True)
```

```bash
motco analyze ... --permutations 999 --seed 1 --residual-correction df --span-split-test
```

It runs `motco.stats.interaction.interaction_split_test` on the analysis's own
inputs:

- **Outcome.** The pooled-standardized joint features in the fitted PLS model's
  input coordinates, the coordinates in which `qr(x_rotations_)` is orthonormal
  and span capture is measured.
- **Basis.** `qr(x_rotations_)`: `span` has the selected rank as its dimension
  and `complement` the rest of the features.
- **Models.** The full (group × stage) and reduced (group + stage) trajectory
  models with the declared covariates, so the tested effect is the group ×
  stage interaction RRPP tests.
- **Null.** Freedman–Lane permutation of the reduced residuals with RRPP's
  serial draws at the analysis's seed, the analysis's permutation count and its
  residual correction.

Per part the record's `span_split` block gives the dimension, the interaction
sum of squares, the full model's residual sum of squares, df_int, df_res, the
pseudo-F `(SS_int / df_int) / (RSS / df_res)` and, with permutations, the
pseudo-F p-value (the test) and the interaction-SS p-value (a diagnostic).
`span` + `complement` = `total` for both sums, and `span_share` is the observed
share of the interaction energy inside the fitted span. `draws_match_rrpp` is
true when RRPP ran serially (`n_jobs` 1), so the split test's draws are RRPP's;
with more jobs RRPP draws a different sequence while the split test keeps the
serial one. The CLI prints one line with the three pseudo-F p-values and the
in-span share.

- **Unchanged outputs.** Latent scores, rank, statistics, p-values, null
  summary and stage means are identical with and without the setting.
- **Latent adjustment.** The test is defined on the covariate-blind basis, so
  requesting it with `covariate_latent_adjustment` (`--latent-adjustment`) is an
  error before fitting.
- **Reading.** "Span" is the span fitted to the sample, not the population stage
  program. How a rejection or a non-rejection of each part is read, and the
  validation status, are on the [measurement visibility](../measurement-visibility.md)
  page.

## Per-feature interaction scan

The split test's complement sums interaction energy over every coordinate
outside the span, so a difference on a few features is lost in the noise of the
rest. The opt-in scan tests the group × stage interaction of each feature on
its own and combines the features by their maximum, so a difference confined to
a few features can be detected and the features carrying it named.

```python
params = TrajectoryAnalysisParams(permutations=999, seed=1, residual_correction="df", interaction_scan=True)
```

```bash
motco analyze ... --permutations 999 --seed 1 --residual-correction df --interaction-scan
```

It runs `motco.stats.interaction.interaction_feature_scan` on:

- **Outcome.** The pooled-standardized joint features. Each feature's F
  ignores its location and scale, so the standardization does not matter; the
  declared unit transform (for example beta to M values) does.
- **Models.** The full and reduced trajectory models with the declared
  covariates, the effect RRPP and the split test test.
- **Null.** Freedman–Lane permutation of the reduced residuals with RRPP's
  serial draws at the analysis's seed, its permutation count and its residual
  correction (`df` cancels in every F).

The record's `interaction_scan` block gives the feature and degenerate counts,
df_int and df_res, `max_f` with `max_feature` and `max_block` and, with
permutations, `p_value_global` (the permutation p-value of the largest F), the
`hits` (features with Westfall–Young step-down max-T adjusted p ≤ `hit_alpha` =
0.05, ordered by F) and per block the features, degenerate features, hits and
`null_max_share` (the share of draws whose largest null F fell in that block,
beside the block's share of features). `draws_match_rrpp` is true when RRPP ran
serially. The CLI prints one line with the maximum F and its feature, the
global p-value and the hit count.

`interaction_scan.csv` (`TrajectoryAnalysisResult.interaction_scan`) has one
row per joint feature in joint order: `block`, `feature`, `ss_interaction`,
`rss`, `f`, `p_value_adjusted` (with permutations), `degenerate` and
`difference[<stage>]` per declared stage, the second group minus the first from
the full model's LS means at the covariate reference row, in standardized units
(the rows that give `stage_means.csv` in latent coordinates). Degenerate
features (zero full-model residual variance, constant ones included) have no F
or adjusted p-value and never enter the maximum.

- **Unchanged outputs.** Latent scores, rank, statistics, p-values, null
  summary, stage means, any `span_split` block and any attribution output are
  identical with and without the setting.
- **Latent adjustment, attribution and block weighting.** The scan reads only
  the standardized features and the trajectory models, so it is allowed with
  all three and is identical with and without latent adjustment. It reads the
  unweighted standardized features, so a block weighting leaves its record and
  table unchanged.
- **Reading.** A hit names a feature whose covariate-adjusted group difference
  changes across stages, with the familywise error rate over all scanned
  features controlled at 0.05; it does not say the feature drives a latent
  trajectory difference, and a scan without hits is uninformative unless power
  is shown. See [measurement visibility](../measurement-visibility.md) for the
  reading and the validation status.

### By block

The joint scan's familywise bar is set by the block that most often gives the
largest null F (on the SEA-AD export ATAC gave 0.62 of the null maxima with
half the features). The opt-in by-block scan splits the familywise error
equally between the declared blocks:

```python
params = TrajectoryAnalysisParams(
    permutations=999, seed=1, residual_correction="df", interaction_scan=True, interaction_scan_by_block=True
)
```

```bash
motco analyze ... --permutations 999 --seed 1 --residual-correction df --interaction-scan --interaction-scan-by-block
```

It runs the same scan with the declared blocks as block labels
(`combination="block_bonferroni"`, see the
[primitive](sd.md#by-block)): the step-down within each block on the same
draws, and each of the K blocks with a non-degenerate feature tested at α/K.

- **Requires the scan.** `interaction_scan_by_block=True` without
  `interaction_scan=True` is rejected before any fitting, naming both
  (`motco analyze` exits with a clean error naming both flags). The setting is
  omitted from the resolved parameters while false.
- **Record.** The `interaction_scan` block gains `combination` and
  `n_blocks_tested` after `max_block`, and each per-block entry gains `max_f`
  and `max_feature` (`null` for a wholly degenerate block) and, with
  permutations, `p_value`, the block's own global p-value before the factor K.
  `p_value_global` and `hits` are the by-block ones; `max_f`, `max_feature`,
  `max_block`, the per-block hit counts and `null_max_share` keep their
  meaning. The CLI's scan line names the combination and K.
- **Table.** `interaction_scan.csv` keeps its columns; `p_value_adjusted` holds
  the by-block adjusted p-values, and the F and group differences are
  unchanged.
- **Unchanged outputs.** Every output other than the scan's p-values and hits
  is identical between the joint and by-block scans.
- **Reading.** A by-block hit keeps the familywise error over all scanned
  features at 0.05, now split equally across the blocks, so each block has the
  same chance of a false hit whatever its size or noise. Detection moves from
  the block with more features or heavier-tailed noise to the others.
  Validation status: see [measurement visibility](../measurement-visibility.md).

## Block weighting

The joint features are z-scored one by one and concatenated, so unweighted a
block's influence on every fitted space grows with its feature count. The
opt-in block weighting multiplies every standardized block by one label-blind
scalar, so that weight is a declared choice:

```python
params = TrajectoryAnalysisParams(permutations=999, seed=1, block_weighting="equal_variance")
```

```bash
motco analyze ... --permutations 999 --seed 1 --block-weighting equal_variance
```

- **Kinds.** `equal_variance` multiplies block *b* by 1/√p_b (p_b its feature
  count, constant features included), so every block has unit total variance
  (the multi-block PLS block scaling). `mfa` multiplies it by the inverse
  standard deviation of the standardized block's leading principal component,
  so every block's dominant direction has unit variance (multiple factor
  analysis). The `equal_variance` weight depends only on the declared block;
  the `mfa` weight depends on the sample, so two cohorts weight differently.
  Neither reads a group or stage label, and both are fitted once on the pooled
  sample, like the standardization, so RRPP's null is unchanged in kind.
- **Metric.** The PLS space is fitted without per-feature rescaling (every
  fit, the cross-validation's included), so the weights set the metric. `delta`
  is in the weighted metric and is not comparable with an unweighted
  analysis's; `angle`, `shape` and the p-values are. The rank can differ,
  because the weights change the space.
- **Record.** A `block_weighting` block after `blocks` names the kind and
  each block's weight and feature count, `latent.integration_params` names the
  kind, and the CLI prints it beside the selected rank. Attribution's
  original-unit mapping and `latent_artifacts.original_scales` divide by the
  weights, so reconstructed features are in their original units. The
  [split interaction test](#split-interaction-test) runs in the weighted metric
  of the fitted space; the [per-feature scan](#per-feature-interaction-scan)
  does not depend on it.
- **Status.** Measured and not adopted; a case study may declare it as a
  sensitivity analysis, with `delta` in the weighted metric. Size, protected
  power and specificity held in its first comparison with no gain at a weak
  stage signal; see
  [measurement visibility](../measurement-visibility.md#which-stage-supervised-space-weighting-and-sparsity).
  On blocks with equal feature counts the weights are equal, so the only change
  is the fit without per-fold re-standardization. An unknown kind is rejected
  before anything is fitted.

## Sparse stage-PLS

The production space loads every component on every feature. At a weak stage
signal on many features the fitted span is mostly noise; the opt-in sparse
stage-PLS-DA keeps the stage objective and the rank rule and adds one
regularization, the number of features each component may load on, selected
by the same held-out AUROC:

```python
from motco.analysis import SparsitySettings

params = TrajectoryAnalysisParams(permutations=999, seed=1, sparsity=SparsitySettings("block"))
```

```bash
motco analyze ... --permutations 999 --seed 1 --sparsity block --sparsity-ladder 1.0,0.5,0.2,0.1,0.05
```

- **Budget.** Every component's weight vector keeps the features with the
  largest absolute weights, shrunk by the largest discarded one (the sPLS-DA
  of Lê Cao et al.; [`SparsePLSDA`](pls.md#sparse-pls-da)). `joint` counts one
  budget over all features; `block` one per declared block, so every block
  keeps its share whatever its size. A keep fraction *f* keeps
  `max(1, round(f · p))` features per group.
- **Selection.** The cross-validation scores every pair of a candidate rank
  and a fraction of the ladder (default `1.0, 0.5, 0.2, 0.1, 0.05`; distinct,
  in (0, 1]) and keeps, on an exact tie, the smaller rank and then the fuller
  budget, so it leaves the ordinary fit only on strictly better held-out
  AUROC. The final model is fitted at the modal rank and the modal fraction.
  A ladder of `1.0` alone reproduces the ordinary analysis exactly.
  `forced_components` skips the cross-validation, so it needs a one-element
  ladder.
- **Record.** A `sparsity` block after `latent` names the scope, the ladder,
  the selected fraction and each component's support per block;
  `latent.integration_params` carries the scope, the ladder and the selected
  fraction, and the CLI prints the fraction beside the selected rank.
  `pls_loadings.csv` shows the features no component loads on at zero.
- **Composition.** Attribution, the [split interaction test](#split-interaction-test),
  the [per-feature scan](#per-feature-interaction-scan) (which never reads the
  fit), [latent adjustment](#latent-adjustment) and [block weighting](#block-weighting)
  run unchanged on a sparse space.
- **Status.** Measured and not adopted; a case study may declare it as a
  sensitivity analysis at many features per sample, with the per-feature test
  beside it. At the generator's feature count it gains nothing over the dense
  fit, costs about seven to nine production fits, and has no real-noise size
  reading at a wide design; see
  [measurement visibility](../measurement-visibility.md#which-stage-supervised-space-weighting-and-sparsity).
  A malformed setting is rejected before anything is fitted.

## Predictive-subspace coordinates

The cross-validated rank both regularizes the stage fit and sets the number of
dimensions the statistics are measured in. The opt-in `latent_coordinates`
keeps the fit and measures in the fitted model's predictive subspace, the
`min(rank, n_stages − 1)` directions of its score space along which the
fitted stage labels move (the row space of its Y loadings), as the
[simulation harness](simulations.md) defines it:

```python
params = TrajectoryAnalysisParams(permutations=999, seed=1, latent_coordinates="predictive")
```

- **Values.** `"predictive"` (the scores projected on the subspace),
  `"predictive_orthonormal"` (the standardized features on an orthonormal
  basis of it) and `"predictive_fitted"` (the fitted stage indicators, one
  column per stage). `"orthonormal"` and `"scores"` are not offered here.
- **What moves.** The statistics, the permutation draws, `latent_scores.csv`
  and `stage_means.csv` are in the measured coordinates. The selected rank,
  the held-out AUROC and `pls_loadings.csv` are those of the fit, which is
  unchanged.
- **Record.** `measurement.latent_coordinates` gives the value and the
  measured dimension beside the selected rank, and
  `latent.integration_params.latent_coordinates` the value.
- **Rejections**, all before any fitting: an unknown value, fewer than three
  stages, attribution and the [split interaction test](#split-interaction-test)
  (both are defined on the fitted span). Covariates, latent adjustment, the
  residual correction, a forced rank, block weighting, sparsity and the
  interaction scan compose with it.
- **Status.** It has **no CLI flag**, and it is a diagnostic, not a test to
  report: the three values exceed size on the SEA-AD plasmode at this entry
  point's case-study configuration (`delta` about 0.13 and `shape` about 0.08
  under permuted labels, where the scores read 0.042 and 0.026). What the
  candidates gain and give up in simulation is on the
  [measurement visibility](../measurement-visibility.md#the-measured-dimension-fit-rank-against-predictive-subspace)
  page. `motco analyze` measures in the scores.

## Bias-corrected full-space estimates

`delta`, `angle` and `shape` are measured in the fitted latent space, which
holds a group difference only through its component inside the span. In the
full standardized feature space the whole difference is there, but the sample
statistics read the noise of every feature as geometry. The opt-in
`corrected_estimates` measures the two trajectories in that space with the
noise removed in expectation
([`estimate_corrected_difference`](sd.md#bias-corrected-estimates-in-the-full-feature-space)):

```python
params = TrajectoryAnalysisParams(corrected_estimates="cell")
```

```bash
motco analyze ... --corrected-estimates cell
```

- **Values.** The value names the noise trace: `"pooled"` (one for every
  sample, the most precise when the noise dispersion is equal), `"group"` (one
  per group) or `"cell"` (one per group × stage cell, which also follows a
  dispersion that differs by stage).
- **What it reads.** The joint standardized features the latent space is fitted
  on (block-weighted when a [block weighting](#block-weighting) is set, which
  the block's `metric` names), with the full trajectory model and LS-mean rows,
  covariates included. It reads them before the latent fit, so the latent
  adjustment, the coordinates, sparsity and the permutation settings do not
  change it.
- **What it reports.** For the signed path-length difference (first group
  minus second), `delta`, `angle` and `shape`, and for each group's path
  length: the uncorrected value, the corrected value and its interval at level
  0.95. The uncorrected values are the trajectory statistics of the full
  feature space under net displacement.
- **Unresolved statistics.** A corrected squared length is resolved when it is
  at least twice its jackknife standard error. `angle` needs both groups'
  squared net displacements resolved; the lengths, `delta` and `shape` need
  every squared stage step of both groups. An unresolved statistic is recorded
  with `resolved: false` and the reason, and has no corrected value and no
  interval: the squared length it depends on is not distinguishable from zero
  at the sample's noise.
- **It measures and does not test.** No permutation is drawn, the block is
  complete with `permutations=0`, and it carries no p-value. An interval that
  excludes zero is not a rejection at the trajectory test's size; detection
  outside the fitted span stays with the
  [split interaction test](#split-interaction-test).
- **What stays the same.** Every other output is identical with and without
  the setting: the latent scores, the loadings, the rank, the statistics, the
  p-values, the null summary, the stage means and any split-test, scan or
  attribution output.
- **Rejections**, all before any fitting: an unknown value,
  `orientation_estimator="pc1"` (the corrected angle is the net-displacement
  angle) and a group × stage cell of fewer than three samples (the standard
  errors come from a delete-one jackknife within the cells). It combines with
  every other option.
- **Record.** The `corrected_estimates` block follows `measurement` and any
  `span_split` and `interaction_scan` block; `params.corrected_estimates` is
  recorded only when set. The CLI prints the corrected `angle` and signed
  path-length difference with their intervals, or that they are unresolved.

**Status: a measurement without an interval claim (`undercoverage`).** The
corrected values measure: the validation confirmed the pre-check's reading on
fresh units, for a feature reweighting within the stage program or onto
stage-constant features. The intervals of the
path lengths and of `shape` covered wherever they were read, but the `angle`'s
interval misses a planted feature reweighting too often at 4 times the features and with
covariates in the model, so no trace is validated and the intervals are not
reported as such ([report](../reports/corrected-estimates-2026-12-09.md);
[measurement visibility](../measurement-visibility.md#measuring-in-the-full-feature-space)).
With unequal group dispersion use `group` or `cell`: one trace is then the
wrong correction for the lengths. At SEA-AD's and ADNI's designs the block
records every statistic as unresolved.

## Example: SEA-AD-style design

Two blocks (RNA and ATAC donor pseudobulks), sex as the group, three ADNC stages:

```bash
motco analyze \
  --block rna=rna_logcpm.csv --block atac=atac_logcpm.csv \
  --metadata donors.csv --sample-col donor_id --group-col Sex --stage-col ADNC \
  --stage-order "Not AD + Low,Intermediate,High" \
  --permutations 999 --seed 20261015 \
  --out-dir results/motco_mtg_astro
```

For the dimensionality sensitivity analysis, re-run with `--forced-components 2`,
`3`, … into separate output directories.

```python
from motco.analysis import (
    OmicsBlock, TrajectoryAnalysisParams, TrajectoryDataset,
    analyze_trajectories, write_analysis_outputs,
)

dataset = TrajectoryDataset(
    blocks=[OmicsBlock("rna", rna), OmicsBlock("atac", atac)],
    metadata=donors,
    sample_col="donor_id", group_col="Sex", stage_col="ADNC",
    stage_order=["Not AD + Low", "Intermediate", "High"],
)
result = analyze_trajectories(dataset, TrajectoryAnalysisParams(permutations=999, seed=20261015))
write_analysis_outputs(result, "results/motco_mtg_astro")
```

## API

::: motco.analysis
