# Design

## Context

See `proposal.md` for the motivation. What shapes the approach:

- **The estimator exists and is checked.** `scripts/bias_corrected_trajectory_precheck.py` holds `ls_mean_gram` and `gram_statistics`. On its 4,400 units the Gram route's uncorrected statistics equal `estimate_difference`'s to 1.4e-13 (`delta`, relative), 4.6e-13° (`angle`) and 1.3e-12 (`shape`), and its committed `cell_table.csv` is the reference this change pins.
- **The formula holds for any full-rank model.** With `M̂ = L·B̂ = W·Y` and `W = L·X⁺`, `E[M̂·M̂ᵀ] = M·Mᵀ + Σ_s tr(Σ_s)·W_s·W_sᵀ` over the strata `s` of the rows, and the traces solve `E[RSS_s] = Σ_t (Σ_{i∈s, j∈t} P_ij²)·tr(Σ_t)` with `P` the residual-maker. The pre-check ran it on the saturated group × stage model only.
- **The analysis already builds the inputs.** `_trajectory_inputs` gives the joint features, the full model and the LS-mean rows with any covariates, and the contrast, before any latent fit. The interaction scan uses the same seam.
- **Four probes were run for this proposal** (`notes.md`; exploratory, not results): 900, 1,500, 3,000 and 3,000 units on the latent-space comparison's designs, comparing interval engines. They decide D4 to D6 below.
- **Constraints.** Every committed driver, fixture and report stays unchanged. An opt-in is byte-identical when absent. Both exports are read in place.

## Goals / Non-Goals

**Goals:**
- The package returns the pre-check's numbers, for any full-rank model and any trace strata.
- Every corrected statistic carries an interval, or is reported as unresolved.
- The cost does not grow with the feature count after one pass over the features.
- The decision is fixed before any validation unit runs.

**Non-Goals:**
- No change to `estimate_difference`, `RRPP`, the harness or any study config.
- No seed and no random draw in the estimator.
- No new dependency.

## Decisions

**D1. The estimator is the pre-check's, moved into `motco.stats.corrected` and pinned to it.**
- **`ls_mean_gram(Y, model_matrix, LS_means, *, strata=None)`** returns the Gram of the LS means, its noise excess and the traces in sorted label order, as the script's function does.
- **`gram_statistics(gram, contrast)`** returns both path lengths, their signed difference (first group minus second), `delta`, the unclipped cosine, `angle` and `shape`, with the script's flags.
- **`estimate_corrected_difference(Y, model_matrix, LS_means, contrast, *, strata=None, level=0.95, resolution_floor=…)`** returns the uncorrected statistics, the corrected ones, their resolution and their intervals, with a `to_dict()`.
- **Two pins.** A test requires the package functions to equal the script's on a generated dataset to 1e-12. The validation's first block reruns the script's 4,400 units through the package and must rebuild its committed table byte for byte.
- **The script is not edited.** It keeps its own copies, so its committed reading stays reproducible from its own file.
- *Alternative: a `correction=` argument on `estimate_difference`.* Rejected. That function returns pairwise matrices for any number of groups under either orientation estimator. The corrected route returns resolution and intervals for two groups under net displacement only, and a new function leaves every existing caller untouched.

**D2. Trace strata are labels on the rows; the analysis offers three.**
- **`pooled`** (no strata): one trace, `RSS / (n − q)`. It is the pre-check's judged estimator and the most precise when the dispersion is equal.
- **`group`:** one trace per group. Items 26 and 27 read that a dispersion difference alone moves `delta`, and the pre-check read this trace as the repair in the full space (1.77 → 0.65).
- **`cell`:** one trace per group × stage cell. It also covers dispersion that differs by stage, which item 20 found in SEA-AD's predictive coordinates.
- **The system must be solvable.** A stratum without residual degrees of freedom makes it singular, and the estimator raises before any estimate.
- **What more strata cost.** Each trace is estimated from fewer rows, but a trace sums over every feature, so its relative error is small beside the Gram's own noise. The validation reports the three traces' interval widths side by side on the same units.

**D3. Statistics are read from a Gram matrix by the pre-check's rules.**
- **The rules.** The matrix is double-centred. A path length is the sum of the roots of its squared steps. `angle` is the arccosine of the net displacements' cosine. `shape` is the Procrustes distance of the two centred unit-size configurations, each projected onto the positive semi-definite cone.
- **A corrected matrix need not be a Gram matrix.** A negative squared step is read as zero, a cosine beyond ±1 is clipped, and a configuration with a negative eigenvalue is projected. Each is counted in the result.
- **These rules alone are not enough.** The root of an unbiased squared length is not unbiased: it reads short where the length is well above its noise (the pre-check's paths read under 1 % and 2–3 % short), and long where it is not, since a negative squared step is read as zero. D6 handles that.

**D4. The standard errors come from a delete-one jackknife within the group × stage cells, in closed form.**
- **Why not the row bootstrap the roadmap sketched.** A row drawn twice adds its own squared norm to the cross products, which no trace removes. In probe 1 the bootstrap's SD of the corrected Gram's parts was 1.5–2.3 times the real one. Its percentile interval is also centred on the uncorrected statistic: it covered a planted 45° in 82 of 100 units and the null's 0° in 25.
- **Why not half-sampling.** It has no ties, but its SD ratio was 1.6–2.4.
- **The jackknife** read 1.2–1.8 in the same probe, the closest of the three. It is deterministic.
- **Closed form.** With `ê_i` the full model's residual row, `h_i` its leverage and `w_i` the column of `W` for sample `i`, deleting sample `i` gives
  - `M̂₍₋ᵢ₎ = M̂ − w_i·ê_iᵀ / (1 − h_i)`;
  - `RSS₍₋ᵢ₎ = RSS − ‖ê_i‖² / (1 − h_i)`;
  - `L·(X₍₋ᵢ₎ᵀX₍₋ᵢ₎)⁻¹·Lᵀ = W·Wᵀ + w_i·w_iᵀ / (1 − h_i)`.

  So every delete-one Gram and its pooled excess follow from `M̂·Êᵀ`, the residual rows' squared norms and the leverages. With strata the residual-maker is downdated as `P_jk − P_ji·P_ik / P_ii`, which needs the n × n residual Gram.
- **Cost.** One pass over the features, then O(n²) memory and at most O(n³) arithmetic, whatever the feature count. At ADNI's 1,501 participants that is estimated at under a minute per estimate; the smoke measures it.
- **The variance** is the stratified jackknife's: `Σ_c ((n_c − 1) / n_c)·Σ_{i∈c} (θ₍₋ᵢ₎ − θ̄_c)²` over the cells `c`.
- **Requirements.** Every cell has at least three samples and no row has leverage 1; otherwise the estimator raises.
- **A test** requires the closed form to equal brute-force refits to 1e-10, with and without covariates and under each trace.

**D5. The lengths and `shape` take a symmetric interval; the `angle` takes a split one on its cosine.**
- **The signed path-length difference, each path length and `shape`** take the estimate ± z·SE, with z the normal quantile of the level. A path length's and `shape`'s lower bound is clamped at zero. `delta`'s interval is that of the absolute value of the signed difference. In probe 2 these covered 96–100 of 100 at equal dispersion wherever the statistic was resolved. Under a dispersion scale of 2 the difference's interval covered 96–98 with a trace per group and 89 with one trace.
- **A symmetric interval fails for the `angle`.** On the unclipped cosine it covered the null in 600 of 600 fresh units, but missed planted rotations in 17–32 of 300 (nominal 15), always with the truth wider than the interval (probe 3).
- **Why.** The cosine's error is dominated by a quadratic noise term with few effective degrees of freedom: its skewness was −1.5 to −2.3. The jackknife standard error had a coefficient of variation of 0.52–0.64 across units and correlated −0.8 to −0.9 with the error, so it is smallest exactly where the corrected angle is too narrow.
- **The split interval.** Let Δ be the corrected cosine minus the uncorrected one, the amount the correction added, and ν the noise's effective degrees of freedom.
  - The quadratic part of the error is read as Δ·(u − 1), with u a chi-square on ν degrees of freedom over ν. Δ depends on the traces and the lengths, so it is stable from unit to unit.
  - The rest of the jackknife variance, `max(SE² − 4·Δ²/ν, 0)`, is read as normal. The jackknife counts a quadratic term twice, hence the 4.
  - The two parts are combined on each side by the root of the sum of their squares (the method of variance estimates recovery). With u_lo and u_hi the chi-square quantiles of the level over ν, the cosine's bounds are `ĉ − √((Δ·(1 − u_lo))² + z²·rest)` and `ĉ + √((Δ·(u_hi − 1))² + z²·rest)`, mapped through the arccosine with the bounds clipped to ±1.
  - A Δ at or below zero leaves the symmetric interval.
- **In probe 4,** on probe 3's 3,000 units, it missed 0–10 of 300 in every cell: 0 at both nulls and both 22.5° cells of `n200` and `seaad`, 5–10 at their four 45° cells, and 1–2 at 7,968 features. Its median width was narrower than the symmetric interval's in nine of ten cells, and one interval had zero width against 62.
- **ν is estimated from the residual rows.** With each residual row divided by the root of its stratum's trace, and R their n × n Gram, `E[R_ij²] = P_ij² + (P_ii·P_jj + P_ij²)·t₂` for i ≠ j, with t₂ the trace of the squared unit-trace covariance. So `t̂₂ = (Σ_{i≠j} R_ij² − Σ_{i≠j} P_ij²) / Σ_{i≠j} (P_ii·P_jj + P_ij²)` and `ν̂ = 1 / t̂₂`, kept within 1 and the residual degrees of freedom. Its median was 7.5–7.9 at 498 features and 128 at 7,968.
- **What ν assumes.** One covariance shape for every stratum, scaled by its trace. Different rows are independent, so the off-diagonal products need no normality.
- *Alternative: the jackknife on the angle itself.* Rejected. Where the corrected angle is 0° in every delete-one sample its standard error is zero: 176 of 300 intervals at `n200`'s null were the point 0°.
- *Alternative: normal draws of the corrected Gram from its jackknife covariance.* Rejected. It needs a seed, it covered like the symmetric interval for the `angle`, and for `shape` its quantiles never include zero.
- *Alternative: half-sampling.* Rejected. In probe 1 its basic interval covered the rotations at 1.4–2.0 times the real-spread width. A half-sample's error about the full sample is nearly symmetric under exchange of the two halves, so by this reasoning (not measured) it covers by width and does not carry the skew.
- **The level** defaults to 0.95.

**D6. A statistic is reported only when the squared lengths it is built from are resolved.**
- **The rule.** A corrected squared length is resolved when it is at least `resolution_floor` times its jackknife standard error.
  - `angle` needs both groups' squared net displacements resolved.
  - The path lengths, their difference, `delta` and `shape` need every squared stage step of both groups resolved.
- **An unresolved statistic** has no corrected value and no interval. The result gives the reason, and always gives the squared lengths, their standard errors and the uncorrected statistic.
- **Why.** Where a squared length is not above its noise, its root measures the noise: at the weak design the corrected angle exists in 16 of 100 units. The group with the smaller cells has the noisier steps, so by this reasoning (not measured in the probes) an unresolved path-length difference leans toward that group.
- **The floor** is a fixed default of the primitive, recorded with every estimate. The validation judges coverage among the resolved estimates, so a floor that lets biased estimates through fails it.

**D7. `motco analyze` gains `corrected_estimates`, absent by default.**
- **Inputs.** `_trajectory_inputs`' joint features (block-weighted when a weighting is set, as the latent fit and the split test see them), full model, LS-mean rows and contrast. The strata are none, the group labels or the group × stage labels.
- **The record block** `corrected_estimates` follows `measurement` and any `span_split` and `interaction_scan` block, before `params`:
  - the feature count, the metric, the trace setting and each trace with its sample count;
  - per group, the uncorrected and corrected path length, the corrected squared net displacement, its noise term and the resolution ratios;
  - for the signed difference, `delta`, `angle` and `shape`: the uncorrected value, the corrected value, `resolved`, the reason when not, and the interval;
  - the level, the floor, the noise's effective degrees of freedom and the counts of clipped, zeroed and projected readings.
- **Validation before any fitting:** an unknown value, the `pc1` estimator, and a cell of fewer than three samples.
- **It combines with every other option.** It reads the features before the latent fit, so the latent adjustment, the coordinates, sparsity and the permutation settings do not touch it.
- **Identity.** `to_dict()` omits the setting while absent, and the committed identity fixtures must pass unchanged.
- **The CLI** adds `--corrected-estimates {pooled,group,cell}` and two printed lines. `docs/api/cli.md` is regenerated from `--help`.

**D8. The validation reads known truths, with no permutation.**
- **The unit** is the pre-check's: one dataset, `concat` features through its own scalers, the three traces, and the truth from the population stage means through the same scalers.
- **`simulation`,** in order:
  - `reproduction`: the pre-check's 4,400 units at their seeds. Its committed table must be rebuilt byte for byte before any other family is merged.
  - `equal`: the latent-space comparison's three designs and fourteen cells at base seed 2044. 500 replicates at `n200` and `seaad`, 200 at `seaad_weak` (16,800 units).
  - `group_dispersion`: `n200` with `group_dispersion_scale` 1.5 and 2 at first-group shares 0.5, 0.8 and 0.2, on the anchor, the magnitude cell and the in-span 45° rotation (9,000 units).
  - `stage_dispersion`: `n200` and `seaad` under the candidate comparison's `last_narrow_strong` and `last_wide_strong`, on the anchor and the in-span 45° rotation (4,000 units).
  - `covariates`: the SEA-AD table with `covariate_type_i_check`'s covariates and injection, imported unchanged, on the anchor and the in-span 45° rotation, read with and without the covariates in the model (1,000 units).
  - `width`: `n200` and `seaad` with `null_feature_copies` 3 and 15, on the anchor and the 45° rotations at φ = 0 and 90. A design keeps its name and seeds, so each unit's reference features are its `equal` unit's (6,000 units).
- **`real_noise`:** the null of both exports, read in place.
  - SEA-AD's astrocyte `cohort_30` export through `plasmode_check`'s contract, the case study's configuration and covariates, 500 label draws within stage.
  - ADNI's metabolomics export through `adni_anchor_check`'s contract, on that run's units at 80, 200 and 500 participants and the full cohort, 500 each at their seeds.
  - The truth is zero for the signed difference, `angle` and `shape`.
- **Why the null only on real noise.** A real export has no population means. A plant would be read against the sample's own configuration, which carries the noise the estimate removes.
- **Execution** follows the parents: `settings.json` bound by hash, shards, complete units resumed, records with seeds and statistics only. No sbatch array: the run is sized for the workstation.

**D9. The decision (rule version 1).** In order:
1. **Reproduction.** `reproduction_failed` unless the rebuilt cell table equals the committed one and every profile is complete.
2. **Measurement.** On the eight 45° rotation cells of `n200` and `seaad` in `equal`, the `pooled` angle must be resolved in at least 95 % of the units, have a median error within 4.5°, and beat the uncorrected angle's absolute error by a one-sided Wilcoxon signed-rank test at 0.05 / 8. Otherwise `no_measurement`.
3. **Coverage,** per trace and family. A resolved estimate misses when its interval excludes the truth. The miss counts of the signed difference, `angle` and `shape` over the family's cells are judged at a nominal 0.05 by `judge_rates`, imported from `stage_span_paper_grade_decision`. A reading with fewer than 100 resolved units is set aside and listed.
   - Every trace is judged in `equal`, `covariates`, `width` and `real_noise`.
   - `group` and `cell` are also judged in `group_dispersion`, and `cell` in `stage_dispersion`.
   - A trace outside a family is tabulated there, not judged.
4. **Usefulness,** per trace. On `n200`'s four 45° rotation cells the median width of the `angle` interval is at most 1.5 times 2·z·SD of the corrected angle's error over the cell's resolved units.
5. **Labels.** A trace is `validated` (coverage in all its families, and usefulness), `simulation_only` (coverage fails in `real_noise` alone, and usefulness holds), `uninformative` (coverage holds in every simulated family, usefulness fails) or `undercoverage`.
6. **Verdict.** `estimates_validated` when a trace is `validated`; else `simulation_only`, `uninformative` or `undercoverage`, the best label any trace reached.

- **Consequences.**
  - `estimates_validated`: open item 3 is done. A case study may report the block under a validated trace, as its own change.
  - `simulation_only`: the block stays a diagnostic, its intervals are not reported on real data, and the real-noise misses need their own diagnosis.
  - `uninformative` or `undercoverage`: the estimates stay available without an interval claim, and the interval's repair is its own change.
  - `no_measurement`: the pre-check's reading did not hold on fresh units, and the roadmap records it.
- **Why real noise can only demote to `simulation_only`.** Its truth is the null alone, and both exports are convenience data, so a failure there limits where the intervals are reported and does not undo the simulated reading (the user's decision of 2026-11-25 for the candidates).

**D10. Documentation.**
- **`docs/measurement-visibility.md`:** a section "Measuring in the full feature space", per the `latent-space-metric-compatibility` delta.
- **`docs/api/sd.md`** gains the three functions; **`docs/api/analysis.md`** the option and the record block; **`docs/api/cli.md`** the regenerated help.
- **`AGENTS.md`:** the module under "Trajectory statistics", one row in the analysis options table and one in the validation drivers table.
- **The report, `docs/roadmap.md`, `CHANGELOG.md` and `mkdocs.yml`** follow the verdict.

## Risks / Trade-offs

- **[The jackknife overstates the spread]** → It read 1.2–1.8 times the real SD of the corrected Gram's parts in probe 1. The symmetric intervals are then conservative, which coverage tolerates and the usefulness criterion bounds.
- **[The split interval was designed on the probes' units]** → Its form follows from the diagnosis of probe 3 and it was read on the same 3,000 units in probe 4, with one trace, no covariates and equal dispersion. The validation reads it on fresh seeds, under each trace, with covariates and on real noise, and its misses stayed one-sided in the probe (up to 10 of 300 on one side).
- **[ν assumes one covariance shape]** → Under the simulated dispersion families the shape is shared by construction. On real noise it need not be, which the `real_noise` family reads.
- **[The resolution floor is one number for every design]** → It is fixed before the run and judged by coverage among the resolved estimates in every family, the wide and the weak ones included.
- **[Real noise is not Gaussian and its dispersion structure is unknown]** → All three traces are judged on both exports' nulls. A failure there gives `simulation_only`, not a silent pass.
- **[Real noise is read at the null only]** → Stated in the report and the documentation. Coverage of a non-zero difference on real noise stays unread.
- **[The scalers are fitted on the sample]** → The truth is read through the unit's own scalers, as the harness's population checkpoint does, so the estimate is conditional on them. The pre-check's small negative bias (paths under 1 % short) is within the measurement margin.
- **[SEA-AD's anchor shares one cohort]** → Its rate is conditional on those donors, as every SEA-AD anchor's has been. ADNI's subsamples give independent datasets below the full cohort.
- **[O(n²) memory]** → 18 MB at ADNI's 1,501 participants. A cohort of 20,000 would need 3.2 GB, which the docstring states.
- **[An interval is read as a test]** → The record carries no p-value, the CLI help says the estimates measure and do not test, and the documentation says detection stays with the split test.

## Migration Plan

1. The estimator, its tests and its API page.
2. The analysis option, its tests and its documentation.
3. The validation driver and its tests. A local smoke replaces the cost estimate.
4. The `simulation` profile: the reproduction block first, the other families only once it reproduces.
5. The `real_noise` profile.
6. `decide`, the committed aggregates, the report, and the roadmap and documentation under the verdict.

Rollback: the module and the option are additive. Removing the option's use restores every output.

## Open Questions

- Whether a case study should report `cell` by default when several traces are `validated`. The validation's side-by-side widths answer it, and the choice belongs to the case study's own change.
