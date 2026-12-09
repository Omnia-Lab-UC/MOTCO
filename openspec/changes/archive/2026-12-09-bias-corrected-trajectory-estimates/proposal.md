# Proposal

## Why

A group difference outside the stage-supervised span is detected but not measured. The split test's complement rejects it (item 16), but no fixed low-dimensional space holds it (item 14), and the full feature space reads noise as geometry: at `n200` the `concat` angle reads 20–26° when the groups do not differ, and a planted 45° rotation 3.1–3.5° too wide.

Open item 3's pre-check (2026-12-03, `corrected_measures`) removed that noise in closed form. `delta`, `angle` and `shape` are functions of the Gram matrix of the LS-mean vectors. The sample Gram exceeds the population one by tr(Σ)·L(XᵀX)⁻¹Lᵀ in expectation, and the full model's residuals estimate tr(Σ) without bias.
- **The angle.** On the four judged cells the corrected angle is 0.7–0.9° narrow in the median, with an RMSE of 2.4–2.6° against 4.3–4.5°. It reads a rotation at φ = 90 as well as at φ = 0.
- **`delta` and `shape`.** With a trace per group the anchor's `delta` under a dispersion scale of 2 goes from 1.77 to 0.65 (population 0). The half-step bend loses its attenuation (0.209 → 0.228 against 0.223).

Four things keep the estimate out of a case study.
- **It is a script.** The estimator lives in `scripts/bias_corrected_trajectory_precheck.py`. `motco analyze` cannot run it, and it has never been run with covariates.
- **It has no interval.** With no rotation the corrected angle is exactly 0° in 65–68 of 100 units and 17–23° at the 90th percentile.
- **It does not say when it has nothing to say.** At the weak design the corrected angle has no value in 85 % of the units. In the probes for this proposal (`notes.md`, not results) no unit there had both net displacements two standard errors above zero, and on the SEA-AD table at 7,968 features 7 of 100 did.
- **Nothing is read on real noise.** Two measurement candidates held size in simulation and then exceeded it on SEA-AD's noise (items 17 and 18).

## What Changes

- **The estimator in the package.** A new module `motco.stats.corrected` holds the pre-check's estimator unchanged.
  - **`ls_mean_gram`** returns the Gram matrix of the LS-mean vectors, its expected noise excess and the trace or traces behind it. Trace strata are any labels, one per sample: none (one trace), the groups, or the group × stage cells.
  - **`gram_statistics`** reads each group's path length, their signed difference, `delta`, the net-displacement `angle` and `shape` from a Gram matrix.
  - **`estimate_corrected_difference`** returns the uncorrected and the corrected statistics, each corrected one with its resolution and its interval.
  - **It measures and does not test.** No permutation is drawn and no p-value is returned. The permutation null carries the same excess, so rejection rates are not expected to change.
- **Intervals from a delete-one jackknife, not from the bootstrap the roadmap sketched.** Four probes for this proposal chose them (`notes.md`; exploratory, not results).
  - **Why not the bootstrap.** A row drawn twice adds its own squared norm to the cross products, and no trace removes it. The row bootstrap's percentile interval covered a planted 45° in 82 of 100 units and the null's 0° in 25, and at 7,968 features its best interval covered in 56 and 63 of 100.
  - **The jackknife** deletes one sample at a time within its group × stage cell. It has a closed form for any full-rank model, so it costs one pass over the features, needs no seed and draws nothing.
  - **The lengths and `shape`.** The signed path-length difference, each path length and `shape` take the estimate ± z·SE. Under the trace that matches the dispersion these covered 96–100 of 100 wherever they were resolved.
  - **The `angle` needs more.** The noise in InterSIM's blocks has about 8 effective dimensions, so the angle's error is skewed, and the jackknife standard error is smallest where the corrected angle is too narrow. A symmetric interval missed planted rotations in 17–32 of 300 units against a nominal 15, always on that side.
  - **The split interval.** The part of the cosine's error that the correction itself accounts for is read as a chi-square on the noise's effective degrees of freedom, estimated from the residual rows. The rest of the jackknife variance is read as normal. On the same 3,000 units it missed 0–10 of 300 in every cell and was narrower in nine cells of ten.
- **A resolution rule.** A corrected squared length is *resolved* when it is at least a fixed multiple of its jackknife standard error. `angle` needs both net displacements resolved; the path lengths, their difference, `delta` and `shape` need every stage step of both groups. An unresolved statistic is reported as such, with no corrected value and no interval.
- **An opt-in in `motco analyze`.** `TrajectoryAnalysisParams.corrected_estimates` (`pooled` | `group` | `cell`; CLI `--corrected-estimates`) runs the estimator on the analysis's joint features with its full model and LS-mean rows, covariates included.
  - **The record** gains a `corrected_estimates` block after `measurement` and any `span_split` and `interaction_scan` block: the traces, and for each statistic the uncorrected value, the corrected value, its resolution and its interval.
  - **It combines with every other option** and needs no permutation. It is rejected with the `pc1` estimator and with a cell of fewer than three samples.
  - **Every other output is unchanged**, and without the setting every output equals the previous release's.
- **A validation driver.** `scripts/corrected_estimates_check.py` (`run --profile simulation|real_noise`, `merge`, `decide`) reads the estimates against known truths. No permutation is drawn, so it is sized for the workstation.
  - **`simulation`** reruns the pre-check's 4,400 units, whose committed table must reproduce, and then reads fresh units at base seed 2044 in five families: equal dispersion (the latent-space comparison's three designs and fourteen cells), unequal group dispersion, unequal stage dispersion, covariates (the covariate validation's construction), and 4 and 16 times the features.
  - **`real_noise`** reads the null on both exports in place under their contracts: SEA-AD's astrocyte export and ADNI's metabolomics export at 80, 200 and 500 participants and the full cohort, with labels permuted within stage, where every true difference is zero.
- **A predeclared decision** (`corrected_estimates_decision.json`, rule version 1).
  - **Reproduction** of the pre-check gates everything.
  - **Measurement:** the pre-check's rule on fresh units, at `n200` and on the SEA-AD table.
  - **Coverage:** the intervals of the resolved estimates miss the truth at no more than the nominal 0.05, judged per family and per trace by the count-plus-ceiling rule.
  - **Usefulness:** at `n200` the angle's interval is no more than 1.5 times as wide as one built from the real spread.
  - **Verdict:** `reproduction_failed` | `no_measurement` | `undercoverage` | `uninformative` | `simulation_only` (coverage holds in simulation and fails on real noise) | `estimates_validated`, with a label per trace.
- **Documentation.**
  - **`docs/measurement-visibility.md`:** a section on measuring in the full feature space. It covers what the corrected estimates measure, what an interval and an unresolved statistic mean, and why they are not a test.
  - **API pages:** `docs/api/sd.md`, `docs/api/analysis.md` and `docs/api/cli.md`.
  - **Report:** a dated report with aggregates under `results/`.
  - **Roadmap and repository guide:** open item 3 and `AGENTS.md`.
  - **Version:** the next minor version after the one on `main` when this is implemented.

**Non-goals.** Each is a separate change:
- applying the estimates to SEA-AD or ADNI. A case-study repository does that, pinning this release, and only for a trace the decision labels `validated`;
- a test built on the corrected statistics, including whether a per-group trace gives a `delta` that holds size under unequal dispersion (open item 17);
- the same estimates in the complement of the fitted span, or block by block;
- the corrected estimates in the simulation harness or in study configs;
- a PC1 orientation from the corrected Gram, and more than two groups;
- plants on real noise. A real export has no population means, so only its null has a known truth.

## Capabilities

### New Capabilities
- `bias-corrected-trajectory-estimates`: the full-space estimator. It covers the LS-mean Gram and its noise excess under one or several traces, the statistics read from a Gram matrix, the resolution rule, the delete-one jackknife and the intervals.
- `corrected-estimates-validation`: the estimator's validation. It covers the simulation and real-noise profiles, reproduction of the pre-check, the predeclared decision and the dated report.

### Modified Capabilities
- `real-data-trajectory-analysis`: `analyze_trajectories` and `motco analyze` gain the opt-in corrected estimates and their record block, byte-identical when absent.
- `module-contracts`: `motco.stats.corrected` joins the public import surface of `motco.stats`.
- `latent-space-metric-compatibility`: the measurement-visibility documentation states what the corrected estimates measure and how an interval, an unresolved statistic and the validation's verdict are read.

## Impact

- **Code:**
  - `src/motco/stats/corrected.py` (new) and the `motco.stats` namespace;
  - `src/motco/analysis.py` (parameter, validation, record block) and `src/motco/cli.py` (flag, printed lines);
  - `src/motco/__init__.py` (version) and `CHANGELOG.md`.
- **Scripts:** `scripts/corrected_estimates_check.py`. It imports `bias_corrected_trajectory_precheck`, `latent_space_comparison`, `covariate_type_i_check`, `candidate_simulation_check`, `plasmode_check`, `adni_anchor_check` and `stage_span_paper_grade_decision` and changes none of them.
- **Tests:**
  - the package estimator against the pre-check's functions, and its uncorrected statistics against `estimate_difference`;
  - the traces against their defining equations, and one stratum against the pooled trace;
  - the closed-form jackknife against brute-force refits, with and without covariates and under each trace;
  - the effective degrees of freedom against known spectra;
  - the symmetric and the split intervals, the resolution rule and every unresolved path;
  - analysis byte identity without the setting, unchanged outputs with it, and the analysis path against the primitive;
  - driver reproduction, resume and settings binding, and every decision path.
- **Compute:** about 41,000 simulated units and 2,500 real-noise units with no permutation, estimated at 20–40 core-hours on the workstation from the probes' seconds per unit. A local smoke replaces the estimate before launch. No cluster run is planned.
- **Data:** the real-noise profile reads the SEA-AD and ADNI exports in place on this workstation. The files' sha256 must equal their parents' committed settings. Records hold seeds and statistics only, never a donor identifier, a label vector or a donor-level value.
- **Compatibility:** every committed configuration, fixture and report is unchanged. The analysis option is off by default, and the module is new.
