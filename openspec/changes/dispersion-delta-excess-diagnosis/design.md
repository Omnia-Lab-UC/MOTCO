# Design

## Context

See proposal.md (Why) for the motivation. The facts below shape the approach.

- **Two sources of excess were separated by the group-dispersion run's recorded arm** (`results/group-dispersion-2026-11-24/`, rejections of 500 on the anchor at n = 200, δ = 2.0, `delta` / `angle` / `shape`):

  | design | unrestricted draws | draws within group |
  |---|---|---|
  | equal dispersion, balanced | 34 / 22 / 23 | 36 / 19 / 22 |
  | s = 2, balanced | 332 / 27 / 27 | 319 / 29 / 28 |
  | s = 2, share 0.8 (wider group the smaller) | 412 / 94 / 118 | 288 / 22 / 10 |
  | s = 2, share 0.2 (wider group the larger) | 109 / 2 / 0 | 223 / 21 / 30 |

  The exchange of residuals between groups is one source. It inflates all three statistics where the wider group is the smaller and deflates them where it is the larger, and the within-group draws remove it. What they leave is on `delta` at δ = 2.0, and on all three statistics in the band (497 / 233 / 113 at δ = 0.05, balanced, s = 2).
- **Why a fixed basis cannot show the guessed source.** A draw within group keeps each group's dispersion, so in any fixed coordinates the null carries the same noise-driven path-length difference as the data. The guess is about what is not fixed: the stage directions are fitted on the measured samples, each group's stage means carry noise in proportion to its dispersion, and the directions lean toward that noise. The wider group's stage means then project further on directions that partly hold their own noise. A draw moves the residuals and keeps the directions, so the alignment is in the observed statistic and absent from the null.
- **The same reading was made once on real noise.** The predictive subspace's size excess on the SEA-AD anchor was traced to the in-sample fit read under RRPP's draws, and coordinates fitted out of fold restored size (roadmap item 19, `both_restore`).
- **The pre-check** (2026-11-30, `notes.md`; scratch, 999 permutations, seeds outside every run; not a result).
  - **The basis.** Under draws within group at n = 200, δ = 2.0 and s = 2, `delta` rejected 31, 31 and 22 times of 50 on the units' own scores (balanced, share 0.8, share 0.2), and 0, 1 and 3 times on a basis fitted to a second sample of the same population. At 25 replicates the other columns read 19, 19, 10 and 25 on their own scores (n = 80, n = 500, δ = 0.5, the band) against 1, 1, 2 and 0.
  - **The paths.** At n = 200 and δ = 2.0 the wider group's path was the longer in 82 to 100 % of units on its own scores and in 40 to 50 % on the independent basis. In the band it stayed the longer on the independent basis too (92 % of units, by 78 % in the mean), and `delta` rejected 0 of 25 there under draws within group: a noise-driven path difference in fixed coordinates is in the null as well.
  - **The refit null** read 0 to 2 of 50 on every statistic at n = 200 and δ = 2.0, and 11 / 6 / 5 of 25 in the band at s = 2.
- **The parent's unit.** `group_dispersion_check.evaluate_unit` runs the univariate baseline's unit and then the within-group arm on a refit at the recorded rank. Its reading helper takes any coordinate matrix and any strata.
- **The seeds.** A unit's dataset seed is a hash of the base seed, the design name and the replicate, and its RRPP seed adds the cell. A committed name gives the committed datasets and draws.
- **The generator draws in a fixed order.** One stream draws the differential indicators and then each group's noise. The population is set by the first draws, so the same seed with the noise taken from another stream gives another sample of the same population.
- **The rule.** `judge_rates` takes rows of available and rejected counts. At 500 replicates a reading exceeds above 34. The families of 15, 21 and 12 readings allow 2, 2 and 1 exceedances and have ceilings of 39, 40 and 39.
- **What was seen before this rule was written.** Every rate of the group-dispersion run and of the unbalance diagnosis, and the pre-check's.

## Goals / Non-Goals

**Goals:**
- Say, under a rule fixed before any unit, whether the excess that within-group draws leave is produced by fitting the stage space on the measured samples.
- Read it on the committed units, so that only the sample that fitted the basis differs from a committed reading.
- Record whether a null that refits the stage space in every draw holds size, as the starting evidence of the change the verdict opens.

**Non-Goals:**
- Adopting any arm. The judged arm needs a second sample of the population, and the refit arm has no power or specificity reading.
- A split-sample or cross-fitted basis, an out-of-fold coordinate system, or any change to the cross-validation.
- A reading at four stages, with covariates or on a cohort's table.

## Decisions

**D1. Every unit is a committed null unit, rerun at its name and seeds, and every design is a gate.**
- The new arms are read on the datasets, the fits and the draws behind the committed counts, so a difference between the two bases is a difference on the same units.
- The per-unit records of the group-dispersion run no longer exist, so the units are regenerated through that run's unit, imported unchanged.
- **The gate:** for each of the sixteen designs, every arm's available and rejected counts on the anchor must equal the committed `rate_table.csv` and `within_group_table.csv` of its profile.
- **Alternative: fresh designs under new names.** The in-sample arm would then be a new reading too, and nothing would tie the run to the counts the roadmap quotes.

**D2. Sixteen designs in three families.**

| family | designs | question |
|---|---|---|
| `control` | `n200`, `n200_r0.8`, `n500_r0.8`, `n200_delta0.5_r0.8`, `band_n320_r0.8` | does an independent basis hold size at equal dispersion? |
| `balanced` | `n200_r0.5_s1.25`, `n200_r0.5_s1.5`, `n200_r0.5_s2`, `n80_r0.5_s2`, `n500_r0.5_s2`, `n200_delta0.5_r0.5_s2`, `band_n320_r0.5_s2` | is the excess gone where no exchange of residuals is involved? |
| `unbalanced` | `n200_r0.8_s1.5`, `n200_r0.8_s2`, `n200_r0.2_s1.5`, `n200_r0.2_s2` | is it gone where the within-group draws moved the reading most, in both directions? |

- **`balanced` carries the question.** With equal groups the unrestricted and the within-group readings nearly agree, so what remains is not the exchange of residuals. The family holds the scale ladder at n = 200 and the largest scale at every column the parent read: n = 80 and 500, δ = 0.5 and the band.
- **`control` gives each column an equal-dispersion reference.** The balanced equal-dispersion designs of the other columns belong to the univariate baseline and the stage-effect scaling run, which have no within-group arm. The group-dispersion run's own equal-dispersion designs at a share of 0.8 are used: n = 500, δ = 0.5 and the band.
- **n = 80 has no control.** Its only committed equal-dispersion design holds 5 samples per stage in the smaller group, which the unbalance diagnosis set aside.
- **Left out:** the shares 0.65 and 0.35, and the unbalanced designs of the other columns. They lie between designs that are read, and the verdict does not turn on them.
- **Alternative: the parent's full cross (46 designs).** Three times the run for the same three questions.

**D3. The independent sample is the unit's population with noise from another stream.**
- **How it is built.** The driver follows the generator's own steps for the unit's parameters and seed: the cell sizes, the differential indicators from the unit's stream, the coupled indicators, the plant (which leaves the anchor unchanged) and each group's noise scale. The two groups' noise is then drawn from a second generator. The dataset keeps the unit's truth and population trajectories.
- **The second stream's seed** is the comparison's hash on the base seed, the design, `"basis"` and the replicate, so it differs from every generator and RRPP seed.
- **The check that it is the generator.** Handed the unit's own stream in place of the second one, the builder must return the unit's dataset exactly. The pre-check's builder did on one unit of each design.
- **Alternative: the same seed with doubled cells, through the public parameters.** The two datasets would then share random numbers across cells.
- **Alternative: a noise-seed parameter on the generator.** A package change with its own identity pins, for one validation driver.
- **Alternative: a split of the unit's own sample.** The measured half has half the cells, so its in-sample counterpart is not a committed reading (proposal, Non-goals).

**D4. The basis is production's fit of the independent sample, at the unit's recorded rank.**
- The independent sample goes through the production pipeline with its own pooled preprocessing, and the stage PLS is fitted at the rank the unit's cross-validation selected, with no cross-validation.
- The unit's pooled-standardized features, the matrix its own fit was fitted to, are projected by the independent fit's `transform`.
- **Why the unit's rank.** The measured dimension is then the committed reading's, and only the fitting sample differs.
- **Why its own preprocessing.** Scalers taken from the unit would make the basis depend on the measured samples through 658 scale factors.
- **Check.** With the unit's own fitted model in place of the independent one, the path reproduces the within-group arm: the statistics to numerical precision (`transform` against the stored training scores differed by 9e-14 at most in the pre-check) and the p-values.

**D5. The judged arm reads draws within group.**
- The question is what those draws leave, so the judged reading is the committed within-group arm with the basis changed: the same samples, residual draws, seed and rank.
- The unrestricted draws on the independent basis are recorded (D8). They are expected to fail where the groups are unequal, for the exchange of residuals, whatever the basis.

**D6. Three families, judged by `judge_rates` on `delta`, `angle` and `shape` at p < 0.05.**
- m = 15, 21 and 12. A reading with fewer than 450 available units of 500 is unavailable and fails its family.
- All three statistics are judged, as in the parents. The excess at δ = 2.0 is `delta`'s, and in the band it is on all three.
- **Why families and not designs.** Sixteen designs judged one by one would give an arm with exact size about sixteen chances of some failure.

**D7. The verdict follows a fixed order.**
1. `reproduction_failed`: the gate.
2. `reference_failed`: `control` fails. An independent basis does not hold size at equal dispersion, so it is no reference, and nothing is read about the excess.
3. `excess_remains`: `balanced` fails. The excess survives a basis the samples did not fit, so the in-sample fit is not its source, or not its only one.
4. `unbalanced_excess_remains`: `unbalanced` fails. With equal groups the excess is the fit's; with unequal groups something else remains under draws within group.
5. `in_sample_fit`: every family holds. On the same samples, draws and rank, the statistics hold size once the basis is fitted elsewhere.

Every family is recorded whatever the verdict.

**D8. The recorded arms.**
- **`independent_unrestricted`.** The independent basis under RRPP's unrestricted draws at the unit's seed.
- **`refit_within`: the stage fit inside the null.**
  - **What it is.** Freedman–Lane on the features. The reduced model (group and stage) is fitted to the unit's pooled-standardized features. Each draw permutes its residuals within group, with the indices RRPP draws for the within-group arm at the unit's seed. The production estimator is fitted to the draw's features and the stage labels at the unit's rank, and `delta`, `angle` and `shape` are computed on its training scores. The p-value is the harness's, against the production statistics.
  - **Why it answers the guess from the other side.** The null statistic then carries the fit's lean toward each group's noise, as the observed one does.
  - **Checks.** The fit of the unpermuted features gives the production statistics exactly (`same_statistics`; a unit that differs leaves this arm only). With the refit replaced by a projection on the unit's fixed basis, the null statistics equal the within-group arm's to numerical precision, since the reduced fit and the projection are both linear.
  - **Why recorded and not judged.** A null is adopted on size, power and specificity together, and this run has no plant. The rank is fixed inside the draws, which is cheaper than the cross-validation production runs and not the same procedure.
  - **It is not expected to hold everywhere.** The pre-check read it within size at δ = 2.0 and at 11 / 6 / 5 of 25 in the band at s = 2. Its draws keep the reduced model's fitted stage means, noise included, and every refit leans on that noise again. That is a guess, and the run's labels by family say where the arm holds.
- **From the parent, unchanged:** the omnibus, `scan`, `fdr`, `total`, `span`, `complement`, `pca_matched` and the within-group statistics.
- Each recorded arm gets a label per family under the same rule. None changes the verdict.

**D9. What is reported beside the verdict.**
- **The in-sample arm on the same families.** The within-group arm's label per family, from this run's records. Under `in_sample_fit` the two labels together are the finding: the same units fail on their own basis and hold on another.
- **Path lengths.** Per unit and basis, the two groups' path lengths and their within-cell dispersion in the coordinates. Per design and basis the tables give the second group's path length over the first's minus one (mean, median and the share above zero), the dispersion ratio and the mean path length. The second group is the wider one under a scale.
- **Why the mean path length.** It gives the share of the own-score path that the independent basis keeps. At δ = 2.0 the pre-check read 0.95 to 0.97. At a weak stage effect most of the own-score path is fitted, and the share is low (0.28 and 0.38 in the band's pre-check). A `holds` there says that the null is valid on a basis the samples did not fit. It does not say that such a basis measures the band's stage program.
- **The fit.** The selected rank and held-out AUROC by design.

**D10. Execution follows the parents.**
- One script with `run`, `merge` and `decide`; `settings.json` bound by hash with the parent files' sha256; round-robin shards; resume by complete unit key; JSONL records with seeds, statistics and counts only.
- A failure of a new arm is recorded for that arm and leaves the unit's other arms.
- An sbatch array with a dry-run variable, BLAS pinned to one thread, run on `ing` from a clean worktree at a pushed revision.
- Committed: aggregates, the decision, provenance and the report under `results/dispersion-diagnosis-<date>/`. Records stay on the cluster.

## Risks / Trade-offs

- **[The rule was written after a pre-check that saw rejection rates]** → The pre-check ran four designs at n = 200 and six at the other columns, at seeds outside the run, and the rule is the repository's standing size rule with no threshold taken from it. The report says so beside the verdict.
- **[The verdict is the one the pre-check predicts]** → What the run adds is the grade (500 replicates on the committed units), the scale ladder, the columns the pre-check read at 25 replicates, and the refit arm's labels by family.
- **[The judged arm is an oracle]** → It locates the excess and repairs nothing: no cohort has a second sample of its population. The refit arm is the cohort-feasible counterpart, and it is recorded only.
- **[An independent basis keeps little of the path at a weak stage effect]** → The share is reported by design (D9), and the report states what a `holds` means where it is low.
- **[No arm's power is read]** → Every unit is a null unit. The report states that a basis or a null that holds size here has no power reading.
- **[The builder uses the generator's internal steps]** → The exact-reproduction test (D3) fails if the generator's order of draws changes.
- **[The band's refit arm is slow]** → The band's cross-validation selects ranks up to 19, and each draw fits at the unit's rank (24 s per unit in the mean and 59 s at most on the workstation). The smoke times every design, and the cap is set from it.
- **[The gate fails]** → The reading stops. A mismatch is diagnosed, never waived.
- **[The result is read as a finding about a cohort]** → The noise is Gaussian with one scale on every feature of one group. Neither case study's dispersion has been read, and neither rejects.

## Migration Plan

No package change and no default moves. What each verdict changes in the documentation:
- **`in_sample_fit`:** the documentation states that the excess under unequal group dispersion is produced by fitting the stage space on the measured samples, with both bases' rates by family and the path-length readings. It follows that no permutation of residuals in a fixed fitted basis restores size, and that a repair must put the fit inside the null or take it off the measured samples. Roadmap open item 17 moves to Done, and a new open item holds that repair, starting from the refit arm's recorded labels, with size, power and specificity to be read. Open item 3 notes that its full-space estimate has no fitted basis, so this term does not arise there, and that the per-group trace is still needed. The interpretability statement keeps its dispersion clause, since production is unchanged.
- **`excess_remains` or `unbalanced_excess_remains`:** the documentation states that the guess is refuted or incomplete, with the families that failed on the independent basis and how much of the excess it removed. Open item 17 stays open, narrowed to what the independent basis leaves.
- **`reference_failed`:** nothing is read about the excess. The roadmap records that an independent basis loses size at equal dispersion, and a diagnosis of that comes first.
- **Rollback:** removing the driver, its tests, the aggregates and the report restores the previous state.

## Open Questions

- The core-hour cap for the array is set from the smoke timing, at the approval gate.
