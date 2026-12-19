# Design

## Context

See proposal.md (Why) for the motivation. The facts below shape the approach.

- **What the dispersion diagnosis read in the band** (`results/dispersion-diagnosis-2026-11-30/`, rejections of 500, `delta` / `angle` / `shape`; δ = 0.05, n = 320):

  | design | own, unrestricted | own, within group | independent, within group (judged) | independent, unrestricted | refit null | `pca_matched` `angle` |
  |---|---|---|---|---|---|---|
  | `band_n320_r0.8` (equal dispersion) | 24 / 37 / 30 | 23 / 34 / 26 | 13 / **42** / 19 | 20 / 40 / 20 | 24 / 51 / 35 | 71 |
  | `band_n320_r0.5_s2` | 498 / 229 / 120 | 497 / 233 / 113 | 14 / **49** / 26 | 76 / 43 / 23 | 139 / 198 / 100 | — |

  The two bold readings are above their families' ceilings (39 and 40) and gave `reference_failed`. On the same basis `delta` reads 13 and 14, about half of the 25 an exact test expects.
- **A group-blind basis fitted without the stage labels fails the same way, and more.** PCA at the production rank reads `angle` at 73, 108 and 87 of 500 on the stage-effect scaling run's balanced band anchors (`band_n320`, `band_n1280_half`, `band_n1280`), where production reads 25, 26 and 35. At δ ≥ 0.25 the same arm reads 23 to 27.
- **What the draws put in the null.** RRPP's draws are Freedman–Lane's: the reduced model's fitted values plus its permuted residuals. With no group effect the fitted values are the stage means pooled over the groups, and they carry the pooled means' noise. A draw adds each cell's own noise on top. So the two groups' trajectories in a draw share the stage program plus one layer of noise that the data's trajectories do not share in addition to their own: the trajectory common to both groups is longer in the null than in the data. At δ = 2.0 the stage program dwarfs that layer. In the band it does not.
- **What a longer common trajectory does to each statistic.** `angle` is the angle between the two groups' net displacements, each the common net displacement plus the group's own deviation, so a longer common part gives smaller null angles and the observed one rejects too often. `delta` is the difference of two path lengths, which grows with the common part when the deviations are fixed, so its null is too wide and it rejects too seldom. Both signs are the ones the committed band readings show on the independent basis.
- **Why the own basis shows less of it.** The own fit puts the measured samples' noise into the stage directions, so the stage program looks stronger in the own scores than it is: the independent basis keeps 0.31 to 0.41 of the own-score path in the band. The pooled means' noise is then small beside the apparent program.
- **None of this is about which sample fitted the basis.** It is a guess that the committed tables agree with and cannot decide: the diagnosis read one null per basis.
- **The pre-check** (2026-12-10, `notes.md`; scratch, 999 permutations, seeds outside every run; not a result). Null datasets of the band at shares of 0.8 and 0.5 (300 each) and of δ = 0.5 at a share of 0.8 (150), each read at forced ranks of 2, 10 and 19 on its own basis and on a basis fitted to a second sample, under unrestricted draws.
  - **The common trajectory.** On the independent basis its squared length in the Freedman–Lane draws was 1.28 to 1.70 times the data's in the band. With the population means in place of the fitted values it was 0.94 to 1.12 times, and under the exchange within stage 0.97 to 1.00. At δ = 0.5 every null read 1.00 to 1.02.
  - **The counts in the band, balanced groups** (of 300, ranks 2 / 10 / 19). `angle`: 5 / 22 / 26 under Freedman–Lane draws, 11 / 17 / 16 with the population means, 8 / 14 / 12 under the exchange. `delta`: 4 / 7 / 7, 13 / 19 / 17 and 9 / 11 / 15. At rank 19, 14 units rejected `angle` under Freedman–Lane draws alone and none under the exchange alone.
  - **At a share of 0.8** the gap was smaller: `angle` 16 / 24 / 24, 19 / 21 / 19 and 15 / 19 / 19, with 5 units against none at rank 19.
  - **It grows with the rank.** At rank 2 no null exceeded on either design, and Freedman–Lane's `angle` read 5 of 300 with balanced groups.
  - **The own basis** read 8 to 17 of 300 on every statistic under both of its nulls.
  - **At δ = 0.5** the three nulls agreed exactly on `angle` (3 or 4 of 150) and within two rejections on `delta`.
  - **What it did not run.** The cross-validated rank, draws within group, the samples' deviations from the population means (`population_null`), and a scale of 2.
- **Two nulls are available in simulation that a cohort does not have.**
  - **Draws about the population means.** The generator's population cell means are exact in the units the fit reads (`PopulationTrajectories`, M-values for methylation). The samples' deviations from them are the noise itself, which is exchangeable within a group at any dispersion scale. On a basis the samples did not fit, the population means plus the permuted deviations are a draw of the data's own distribution.
  - **Exchange within stage.** With no group effect at all, the group labels are exchangeable within a stage. Production's fit, its cross-validation folds and its rank read the features and the stage labels only, so the own basis is unchanged by that exchange, and so is any basis fitted elsewhere.
- **The rule.** `judge_rates` takes rows of available and rejected counts. At 1,000 replicates a reading exceeds above 63. Families of 18 and 9 readings allow 2 and 1 exceedances and have ceilings of 70 and 68.
- **What was seen before this rule was written.** Every rate of the dispersion diagnosis, of the group-dispersion run and of the stage-effect scaling run, and the pre-check's.

## Goals / Non-Goals

**Goals:**
- Say, under a rule fixed before any unit, whether a stage basis the measured samples did not fit holds size at a weak stage effect.
- Say whether the excess the dispersion diagnosis read there recurs on fresh units, and if it does, whether it belongs to the basis or to the permutation null's fitted means.
- Name the reference that open item 17's reading can use, and the stage effects at which Freedman–Lane draws on a fixed basis hold.

**Non-Goals:**
- Reading open item 17's source. The eleven unequal-dispersion designs need their own fresh units and decision.
- Adopting any null. The population null and the independent basis need what no cohort has, and the exchange within stage has no power or specificity reading.
- A reading at four stages, with covariates, at other feature counts or on a cohort's table.

## Decisions

**D1. The judged units are fresh, and the two committed designs that failed are rerun as a gate.**
- **Why fresh.** The band was chosen for diagnosis because two of its readings failed. A second reading of the same units would inherit that selection, as the unbalance diagnosis found when a committed 0.088 read 0.045 on fresh datasets (roadmap item 27).
- **Why the gate.** `band_n320_r0.8` and `band_n320_r0.5_s2` are rerun at their names and seeds through `dispersion_diagnosis_check.evaluate_unit`, imported unchanged, at 500 replicates. Every arm's counts must equal the diagnosis's committed `rate_table.csv` and `within_group_table.csv`, the 42 and the 49 included. That ties this driver's bases, seeds and environment to the readings it diagnoses.
- **What the gate units add.** The new nulls are read on them and reported beside the committed counts: on the units where Freedman–Lane read 42, what the population null reads. Those readings are descriptive and outside both families.
- **Alternative: judge the committed units.** The new nulls are unseen there, but the units were selected on a reading the nulls are correlated with.
- **Alternative: no gate.** A thousand units cheaper, and nothing would tie the fresh readings to the counts the roadmap quotes.

**D2. Six fresh designs: the band three ways, and a stage-effect ladder.**

| design | n | δ | share | s | question |
|---|---|---|---|---|---|
| `ib_band_r0.8` | 320 | 0.05 | 0.8 | 1 | the reading that gave `reference_failed`, on fresh units |
| `ib_band_r0.5` | 320 | 0.05 | 0.5 | 1 | the same with equal groups: is unbalance needed? |
| `ib_band_r0.5_s2` | 320 | 0.05 | 0.5 | 2 | the diagnosis's second failing reading, on fresh units |
| `ib_delta0.1_r0.8` | 320 | 0.1 | 0.8 | 1 | the ladder |
| `ib_delta0.2_r0.8` | 320 | 0.2 | 0.8 | 1 | the ladder |
| `ib_delta0.5_r0.8` | 320 | 0.5 | 0.8 | 1 | the ladder's top, where every committed reading holds |

- **Generators.** Each is the committed `band_n320` generator of the group-dispersion run's `columns` profile with the share and the scale set by `group_dispersion_check.design_generator`, and on the ladder with the three stage-effect keys replaced. Nothing else differs.
- **Names and seeds.** The names are new, and the seeds are the comparison's hashes on the base seed 2043 and the name, so no dataset, draw or independent sample is a committed one.
- **1,000 replicates.** The failing readings were 42 and 49 of 500, rates of 0.084 and 0.098. At 1,000 replicates a rate of 0.084 lies 2.3 standard errors above the reading's bound and above the family's ceiling, and a rate of 0.05 exceeds the bound in 2.8 % of readings.
- **Why a ladder.** One column says that the band fails. A ladder says where a fixed basis starts to hold under residual permutation, which is the scope the documentation needs, and it shows whether the excess falls as the stage program grows against the same noise.
- **Left out:** larger samples at δ = 0.05 (the stage-effect scaling run's `band_n1280`), the share 0.2 and the scales 1.25 and 1.5. The first is four times the cost per unit. The others belong to open item 17's reading.

**D3. A fresh unit is the dataset, the production fit and its evaluation.**
- The diagnosis's unit also runs the split test, the scan, the false-discovery reading, PCA at the production rank and the refit null. None answers this question, and the refit null alone is a third of the band's unit.
- A fresh unit generates the dataset, fits production with its cross-validation (`pls_cv`, rank floor 2, net displacement) and evaluates it at the unit's RRPP seed, as the univariate baseline's unit does for its production arm. Its statistics, p-values and rank must equal that unit's on the same dataset and seed.

**D4. Two bases, and the independent one also at fixed ranks.**
- **Own:** the production scores.
- **Independent:** the diagnosis's, with its builder and its `basis_seed` function imported unchanged. Production is fitted to a second sample of the unit's population at the unit's cross-validated rank, with no cross-validation and under its own pooled preprocessing, and the unit's pooled-standardized features are projected by that fit.
- **Fixed ranks 2 and 19.** The cross-validated rank is selected on the measured samples, from 2 to the cap of 19 in the band. The independent basis at that rank is therefore not wholly a basis the samples did not choose. The same independent sample fitted at ranks 2 and 19 is, and it brackets the band's range. In the pre-check the Freedman–Lane excess was absent at rank 2 and largest at rank 19, so these readings also say how the excess moves with the measured dimension. They are recorded.
- **Alternative: the rank from the independent sample's own cross-validation.** A second cross-validated fit per unit, which doubles the run, and the measured dimension would then differ from the committed reading's.

**D5. Four nulls on one set of indices.**

All draws are taken at the unit's RRPP seed. The within-group indices are the ones `RRPP(..., strata=<group>)` draws, so `fl_within` is the diagnosis's judged arm.

| null | fitted part | permuted part | draws | bases |
|---|---|---|---|---|
| `fl_within` | reduced model's fitted values | its residuals | within group | all |
| `fl_unrestricted` | reduced model's fitted values | its residuals | unrestricted | own, independent |
| `population_means` | projected population cell means | reduced model's residuals | within group | independent |
| `population_null` | projected population cell means | the samples' deviations from them | within group | independent, fixed ranks |
| `exchange` | none | the rows | within stage | own, independent |

- **`population_null` is the reference.** On a basis the samples did not fit, the deviations from the population means are the noise, exchangeable within a group at any scale, so each draw is a draw of the data's distribution. Two things in it are still read from the measured samples and not refitted in a draw: the pooled scalers and, at the cross-validated rank, the rank. The fixed-rank readings remove the second.
- **`population_means` separates the two halves of a Freedman–Lane draw.** It keeps the estimated residuals and replaces only the fitted values. If it holds where `fl_within` exceeds, the fitted values carry the excess.
- **The population means.** `dataset.population_trajectories` under the unit's own fitted preprocessor (`transform_population`), one row per sample, projected by the basis's model. A test compares them with the cell means of a large independent sample.
- **`exchange` is the one null here that needs nothing a cohort lacks.** It is recorded on both bases. It tests the absence of any group effect, a group offset included, where the trajectory test's null keeps the offset in its reduced model; and at unequal dispersion the labels are not exchangeable, so on `ib_band_r0.5_s2` its reading is recorded and expected to fail.
- **`population_null` is not read on the own basis.** The own basis is fitted to the deviations themselves, so the draws would not be draws of the data's distribution.
- **Draws within group at equal dispersion too.** The diagnosis judged the within-group arm in every family, and its failing reading at equal dispersion is that arm's. `fl_unrestricted` is recorded beside it.

**D6. The observed statistic is one per basis.**
- Every null on a basis is compared with the same observed `delta`, `angle` and `shape`, the harness's statistics on that basis's coordinates, by the harness's p-value rule.
- The nulls on a basis share one loop of 999 draws, so a difference between two nulls' p-values on a unit is a difference in what was permuted, not in which indices were drawn.

**D7. The common trajectory is recorded where the guess says to look.**
- Per unit and basis: the squared length of the net displacement pooled over the two groups (the mean of the two groups' last-stage minus first-stage LS means), in the observed LS means, in the projected population means, and as the mean over each null's draws.
- Per design and basis the tables give each null's mean over the observed mean. The guess predicts a ratio above one for the Freedman–Lane draws in the band, near one for the population null and the exchange, and near one for every null at δ = 0.5.
- The path lengths and within-cell dispersions of the diagnosis's `path_geometry` are recorded as there.

**D8. Two families, a fixed order, and everything else beside the verdict.**
- **`reference` (m = 18):** `population_null` on the independent basis at the cross-validated rank, `delta`, `angle` and `shape` at p < 0.05, on the six fresh designs.
- **`replication` (m = 9):** `fl_within` on the same basis, on the three fresh designs at δ = 0.05.
- A reading with fewer than 900 available units of 1,000 is unavailable and fails its family.
- **The verdict**, the first that applies:
  1. `reproduction_failed`: the gate.
  2. `reference_invalid`: `reference` fails. A basis the samples did not fit loses size under draws of the data's own distribution, so the builder, the projection, the selected rank or the statistic is at fault, and nothing is read about the Freedman–Lane draws.
  3. `not_replicated`: both families hold. On fresh units the independent basis holds size in the band under the draws the diagnosis judged.
  4. `estimated_null`: `reference` holds and `replication` fails. The basis holds under the population null and loses size under Freedman–Lane draws on the same units and indices, so the excess belongs to the null's fitted values and not to the basis.
- **Why `reference` is judged first.** `replication` reads a difference between nulls only if the basis has one null under which it holds.
- **Why the ladder is not a family.** Where between δ = 0.05 and 0.5 the Freedman–Lane draws come back is a map, read design by design. A family over it would fail or hold on where the ladder's steps were put.
- **Beside the verdict, deciding nothing:**
  - a label per null and basis under the same rule, on the three fresh designs at δ = 0.05 and on the three others;
  - the ladder: by δ, the counts of `fl_within`, `population_means` and `population_null` on the independent basis and of `fl_unrestricted` and `exchange` on the own basis;
  - the fixed-rank readings;
  - the common-trajectory ratios by design and basis (D7);
  - the gate designs' counts under every new null beside their committed counts;
  - the selected rank and held-out AUROC by design.

**D9. Execution follows the parents.**
- One script with `run`, `merge` and `decide`; `settings.json` bound by hash with the parent files' sha256; round-robin shards; resume by complete unit key; JSONL records with seeds, statistics and counts only.
- A failure of one basis or one null is recorded for it and leaves the unit's other readings.
- An sbatch array with a dry-run variable, BLAS pinned to one thread, run on `ing` from a clean worktree at a pushed revision.
- Committed: aggregates, the decision, provenance and the report under `results/independent-basis-<date>/`. Records stay on the cluster.

## Risks / Trade-offs

- **[The rule was written after a pre-check that saw rejection rates]** → The pre-check ran at seeds outside the run and at forced ranks, and the rule is the repository's standing size rule with no threshold taken from it. The report says so beside the verdict.
- **[The verdict is the one the pre-check predicts]** → What the run adds is the grade (1,000 replicates), the cross-validated rank the diagnosis read, the second failing design, the ladder and the tie to the committed counts.
- **[`population_null` is not exactly exact at the cross-validated rank]** → The rank and the pooled scalers are read from the measured samples. The fixed-rank readings are recorded beside the judged one, and `reference_invalid` names the rank among its candidates.
- **[The judged nulls are oracles]** → They locate the excess and repair nothing: no cohort has its population means or a second sample. `exchange` is the cohort-feasible reading, recorded only, and it tests a wider null.
- **[A finding about Freedman–Lane draws is read as a finding about production]** → Production's own readings are recorded on every fresh design under its own draws and under the exchange. The report states them beside the independent basis's, and states that the committed own-basis band readings hold at equal dispersion.
- **[No null's power is read]** → Every unit is a null unit. The report states that a null that holds size here has no power reading.
- **[The ladder's steps miss the transition]** → Three steps between 0.05 and 0.5. The report gives the map it read and says between which steps the reading changes.
- **[The gate fails]** → The reading stops. A mismatch is diagnosed, never waived.
- **[The result is read as a finding about a cohort]** → Gaussian noise at 658 features, three stages, no covariates. The case studies' held-out AUROC (0.60 and 0.64) is the band's, which is why the band matters, but neither cohort was read against these nulls.

## Migration Plan

No package change and no default moves. What each verdict changes in the documentation:
- **`estimated_null`:** the documentation states that a stage basis the measured samples did not fit holds size at a weak stage effect under draws about the population means, and that Freedman–Lane draws on it do not: the reduced model's fitted stage means carry noise that every draw keeps, which lengthens the trajectory common to both groups. It gives the ladder, the common-trajectory ratios and production's own readings. Roadmap open item 18 moves to Done. Open item 17 names its reference: the independent basis under the population null, read on fresh units of the unequal-dispersion designs under a decision written before they run. If production's own `angle` exceeds on a fresh band design, the "Not yet established" entry on the stage effect says so with the count, and a new open item holds what a null would need there.
- **`not_replicated`:** the documentation states that the diagnosis's two failing readings did not recur at 1,000 replicates on fresh units, with the counts. Open item 18 moves to Done, and open item 17's reading uses the independent basis under draws within group, on fresh units.
- **`reference_invalid`:** nothing is read about the Freedman–Lane draws. Open item 18 stays open, narrowed to what the fixed-rank readings and the exchange show.
- **Rollback:** removing the driver, its tests, the aggregates and the report restores the previous state.

## Open Questions

- The core-hour cap for the array is set from the smoke timing, at the approval gate.
