# Design

## Context

See proposal.md (Why) for the motivation. The facts below shape the approach.

- **Where the dimension is fixed.** `generate_omics` checks every indicator matrix against the reference's feature counts and draws each group × stage cell from the reference means and covariance. The semi-synthetic layer draws the baseline indicators on the reference's 367 CpGs from the dataset's one random stream, derives genes and proteins through the reference's incidence maps, and names the columns after the reference. Nothing else in the harness depends on the count: preprocessing, the fit, the checkpoints, the split test and the scan take whatever columns a dataset has.
- **What reads a dataset by position.** The attribution diagnostics align truth indicators to the joint feature order and raise when the lengths differ. The scan's population-null mask and the realized-geometry checkpoints read the population trajectories by column name. A widened dataset therefore needs truth and population entries for every column.
- **What the fidelity protocol covers.** A `delta` × `p.DMP` grid of {0, 1, 2} × {0.2, 0.5} against InterSIM (`simulations/FIDELITY.md`). A draw with no differential feature at a non-zero effect is not in it. At δ = 0 the generator, like InterSIM, switches the cross-omic blend of the expression and protein means off, so that cell is not the same model.
- **What the parents committed.** The univariate baseline's `stage_span` profile: four three-block designs at base seed 2043 (`n80`, `n200`, `n500` at δ = 2.0 and `n200_delta0.5`), thirteen cells, 500 control and 200 planted replicates at 999 permutations, with rate, paired and cell tables. The stage-effect scaling run's `band` profile: `band_n320` (δ = 0.05) with eleven cells at the same grade. The baseline's per-unit records were removed from the cluster after the merge, so only counts exist at width 1.
- **The seeds.** A unit's dataset seed is a hash of the base seed, the design name and the replicate, and its RRPP seed adds the cell. The unit builds its generator parameters from a per-design dictionary, so a design may carry any generator setting.
- **Where a unit's time goes** (the probe, profiled at n = 80 and 2,632 features, 103 s for the unit):
  - 69 s in the cross-validation. It makes about 1,100 fits per unit (5 repeats × 4 outer × 3 inner folds × 18 candidate ranks, plus the outer scores), each candidate rank from scratch. About 48 s of the 69 s is scikit-learn checking the data frame's columns one by one on every fit and prediction (5.8 million calls).
  - 31 s in the realized-geometry checkpoints: `shape` solves its Procrustes alignment from a features × features matrix, 292 decompositions per unit. At 10,528 features that matrix is 887 MB.
- **The probe** (2026-12-01, `notes.md`; scratch scripts at seeds outside every run; not results). Null copies appended after generation to stage-span datasets on three blocks, three stages, balanced groups; production with the study configs' cross-validation, 199 permutations.

  - **The fit.** At n = 80 and δ = 2.0 the share of the pooled stage program inside the span was 0.94, 0.77 and 0.43 at widths 1, 4 and 16, and the median rank 2, 3 and 6. At n = 200 and δ = 0.5 it was 0.91, 0.71 and 0.36, with ranks 3, 7 and 8. The held-out AUROC stayed above 0.92. On single units at δ = 2.0 the capture followed the features per sample across sample sizes (0.82 at 21, 0.68 at 53).
  - **Power.** At n = 80, `delta` rejected a stretch of e = 0.1 in 10, 4 and 0 of 11 units and `shape` a bend of e = 0.25 in 10, 4 and 0, against `fdr`'s 5, 4, 1 and 11, 8, 6. `angle` rejected a rotation of e = 0.5 in 11, 9 and 8, and `fdr` in all.
  - **The band.** On one unit of `band_n320` the held-out AUROC was 0.63, 0.47 and 0.46 and the capture 0.19, 0.02 and 0.004.
  - **Size.** `angle` rejected 3 of 10 null datasets at n = 200, δ = 0.5 and width 16. On 48 fresh null datasets of that cell alone `delta`, `angle` and `shape` rejected 0, 1 and 1.
  - **Timing** with the three cost changes of D6, on a loaded workstation, per unit at 658 / 2,632 / 10,528 features: `n80` 6 / 8 / 30 s; `n200` 11 / 29 / 232 s; `n200_delta0.5` 6 / 15 / 200 s; `n500` 16 / 98 / 506 s; `band_n320` 15 / 53 / 432 s; the band's stage effect at n = 80, 9 / 15 / 63 s. The fit is nearly all of it.

## Goals / Non-Goals

**Goals:**
- Let the generator add features that carry no signal without moving any committed dataset, seed stream or identifier, and with a statement of what the added features are.
- Say, under a rule fixed before any unit, whether the trajectory test holds its size at 4 and 16 times the reference features, and which analysis leads at the widest width.
- Give, for each plant of the committed map, what it lost or gained against its own 658-feature dataset, with the capture, the rank and the held-out AUROC beside it, so that a cohort can be placed by its features per sample and its stage signal.
- Make a unit at 10,528 features affordable without changing any number the package produces.

**Non-Goals:**
- A stage program in the added features, noise shared between copies, or blocks widened unequally (D1).
- Reading the measurement candidates or `concat` at width.
- A filtering step, a recommendation rule or any default in `motco analyze`.
- Any speed-up that changes a number, such as a kernel form of the fit or a cheaper selection rule.

## Decisions

**D1. The width is added as null copies of the reference, appended to the dataset the generator already makes.**
- **The setting.** `SemiSyntheticTrajectoryParams.null_feature_copies`: a positive integer c. Every block gains c copies of its reference features, so three blocks hold 658·(1 + c) features. `None` is the default and 0 normalizes to it, the hash-omitted spelling.
- **What a copy is.** For each group, one `generate_omics` call on the reference with every indicator at zero, the group's effect sizes, cell sizes and noise scales. Its features have the reference means and covariance and the same mean in every group × stage cell. A null-copy gene is distributed as a reference gene that happens to be differential at no stage.
- **Why copies of the reference.** It is the one widening with a fidelity statement that costs nothing new: the copy is the validated sampler's own output (D5). The noise keeps the reference's structure within a copy, so the fit meets correlated null features and not white noise.
- **Why null.** The roadmap's three first readings, size at many features per sample, the capture, and the map as the share of null features grows, all hold the stage program fixed and add features without it. It is also the case a label-blind filter addresses.
- **Columns.** A block's reference features first, then the copies in order, named `<feature>.null<j>`. A name clash is an error.
- **Alternative: a widened reference object** (tiled means, block-diagonal covariance, tiled incidence maps) handed to the unchanged generator. Everything downstream would work, and the stage program would spread over every copy. But the baseline indicators would be drawn on a wider matrix, so no widened dataset would contain a committed one, and sampling would decompose a 5,872 × 5,872 covariance per cell.
- **Alternative: a stage program in every copy at a weaker effect per feature.** It is the other end of what a cohort may hold, and it is what the first alternative gives. Holding the total stage signal fixed while spreading it needs a calibration like the stage-effect scaling run's, and plants defined over every copy. It is a later change that can reuse this one's streams.
- **Alternative: independent standard-normal columns.** No fidelity statement and no correlation among the added features.
- **Alternative: resampling reference features with their covariance blocks.** It gives blocks of unequal content and no cleaner statement than a whole copy.
- **Alternative: a count per block.** Real blocks differ in width by orders of magnitude. The scalar is the case a first reading should hold fixed, and it can stay the default spelling if a per-block form is added.

**D2. Each copy has its own stream, so the dataset it joins is untouched and the widths are nested.**
- **The stream.** Copy j is drawn from `np.random.default_rng([seed, NULL_COPY_STREAM, j])`, the first group's cells then the second's, after the dataset's own sampling. The convention is the out-of-span direction's (`SPAN_ALIGNMENT_STREAM`).
- **What it gives.**
  - The dataset's sampling stream is the one without the setting. The reference-feature columns, the metadata, the indicators and the plant are byte-identical to the unwidened dataset, under every mode and construction.
  - Copy j does not depend on c. The dataset at c = 3 is a column prefix of the dataset at c = 15.
  - Identity while absent is structural: without the setting no line of the new path runs.
- **Dispersion settings reach the copies.** Each copy's call takes the per-cell noise scales of `group_dispersion_scale` and `stage_dispersion_scale`, which are stated for every feature.
- **Alternative: draw the copies from the dataset's stream after everything else.** The reference features would still be untouched, but a copy would depend on what the group transform drew, and on c.

**D3. The trajectory construction stays on the reference features.**
- **What stays.** The baseline indicators, the surgeries and their destination pools, the stage-span plant with its null and planted pooled scales, and the out-of-span direction with its support are computed by the code that computes them today, on the reference. No copy receives a plant.
- **Why it is exact.** A copy's population means are constant over the cells, so in pooled-standardized coordinates the widened stage configuration is the reference's padded with zeros. Every intended `delta`, `angle` and `shape` is the one recorded without the setting, and the planted-scale fixed point is unchanged, since a copy's pooled SD has no between-cell term.
- **The out-of-span direction.** It is drawn among the reference features whose null stage means are constant. Counting the copies as available would change the direction, its support and its seed stream at every width, and `span_support` = 20 would no longer be the committed cell.
- **Alternative: compute the plant on the widened configuration.** The same plant up to rounding, at the price of byte identity and of a decomposition of a wider matrix.

**D4. Truth and the population trajectories cover every column, and the setting is invisible while absent.**
- **Truth.** A `null_feature_copies` block (the count, each block's reference and total feature counts) and indicator matrices with zero rows for the copies, so that anything aligning truth to the feature order keeps working. Indicator counts do not change.
- **Population trajectories.** The copies' base means in every cell, so the checkpoints, the span capture and the population-null mask read the widened space.
- **Identifiers.** The field joins `grid._SIGNATURE_OMIT_WHEN_NONE` and `study.config._DUMP_OMIT_WHEN_NONE`. Cell ids, signatures, matched seeds, records and dumped configs are unchanged while it is `None`.
- **Zero-effect cells keep it.** The width is part of the design, like `group_stage_sizes`, not of the group transform.
- **Study configs** accept `generator.null_feature_copies` through the generic handling of generator settings, with 0 normalized to absent at load and on an axis. `motco simulate` does not expose it.

**D5. The fidelity statement has an exact part and a part checked against InterSIM.**
- **Exact.** A null copy equals a direct `generate_omics` call at zero indicators on its stream. That call is the sampler the committed protocol validates, on the code path of a non-differential feature.
- **Against InterSIM.** InterSIM at `p.DMP` = 0 and δ = 2.0 is the same model: no differential feature, the cross-omic blend on. The committed R script is run for that one cell at the committed protocol's sample size, replicate count and seed, packed into `tests/data/intersim_null_copy_fixture.npz`, and the numpy draw is held to the committed battery and criterion. The probe ran the script at `p.DMP` = 0 on three replicates through the dev flake; it runs, with a differential rate of 0.
- **Why a second fixture.** Regenerating the committed fixture with a seventh cell would change a committed file that six cells do not need changed.
- **What is assumed and not validated.** Independence between copies and from the reference features. InterSIM has nothing to compare it with. The widened covariance is block-diagonal with the reference's blocks repeated, and the report says so beside every claim.
- **One effect size is enough.** With no differential feature the model depends on δ only through whether it is zero.

**D6. Three cost changes, none of which changes a number.**
- **(a) Arrays for the inner-loop fits.** An inner-loop fit and its prediction receive `np.asarray` of the fold's frames. That is the array scikit-learn converts the frame to, with the same memory layout, so the arithmetic is the same. The outer-fold scores are still fitted on frames, and the returned models on the full-input array, as before.
- **(b) One fit per inner fold.** NIPALS extracts components in sequence, and the first k of a rank-K fit are the rank-k fit's bit for bit. Without a sparsity design, each inner fold is fitted once at the largest candidate rank. A lower candidate's rotations and coefficients are rebuilt from the leading k components with the estimator's own post-fit expressions, and its held-out predictions are those of a separate fit exactly.
  - **Checked in the probe.** For ranks 2 to 19 on three synthetic folds, components and predictions were equal by `np.array_equal`. In the harness, 16 units at 658 and 2,632 features matched the unchanged code in every recorded field, and 9 units at 658, 2,632 and 10,528 features matched the per-rank fits.
  - **What it leans on.** The estimator's fitted centring and scaling vectors, which are private attributes, and three lines of its post-fit algebra. The sparse estimator already mirrors the same internals. The identity fixture fails loudly if a scikit-learn release changes them.
  - **The sparse path** keeps one fit per candidate: its candidates differ in keep fraction, and its components depend on the support.
  - **`n_jobs`.** The inner pool distributes candidates. On the dense path there is one fit per fold and no pool is started; the argument is still accepted.
- **(c) Wide checkpoints in their row space.** In `geometry_from_means`, group-stage means with more than 1,000 columns are replaced by their coordinates in an orthonormal basis of their row space (a QR of the transposed means), at most groups × stages dimensions. The map is an isometry on everything the statistics use, so path lengths, `delta`, `angle` and `shape` are the full-column values to rounding.
  - **Equal rows stay equal.** The QR alone leaves bit-identical rows apart by rounding (a constant group's path came out at 1.7e-15 on 1,316 columns), and the statistics' degeneracy tolerances are absolute (1e-15). Rows equal in the input are therefore given equal coordinates, so a zero step, a zero net displacement or a constant trajectory is exactly zero, as on the full columns.
  - **Why a threshold.** Below it the code path is the old one, so every committed checkpoint value and every fixture is byte-identical. The generator's widest unwidened checkpoint has 658 columns and the narrowest three-block widened one 1,316.
  - **Why in the diagnostics.** The tested statistics are measured in at most 20 dimensions and never reach it. `motco.stats.trajectory` is not touched, so no p-value can move.
- **Alternative: a kernel form of the fit**, or the SVD algorithm for the first singular vectors. Both are much faster at many features and neither is bit-identical, so every committed count would have to be re-read.
- **Alternative: make the checkpoints optional.** The unit is the parent's and builds its own evaluation parameters, so it could not turn them off, and the span capture is computed with them.
- **Alternative: change the Procrustes primitive at every dimension.** It would also make `concat` affordable, and it would move the last bits of `shape` in committed latent measurements above 2K dimensions.

**D7. The unit is the parent's, and a design keeps its name at every width.**
- **The unit.** `univariate_baseline_check.evaluate_unit`, handed a settings block of the shape its `stage_span` profile writes. One dataset, one cross-validated production fit, the trajectory statistics with their null distributions, the split test and the scan on the fit's standardized features at the unit's RRPP seed, and `pca_matched` as the one recorded space.
- **The width.** A width w sets `null_feature_copies` to w − 1 in a design's generator and changes nothing else. Each profile and width has its own settings and output directory.
- **Why the name is kept.** The seeds hash the design name. With the committed name a unit at width 4 or 16 has the dataset seed and the RRPP seed of the same unit at width 1. By D2 its dataset is the width-1 dataset with features appended, and the draws permute the same rows. The only thing that differs between the widths of a unit is the appended features.
- **What it buys.** Costs and gains are read within unit (D12), which a comparison of two independent samples of 200 cannot match.
- **Alternative: new design names per width**, as the group-dispersion run used. New datasets at every width, and the width effect read across independent samples.

**D8. Three profiles, and width 16 only where it is informative.**
- **Widths.** 1 (658 features), 4 (2,632) and 16 (10,528). The steps are equal on the log scale, and 16 reaches SEA-AD's 125 features per donor at n = 80 (132) and 21 to 53 per sample at n = 500 to 200, the range a filtered multi-omic cohort is likely to sit in.
- **`core`**: the univariate baseline's four designs and thirteen cells.
  - Widths 1 and 4: every design and cell.
  - Width 16: every cell of `n80`, `n200` and `n200_delta0.5`; the two controls of `n500`.
- **`band`**: `band_n320` with its eleven cells at widths 1 and 4, and its two controls at width 16. In the probe its held-out AUROC fell from 0.63 to 0.47 at width 4 and its capture from 0.19 to 0.02, so at width 16 only size is left to read.
- **`small`**: `band_n80`, the band's stage effect at n = 80 and balanced groups, anchor and translation at every width. It has almost no stage signal out of fold (AUROC 0.54 in the probe) and reaches 132 features per sample. No committed design is null-only at that ratio.
- **Units.** 16,600 at width 1, 16,600 at width 4 and 12,600 at width 16: 45,800.
- **Why `n500` and the band are controls-only at width 16.** A unit there costs about 500 and 430 s against 30 s for `n80`. Their planted cells would be about 520 core-hours of the run for two designs, one of which has no stage signal left.
- **Not run.** Widths 2, 8 and 64; four stages; unbalanced groups; two blocks; the feature-set surgeries, whose plants already keep about 1 % of their energy in the span.
- **Alternative: every cell of every design at width 16.** About 1,450 core-hours against about 920.
- **Alternative: width 8 as the widest.** Half the cost, and it stops at 66 features per sample at n = 80 and 10 at n = 500.

**D9. Width 1 is the gate.**
- At width 1 the units of `core` and `band` carry no `null_feature_copies` key, so their settings are the parents' and their units the committed ones. For every design, cell and arm the available and rejected counts must equal the committed rate tables.
- It is the end-to-end check, on the cluster, that the three cost changes and the changed generator leave the committed numbers where they were. It also gives the per-unit records at width 1 that D12 pairs against.
- **Bound by sha256:** `settings.json`, `rate_table.csv`, `paired_table.csv` and `cell_table.csv` of both parent profiles.
- With D6 the 16,600 units cost about 50 core-hours, less than rerunning one design did before.

**D10. Size is judged in one family per width.**
- **The readings.** `delta`, `angle` and `shape`, each at p < 0.05, on the anchor and the translation of every design at widths 4 and 16. The single statistics are judged, not the omnibus, as in the group-dispersion run.
- **The rule.** `judge_rates` of the stage-span paper grade, imported unchanged. At 500 replicates the bound is 34 rejections.
- **The families.** `width_4` and `width_16`, each over the four designs of `core`, `band_n320` and `band_n80`: 36 readings, 3 allowed above the bound, ceiling 41.
- **`band_n80` has its own reference.** It is the one design with no committed reading. Its six width-1 readings form a family (1 allowed, ceiling 37). If it fails, the design leaves the width families (30 readings, 3 allowed, ceiling 40) and is reported apart, since a failure at width 1 is not a failure of width.
- **A reading below 450 available units is unavailable**, and an unavailable reading fails its family.
- **Why by width and not by stage effect.** The verdict has to say up to which width size holds. Which design failed is in the family's record.

**D11. The verdict is the parent's map, read at width 16.**
- **Order**, the first that applies:
  1. `reproduction_failed`: the gate.
  2. `size_excess`: `width_4` or `width_16` fails. The decision names the narrowest failing width. The map of a width whose family holds is still recorded.
  3. `no_admissible_baseline`: neither `fdr` nor `total` holds size on the width-16 controls.
  4. From the width-16 labels: `complementary` (each side leads in at least one cell), `production_leads`, `baseline_leads` (only one side does) or `unresolved`.
- **The labels.** `univariate_baseline_check.label_cells`, imported unchanged: for each signal cell, paired exact tests of the production omnibus against each admissible per-feature arm on the same units, at 0.025 divided by the cells of that width, with a margin of 0.10. Width 16 has 33 signal cells, width 4 and width 1 have 53.
- **Why the parent's rule.** The question is whether its verdict, `complementary`, survives. The same rule on the same cells and seeds answers it without a new threshold.
- **Why width 16 decides.** It is the claim the documentation would make. Width 4's verdict is recorded beside it, and so is width 1's on this run's units. The parent judged its labels in a family of 71 cells with the surgery profile, so a label at the margin may differ from the committed one; the report compares them.
- **Alternative: a verdict on the count of lost leads.** It needs a threshold for how many losses are too many, chosen after a probe that saw rates.

**D12. What is reported beside the verdict.**
- **Costs and gains within unit.** For every signal cell at widths 4 and 16 (86 pair-cells), and for the production omnibus, the cell's target statistic, `fdr` and `total`: `width_costs`, `width_gains` or `unresolved` against the same units at width 1. The test is the parent's exact test on discordant pairs (`production_latent_space_check.paired_p_values`) at 0.025 / 86, with a 0.10 margin on the paired difference in rate. A unit that failed at either width leaves its pair and is counted.
- **The fit.** By design and width: the selected rank's quantiles, the median held-out AUROC, the median share of the pooled stage program and of the population group difference inside the span.
- **The grade.** The parent's characterization grade per design and width (`names_kind` | `detects_only` | `no_detected_cell`).
- **Recorded arms.** `production` (the omnibus), `scan`, `fdr`, `total`, `span`, `complement` and `pca_matched`: a label per size family under the same rule, and every rate per design, cell and width.
- **The `small` profile's rates** at the three widths.
- None of these changes the verdict.
- **No added arm.** The unit is the parent's. A within-stage null or a sparse fit on the same units would be read by a later run on these seeds.

**D13. Execution follows the parent.**
- One script, `scripts/feature_count_check.py`, with `run --profile core|band|small --width 1|4|16`, `merge --profile --width` and `decide`; a `settings.json` per profile and width bound by hash with the parents' sha256; round-robin shards; resume by complete unit key; JSONL records with seeds, statistics and counts only; an sbatch array with profile, width and dry-run variables, BLAS pinned to one thread, run on `ing` from a clean worktree at a pushed revision.
- Where a profile and width hold designs with different cell lists (`core` at width 16), the settings hold one unit block per cell list, each of the parent's shape.
- Width 1 is run and merged first. Widths 4 and 16 are not merged until the reproduction passes.
- The merge uses the parent's rate, paired and cell tables and accounting, imported unchanged.
- Committed: aggregates, the decision, provenance and the report under `results/feature-count-<date>/`. Records stay on the cluster.

## Risks / Trade-offs

- **[The rule was written after a probe that saw rejection rates]** → The probe ran 199 permutations on a handful of replicates at seeds outside the run. The size rule and the labels are the repository's standing ones with no threshold chosen from the probe. The designs kept at width 16 were chosen from its timings and from the band's lost stage signal, and the report says so.
- **[The verdict the probe predicts is a loss for production]** → The product is the map by width: which plants lose how much at 33, 53 and 132 features per sample, where the per-feature test loses too, and where size holds. That is what a cohort's filter is chosen from.
- **[Null copies are not what a cohort's extra features are]** → Real features carry weak signal, share factors and differ by block. The copies are the worst case for a variance-following fit in one respect (pure noise) and a mild one in another (no factor that runs through every feature). The report states both beside every claim, and the dense case is named as the next change.
- **[The single fit leans on scikit-learn internals]** → It is pinned three ways: exact-equality tests per rank, the committed identity fixture, and the gate's 16,600 reproduced units. A release that breaks it breaks a test, not a result.
- **[A cost change is not exact on the cluster's BLAS]** → The gate is run there. A mismatch stops the reading and is diagnosed, never waived.
- **[The 1,000-column threshold splits one function into two paths]** → Both are tested against each other on the same means at 1,316 columns, and the constant is named.
- **[Paired labels at width 1 need this run's records]** → Width 1 is run first and must reproduce the committed counts, so the pairs rest on units that are the committed ones.
- **[Memory at 10,528 features]** → A unit holds several n × 10,528 matrices and the scan's draws. The smoke records peak memory by design, and the array's request is set from it.
- **[Compute overrun]** → The smoke measures per-unit time by design and width. The levers are, in order: the planted cells of `n200` and `n200_delta0.5` at width 16 at 100 replicates (about 130 core-hours); `n500`'s controls at width 16 (about 140); the band's planted cells at width 4 (about 25). The projection goes to the user with a cap.
- **[`size_excess` leaves the widest map unread]** → The narrower width's map is recorded, and a size failure at many features per sample is itself the finding a cohort needs first.

## Migration Plan

The package gains one opt-in generator setting and three cost changes (0.28.0); no default moves and no committed identifier or number changes.
- **On `complementary`:** the documentation states that the map holds up to 10,528 features, with the cells each side keeps and the costs by width. The roadmap's dimension entry is rewritten with the features per sample read.
- **On `baseline_leads`:** the documentation states that the trajectory test keeps no detection advantage at 16 times the features, with the width-4 reading beside it, and that a cohort above the features per sample at which production still led is read by the per-feature test first or filtered label-blind upstream. The roadmap opens the candidates at width (sparse stage-PLS first) on these seeds.
- **On `production_leads` or `unresolved`:** the documentation states the labels as read; under `unresolved` the width-4 map is the widest claim.
- **On `size_excess`:** the documentation states the narrowest width and the features per sample at which size was lost, for which statistic and design, and the interpretability statement of that statistic gains a dimension clause. The roadmap opens a diagnosis as its own change. The map at a width whose family holds is stated with that scope.
- **On `no_admissible_baseline`:** the documentation states that no per-feature combination held size at width 16, and the comparison stops at width 4.
- **Under any verdict:** the costs and gains, the capture, the rank and the AUROC by features per sample go to the measurement-visibility page as guidance for placing a cohort; roadmap open item 15 moves to Done; the entries that waited on it (the candidates' size at many features per sample) are updated.
- **Rollback:** the setting is opt-in and absent everywhere. Removing it, the driver, the tests and the report restores the previous state; the cost changes can be reverted on their own, since no number depends on them.

## Open Questions

- The core-hour cap and the memory request for the arrays are set from the smoke, at the approval gate.
