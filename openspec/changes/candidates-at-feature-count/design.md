# Design

## Context

See proposal.md (Why) for the motivation. The facts below shape the approach.

- **What item 30 committed.** `results/feature-count-2026-12-01/` holds, for each of nine profile-widths, the settings, a rate table (every arm of the univariate baseline's unit by design and cell), a paired table (the production omnibus against `scan`, `fdr` and `total`) and a cell table, and the decision. Its per-unit records are not committed. Their sha256 is in `PROVENANCE.txt`, and copies exist on `ing` and on one workstation.
- **What item 28 committed.** `results/candidate-simulation-2026-11-25/committed/rate_table.csv` holds `delta`, `angle` and `shape` singly at p < 0.05 for `pls_cv`, `predictive_orthonormal` and `weighted` on `n80`, `n200`, `n500`, `n200_delta0.5` and `band_n320`, and for `sparse_block` on `n200`, `n200_delta0.5` and `band_n320`. Those designs, cells and seeds are item 30's width-1 units.
- **How each parent builds a unit.**
  - `feature_count_check.profile_settings(profile, width)` returns parent-shaped blocks, and `evaluate_unit(unit, block)` is the univariate baseline's unit: one dataset, one cross-validated production fit, the trajectory statistics, the split test, the scan and `fdr` on the fit's standardized features, and `pca_matched`. The record holds the rank and every arm's rejection. It does not return the fit.
  - `candidate_simulation_check.evaluate_unit(unit, settings, arms)` generates the same dataset from a parent-shaped block held in a group of its settings. For `weighted` and `sparse_block` it makes one cross-validated fit with only `integration_params` changed, read from the settings' arm definitions. For `predictive_orthonormal` it fits production again.
  - `group_dispersion_check.forced_rank_params` refits production at a recorded rank with no cross-validation, and its `same_statistics` checks that the refit is the unit's fit. That run and its two diagnoses added their arms this way.
- **The per-feature arms do not depend on the latent fit.** The scan and `fdr` read the pooled-standardized features. A candidate is therefore paired against the unit's own `fdr` and `total`.
- **The sparse cross-validation.** `plsda_doubleCV` scores every (rank, keep fraction) pair: 18 ranks × 5 fractions on each of 60 inner folds, each from its own fit, 5,400 fits per unit. `SparsePLSDA` extracts components in sequence with a fixed budget per component, so a component depends on the earlier ones and not on the requested rank. `_leading_components` (0.28.0) already rebuilds a lower rank from a higher-rank fit with the estimator's post-fit expressions, which the sparse estimator mirrors.
- **The probe** (2026-12-02, `notes.md`; scratch scripts at base seed 990019; no permutation drawn, so no test was read).
  - **The fit.** The table in proposal.md. At 10,528 features the sparse fit's span holds 0.88, 0.94 and 0.84 of the pooled stage program at `n80`, `n200` and `n200_delta0.5`, against 0.42, 0.67 and 0.36 for production, at ranks 2, 2 and 3–4 against 6–9, 4–5 and 7–8. `weighted` keeps production's capture at a lower rank. On `band_n320` every fit's held-out AUROC is 0.53–0.54 at 2,632 features and 0.51–0.52 at 10,528.
  - **The selected budget.** At 658 features the full budget in 15 of 18 units of `n80`, `n200` and `n200_delta0.5`. At 10,528 features 0.1–0.2 at δ = 2.0 and n ≤ 200, and 0.05, the ladder's floor, in 5 of 6 units at δ = 0.5.
  - **Exactness of one fit per keep fraction.** In 6 units (`n80` at 658, 2,632 and 10,528 features, `n200` at 2,632, `n200_delta0.5` and `band_n320` at 658, the last at rank 19) the patched route's latent matrix and metadata equalled the package's exactly. It made 300 inner fits where the package makes 5,400.
  - **Timing** of the fit per unit (medians, 12 workers on the office workstation, at 658 / 2,632 / 10,528 features):

    | design | production | `sparse_block`, one fit per keep fraction |
    |---|---|---|
    | `n80` | 1.8 / 2.7 / 7.9 s | 10 / 17 / 60 s |
    | `n200` | 2.2 / 4.5 / 38 s | 12 / 27 / 229 s |
    | `n200_delta0.5` | 2.3 / 4.8 / 36 s | 13 / 28 / 249 s |
    | `n500` | 4.4 / 14 / 183 s | 20 / 73 / 332 s |
    | `band_n320` | 3.2 / 7.6 / 100 s | 16 / 39 / 251 s |

    The sparse fit as packaged took 31–87 s at 658 features, 101–169 s at 2,632 and 377 s at `n80` and 10,528. `weighted` costs a production fit. Generating a dataset takes 0.2 / 0.7 / 2.5 s and an arm's evaluation at 999 permutations 0.3–0.6 s at every width.
  - **The iteration cap.** In 21 of the probe's 71 processes at least one sparse component reached the estimator's 1,000 iterations.

## Goals / Non-Goals

**Goals:**
- Say, under a rule fixed before any unit, whether a candidate holds size at 4 and 16 times the reference features and leads the per-feature test on any cell at the widest width.
- Read every candidate on the datasets and permutations item 30 read production on, so that a candidate, production and the per-feature arms are compared within unit.
- Make the sparse arm affordable at 10,528 features without changing a number.

**Non-Goals:**
- A composed unit that shares one production fit between the two parents' code paths (D2).
- A sparse arm other than the shipped default, and any tuning of a candidate from this run's readings.
- A statement about a candidate's off-target behaviour that decides anything. The grade is recorded.

## Decisions

**D1. One fit per inner fold and keep fraction on the sparse path.**
- **The rule.** With a sparsity design, each inner fold is fitted once per keep fraction at the largest candidate rank, and each lower rank at that fraction is scored from the leading components (`_leading_components`). The fraction 1.0 is `PLSRegression.fit`, as before.
- **Why it is exact.** The thresholded power method of component k reads only the deflated matrices left by components 1 to k − 1, with the same budget at every component. A fit whose response residual becomes constant stops at the same component either way. The rebuilt rotations and coefficients use the expressions `SparsePLSDA._fit_sparse` ends with.
- **The parallel inner loop** (`n_jobs`) distributes keep fractions instead of candidates. Its results equal the serial ones, as today.
- **What stays.** The candidate order, the tie rules (smaller rank, then fuller budget), the outer scores and the per-repeat refits.
- **How it is pinned.** Exact-equality tests per rank and scope; the comparison with a per-candidate reference route kept in the tests; the existing sparse tests; and gate G2 below on the cluster.
- **Alternative: leave the sparse path as it is.** The sparse arm would cost four to seven times as much in the probe, about six at 10,528 features: several thousand core-hours.
- **Alternative: a shorter ladder or a lower rank cap for this run.** Each changes the arm, so the width-1 units would no longer be item 28's.

**D2. A unit is item 30's unit plus three arms on the same dataset and seed.**
- **`baseline`.** `feature_count_check.evaluate_unit`, imported unchanged, on the block `feature_count_check.profile_settings` builds. It gives production's omnibus and single statistics, `fdr`, `total` and the recorded arms, and the rank. The driver refuses to build a profile-width whose rebuilt settings differ from item 30's committed ones, naming the keys.
- **`predictive_orthonormal`.** The unit's dataset again, production refitted at the baseline's rank (`forced_rank_params`), `pls_coordinates_from_pls` on that fit, and one evaluation at the unit's RRPP seed. The refit's score statistics and p-values under the same draws must equal the baseline's production ones (`same_statistics`, and equal p-values); a unit that fails is `inconsistent`, leaves the arm's rates and is counted. The arm runs in the same call as `baseline`.
- **`weighted` and `sparse_block`.** `candidate_simulation_check.evaluate_unit`, imported unchanged, on settings that wrap the unit's block as one of its groups, with its arm catalogue and every design listed for the sparse arm. Each is one cross-validated fit and one evaluation.
- **Rejections.** The single statistics at p < 0.05 and the omnibus at min p ≤ 0.05 / 3, the univariate baseline's rules, for every arm.
- **Records.** One line per (unit, arm). `--arms` takes `production` (the baseline and the predictive arm), `weighted` and `sparse_block`; a resume skips complete keys of its own shard file, as in item 28.
- **Alternative: one composed unit with one production fit** feeding the trajectory arms, the scan and the predictive arm. It saves nothing over the refit and re-implements both parents' unit code in a third place.
- **Alternative: read `fdr` and production per unit from item 30's merged records**, bound by the sha256 its provenance commits. It saves about 300 core-hours and makes the reading depend on files outside the repository.
- **Alternative: item 28's `pls_cv` arm as the reference.** It has no per-feature arm, and its production fit would be a second one beside the baseline's.

**D3. The designs, cells, widths and seeds are item 30's.**
- **Kept.** The three profiles, the design names, the widths 1, 4 and 16, and its trim at width 16 (`n500` and `band_n320` on their controls). Every unit therefore has item 30's dataset seed and RRPP seed, and its dataset at width 4 or 16 is its width-1 dataset with null features appended.
- **Every arm runs every design and cell.** One unit list and one family composition serve the four arms. `sparse_block` is no longer limited to item 28's three designs, which were chosen for its cost before D1.
- **Width 1 is run for every arm.** It carries the gates (D4) and the units each arm's width costs are paired against. `sparse_block` at width 1 on `n80`, `n500` and `band_n80` has no committed parent and is a first reading.
- **Alternative: only widths 4 and 16.** It loses gate G2 and the within-unit costs, and saves under a tenth of the run.
- **Alternative: leave `n500` out of the sparse arm at width 16.** Its 1,000 controls are about 90 of the sparse arm's 910 workstation core-hours, and leaving them out would give that arm a family of its own. It stays a lever (Risks).

**D4. Three checks tie the run to committed numbers.**
- **G1, every width.** For each profile-width, the baseline's rate and paired tables, built by item 30's merge functions, must equal item 30's committed tables in every row.
- **G2, width 1.** Each candidate's `delta`, `angle` and `shape` counts must equal item 28's committed rate table on the designs it holds: `predictive_orthonormal` and `weighted` on `n80`, `n200`, `n500`, `n200_delta0.5` and `band_n320` (378 rows), `sparse_block` on `n200`, `n200_delta0.5` and `band_n320` (111 rows). It checks the cost change of D1, the refit route of D2 and the cluster's environment.
- **Per unit.** The predictive arm's consistency check (D2).
- **Order.** Width 1 is run and merged first for every arm. Widths 4 and 16 are not merged until G1 and G2 pass at width 1. G1 is checked again at each wide merge.
- A mismatch stops the reading and is diagnosed, never waived.

**D5. Size is judged per arm in item 30's families.**
- **The reading.** `feature_count_check.size_reading`, imported unchanged, on a view of the merged tables in which the arm's `delta`, `angle` and `shape` stand in production's rows. The families are `width_4` and `width_16` over the controls of every design the arm ran at that width, with `band_n80` entering when the arm's own six width-1 readings of it hold.
- **Sizes.** 36 readings with `band_n80` (3 allowed above 34 of 500, ceiling 41), 30 without it (3 allowed, ceiling 40), as in item 30. A family formed over fewer designs, after a lever of the Risks section, takes its allowance and ceiling from the same rule.
- **A reading below 450 available units is unavailable** and fails its family. An inconsistent or failed unit is not available.

**D6. The map is item 30's, with the candidate in production's place.**
- **The pairs.** For each signal cell, the candidate's omnibus against the unit's `fdr` and `total` by `univariate_baseline_check.paired_row`.
- **The labels.** `univariate_baseline_check.label_cells`, the function item 30's map calls, imported unchanged, on the arm's view and with the divisor below: `candidate_leads` when it gains on every admissible per-feature arm, `baseline_leads` when one of them gains on it, else `unresolved`.
- **Admissible arms.** The per-feature arms that hold size at that width on this run's controls, by `feature_count_check.arm_admissibility`. Under G1 these are item 30's: `fdr` and `total` at widths 1 and 16, `fdr` at width 4.
- **The level.** 0.025 over the signal cells of the width times the three candidates: 0.025 / 99 at width 16 and 0.025 / 159 at widths 1 and 4, with the 0.10 margin. Three arms are read on the same cells, and a lead by any of them changes the verdict. The divisors are fixed, whether or not every arm ran every cell.
- **Alternative: 0.025 over the cells alone, as item 30.** A lead would then be three times as likely by chance as production's was.

**D7. The verdicts.**
- **Each arm at width 16**, the first that applies: `not_run` | `size_excess` (its `width_16` family fails; its map is still recorded) | `restores_leads` (at least one cell `candidate_leads`) | `baseline_leads` (none, and at least one cell `baseline_leads`) | `unresolved`.
- **The run**, the first that applies:
  1. `reproduction_failed`: G1 or G2.
  2. `candidate_restores`: an arm reads `restores_leads`.
  3. `baseline_leads`: an arm reads `baseline_leads`.
  4. `unresolved`: an arm reads `unresolved`.
  5. `size_excess`: every arm run at width 16 fails size there.
- **Why one led cell.** It is the rule under which production's map read `baseline_leads`: no cell led at width 16. The same rule on the same cells and units says whether a candidate changes that, with no threshold chosen after a probe.
- **Why width 16.** It is item 30's verdict width. The same labels at widths 1 and 4 are recorded per arm.
- **Alternative: a verdict on the count of led cells against production's 12 at width 1.** It needs a threshold for how many are enough.

**D8. What is reported beside the verdict.**
- **Against production.** For each arm and each signal cell at widths 4 and 16, the candidate against production on the same units, on the omnibus and on the cell's target statistic: `candidate_gains`, `candidate_loses` or `unresolved`, by the exact test on discordant pairs at 0.025 / 258 with the 0.10 margin (86 cells × 3 arms).
- **Against width 1.** Each arm's omnibus and target statistic at widths 4 and 16 against its own units at width 1, paired and labelled as item 30 labelled production's width costs (`feature_count_check.width_pair_label`), at the same 0.025 / 258.
- **The fit.** By design, width and arm: the rank's quantiles, the median held-out AUROC, the median capture of the pooled stage program and of the group difference, and for `sparse_block` the keep fraction's distribution, the share of units at the ladder's floor and the support by block.
- **The grade.** `univariate_baseline_check.characterization_grade` on each arm's view, per design and width.
- **The maps at widths 1 and 4**, each arm's verdict there, and each candidate's width-1 rates beside item 28's on the designs that run did not read.
- **The predictive arm's inconsistent units**, counted by design and width.
- None of these changes a verdict.

**D9. Execution.**
- One script with `run --profile --width --arms`, `merge --profile --width` and `decide`. A `settings.json` per profile and width holds item 30's settings for that profile-width, the candidate wrapper and every bound sha256 under one hash; each arm selection is recorded outside the hash. Round-robin shards; JSONL records with seeds, statistics and counts only; an sbatch array with profile, width, arms, designs and dry-run variables, BLAS pinned to one thread, run on `ing` from a clean worktree at a pushed revision.
- **`merge` writes every pairing as counts.** The candidate against each per-feature arm, the candidate against production, and each arm at a wide width against its own width-1 units (read from the width-1 merged records) are tables of paired and discordant counts. `decide` reads tables only, so the committed aggregates regenerate the decision.
- **Tiers.**
  1. `production` and `weighted` at every width (about 670 core-hours on `ing`).
  2. `sparse_block` at widths 1 and 4, and at width 16 on `n80` and `band_n80` (about 570).
  3. `sparse_block` at width 16 on `n200`, `n200_delta0.5`, `n500` and `band_n320` (about 1,070).
- **A predeclared stop.** Tier 3 need not run when tier 2's readings of `n80` and `band_n80` at width 16 already fail the arm's `width_16` family: more of them above the bound than the family allows, or one above its ceiling. The family cannot hold whatever tier 3 reads, the arm is `size_excess`, and its map is recorded on `n80` alone. The user may launch tiers 2 and 3 together and forgo the stop.
- Each tier has its own projection from the smoke, its own cap and approval. The decision rule is committed before tier 1 and is not amended between tiers.
- Committed: aggregates, the decision, provenance and the report under `results/candidate-feature-count-<date>/`. Records stay on the cluster.

## Risks / Trade-offs

- **[The rule was written after a probe]** → The probe drew no permutation, so it saw no rejection. It saw captures, ranks and keep fractions, which is why `sparse_block` is expected to gain. The size rule and the labels are the repository's standing ones, and the tiers were cut from its timings.
- **[The sparse fit selects in sample and no draw refits it]** → Size is judged first for each arm, on 500 controls per design and width, and an arm that fails reads `size_excess` whatever its map shows. The SEA-AD plasmode's `size_excess` stays a recorded limit under every verdict.
- **[The ladder's floor binds]** → At δ = 0.5 and 10,528 features five of the probe's six units selected 0.05. The share of units at the floor is reported by design and width, and a deeper ladder is named as the follow-up when an arm at the floor does not restore.
- **[A lead on one cell is called a restoration]** → The verdict names the cells, and the report gives each arm's led cells by plant family beside production's 12 at 658 features. The documentation states the count, not only the label.
- **[The single fit leans on scikit-learn internals]** → As in 0.28.0: exact-equality tests, the reference route in the tests and G2 on the cluster. A release that breaks it breaks a test.
- **[Two production fits per unit when `weighted` runs]** → `weighted` is its own fit by definition. The predictive arm adds a fixed-rank fit, not a cross-validation.
- **[The refit is not the unit's fit]** → Checked per unit on statistics and p-values. G2 holds the route to item 28's counts, which were built on the cross-validated fit itself.
- **[Compute]** → The largest run so far, about 2,300 core-hours, half of it `sparse_block` at width 16 (proposal.md, Impact). The ratio of `ing` to the workstation is the weakest number: item 28 measured 1.5 to 2.3. The levers, in order, with their saving at 1.8:
  1. the stop of D9 (tier 3, about 1,070, when the sparse arm fails size early);
  2. `n500`'s controls at width 16 for `sparse_block` (about 170; its family then has 30 readings, or 24 without `band_n80`: 3 or 2 allowed, ceiling 40);
  3. `band_n320`'s controls at width 16 for `sparse_block` (about 130; with lever 2, 24 readings or 18: 2 allowed, ceiling 40 or 39).

  A lever is taken at an approval gate, before any unit of its tier, and recorded in the decision. No lever changes a replicate count: fewer planted replicates would weaken the labels the verdict rests on. The projection goes to the user with a cap per tier.
- **[Sparse components reach the iteration cap]** → The estimator's behaviour, identical under both routes of D1 and part of the arm item 28 read. The smoke counts the warnings by design and width, and the report states them.
- **[Memory at 10,528 features]** → The smoke records peak memory per arm, design and width, and the array's request is set from it.
- **[`reproduction_failed` from environment drift]** → Width 1 is run and merged first, at under a tenth of the cost.

## Migration Plan

The package gains one cost change (0.29.0); no default moves and no committed identifier or number changes.
- **On `candidate_restores`:** the documentation names each restoring arm, the cells it leads at 10,528 features by plant family, its size readings and its limits (null copies; for `sparse_block` the SEA-AD plasmode's `size_excess` and item 28's `specificity_excess` in the weak-stage family; for `predictive_orthonormal` its failures in the unbalanced and ADNI-design families and under stage-unequal noise). The arm stays opt-in. The roadmap opens a rule that recommends it from a cohort's features per sample, with real-noise size at that design as its condition.
- **On `baseline_leads`:** item 30's guidance stands for every candidate: a cohort above the features per sample at which production led is read by the per-feature test first, or filtered label-blind upstream. Where the sparse arm sat at the ladder's floor, the roadmap names the deeper ladder as a possible change.
- **On `unresolved`:** the documentation states the labels as read; no candidate changes the guidance.
- **On `size_excess`:** the documentation states, per arm, the narrowest failing width, the statistic and the designs. No candidate is usable at that width without a null that refits its selection, which the roadmap may open.
- **Under any verdict:** the per-arm captures, ranks and keep fractions by features per sample go to the "Many null features" section; roadmap open item 19 moves to Done; open item 1's "what a default would now need" is updated with what the candidates read at width.
- **Rollback:** the cost change can be reverted on its own, since no number depends on it. Removing the driver, its tests and the report restores the previous state.

## Open Questions

- The core-hour cap of each tier and the memory request are set from the smoke, at the approval gate.
