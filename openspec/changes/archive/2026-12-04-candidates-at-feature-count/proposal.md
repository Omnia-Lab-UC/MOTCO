# Proposal

## Why

The feature-count validation (roadmap item 30, `baseline_leads`) read production alone. At 16 times the reference features production leads the per-feature test on no signal cell, and it loses power in 25 of 33 cells against its own units at 658 features. Its span keeps 0.43 of the stage program at n = 80 and 0.35 at n = 200 with a weak stage effect. The three measurement candidates were not read there (roadmap open item 19).

- **Sparse stage-PLS is the candidate built for this case.** It keeps a budget of features per component, so it may keep the stage program a dense fit spreads over the null features. At 658 features it had little to select: its cross-validation chose the full budget in 12 of 13 cells of `n200` (item 28).
- **The other two cost little to add.** `weighted` is one more cross-validated fit, and `predictive_orthonormal` is two directions of the production fit. Item 28 found that `predictive_orthonormal` gains where production's CV rank exceeds K − 1, and null features raise that rank from 2 to 6–8.
- **Size is the open risk.** A sparse fit selects its features on the analysed sample and no permutation draw refits it. Its one reading near this regime, the SEA-AD plasmode anchor at 125 features per donor, was `size_excess` (item 17, `delta` 0.11 at 100 replicates).
- **What it settles.** Whether a cohort at many features per sample is read by a candidate, or by the per-feature test first as item 30's guidance now says.

An exploratory probe on 2026-12-02 (`notes.md`; not a result) fitted production, `weighted` and `sparse_block` to null datasets of item 30's designs at seeds outside every run, with no permutation drawn. Each cell gives the selected rank and the median share of the pooled stage program inside the span:

| design | features | production | `weighted` | `sparse_block` | selected keep fraction |
|---|---|---|---|---|---|
| `n80` (δ = 2.0), of 6 | 2,632 | rank 3–4, 0.77 | rank 2, 0.75 | rank 2, 0.88 | 0.5 |
| | 10,528 | rank 6–9, 0.42 | rank 4–5, 0.43 | rank 2, 0.88 | 0.1–0.2 |
| `n200` (δ = 2.0), of 6 | 2,632 | rank 2–3, 0.89 | rank 2, 0.89 | rank 2, 0.93 | 0.5–1.0 |
| | 10,528 | rank 4–5, 0.67 | rank 3–4, 0.67 | rank 2, 0.94 | 0.2 |
| `n200_delta0.5`, of 6 | 2,632 | rank 4–9, 0.72 | rank 4–10, 0.73 | rank 2–3, 0.86 | 0.1–0.2 |
| | 10,528 | rank 7–8, 0.36 | rank 6–7, 0.38 | rank 3–4, 0.84 | 0.05 in 5, 0.1 in 1 |
| `n500` (δ = 2.0), of 2 | 10,528 | rank 3, 0.84 | rank 2, 0.84 | rank 2, 0.94 | 0.5 |
| `band_n320` (δ = 0.05), of 2 | 2,632 | rank 2, 0.03 | rank 2, 0.03 | rank 2, 0.04 | 0.05, 1.0 |
| | 10,528 | rank 2–8, 0.01 | rank 2–5, 0.01 | rank 2–5, 0.01 | 0.05, 0.2 |

- **The sparse fit keeps the stage program.** At 10,528 features its span holds 0.84 to 0.94 where production's holds 0.36 to 0.84, at rank 2 to 4 where production selects 3 to 9. Item 30 found that production's rotations follow the selected rank.
- **Block weighting does not move the capture.** It selects a lower rank (2 where production selects 3–4 at `n80` and 2,632 features), which is where `n80`'s rotations collapsed.
- **Nothing helps the case-study regime.** At δ = 0.05 the held-out AUROC is 0.53 to 0.54 for every fit at 2,632 features. A sparse fit selects by that AUROC and has nothing to select on.
- **The ladder's floor binds once.** At δ = 0.5 and 10,528 features five of six units selected 0.05, the smallest fraction of the default ladder.
- **The probe read no test.** Whether the sparse fit holds size, and whether the kept capture becomes power, is what the run reads.

The probe also measured the cost. The sparse cross-validation fits every (rank, keep fraction) candidate from scratch, 90 fits per inner fold. A sparse fit extracts its components in sequence like a dense one, so one fit per keep fraction at the largest rank gives every lower rank exactly. Patched in from the probe's script, that route returned the same latent matrix and metadata as the package in all six units compared, up to 10,528 features, in a quarter to a seventh of the time.

## What Changes

- **One cost change that keeps every number** (MOTCO 0.29.0). With a sparsity design, `plsda_doubleCV` fits each inner fold once per keep fraction, at the largest candidate rank, and scores every lower rank from that fit's leading components. Every output is byte-identical. The dense path, the estimator and every default are untouched.
- **A validation driver.** `scripts/candidate_feature_count_check.py` (`run --profile core|band|small --width 1|4|16 --arms …` | `merge` | `decide`; sbatch array beside it). Every unit is a unit of the feature-count validation, at its design name, dataset seed and RRPP seed.
  - **`baseline`** is that validation's unit, imported unchanged: production, the per-feature arms `fdr` and `total`, and its recorded arms.
  - **`predictive_orthonormal`** is built on a refit of production at the unit's recorded rank, with no second cross-validation. The refit's score statistics and p-values must equal the unit's.
  - **`weighted`** and **`sparse_block`** are their own cross-validated fits through the candidate comparison's unit, imported unchanged, with the arm definitions item 28 used (`equal_variance`; `block` scope over the default ladder).
  - Records hold one line per unit and arm, so an arm selection run later appends.
- **The designs are item 30's**, every cell at every width it ran, for every arm: `core` (`n80`, `n200`, `n500`, `n200_delta0.5`; thirteen cells, `n500` on its controls at width 16), `band` (`band_n320`; eleven cells, controls at width 16) and `small` (`band_n80`, controls). 45,800 units per arm at 999 permutations. At width 1, `sparse_block`'s readings on `n80`, `n500` and `band_n80` are its first.
- **Two gates.**
  - At every width, `baseline` must reproduce item 30's committed rate and paired tables exactly.
  - At width 1, each candidate must reproduce item 28's committed counts exactly: `predictive_orthonormal` and `weighted` on five designs, `sparse_block` on three. This ties the cost change and the refit route to committed numbers on the cluster.
- **A predeclared decision.** `candidate_feature_count_decision.json` (rule version 1). Each candidate is read by the decision functions item 30 used, imported unchanged, with the candidate's readings in production's place.
  - **Size.** `delta`, `angle` and `shape` at p < 0.05 on the controls, in one family per arm and width (`judge_rates`; 36 readings, with `band_n80` entering when the arm's own width-1 reading of it holds).
  - **The map.** Each signal cell's label from paired exact tests of the candidate's omnibus against the per-feature arms that hold size at that width, on the same units: `candidate_leads`, `baseline_leads` or `unresolved`. The level is 0.025 over the cells and the three arms, with the 0.10 margin.
  - **Each arm's verdict at width 16**, the first that applies: `not_run` | `size_excess` | `restores_leads` (it leads in at least one cell) | `baseline_leads` | `unresolved`.
  - **The run's verdict**: `reproduction_failed` | `candidate_restores` | `baseline_leads` | `unresolved` | `size_excess`.
  - **Beside it, changing nothing:** the same reading at widths 1 and 4; each candidate against production on the same units (omnibus and target statistic, 258 pair-cells); each arm's cost or gain against its own units at width 1; by design, width and arm the rank, the AUROC, the capture, the keep fraction and the share of units at the ladder's floor; the characterization grade per arm.
- **Three tiers, each launched on its own approval.** (1) `baseline`, `predictive_orthonormal` and `weighted`; (2) `sparse_block` at widths 1 and 4, and at width 16 on the two n = 80 designs; (3) `sparse_block` at width 16 on the rest. Tier 3 need not run if tier 2 already shows the sparse arm failing size at width 16.
- **Documentation and records.** A dated report `docs/reports/candidate-feature-count-<date>.md`; aggregates under `results/candidate-feature-count-<date>/`; the "Many null features" section of `docs/measurement-visibility.md`; roadmap open item 19 and open item 1's "what a default would now need"; `AGENTS.md`; `CHANGELOG.md`.

**Non-goals.**
- **A deeper ladder.** The arm is the shipped default, the one item 28 read. If a design's units sit at the 0.05 floor and the arm does not restore, a ladder with smaller fractions is the named follow-up.
- **A rule or a default.** No recommendation from a cohort's features per sample, and nothing changes in `motco analyze` or the harness.
- **Speed-ups that change a number**, such as a shorter ladder, a lower rank cap or another thresholding routine.
- **Other widenings.** Signal spread over the copies, noise shared between copies, blocks widened unequally, four stages and unbalanced groups at width.
- **Real noise.** No export is read. The sparse arm's `size_excess` on the SEA-AD plasmode stays a recorded limit whatever this run reads.
- **Other nulls.** The within-stage draws and the residual corrections are not arms.

## Capabilities

### New Capabilities
- `candidate-feature-count-validation`: the judged reading of the measurement candidates on the feature-count validation's widened designs. It covers the arms and how each is built on a unit, the shared datasets and seeds, the two reproductions, the size families and the map per arm, the verdicts, the recorded comparisons and the dated report.

### Modified Capabilities
- `plsda-nested-cv`: with a sparsity design the inner loop fits each fold once per keep fraction and scores every candidate rank from that fit. Outputs are byte-identical.
- `latent-space-metric-compatibility`: the measurement-visibility documentation states what each candidate reads at many null features, with its size, its map and its limits.

## Impact

- **Code:** `src/motco/stats/pls.py` (the sparse inner loop); `src/motco/__init__.py` and `CHANGELOG.md` (0.29.0). `sparse_pls.py`, `motco.simulations`, `motco.analysis` and the CLI are not touched.
- **Scripts:** `scripts/candidate_feature_count_check.py` and `scripts/candidate_feature_count_array.sbatch`. They import unchanged `feature_count_check` (settings, the unit, the tables, the size, map, cost and grade functions), `candidate_simulation_check` (the own-fit arms and their records), `group_dispersion_check` (the refit at a recorded rank), `univariate_baseline_check` (rules, pairs, labels), `latent_space_comparison` (seeds, settings binding) and `stage_span_paper_grade_decision` (`judge_rates`).
- **Committed parents bound by sha256:** under `results/feature-count-2026-12-01/`, each profile-width's `settings.json`, `rate_table.csv` and `paired_table.csv`; under `results/candidate-simulation-2026-11-25/committed/`, `settings.json` and `rate_table.csv`; and the two parents item 30 bound.
- **Tests:** sparse cases in `tests/test_plsda_single_fit.py`; `tests/test_plsda_sparsity.py` adapted where it injects scores per candidate; `tests/test_candidate_feature_count_check.py`. Every committed identity fixture must pass unchanged.
- **Dependencies:** none added.
- **Compute:** 45,800 units per arm, the largest run so far.
  - **Per unit** in the probe (12 workers on the office workstation), at 658 / 2,632 / 10,528 features: a production or `weighted` fit 2–4 / 3–16 / 8–180 s from n = 80 to n = 500, and a `sparse_block` fit with the cost change 10–20 / 17–73 / 60–330 s. An arm's evaluation adds under a second.
  - **Projection before the smoke:** about 1,110 core-hours for the candidates on that workstation (`sparse_block` 910, of which 670 at width 16; `weighted` 180; `predictive_orthonormal` 30). Item 28's projections from the same workstation ran 1.5 to 2.3 times longer on `ing`. At 1.8 times, with the baseline's recorded 300, the run is about 2,300 core-hours: 670 in tier 1, 570 in tier 2 and 1,070 in tier 3.
  - Without the cost change the sparse arm would take about six times as long.
  - A local smoke replaces the estimate, and each tier's launch waits on the user's approval with a cap.
- **Compatibility:** every committed configuration, fixture, record and report is unchanged. `motco analyze --sparsity` runs the same cross-validation and gets the same outputs faster. The parents' committed files are read, hashed and refused by name if changed.
