# Proposal

## Why

Every simulated reading sits at the generator's 658 features (367 CpGs, 131 genes, 160 proteins), 1 to 8 features per sample. The data MOTCO is meant for holds far more, and the one high-dimensional export read so far, SEA-AD, holds 125 per donor. Nothing says whether the committed claims hold when most features carry no signal (roadmap open item 15).

- **Size.** At many features per sample the trajectory test has been read for size on SEA-AD's one fit only. The per-feature max-T scan already exceeds at n = 80 on 658 features (roadmap item 24).
- **Visibility.** At SEA-AD's stage signal the fitted span keeps 0.10 of the stage program (item 14). No simulated design says how that share falls as null features are added, at a known truth.
- **The map against the per-feature test.** In simulation the two analyses are complementary (item 24): production leads on small stretches and bends of the stage program, 0.815 against 0.235 at e = 0.05 and n = 200. A stage-supervised fit collects noise from every null feature, while a per-feature test pays only for multiplicity, so the leads may not survive. That map is the paper's main claim against the default analysis, and how hard to filter the intended ROSMAP and ADNI exports depends on it.
- **The generator cannot produce it.** Its dimension is fixed by the InterSIM reference.

An exploratory probe on 2026-12-01 (`notes.md`; not a result) prototyped the widening outside the package: independent copies of the reference with no differential feature, appended to datasets of two committed three-block stage-span designs at seeds outside every run. A width of 4 or 16 is 2,632 or 10,528 features. It read production's test and the per-feature false-discovery test (`fdr`) at 199 permutations, on 11 replicates at n = 80 and 10 at n = 200. Each cell gives the target statistic's rejections, then `fdr`'s:

| design | width | features per sample | median rank | capture | stretch e = 0.1 | rotation e = 0.5 | bend e = 0.25 |
|---|---|---|---|---|---|---|---|
| `n80` (δ = 2.0), of 11 | 1 | 8.2 | 2 | 0.94 | 10 / 5 | 11 / 11 | 10 / 11 |
| | 4 | 32.9 | 3 | 0.77 | 4 / 4 | 9 / 11 | 4 / 8 |
| | 16 | 131.6 | 6 | 0.43 | 0 / 1 | 8 / 11 | 0 / 6 |
| `n200_delta0.5`, of 10 | 1 | 3.3 | 3 | 0.91 | 2 / 2 | 10 / 10 | 3 / 2 |
| | 4 | 13.2 | 7 | 0.71 | 0 / 0 | 10 / 10 | 0 / 0 |
| | 16 | 52.6 | 8 | 0.36 | 0 / 0 | 5 / 10 | 0 / 0 |

- **The span loses the stage program.** The share of the pooled stage program inside the fitted span falls from 0.94 to 0.43 at n = 80 and from 0.91 to 0.36 at n = 200 and δ = 0.5, while on the anchor the held-out AUROC stays at 0.93 or above and the selected rank rises. On single units of the other designs at δ = 2.0 the capture follows the features per sample: 0.82 at 21 (n = 500, width 16) and 0.68 at 53 (n = 200, width 16).
- **Production's stretches and bends go first.** At n = 80, `delta` on the stretch goes from 10 of 11 to 4 and to 0, and `shape` on the bend the same way. The rotation holds better (11, 9, 8).
- **The per-feature test loses less.** `fdr` keeps the rotation at every width and half of the bend at width 16. The stretch production led on at width 1 (10 against 5) is level at width 4 (4 against 4).
- **The case-study regime does not survive width 4.** On one unit of `band_n320` the held-out AUROC goes from 0.63 to 0.47 and the capture from 0.19 to 0.02.
- **Size shows nothing on these counts.** `angle` rejected 3 of 10 null datasets at n = 200 and width 16. A second probe of that cell alone, on 48 fresh null datasets, read `delta`, `angle` and `shape` at 0, 1 and 1.

So the probe points at a loss for production, by width 4 for small stretches and bends. It cannot say where each cell of the committed map lands, or whether size holds, which is what the run reads.

The probe also found why a unit is slow at many features, and that three changes remove the cost while leaving every number as it is:

- **The cross-validation fits every candidate rank from scratch.** A fit at rank k is, bit for bit, the first k components of a fit at a higher rank, so one fit per inner fold at the largest candidate rank gives every candidate's held-out predictions exactly.
- **The cross-validation hands data frames to the estimator**, which checks every column's type on each of about 2,200 fits and predictions per unit.
- **The feature-space geometry checkpoints decompose a features × features matrix** for `shape`. At 10,528 features that is one 887 MB matrix per call, and by extrapolation from 2,632 features about half an hour per unit.

With the three prototyped as patches, 16 units were compared field by field with the unchanged code at 658 and 2,632 features: every p-value, rank, AUROC, statistic and capture was identical. Nine more units at up to 10,528 features matched the rank-by-rank fits in the same way. A unit went from 14–17 s to 3.5–4.1 s at 658 features and from 52–84 s to 4.7–6.7 s at 2,632.

## What Changes

- **An opt-in width in the generator.** `SemiSyntheticTrajectoryParams.null_feature_copies` (a positive integer c) appends c null copies of the reference to every block: 658·(1 + c) features on three blocks.
  - **A null copy** is the generator's own draw of the reference with no differential feature at any stage in either group: the reference means and covariance, independent of the reference features and of every other copy.
  - **The dataset it is appended to is untouched.** Each copy is drawn from its own stream, derived from the seed and the copy's index. The reference features of a widened dataset are the unwidened dataset byte for byte, and the copies at one width are the first copies at any larger width.
  - **The trajectory construction stays on the reference features**: indicators, surgeries and their pools, the stage-span plant and the out-of-span direction. The intended geometry is the one recorded without the setting.
  - **Identity.** `None` is the default and 0 normalizes to it. While absent, every dataset, truth record, cell id, signature, matched seed and dumped config is unchanged (`grid._SIGNATURE_OMIT_WHEN_NONE`). Zero-effect cells keep it.
  - MOTCO 0.28.0.
- **A fidelity statement for the copies.** A null copy is a call of the validated sampler at zero indicators, which is InterSIM's model at `p.DMP` = 0. That cell is not in the committed fidelity grid, so a fixture of its own is generated from the committed R script and the numpy draw is checked against it on the same statistic battery. The committed grid fixture does not change.
- **Three cost changes that keep every number** (design D6). One fit per inner fold in `plsda_doubleCV` when no sparsity design is given; arrays, not frames, for the inner-loop fits; and geometry checkpoints with more than 1,000 columns measured in the row space of their means. The first two leave every output byte-identical. The third leaves every checkpoint at 1,000 columns or fewer byte-identical and agrees with the full computation to rounding above that.
- **A validation driver.** `scripts/feature_count_check.py` (`run --profile core|band|small --width 1|4|16` | `merge` | `decide`; sbatch array beside it). Every unit is the univariate baseline's unit, imported unchanged: one dataset, one production fit, `delta`, `angle` and `shape`, then the split test and the scan on the same fit, with PCA at the production rank recorded.
  - **A design keeps its name at every width**, so the units of one design, cell and replicate share their dataset seed and RRPP seed. Width 4 (2,632 features) and width 16 (10,528) are the committed dataset with null features appended, read under the committed permutations.
  - **`core`**: the univariate baseline's four stage-span designs (`n80`, `n200`, `n500` at δ = 2.0 and `n200_delta0.5`) with its thirteen cells. At width 16 they hold 132, 53, 21 and 53 features per sample.
  - **`band`**: the stage-effect scaling run's `band_n320` (δ = 0.05, held-out AUROC 0.664, the case studies' regime) with its eleven cells.
  - **`small`**: `band_n80`, the band's stage effect at n = 80, anchor and translation only. It is the design nearest SEA-AD's 125 features per donor with almost no stage signal out of fold.
  - **Width 16 is trimmed to where it is informative.** Every cell of `n80`, `n200` and `n200_delta0.5`, and the two controls of `n500`, `band_n320` and `band_n80`. A unit of `n500` or `band_n320` costs about 15 times a unit of `n80` there, and the band has no stage signal left to plant on.
  - 16,600 units at width 1, 16,600 at width 4 and 12,600 at width 16, at 999 permutations: 45,800 in all.
- **The gate.** At width 1 the units of `core` and `band` are the committed runs' units, and every committed row of both rate tables must be reproduced exactly. It ties the three cost changes, the changed generator and the cluster's environment to the committed tables.
- **A predeclared decision.** `feature_count_decision.json` (rule version 1):
  - **Size.** `delta`, `angle` and `shape` at p < 0.05 on the controls, under the count-plus-ceiling rule (`judge_rates`, imported unchanged), in the families `width_4` and `width_16` (36 readings each). `band_n80` enters them only if its own width-1 family holds.
  - **The map.** At each width, the univariate baseline's label of every signal cell (53 at widths 1 and 4, 33 at width 16): `production_leads`, `baseline_leads` or `unresolved`, by its paired exact tests against the per-feature arms that hold size at that width.
  - **Verdict**, the first that applies: `reproduction_failed` | `size_excess` | `no_admissible_baseline` | then the univariate baseline's verdict on the width-16 labels, `complementary` | `production_leads` | `baseline_leads` | `unresolved`.
  - **Beside it, changing nothing:** every cell's cost or gain against its own units at width 1, by paired exact tests with a 0.10 margin (86 pair-cells), for the production omnibus, the target statistic, `fdr` and `total`; the map and verdict at widths 1 and 4; by design and width the rank, the held-out AUROC, the span capture and the characterization grade; each recorded arm's size label; the `small` profile.
- **Documentation and records.** A dated report `docs/reports/feature-count-<date>.md`; aggregates under `results/feature-count-<date>/`; a section of `docs/measurement-visibility.md` on what null features do to the measurement and how a cohort is placed by its features per sample and stage signal; `docs/api/simulations.md`; `simulations/FIDELITY.md`; roadmap open item 15 and the dimension entry; `AGENTS.md`; `CHANGELOG.md`.

**Non-goals.**
- **Signal in the copies.** A stage program spread over every copy at a weaker effect per feature (dense and weak) is the other end of what a cohort may hold. It needs a calibration of its own and is a later change.
- **Noise shared between copies.** The widened covariance is block-diagonal with the reference's blocks repeated. A factor that runs through every feature is not simulated.
- **Blocks widened unequally**, as a methylation array against a proteomics panel.
- **The candidates at width.** `sparse_block`, `weighted` and `predictive_orthonormal` are not read. Sparse stage-PLS is the candidate built for many null features, and reading it there is the follow-up if production loses its leads.
- **`concat` at width.** Its draws still decompose a features × features matrix per permutation.
- **A filtering rule or any default** in `motco analyze` or the harness, and `motco simulate` as a user of the setting.
- **Matching a cohort.** No design reproduces a cohort's cell table, covariates or blocks, and no real noise is read (roadmap open item 2).

## Capabilities

### New Capabilities
- `feature-count-validation`: the judged reading of the trajectory test and the per-feature tests as null features are added to committed designs. It covers the three profiles, the shared seeds across widths, the reproduction of the committed parents at width 1, the size families, the map and verdict by width, the paired costs and gains, and the dated report.

### Modified Capabilities
- `semisynthetic-trajectory-generator`: the generator gains the opt-in `null_feature_copies`, with its validation, its streams, its truth record and its invisibility while absent.
- `numpy-omics-generator`: the fidelity validation gains the cell with no differential feature, from a fixture of its own.
- `plsda-nested-cv`: without a sparsity design the inner loop fits each fold once and scores every candidate rank from that fit; inner-loop fits receive arrays. Outputs are byte-identical.
- `realized-geometry-diagnostics`: a checkpoint with more than 1,000 columns is measured in the row space of its means.
- `trajectory-power-study`: study configurations accept `generator.null_feature_copies`, hash-omitted while absent and kept by null cells.
- `latent-space-metric-compatibility`: the measurement-visibility documentation states what null features do to size, capture, rank and the map, and how a cohort is placed.

## Impact

- **Code:**
  - `src/motco/simulations/semisynthetic.py`: the field, its validation and normalization, the null-copy draws and their stream, the widened frames, truth and population trajectories;
  - `src/motco/stats/pls.py`: one fit per inner fold on the dense path and arrays for the inner-loop fits;
  - `src/motco/simulations/diagnostics.py`: wide checkpoints in their row space;
  - `src/motco/simulations/grid.py` and `src/motco/simulations/study/config.py`: `null_feature_copies` in the omit-when-`None` sets and the config normalization;
  - `src/motco/__init__.py` and `CHANGELOG.md`: 0.28.0.

  `generate_omics`, `motco.stats.trajectory`, `motco.stats.permutation`, `motco.analysis` and the CLI are not touched.
- **Scripts:** `scripts/feature_count_check.py` and `scripts/feature_count_array.sbatch`. They import unchanged `univariate_baseline_check` (the unit and its arms, the tables, the labels, the grade), `latent_space_comparison` (seeds, settings binding), `stage_effect_scaling_check` (the band's cells) and `stage_span_paper_grade_decision` (`judge_rates`).
- **Committed parents bound by sha256:** `settings.json`, `rate_table.csv`, `paired_table.csv` and `cell_table.csv` under `results/univariate-baseline-2026-11-23/stage_span/` and under `results/stage-effect-scaling-2026-11-24/band/`.
- **Tests:** `tests/test_null_feature_copies.py`, `tests/test_plsda_single_fit.py`, a wide-checkpoint case in `tests/test_realized_geometry.py`, a null-copy case in `tests/test_generator_fidelity.py` with `tests/data/intersim_null_copy_fixture.npz`, and `tests/test_feature_count_check.py`. Every committed identity fixture must pass unchanged.
- **Dependencies:** none added. Regenerating the new fidelity fixture needs R and InterSIM from the dev flake, once.
- **Compute:** 45,800 units. With the three cost changes the probe measured, per unit at 10,528 features on a loaded workstation, about 30 s at n = 80, 200–230 s at n = 200, 430 s at n = 320 and 500 s at n = 500, against 6–16 s at 658. That puts the estimate before the smoke at about 900 core-hours on `ing`: 50 at width 1, 180 at width 4 and 690 at width 16. Without the cost changes the same units would take several times that at widths 1 and 4 and could not run at width 16. A local smoke replaces the estimate, and launch waits on the user's approval with a cap.
- **Compatibility:** every committed configuration, fixture, record and report is unchanged. `motco analyze` runs the same cross-validation, so it gets the same outputs faster (`tests/test_analysis_identity.py`). The setting is absent by default everywhere, the cost changes are pinned by the existing identity fixtures and by the gate, and the parents' committed files are read, hashed and refused by name if changed.
