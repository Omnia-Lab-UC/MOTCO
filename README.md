# MOTCO — Multi-omics Trajectory Comparison

[![Docs](https://img.shields.io/badge/docs-GitHub%20Pages-blue)](https://omnia-lab-uc.github.io/MOTCO/)

MOTCO tests whether two groups follow different molecular trajectories across ordered stages. It builds one latent space from the multi-omic features, measures each group's trajectory in it, and compares the trajectories by three statistics with permutation p-values (RRPP):

| Statistic | Meaning |
|-----------|---------|
| `delta` | Difference in trajectory size (total path length). |
| `angle` | Angle in degrees between the groups' directions of change. |
| `shape` | Procrustes distance between the trajectories' shapes, after removing location, scale and any orthogonal transformation (reflections included). |

The package also ships a semi-synthetic simulation framework, which is how the measurement was validated.

## Install

Python 3.11 or later.

```bash
pip install motco
# or with uv:
uv add motco
```

For development, from a clone:

```bash
uv venv && source .venv/bin/activate
uv sync --extra test
motco --help
```

## Analyse your own data

Use `motco analyze`, or `motco.analysis.analyze_trajectories` from Python. It runs the production measurement in one step: pooled standardization, a PLS-DA latent space supervised by stage with a cross-validated rank, the three statistics with the net-displacement orientation estimator, and RRPP p-values.

```bash
motco analyze \
  --block rna=rna_logcpm.csv --block atac=atac_logcpm.csv \
  --metadata donors.csv --sample-col donor_id --group-col Sex --stage-col ADNC \
  --stage-order "Not AD + Low,Intermediate,High" \
  --permutations 999 --seed 20261015 \
  --out-dir results/motco_mtg_astro
```

Each block is a samples × features table whose rows match the metadata's sample column. You declare the stage order and each block's units; MOTCO does not normalize, filter or impute. The output directory holds the record (`result.json`: statistics, p-values, selected rank, null summary), the latent scores, the loadings and the stage means. See the [real-data analysis guide](https://omnia-lab-uc.github.io/MOTCO/api/analysis/) for the input contract, covariates and the opt-in options.

Before reading a result, read what the measurement can and cannot see:

- [Measurement visibility](https://omnia-lab-uc.github.io/MOTCO/measurement-visibility/): which group differences the stage-supervised space sees, what a non-rejection means, and the tests for differences outside it.
- [Scientific roadmap](https://omnia-lab-uc.github.io/MOTCO/roadmap/): what is established, what is not, and at which designs.

## Building blocks

`motco analyze` is the supported pipeline. The other four subcommands expose its parts, for method development and exploration:

| Subcommand | Purpose |
|------------|---------|
| `motco plsr` | PLS-DA with double cross-validation |
| `motco snf` | Similarity Network Fusion with an optional spectral embedding |
| `motco de` | Trajectory differences on a latent matrix you supply, with optional RRPP |
| `motco simulate` | One semi-synthetic dataset from the numpy generator |

Chaining `motco plsr` and `motco de` by hand is not the same analysis as `motco analyze`: `motco de` and the statistics primitives (`estimate_difference`, `RRPP`) measure `angle` with PC1 unless told otherwise, `motco plsr` applies no rank floor, and neither records the selected rank or the null summary. SNF is a supported integration path, but its use with these Euclidean statistics is not validated.

### Quick start

The bundled toy dataset at `examples/data/toy/` runs the building blocks end to end, from a clone. It exercises the commands; it is not the `motco analyze` measurement.

```bash
# 1. A PLS-DA latent space supervised by stage
motco plsr \
  --input examples/data/toy/methylation.csv \
  --input examples/data/toy/expression.csv \
  --input examples/data/toy/proteomics.csv \
  --metadata examples/data/toy/metadata.csv \
  --label-col stage \
  --cv1-splits 3 --cv2-splits 3 --n-repeats 3 --max-components 5 \
  --out-scores results/latent_pls.csv

# 2. (Alternative) An SNF latent space
motco snf \
  --input examples/data/toy/methylation.csv \
  --input examples/data/toy/expression.csv \
  --input examples/data/toy/proteomics.csv \
  --K 10 --k 10 --t 20 \
  --out-embedding results/latent_snf.csv

# 3. Trajectory differences with RRPP
motco de \
  --Y results/latent_pls.csv \
  --model-full examples/data/toy/model_full.csv \
  --model-reduced examples/data/toy/model_reduced.csv \
  --ls-means examples/data/toy/ls_means.csv \
  --contrast examples/data/toy/contrast.json \
  --rrpp-permutations 999 \
  --out-json results/de_result.json

# 4. (Optional) A fresh semi-synthetic dataset
motco simulate \
  --seed 42 --n-samples 90 --n-stages 3 \
  --trajectory-mode orientation --effect-size 1.0 \
  --p-dmp 0.2 --cluster-mean-shift 0.10 \
  --out-dir results/simulated/
```

The small CV settings keep the quick start fast. `examples/motco_example.ipynb` walks through the same steps in Python.

The [CLI reference](https://omnia-lab-uc.github.io/MOTCO/api/cli/) lists every option, and the [documentation site](https://omnia-lab-uc.github.io/MOTCO/) covers the Python modules.

## Simulations

The generator, the evaluation harness and the grid runner are documented in the [simulations guide](https://omnia-lab-uc.github.io/MOTCO/api/simulations/). Generation is numpy-native and samples from a cached InterSIM reference, so R is not needed at runtime; R and InterSIM are needed only to regenerate that cache or the fidelity fixtures (`src/motco/simulations/FIDELITY.md`):

```r
install.packages("InterSIM", repos = c("https://cran.r-universe.dev", "https://cloud.r-project.org"))
```

The declarative, sharded power study (`motco.simulations.study`, driven by `scripts/run_study_shard.py` and `scripts/motco_study.py`) is described in `src/motco/simulations/study/README.md`, with the committed configs and their schema in `examples/trajectory_power_study/`.

## License

This project is licensed under the terms of the LICENSE file included in this repository.
