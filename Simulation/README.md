# Simulation Bayesian Hierarchical Model Study

Reproducible Julia implementation of the three simulation experiments presented in the accompanying manuscript.

## Table of Contents

- [Introduction](#introduction)
- [Simulation Design](#simulation-design)
- [Project Structure](#project-structure)
- [Getting Started](#getting-started)
- [Usage](#usage)
- [Results](#results)
- [Dependencies](#dependencies)

## Introduction

This project reproduces metabolite estimation and prediction, subclass mean estimation, and label corruption experiments using limma moderated and MatrixLM shrunk-variance observation summaries.

## Simulation Design

Each dataset contains 300 metabolites, 10 covariates, and four subclasses with proportions `0.55`, `0.25`, `0.15`, and `0.05`. Sample sizes are `50`, `75`, `100`, `150`, `200`, `300`, `400`, `550`, `700`, `850`, and `1000`, with 70% training and 30% testing observations. The low, moderate, and high heterogeneity regimes use `(tau_v, tau_w)` of `(0.06, 0.04)`, `(0.12, 0.08)`, and `(0.24, 0.16)`.

Metabolite estimation and prediction use 100 repetitions, comparing subclass and global Bayesian fits with the corresponding baseline. Subclass mean estimation uses 1,000 repetitions and evaluates posterior subclass means against the simulated means. Label corruption uses 100 repetitions at sample sizes `50`, `100`, `200`, `400`, `700`, and `1000`; `0%`, `10%`, `25%`, `40%`, `60%`, `80%`, and `100%` of metabolite labels are reassigned to a different subclass.

Estimation MSE uses the known simulated parameters; prediction MSE uses held-out observations. Figures show mean baseline MSE divided by mean Bayesian MSE across repetitions. Values above one favor Bayesian estimation. Fits use `mu0 = 0.0`, `s0 = 1.0`, `halfcauchy_scale = 1.0`, 2,000 Gibbs iterations, and 100 burn-in iterations. Simulation, split, corruption, and Gibbs seeds are deterministic.

## Project Structure

- Project.toml : Julia dependencies and exact compatibility versions.
- Manifest.toml : Resolved Julia environment.
- run_sim_mse.jl : Metabolite estimation and prediction.
- run_sim_subclass_mse.jl : Subclass mean estimation.
- run_sim_label_corruption.jl : Label corruption experiment.
- run_sim_plots.jl : Generates six figures from saved summaries.
- gibbs_src/ : Gibbs sampler and supporting functions.
- results/ : Numerical summaries and figures.

## Getting Started

### Prerequisites

- **Julia**: Julia 1.12.3.
- **R**: R 4.5.2 with limma 3.66.0, accessible through RCall.

### Installation

```bash
git clone https://github.com/senresearch/BayesHierarchy_MLM.git
cd BayesHierarchy_MLM/Simulation
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

If limma is not installed, run in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma", version = "3.22")
```

## Usage

### Reproducing numerical results

```bash
julia --project=. run_sim_mse.jl
julia --project=. run_sim_subclass_mse.jl
julia --project=. run_sim_label_corruption.jl
```

Defaults are 100, 1,000, and 100 repetitions respectively. Each script accepts a positive integer argument for the number of repetitions, for example `julia --project=. run_sim_mse.jl 1`. Nondefault repetition runs add an `_R<count>` suffix to filenames.

### Reproducing manuscript figures

```bash
julia --project=. run_sim_plots.jl metabolite
julia --project=. run_sim_plots.jl subclass
julia --project=. run_sim_plots.jl corruption
```

Plotting reads saved summaries without refitting. For a nondefault run, pass its repetition count as the second argument, for example `julia --project=. run_sim_plots.jl metabolite 1`.

## Results

Each experiment writes `_all_reps.csv` and `_summary.csv` files under `results/tables/`, with these prefixes:

- `simulation_primary_methods`
- `simulation_subclass`
- `simulation_label_corruption`

The six PDFs under `results/figures/` are:

```text
sim_est_pred_ratio_limma_moderated.pdf
sim_est_pred_ratio_matrixlm_shrunk.pdf
sim_subclass_est_ratio_limma_moderated.pdf
sim_subclass_est_ratio_matrixlm_shrunk.pdf
sim_label_corruption_est_ratio_limma_moderated.pdf
sim_label_corruption_est_ratio_matrixlm_shrunk.pdf
```

## Dependencies

This project is distributed as a fully reproducible Julia environment. All required package versions are specified in Project.toml and Manifest.toml. Running Pkg.instantiate() automatically installs the exact package versions used in the manuscript analyses.
