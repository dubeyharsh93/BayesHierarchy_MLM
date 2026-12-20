# COPDGene Study Bayesian Hierarchical Model Analysis

Reproducible Julia implementation of the Bayesian hierarchical model analysis for the COPDGene Study metabolomics application presented in the accompanying manuscript.

## Table of Contents

- [Introduction](#introduction)
- [Analysis Design](#analysis-design)
- [Project Structure](#project-structure)
- [Getting Started](#getting-started)
- [Usage](#usage)
- [Results](#results)
- [Dependencies](#dependencies)

## Introduction

This directory contains the reproducible Julia implementation of the Bayesian hierarchical model analysis for the COPDGene Study metabolomics application. The project is distributed as a self-contained Julia environment and reproduces the repeated-subsampling results and Reference MSE Ratio figures reported for COPDGene.

## Analysis Design

The analysis evaluates how the benefit of biologically informed partial pooling changes with the amount of available training data. Each repetition reserves 50% of subjects as a fixed reference set. Training samples of sizes `40`, `60`, `80`, `100`, `125`, `150`, `200`, `250`, and `300` are drawn independently from the remaining subjects. Metabolite estimation uses 100 repetitions; superclass mean estimation uses 300.

For each split, limma coefficients and moderated standard errors, or MatrixLM coefficients and shrunk-variance standard errors, are supplied to the Bayesian hierarchy. Metabolite estimates use superclass grouping and a separate global model with one group. Group-mean estimates use posterior superclass means. Each method is evaluated against its corresponding held-out reference estimates.

For each covariate, the Reference MSE Ratio is

```text
mean raw reference MSE / mean Bayesian reference MSE
```

where each mean is taken across repeated splits. Values greater than one indicate closer agreement of the Bayesian training estimates with the independent reference estimates.

## Project Structure

- **BayesHierarchy/**
  - Project.toml : Julia package dependencies.
  - Manifest.toml : Pinned package versions ensuring reproducibility.
  - run_copd_mse.jl : Runs the metabolite analysis and writes covariate-specific Reference MSE summaries.
  - run_copd_group_mse.jl : Runs the superclass mean analysis and writes Reference MSE summaries.
  - run_copd_plot.jl : Generates the manuscript Reference MSE Ratio figures from the saved summary tables.
  - gibbs_src/ : Contains the implementation of the Bayesian hierarchical Gibbs sampler together with supporting utility functions used throughout the analysis.
  - results/ : Stores the repetition-level metrics, summary tables, and manuscript figures.

- **data/**
  - **processed/COPDGene/**: Directory for the required processed COPDGene data files.

- **notebooks/**
  - **preprocessing/**: Contains .ipynb notebooks and .jl files for data preprocessing and wrangling.

- **src/**: Source code containing functions for preprocessing and wrangling.

## Getting Started

### Prerequisites

- **Julia**: Julia 1.12.3
- **R**: R 4.5.2 with limma 3.66.0, accessible through RCall.

### Installation

Clone the repository:

```bash
git clone https://github.com/senresearch/BayesHierarchy_MLM.git
cd BayesHierarchy_MLM/COPDGene/BayesHierarchy
```

Instantiate

```bash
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
julia --project=. run_copd_mse.jl
julia --project=. run_copd_group_mse.jl
```

The defaults are 100 repetitions for metabolite estimation and 300 for superclass means. 

The code above produces, with the default settings:

```text
results/tables/copdgene_fixed_reference_superclass_all_reps.csv
results/tables/copdgene_fixed_reference_superclass_summary.csv
results/tables/copdgene_fixed_reference_superclass_selected.csv
results/tables/copdgene_superclass_mean_all_reps.csv
results/tables/copdgene_superclass_mean_summary.csv
```

A positive integer argument changes the repetition count, for example:

```bash
julia --project=. run_copd_mse.jl 1
julia --project=. run_copd_group_mse.jl 1
```

Nondefault repetition counts add an `_R<count>` suffix to output filenames.

### Reproducing manuscript figures

```bash
julia --project=. run_copd_plot.jl metabolite
julia --project=. run_copd_plot.jl group
```

Produces

```text
results/figures/copdgene_reference_mse_ratio_superclass_limma_moderated.pdf
results/figures/copdgene_reference_mse_ratio_superclass_matrixlm_shrunk.pdf
results/figures/copdgene_superclass_mean_reference_mse_ratio_limma_moderated.pdf
results/figures/copdgene_superclass_mean_reference_mse_ratio_matrixlm_shrunk.pdf
```

The plotting script reads saved summaries and does not refit either model. For a nondefault run, pass the repetition count as the second argument, for example `julia --project=. run_copd_plot.jl metabolite 1`.

## Results

All generated figures and numerical summaries are written to the `results/` directory. The manuscript figures display Reference MSE Ratio learning curves for Age, BMI, and Sex.

The split and Gibbs seeds are deterministic. Running the analysis with the pinned Julia environment, the same input data, and the same repetition count reproduces the same design and results.

## Dependencies

This project is distributed as a fully reproducible Julia environment. All required package versions are specified in Project.toml and Manifest.toml. Running Pkg.instantiate() automatically installs the exact package versions used in the manuscript analyses.
