# PANSTEATITIS Study Bayesian Hierarchical Model Analysis

Reproducible Julia implementation of the Bayesian hierarchical model analysis for the PANSTEATITIS metabolomics application presented in the accompanying manuscript.

## Table of Contents

- [Introduction](#introduction)
- [Analysis Design](#analysis-design)
- [Project Structure](#project-structure)
- [Getting Started](#getting-started)
- [Usage](#usage)
- [Results](#results)
- [Dependencies](#dependencies)

## Introduction

This directory contains the reproducible Julia implementation of the Bayesian hierarchical model analysis for the PANSTEATITIS metabolomics application presented in the accompanying manuscript. The project is distributed as a self-contained Julia environment and reproduces the repeated-subsampling table reported for the Age covariate.

## Analysis Design

The PANSTEATITIS analysis evaluates the benefit of biologically informed partial pooling across training sizes of `10`, `15`, and `20`. Each of 100 repetitions reserves 50% of subjects as a fixed reference set. One training sample of each size is drawn independently from the remaining subjects, giving 100 repetitions per training size. Training samples are redrawn from the same pool until their design matrix has full column rank; the reference set remains unchanged.

For each split, limma coefficients and moderated standard errors, and MatrixLM coefficients and shrunk-variance standard errors, are supplied to separate grouped and global Bayesian fits. Each method is evaluated against its corresponding reference coefficients, which remain fixed across training sizes within a repetition.

For each covariate, the Reference MSE Ratio is

```text
mean raw reference MSE / mean Bayesian reference MSE
```

where each mean is taken across repeated splits. Values greater than one indicate closer agreement of the Bayesian training estimates with the independent reference estimates. Error Reduction reports the corresponding percentage decrease in mean reference MSE.

The tables report results for the `Age` coefficient: limma for the manuscript and MatrixLM for the appendix. The analysis excludes the intercept and uses curated biochemical subclass annotations for the metabolite hierarchy. The separate global fit assigns all metabolites to one group.

## Project Structure

- **BayesHierarchy/**
  - Project.toml : Julia package dependencies.
  - Manifest.toml : Pinned package versions ensuring reproducibility.
  - run_pans_mse.jl : Runs the repeated-subsampling analysis and writes and prints the manuscript and appendix tables.
  - gibbs_src/ : Contains the implementation of the Bayesian hierarchical Gibbs sampler together with supporting utility functions used throughout the analysis.
  - results/ : Stores repetition-level metrics and summary tables.

- **data/**
  - **processed/**: Directory for the required processed PANSTEATITIS data files.

- **notebooks/**
  - **preprocessing/**: Contains notebooks and Julia files for data preprocessing and wrangling.

- **src/**: Source code containing functions for preprocessing and wrangling.

## Getting Started

### Prerequisites

- **Julia**: Julia 1.12.3
- **R**: R 4.5.2 with limma 3.66.0, accessible through RCall.

### Installation

Clone the repository:

```bash
git clone https://github.com/senresearch/BayesHierarchy_MLM.git
cd BayesHierarchy_MLM/PANSTEATITISstudy/BayesHierarchy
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
julia --project=. run_pans_mse.jl
```

Produces, with the default settings:

```text
results/tables/pansteatitis_fixed_reference_all_reps.csv
results/tables/pansteatitis_fixed_reference_summary.csv
results/tables/pansteatitis_fixed_reference_age.csv
results/tables/pansteatitis_rmr_limma_moderated.tex
results/tables/pansteatitis_rmr_matrixlm_shrunk.tex
```

The default analysis uses 100 repetitions. A positive integer argument changes the repetition count, for example:

```bash
julia --project=. run_pans_mse.jl 1
```

The script also prints both booktabs-formatted LaTeX tables in the terminal. Nondefault repetition counts add an `_R<count>` suffix to output filenames.

## Results

All generated numerical summaries are written to `results/tables/`.

The split and Gibbs seeds are deterministic. Running the analysis with the pinned Julia environment, the same input data, and the same repetition count reproduces the same design and results.

## Dependencies

This project is distributed as a fully reproducible Julia environment. All required package versions are specified in Project.toml and Manifest.toml. Running Pkg.instantiate() automatically installs the exact package versions used in the manuscript analyses.
