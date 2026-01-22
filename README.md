# ELFA

**Empirical Likelihood for Fairness Analysis**

This repository contains code and data for empirical likelihood (EL) methods applied to statistical inference and fairness analysis, with comparisons to alternative approaches such as the Bootstrap method.

## Overview

This project implements and evaluates empirical likelihood methods across multiple statistical models, including:

- **Model 1**: Homoskedastic linear models
- **Model 2**: Heteroskedastic linear models  
- **Model 3**: Power analysis and multi-group comparisons

The repository includes simulation studies, real-world data analysis (COMPAS dataset), and comprehensive comparisons of coverage probability (CP), adaptive length (AL), and false discovery rate (FDR) performance.

## Repository Structure

### Core
Core simulation scripts for Models 1 and 2:
- `Model1-EL.R`: Empirical likelihood for homoskedastic models
- `Model1-Candes-CP.R`: Candes method comparison for Model 1
- `Model2-EL.R`: Empirical likelihood for heteroskedastic models
- `Model2-Candes-CP.R`: Candes method comparison for Model 2
- `GlambdaChen.R`: Supporting functions for lambda calculations

### Tabs1-2 and Figs1-2
Coverage probability analysis and Q-Q plots:
- Data generation and analysis scripts
- Coverage probability tables
- Q-Q plots comparing EL and EEL methods

### Figs3-4
Multi-group comparison and contrast analysis:
- Power analysis for Model 3
- Comparison plots across different error types and time points
- Contrast analysis scripts

### Tab3
Computational time comparisons:
- Performance benchmarks for different methods

### Tab4-5
Adaptive length (AL) analysis:
- AL comparisons for Models 1 and 2
- Epsilon parameter analysis

### Tab6
False Discovery Rate (FDR) analysis:
- EL-based FDR control methods
- FDR example demonstrations

### RealData
COMPAS dataset fairness analysis:
- Fairness assessment using empirical likelihood methods
- Demographic subgroup analysis (age, race, gender)
- Adaptive length and flag analysis

## Key Features

- **Empirical Likelihood Methods**: Implementation of EL and EEL approaches
- **Fairness Analysis**: Application to COMPAS recidivism risk assessment data
- **Comprehensive Comparisons**: Statistical performance evaluation across multiple metrics
- **Reproducible Research**: Complete simulation and analysis pipelines

## Usage

Each directory contains self-contained R scripts. To run an analysis:

1. Navigate to the relevant directory
2. Source the required helper functions (e.g., `GlambdaChen.R`)
3. Execute the main analysis script

Example:
```r
source('GlambdaChen.R')
source('Model1-EL.R')
```

## Data

- **Simulated Data**: Generated within each script for reproducibility
- **COMPAS Data**: Automatically downloaded from ProPublica's GitHub repository when running RealData scripts

## Citation

If you use this code in your research, please cite appropriately.

