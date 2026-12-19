# treeCS

R implementation of the methods proposed in 
**Hierarchical Representation of Uncertainty in Regression Tree Structures**.

## Overview

This repository contains the implementation of the proposed selective inference procedures with code to reproduce the simulation studies and data application presented in the paper.

## Repository Structure

- `R/`: Implementation of the proposed methods and supporting functions.
- `simulations/`: Simulation studies and corresponding results.
- `application/`: Data application and corresponding results.
- `figures/`: Figures presented in the manuscript.

## Reproducibility

### Simulation Study 1: Conditional Power

- `simulations/sim1_alg1.ipynb`: Conditional power using direct Monte Carlo.
- `simulations/sim1_alg2.ipynb`: Conditional power using self-normalized
  importance sampling (SNIS).

### Simulation Study 2: Confidence Set Coverage

- `simulations/sim2_alg2.ipynb`: Empirical coverage of the confidence sets for splitting features (CFCS) and cutpoints (CCS).

### Data Application

- `application/application.ipynb`: Application of the proposed methods to the diamonds dataset available in the `ggplot2` R package.

The notebooks load the supporting functions from the `R/` directory. Precomputed results are provided in the corresponding results directories. Generated figures are saved in the `figures/` directory.

## Software Requirements

The implementation is written in R, with simulation studies and the data application provided as Jupyter notebooks. 

Run each notebook from its corresponding directory to ensure that relative file paths are resolved correctly. 

The simulation studies use parallel processing and may require substantial computational time.