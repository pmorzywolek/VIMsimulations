# VIM_simulations

This repository contains **R code** for reproducing the simulation experiments and empirical analysis from the paper *“Inference on Variable Importance for Treatment Effect Heterogeneity: Shapley Values and Beyond”* (https://arxiv.org/abs/2510.18843).

## Simulation experiments

- **`VIM_simulations_main.R`**  
  Main script for running the simulation experiments.

- **`sim_data.R`**  
  Defines the data-generating mechanisms used in the simulation experiments.

- **`functions.R`**  
  Contains helper functions for estimating variable importance measures and conducting hypothesis tests.

- **`plot_simulations.R`**  
  Generates figures summarizing the simulation results.

## Empirical analysis

- **`Empirical_example/run_empirical.R`**  
  Main script for running the empirical analysis using synthetic data.

- **`Empirical_example/make_synthetic_data.R`**  
  Generates synthetic trial data for illustrating the empirical analysis.

- **`Empirical_example/plot_empirical.R`**  
  Generates figures displaying global variable importance estimates and simultaneous confidence bands for local variable importance measures.

## Running the analyses

- Open the repository as an RStudio project.
- Open `VIM_simulations_main.R` or `Empirical_example/run_empirical.R`.
- Set the working directory to the source file location and adjust the analysis settings at the top of the script.

Missing R packages are installed automatically. The empirical analysis uses synthetic data, which are generated automatically if not already available.

The plotting scripts use the saved numerical results without repeating the estimation procedure.

## License

This repository is licensed under the MIT License.
