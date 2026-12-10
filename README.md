# Running the R analyses

The package contains two main scripts:

- `VIM_simulations_main.R`: simulation experiments.
- `Empirical_example/run_empirical.R`: empirical analysis.

Analysis and plotting scripts have editable paths at the top and install missing R packages
automatically (internet access is needed on the first installation). A personal
R library is used if the system library is read-only. The helper files are loaded by the main scripts; do not run them
separately.

## Simulations

1. Open `VIM_simulations_main.R` in RStudio.
2. Select **Session > Set Working Directory > To Source File Location** and
   leave `script_dir <- "."`. Alternatively, set `script_dir` to the package
   folder, e.g. `"C:/Projects/GitHub_reproduction_code"`.
3. Set the parameters at the top of the file.
4. Click **Source**.

The defaults run a small example: total sample size 500, two Monte Carlo
replications, and 99 bootstrap draws.

The main settings are:

| Parameter | Choices or interpretation |
| --- | --- |
| `sim_scenario` | `"regular"` for Experiment 1 (5 covariates); `"HD10"` for Experiment 2 (10 covariates) |
| `n` | Total sample size, including training and evaluation observations |
| `sigma` | Covariate dependence parameter |
| `beta` | Coefficient of the X1 CATE term |
| `alternative_type` | `"smooth"` or `"rough"` |
| `n_sims` | Number of Monte Carlo replications per configuration |
| `n_boot` | Number of bootstrap draws per replication and measure |
| `VIM_method` | `"LOO"`, `"KOI"`, `"Shapley_exact"`, `"Shapley_MC"`, or `"all"` |
| `n_MC` | Number of permutations for approximate Shapley |
| `run_name` | Name of the output folder under `results/` |

With `VIM_method <- "all"`, Experiment 1 computes both exact and approximate
Shapley; Experiment 2 computes approximate Shapley only.

To run the paper's simulation grid, set:

```r
n <- c(250L, 500L, 1000L, 2000L)
sigma <- c(0, 0.4, 0.8)
beta <- c(0, 1, 5)
alternative_type <- c("smooth", "rough")
n_sims <- 1000L
n_boot <- 5000L
VIM_method <- "all"
n_MC <- 40L
alpha <- 0.05
train_fraction <- 0.5
nuisance_learner <- "ranger"
bandwidth <- NULL
```

Run `"regular"` and `"HD10"` separately, using a different `run_name` for each.
The full grid takes substantially longer than the default example.

Results are saved in `results/<run_name>/`, one CSV and RDS file per
configuration. The CSV contains replication-level numerical results; the RDS
also contains run settings and R session information. After the run, `results`
in the RStudio Environment contains the last configuration's result table.

To read a saved file:

```r
files <- list.files(file.path(script_dir, "results", run_name), pattern="[.]rds$", full.names=TRUE)
output <- readRDS(files[1])
output$results
```

An unchanged rerun skips completed configurations. Choose a new `run_name`
when changing parameters or code.

## Empirical analysis

1. Open `Empirical_example/run_empirical.R` in RStudio.
2. Select **Session > Set Working Directory > To Source File Location** and
   leave `script_dir <- "."`. Alternatively, set `script_dir` to the
   `Empirical_example` folder.
3. Set the input file, output folder, and analysis parameters at the top.
4. Click **Source**.

By default, the script creates `synthetic_trial.csv` if it is missing, then
analyses that artificial dataset. All 597 synthetic patients satisfy the inclusion
criteria. No separate data-generation step is needed.
The default uses 199 bootstrap draws.

For authorized real trial data, place the CSV in `Empirical_example/` and set:

```r
input_file <- file.path(script_dir, "data.csv")
results_dir <- file.path(script_dir, "results", "trial_analysis")
n_boot <- 5000L
```

The input must use the column names and coding shown in the synthetic-data
generator. Titers must be positive values on their original scale; the analysis
applies log10. Check country and sex coding against the data dictionary.

Other parameters at the top control `alpha`, `train_fraction`, `seed`,
`num_threads`, `bandwidth`, `grid_points`, and `grid_probs`. The script computes
LOO, KOI, and exact Shapley for all six baseline covariates.

The numerical outputs are saved in `results_dir`:

| File | Contents |
| --- | --- |
| `importance.csv` | Global importance estimates, confidence intervals, and p-values |
| `confidence_bands.csv` | Local function estimates and confidence-band endpoints |
| `final_results.rds` | Complete numerical outputs and analysis settings |
| `slice_profile.csv` | Reference covariate profile used for the function slices |
| `split_ids.rds` | Training and evaluation participant IDs |
| `final_results_settings.txt` | Recorded analysis settings |

The global importance table is also printed in the Console and available as
`norm_results` in the RStudio Environment. To load the complete saved output:

```r
output <- readRDS(file.path(results_dir, "final_results.rds"))
output$norm_results
output$bands
```

Choose a new `results_dir` for another analysis; existing outputs are not
overwritten. Keep real participant data and their analysis outputs local.
The analysis scripts save numerical outputs; the plotting scripts below read those outputs without repeating estimation.


## Plotting simulation results

Use the same RStudio working-directory setting as for the simulation runner.

Open `plot_simulations.R` in the package folder, set `script_dir` and
`run_name` to select the simulation run you want to plot, then click **Source**.
The default input is `results/example_run/`.

The script checks the completed configurations and replication counts, then
saves the following in `<results_dir>/plots/`:

- `rejection_rates.csv`: rejection proportions, counts and Monte Carlo standard errors.
- `simulation_regular.pdf` and `.png`, or `simulation_HD10.pdf` and `.png`:
  the simulation panel display for the selected run.

Small runs can be plotted: a single sample size gives points without connecting
lines, and only the available panel types are displayed. These plots describe
the small run, not the paper's full Monte Carlo study.

For the paper's layout, rows are importance measures and columns are null,
smooth-alternative and rough-alternative configurations. Null definitions apply
to the tested variable X1: beta=0 for LOO, and beta=0 with sigma=0 for KOI and
Shapley. Correlated beta-zero KOI/Shapley configurations are retained in the
summary CSV but omitted from these panels, matching the paper's display.
All probability axes start at zero; dashed lines indicate the nominal level.

## Plotting the empirical analysis

Use the same RStudio working-directory setting as for the empirical runner.

Open `Empirical_example/plot_empirical.R`, set `script_dir` to that folder and
`run_name` to the output subfolder used by the empirical analysis, then click **Source**.
The default input is `results/demo/final_results.rds` relative to the empirical
folder. Plots are saved next to that RDS in a `plots/` subfolder:

- `importance.pdf` and `.png`: global RKHS norms and their saved confidence intervals.
- `confidence_bands_three_columns.pdf` and `.png`: six covariate rows and three
  measure columns (KOI, LOO and Shapley).

Continuous slices show estimates with shaded bands; categorical covariates use
points and vertical intervals. The other covariates are held at the reference
profile saved by the analysis. The bands are simultaneous separately for each
variable--measure pair, without adjustment across pairs. Colours, type sizes
and grey facet headers follow the manuscript figures. No model is refitted.


Both plotting files are organized into settings, loading, data preparation, and
figure construction/saving. Font sizes and figure dimensions are set at the top.
The simulation script uses ggplot2 and ggh4x; the empirical script uses ggplot2
and R's built-in grid graphics to align the covariate rows. Missing packages install automatically.
PDF and PNG files are produced in one run. The scripts do not change estimates,
confidence intervals, confidence bands, or hypothesis-test decisions.
