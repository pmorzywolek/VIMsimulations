# Monte Carlo study of tests based on RKHS-embedded importance functions.
# Set the parameters below, then click Source in RStudio.
# Set the working directory to this folder, or enter its path in script_dir.

# Run settings ---------------------------------------------------------------
script_dir <- "."
run_name <- "example_run"       # A new name creates a separate output folder.
sim_scenario <- "regular"       # "regular": 5 covariates; "HD10": 10.
n <- 500L                      # Total size of training + evaluation samples.
sigma <- 0                     # Latent Gaussian correlation; X has uniform margins.
beta <- 0                      # Coefficient of g(X1) in the CATE; see sim_data.R.
alternative_type <- "smooth"   # "smooth" or "rough".
n_sims <- 2L                   # Use 1000L for the paper study.
n_boot <- 99L                  # Use 5000L for the paper study.
VIM_method <- "all"             # "LOO", "KOI", "Shapley_exact", "Shapley_MC", "all".
n_MC <- 40L                    # Permutations for approximate Shapley.
test_variable <- "X1"
alpha <- 0.05                  # Nominal test level; also used for norm intervals.
train_fraction <- 0.5          # N_train=floor(n*train_fraction); n_eval=n-N_train.
nuisance_learner <- "ranger"    # "ranger" or "oracle" (true simulated nuisances).
bandwidth <- NULL              # Kernel denominator b in exp(-distance^2/b); NULL uses median rule.
seed <- 20261210L              # Reproducible local streams; not the historical paper draws.
num_threads <- 1L              # Threads used by each ranger fit.

# 1. Load the estimator and data-generating mechanism -------------------------
if (!all(file.exists(file.path(script_dir, c("functions.R", "sim_data.R")))))
  stop("Set script_dir to the package folder, or set that folder as the working directory.", call.=FALSE)

# Install missing packages and load the shared code.
source(file.path(script_dir, "functions.R"))
.vim_install_packages(c("copula", "KRLS", "ranger"))
source(file.path(script_dir, "sim_data.R"))
options(vim.num_threads=num_threads)

# 2. Define the Monte Carlo configurations -----------------------------------
# n, sigma, beta, and alternative_type can be vectors to run a grid.
configurations <- simulation_grid(sim_scenario, n, sigma, beta, alternative_type,
                                  train_fraction, test_variable)
VIM_method <- match.arg(VIM_method, c("LOO", "KOI", "Shapley_exact", "Shapley_MC", "all"))
if (VIM_method == "Shapley_exact" && any(configurations$X_dim > 6L))
  stop("Use Shapley_MC or all for more than six covariates.")
estimator_method <- switch(VIM_method, LOO="LOCO", KOI="LOCO",
                           Shapley_exact="Shapley", Shapley_MC="Shapley", all="all")
shapley_mode <- switch(VIM_method, Shapley_exact="exact", Shapley_MC="MC", "auto")
output_dir <- file.path(script_dir, "results", run_name)
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
source_md5 <- unname(tools::md5sum(file.path(script_dir,
  c("functions.R", "sim_data.R", "VIM_simulations_main.R"))))

message("Starting ", nrow(configurations), " configuration(s), ", n_sims,
        " replication(s) each, with ", n_boot, " bootstrap draws.")
# 3. Estimate importance and obtain evaluation-sample bootstrap inference -----
# Each RDS retains replication-level results and the estimation settings.
for (j in seq_len(nrow(configurations))) {
  cfg <- configurations[j, , drop=FALSE]
  rownames(cfg) <- NULL
  message("Configuration ", j, "/", nrow(configurations), ": ", cfg$config_id)
  rng_seed <- seed + j
  set.seed(rng_seed)
  settings <- list(configuration=cfg, test_variable=test_variable,
    configuration_ids=configurations$config_id, n_sims=n_sims, n_boot=n_boot,
    n_MC=n_MC, alpha=alpha, train_fraction=train_fraction,
    nuisance_learner=nuisance_learner, VIM_method=VIM_method,
    bandwidth=bandwidth, num_threads=num_threads, rng_seed=rng_seed, source_md5=source_md5)
  result_file <- file.path(output_dir, paste0(cfg$config_id, ".rds"))
  if (file.exists(result_file)) {
    saved <- readRDS(result_file)
    if (!identical(saved$settings, settings))
      stop("This run folder contains different settings. Change run_name at the top to keep both runs.", call.=FALSE)
    results <- saved$results
    message("Already completed; keeping saved results.")
    next
  }

  # Within training, cross-fit g and mu in two folds, then fit the CATE and
  # coalition regressions. Refit g and mu on full training for evaluation.
  # All selected importance measures share these fits within a replication.
  fit <- importance_test(V=if (VIM_method == "KOI") test_variable else paste0("X", seq_len(cfg$X_dim)),
    test_variable=test_variable,
    X_dim=cfg$X_dim, n=cfg$n, n_sims=n_sims, n_boot=n_boot, alpha=alpha, n_MC=n_MC,
    sigma=cfg$sigma, beta=cfg$beta, alternative_type=cfg$alternative_type,
    VIM_method=estimator_method, nuisance_learner=nuisance_learner, sim_scenario=sim_scenario,
    train_fraction=train_fraction, bandwidth=bandwidth, shapley_mode=shapley_mode)

  # The statistic is ||gamma_hat||_H^2; zeta_hat estimates the quantile of
  # ||sqrt(n_eval)(P_n^sharp-P_n)phi_hat||_H^2. The threshold is zeta_hat/n_eval.
  # Norm intervals project the same confidence ball using the triangle inequality.
  results <- fit[setdiff(names(fit), "calculation")]
  if (VIM_method != "all") results$method <- VIM_method
  if (estimator_method == "LOCO") results$replication <- seq_len(n_sims)
  results$config_id <- cfg$config_id
  results$one_step_RKHS_norm <- sqrt(fit$one_step_RKHSnorm_squared)
  radius <- sqrt(fit$zeta_hat / cfg$n_eval)
  results$CI_low <- pmax(0, results$one_step_RKHS_norm-radius)
  results$CI_up <- results$one_step_RKHS_norm+radius
  results$reject <- as.integer(fit$one_step_RKHSnorm_squared > fit$zeta_hat/cfg$n_eval)
  results$bandwidth <- attr(fit, "bandwidth")[results$replication]
  results$lambda <- attr(fit, "lambda")
  save_run_file(list(settings=settings, results=results, session_info=sessionInfo()), result_file)
  write.csv(results, sub("[.]rds$", ".csv", result_file), row.names=FALSE)
}
message("Finished. Results saved in: ", normalizePath(output_dir, winslash="/"))
message("Open a CSV for the result table, or an RDS for results plus run settings.")
message("Preview of the last configuration (small example runs are not power studies):")
print(head(results[c("replication", "method", "one_step_RKHS_norm", "p_value", "reject")]), row.names=FALSE)
