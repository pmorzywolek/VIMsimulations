# Empirical estimation of LOO, KOI and exact Shapley importance.
# Inference is for the RKHS embedding and its norm, not the unembedded CATE.
# Set the parameters below, then click Source in RStudio.
# Set the working directory to Empirical_example/, or enter its path below.

# Run settings ---------------------------------------------------------------
script_dir <- "."                     # Folder containing this script and the data.
input_file <- file.path(script_dir, "synthetic_trial.csv")  # Created if missing. For real data: "data.csv".
results_dir <- file.path(script_dir, "results", "demo")     # Use a new folder for a new run.
n_boot <- 199L                        # Demonstration setting; paper analysis uses 5000L.
alpha <- 0.05                        # Nominal level for each variable--measure pair.
train_fraction <- 0.5                # Independent training and evaluation samples.
seed <- 803L                         # Split/RNG seed used in the empirical reference script.
num_threads <- 1L                     # Threads used by each ranger fit.
bandwidth <- NULL                     # Denominator b in exp(-distance^2/b); NULL uses training median.
grid_points <- 101L                   # Points per continuous confidence-band slice.
grid_probs <- c(0.05, 0.95)           # Training quantiles defining each slice.

# 1. Load the estimator and check the analysis inputs -------------------------
if (!file.exists(file.path(script_dir, "..", "functions.R")))
  stop("Set script_dir to the Empirical_example folder, or set that folder as the working directory.", call.=FALSE)
if (dir.exists(results_dir) && length(list.files(results_dir)))
  stop("This output folder already contains results. Change results_dir at the top to keep both runs.", call.=FALSE)

# Install missing packages and load the shared code.
source(file.path(script_dir, "..", "functions.R"))
.vim_install_packages(c("KRLS", "ranger"))
options(vim.num_threads=num_threads)
.vim_integer(grid_points, "grid_points")
if (length(grid_probs) != 2L || any(!is.finite(grid_probs)) ||
    grid_probs[1L] < 0 || grid_probs[2L] > 1 || grid_probs[1L] >= grid_probs[2L])
  stop("grid_probs must contain two increasing probabilities between zero and one.")

# 2. Restrict the cohort and define the observed data -------------------------
# Create only the explicitly named synthetic example, never a missing real dataset.
if (!file.exists(input_file) && basename(input_file) == "synthetic_trial.csv") {
  source(file.path(script_dir, "make_synthetic_data.R"))
  make_synthetic_data(input_file)
}
if (!file.exists(input_file))
  stop("Input file not found: ", input_file, ". Check input_file at the top.", call.=FALSE)
message("Reading data from ", input_file)
dt <- read.csv(input_file)
required_columns <- c("Ptid", "Trt", "Sex", "Age", "BMI", "Country",
  "Day43pseudoneutid50_BA.1", "Bpseudoneutid50_BA.1", "BbindSpike_omicron",
  "Day43bindSpike_omicron", "Perprotocol", "Bserostatus", "ph2.D43.nAb", "Trialstage")
missing_columns <- setdiff(required_columns, names(dt))
if (length(missing_columns))
  stop("Input data are missing columns: ", paste(missing_columns, collapse=", "), call.=FALSE)

# Retain the reference analysis's complete-case restriction. Day43 binding
# antibody is used for eligibility, although it is not the analysed outcome.
kp <- dt$Perprotocol==1 & dt$Bserostatus==1 & dt$ph2.D43.nAb==TRUE & dt$Trialstage==2 & !is.na(dt$Bpseudoneutid50_BA.1) &
  !is.na(dt$Day43pseudoneutid50_BA.1) & !is.na(dt$BbindSpike_omicron) &
  !is.na(dt$Day43bindSpike_omicron)
dt <- dt[which(kp),]
message("Retained ", nrow(dt), " participants after filtering.")

# Define Y=log10(Day43 BA.1 neutralization), binary A, and six baseline X variables.
relevant_variables <- c("Ptid", "Day43pseudoneutid50_BA.1", "Trt", "Sex", "Age", "BMI", "Country", "Bpseudoneutid50_BA.1", "BbindSpike_omicron")
dt <- dt[, relevant_variables]

countries <- ifelse(dt$Country==1,"USA",ifelse(dt$Country==2,"Honduras",
  ifelse(dt$Country==4,"Mexico",ifelse(dt$Country==6,"Japan",
  ifelse(dt$Country==7,"India",ifelse(dt$Country==9,"Ghana","Kenya"))))))
value <- dt$Day43pseudoneutid50_BA.1


# Check the retained cohort before applying log10 and fitting models.
if (anyDuplicated(dt$Ptid) || !all(complete.cases(dt[, c(
    "Ptid", "Sex", "Age", "BMI", "Country", "Trt")])))
  stop("Check participant IDs and missing baseline values.")
if (!all(dt$Trt %in% c(0, 1)) || length(unique(dt$Trt)) != 2L)
  stop("Trt must be coded 0 (placebo) and 1 (vaccine).")
titers <- dt[, c("Day43pseudoneutid50_BA.1", "Bpseudoneutid50_BA.1", "BbindSpike_omicron")]
if (any(!is.finite(as.matrix(titers)) | as.matrix(titers) <= 0))
  stop("Titers must be positive values on their original scale.")

variable_labels <- c("Age", "BA.1 NAb", "BMI", "Country", "S-IgG (Omicron)", "Sex")
covariates <- paste0("X", 1:6)
continuous <- c("X1", "X2", "X3", "X5")
X <- data.frame(X1=dt$Age, X2=log10(dt$Bpseudoneutid50_BA.1),
                X3=dt$BMI, X4=factor(countries),
                X5=log10(dt$BbindSpike_omicron), X6=factor(dt$Sex))
# Factors are created after filtering: only retained countries and sexes
# define the levels used in the analysis and confidence-band grids.
A <- dt$Trt
Y <- log10(value)
n <- nrow(dt)

# 3. Split observations and standardize continuous covariates ------------------
# The same outer split is used for all variables and measures. Only training
# observations determine means and standard deviations for the kernel inputs.
n_train <- floor(n*train_fraction)
set.seed(seed)
train_rows <- sample.int(n, n_train)
eval_rows <- setdiff(seq_len(n), train_rows)
center <- vapply(X[train_rows, continuous], mean, numeric(1))
spread <- vapply(X[train_rows, continuous], sd, numeric(1))
spread[spread == 0] <- 1
X[continuous] <- as.data.frame(scale(X[continuous], center=center, scale=spread))
samples <- list(
  train=list(X=X[train_rows, ], A=A[train_rows], Y=Y[train_rows]),
  evaluation=list(X=X[eval_rows, ], A=A[eval_rows], Y=Y[eval_rows])
)

# 4. Specify one-dimensional slices of the embedded importance functions -------
# Choose the observed training profile minimizing squared standardized distance
# to continuous medians, plus one per mismatch with each categorical mode.
# These slices are evaluations of the multivariate estimand, not conditional
# averages over the remaining covariates.
train_X <- samples$train$X
distance <- rowSums(sweep(as.matrix(train_X[continuous]), 2L,
                          vapply(train_X[continuous], median, numeric(1)))^2)
for (variable in c("X4", "X6")) {
  modal_level <- names(which.max(table(train_X[[variable]])))
  distance <- distance + (train_X[[variable]] != modal_level)
}
reference_profile <- train_X[which.min(distance), , drop=FALSE]
# Continuous slices span the central training range. Categorical slices
# contain every level. Each grid varies the variable whose importance is tested.
band_grids <- setNames(lapply(covariates, function(variable) {
  values <- if (is.factor(train_X[[variable]])) {
    factor(levels(train_X[[variable]]), levels=levels(train_X[[variable]]))
  } else {
    seq(quantile(train_X[[variable]], grid_probs[1L]),
        quantile(train_X[[variable]], grid_probs[2L]), length.out=grid_points)
  }
  grid <- reference_profile[rep(1L, length(values)), , drop=FALSE]
  grid[[variable]] <- values
  grid
}), covariates)

# 5. Fit nuisance functions and compute one-step estimates and bands ------------
# For a tested covariate, all measures share the nuisance fits. Nuisance models
# are refitted for each tested covariate, following the reference analysis.
# sigma, beta, alternative_type and n_MC below are unused simulation arguments:
# data=samples supplies observed data, and shapley_mode="exact" enumerates coalitions.
message("Training sample: ", n_train, "; evaluation sample: ", n-n_train,
        ". Computing all three measures for each baseline covariate.")
analysis_time <- system.time(fits <- lapply(covariates, function(variable) {
  message("Variable ", match(variable, covariates), "/", length(covariates),
          ": ", variable_labels[match(variable, covariates)])
  importance_test(V=covariates, test_variable=variable, X_dim=ncol(X), n=n,
    n_sims=1L, n_boot=n_boot, alpha=alpha, n_MC=40L, sigma=0, beta=0,
    alternative_type="smooth", VIM_method="all", nuisance_learner="ranger",
    sim_scenario="empirical", train_fraction=train_fraction, shapley_mode="exact",
    data=samples, bandwidth=bandwidth, band_grid=band_grids[[variable]])
}))
names(fits) <- covariates

# 6. Summarize global importance and function-valued uncertainty ----------------
# Section 3.4: project the RKHS confidence ball onto ||gamma||_H, truncate the
# lower endpoint at zero. Section 3.3: K(x,x)=1 gives band radius sqrt(cutoff/n_eval).
# These are confidence-ball projections, not the alternative delta-method interval.
norm_results <- do.call(rbind, lapply(seq_along(fits), function(i) {
  fit <- fits[[i]]
  estimate <- sqrt(fit$one_step_RKHSnorm_squared)
  half_width <- sqrt(fit$zeta_hat / attr(fit, "n_eval"))
  data.frame(variable=variable_labels[i], method=sub("_exact$", "", fit$method),
             estimate=estimate, norm_squared=fit$one_step_RKHSnorm_squared,
             bootstrap_cutoff=fit$zeta_hat, p_value=fit$p_value, lower=pmax(0, estimate-half_width),
             upper=estimate+half_width)
}))
# Adjust the six covariate tests separately within each importance measure.
norm_results$p_value_BH <- ave(norm_results$p_value, norm_results$method,
                              FUN=function(p) p.adjust(p, method="BH"))
# Long table with the tested variable and its plotted coordinate.
# Continuous coordinates are returned in original units (log10 for titers).
bands <- do.call(rbind, lapply(seq_along(covariates), function(i) {
  variable <- covariates[i]
  band <- attr(fits[[variable]], "confidence_band")
  band$method <- sub("_exact$", "", band$method)
  for (column in continuous)
    band[[column]] <- band[[column]] * spread[column] + center[column]
  band$variable <- variable_labels[i]
  band$covariate <- variable
  band$coordinate <- as.character(band[[variable]])
  band$coordinate_type <- if (variable %in% continuous) "continuous" else "categorical"
  band
}))
rownames(bands) <- NULL

# Check the numerical confidence-set projections before saving.
stopifnot(nrow(norm_results) == 18L, nrow(bands) == 3L*sum(vapply(band_grids, nrow, integer(1))),
          all(norm_results$lower >= 0), all(is.finite(norm_results$upper)),
          all(is.finite(bands$lower)), all(is.finite(bands$upper)),
          isTRUE(all.equal(bands$upper, bands$estimate + bands$radius)),
          isTRUE(all.equal(bands$lower, bands$estimate - bands$radius)))

# Record the reference profile on the original and log10 assay scales.
reference_profile[continuous] <- as.data.frame(sweep(
  sweep(as.matrix(reference_profile[continuous]), 2L, spread, "*"), 2L, center, "+"))
rownames(reference_profile) <- NULL
names(reference_profile) <- c("Age", "log10_baseline_NAb", "BMI", "Country",
                             "log10_baseline_IgG", "Sex")

# 7. Save estimates, reference profile, data split and analysis settings --------
settings <- list(
  input_file=input_file, n_total=n, n_train=n_train, n_eval=n-n_train,
  cohort_filter=paste(deparse(substitute(
    Perprotocol==1 & Bserostatus==1 & ph2.D43.nAb==TRUE & Trialstage==2 &
    !is.na(Bpseudoneutid50_BA.1) & !is.na(Day43pseudoneutid50_BA.1) &
    !is.na(BbindSpike_omicron) & !is.na(Day43bindSpike_omicron))), collapse=" "),
  treatment="0 = placebo; 1 = vaccine",
  country_mapping="1 USA; 2 Honduras; 4 Mexico; 6 Japan; 7 India; 9 Ghana; all other nonmissing codes Kenya",
  country_codes=sort(unique(dt$Country)),
  outcome="log10 Day43pseudoneutid50_BA.1",
  training_centers=center, training_scales=spread,
  categorical_levels=lapply(X[c("X4", "X6")], levels),
  seed=seed, train_fraction=train_fraction, alpha=alpha, n_boot=n_boot,
  num_threads=num_threads,
  nuisance_learner="ranger; twofold training cross-fitting; refit on full training for evaluation",
  cate_and_coalitions="Kernel ridge regression; coalition regressions use fitted training CATE",
  kernel="Gaussian; categorical mismatch contributes one to squared distance",
  bandwidth_rule=if (is.null(bandwidth)) "Half the median squared training distance" else "User-specified",
  bandwidth=attr(fits[[1]], "bandwidth"),
  lambda_rule="sqrt(log(n_train)/n_train)", lambda=attr(fits[[1]], "lambda"),
  methods=c("KOI", "LOO", "exact Shapley"),
  bootstrap="Evaluation resampling with fitted nuisances, kernel and weights fixed",
  intervals="Projected RKHS confidence ball, lower norm endpoint truncated at zero",
  bands="Separate simultaneous band per variable and method, holding other covariates fixed",
  p_values="(1 + bootstrap exceedances)/(B + 1)",
  multiplicity="BH across six covariates separately within each method",
  slice_profile=reference_profile, grid_sizes=vapply(band_grids, nrow, integer(1)),
  continuous_grid=list(training_quantiles=grid_probs, points=grid_points),
  elapsed_seconds=unname(analysis_time["elapsed"]),
  code_md5=tools::md5sum(file.path(script_dir, c("../functions.R", "run_empirical.R"))),
  session_info=sessionInfo()
)
dir.create(results_dir, recursive=TRUE, showWarnings=FALSE)
saveRDS(list(norm_results=norm_results, bands=bands, variable_labels=variable_labels,
             alpha=alpha, settings=settings, data_label=if (basename(input_file) == "synthetic_trial.csv") "Synthetic illustration" else "Trial analysis",
             band_x_label="Baseline BA.1 NAb (log10 scale)"),
        file.path(results_dir, "final_results.rds"))
write.csv(norm_results, file.path(results_dir, "importance.csv"), row.names=FALSE)
write.csv(bands, file.path(results_dir, "confidence_bands.csv"), row.names=FALSE)
write.csv(reference_profile, file.path(results_dir, "slice_profile.csv"), row.names=FALSE)
saveRDS(list(training=dt$Ptid[train_rows], evaluation=dt$Ptid[eval_rows]),
        file.path(results_dir, "split_ids.rds"))
writeLines(capture.output(str(settings, give.attr=FALSE)),
           file.path(results_dir, "final_results_settings.txt"))
message("Finished. Results saved in: ", normalizePath(results_dir, winslash="/"))
message("importance.csv: global estimates, intervals and p-values.")
message("confidence_bands.csv: local function estimates and bands.")
message("final_results.rds: complete numerical results and run settings.")
print(norm_results, row.names=FALSE)
