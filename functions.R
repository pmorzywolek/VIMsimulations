# One-step RKHS estimators with independent nuisance-training and evaluation data.
# All nuisance fitting uses the training sample; bootstrap resamples evaluation
# contributions with fitted nuisances held fixed. The median bandwidth uses
# training covariates only and remains fixed during evaluation and bootstrap.

# Estimate g(x)=P(A=1|X=x) and mu(a,x)=E[Y|A=a,X=x] using training observations.
comp_nuisance_params = function(Y,A,X,newX,nuisance_learner){
  
  ### Inputs:
  # Y - outcome
  # A - binary treatment 
  # X - training data frame of covariates
  # newX - held-out covariate data frame used for predictions
  # nuisance_learner - chosen model to compute nuisance parameters ("ranger", "HAL" or "SL")
  
  # Fit on all covariates in one training fold and predict the held-out fold.
  # These nuisance estimates are shared across all coalitions.
  nuisance_learner <- match.arg(nuisance_learner, c("ranger", "HAL", "SL"))
  package <- switch(nuisance_learner, ranger = "ranger", HAL = "hal9001", SL = "SuperLearner")
  .vim_require(package)
  if (length(Y) != nrow(X) || length(A) != nrow(X) || !nrow(newX) ||
      !identical(names(X), names(newX)) || any(!A %in% c(0, 1)) ||
      any(!is.finite(Y))) stop("Invalid nuisance training/prediction data")

  n_val <- nrow(newX)
  # The joint outcome model includes treatment as a predictor. Predict each
  # held-out observation at A=0 first, then at A=1 in the same row order.
  outcome_train <- data.frame(X = X, A = A)
  outcome_predict <- data.frame(X = rbind(newX, newX),
                                A = rep(c(0, 1), each = n_val))

  # The paper runs use ranger regression forests: A is numeric 0/1 for g,
  # and the outcome forest has A as an additional covariate (an S-learner).
  # They are not probability forests or separate outcome fits by treatment arm.
  if (nuisance_learner == "HAL") {
    gn_model <- .vim_fit_hal(X, A, "binomial")
    gn_val <- predict(gn_model, new_data=newX)
    Qn_model <- .vim_fit_hal(outcome_train, Y, "gaussian")
    Qn_val <- predict(Qn_model, new_data=outcome_predict)
  } else if (nuisance_learner == "ranger") {
    factor_handling <- if (any(vapply(X, is.factor, logical(1)))) "order" else "ignore"
    gn_model <- ranger::ranger(y=A, x=X, respect.unordered.factors=factor_handling,
                              num.threads=getOption("vim.num_threads", NULL))
    gn_val <- predict(gn_model, newX, num.threads=getOption("vim.num_threads", NULL))$predictions
    Qn_model <- ranger::ranger(y=Y, x=outcome_train, respect.unordered.factors=factor_handling,
                              num.threads=getOption("vim.num_threads", NULL))
    Qn_val <- predict(Qn_model, outcome_predict, num.threads=getOption("vim.num_threads", NULL))$predictions
  } else {
    SL.library <- c("SL.ranger", "SL.earth", "SL.gam", "SL.glm", "SL.hal9001")
    gn_model <- SuperLearner::SuperLearner(Y=A, X=X, SL.library=SL.library,
      family="binomial", cvControl=list(V=2))
    gn_val <- as.vector(predict(gn_model, newdata=newX, onlySL=TRUE)$pred)
    Qn_model <- SuperLearner::SuperLearner(Y=Y, X=outcome_train,
      SL.library=SL.library, cvControl=list(V=2))
    Qn_val <- as.vector(predict(Qn_model, newdata=outcome_predict, onlySL=TRUE)$pred)
  }

  # Predictions of the outcome under treatment and under no-treatment from the outcome regression model
  Q0n_val = Qn_val[1:n_val]
  Q1n_val = Qn_val[(n_val+1):(2*n_val)]
  
  # Return numeric propensity and treatment-specific outcome predictions.
  my_list <- list(gn = as.numeric(gn_val),Q0n = as.numeric(Q0n_val),Q1n = as.numeric(Q1n_val))
  if (any(lengths(my_list) != n_val) || any(!is.finite(unlist(my_list))))
    stop("Nuisance predictions have invalid lengths or nonfinite values")
  return(my_list)
}

# Select the HAL lasso penalty with two folds. cv.glmnet requires at least three.
.vim_fit_hal <- function(X, Y, family) {
  fold_id <- integer(length(Y))
  if (family == "binomial") {
    # Balance treatment classes across the two validation folds.
    for (a in 0:1) {
      ids <- which(Y == a)
      if (length(ids) < 4L)
        stop("Two-fold HAL propensity CV needs at least four observations per treatment class.")
      fold_id[ids] <- sample(rep(1:2, length.out=length(ids)))
    }
  } else {
    fold_id <- sample(rep(1:2, length.out=length(Y)))
  }

  # Use the same basis and penalty grid for both folds and the full training fit.
  fit <- hal9001::fit_hal(X=X, Y=Y, family=family, max_degree=2L, return_x_basis=TRUE,
    fit_control=list(cv_select=FALSE, foldid=fold_id, maxit=10^6))
  basis <- fit$x_basis
  lambda <- fit$lambda_star
  cv_loss <- numeric(length(lambda))
  for (fold in 1:2) {
    validation <- fold_id == fold
    fold_fit <- glmnet::glmnet(basis[!validation, , drop=FALSE], Y[!validation],
      family=family, lambda=lambda, standardize=FALSE, maxit=10^6)
    available <- lambda >= min(fold_fit$lambda)
    prediction <- predict(fold_fit, newx=basis[validation, , drop=FALSE],
                          s=lambda[available], type="link")
    observed <- Y[validation]
    # Use binomial log loss for propensity and squared error for outcome.
    loss <- if (family == "binomial") {
      pmax(prediction, 0) - observed*prediction + log1p(exp(-abs(prediction)))
    } else {
      (observed - prediction)^2
    }
    cv_loss[available] <- cv_loss[available] + colSums(loss)
    cv_loss[!available] <- Inf
  }
  if (!any(is.finite(cv_loss))) stop("No HAL penalty could be evaluated in both folds.")

  # Predict with the selected coefficients from the full training fit.
  selected <- which.min(cv_loss)
  fit$coefs <- fit$coefs[, selected, drop=FALSE]
  fit$lambda_star <- lambda[selected]
  fit$x_basis <- NULL
  fit
}


# Install only missing dependencies. A personal library is used when the
# system library is read-only; it is reused by later runs of these scripts.
.vim_install_packages <- function(packages) {
  user_library <- file.path(path.expand("~"), "R", paste0("VIM-library-", getRversion()))
  if (dir.exists(user_library)) .libPaths(c(user_library, .libPaths()))
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
  if (!length(missing)) return(invisible(NULL))
  library_dir <- .libPaths()[1L]
  if (file.access(library_dir, 2L) != 0L) {
    dir.create(user_library, recursive=TRUE, showWarnings=FALSE)
    if (!dir.exists(user_library) || file.access(user_library, 2L) != 0L)
      stop("Cannot create a writable R package library: ", user_library, call.=FALSE)
    library_dir <- user_library
    .libPaths(c(library_dir, .libPaths()))
  }
  install.packages(missing, repos="https://cloud.r-project.org", lib=library_dir)
  if (!all(vapply(packages, requireNamespace, logical(1), quietly=TRUE)))
    stop("A required package could not be installed. Check the installation messages above.", call.=FALSE)
  invisible(NULL)
}

# Internal helpers validate inputs before model fitting and matrix operations.
.vim_require <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Install package: ", package)
}
.vim_integer <- function(x, name) {
  if (length(x) != 1L || !is.finite(x) || x < 1 || x != floor(x) ||
      x > .Machine$integer.max) stop(name, " must be a positive integer within R's integer range")
}
.vim_alpha <- function(alpha) {
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must lie strictly between 0 and 1")
}
.vim_variables <- function(V, test_variable) {
  if (!is.character(V) || !length(V) || anyNA(V) || anyDuplicated(V) ||
      any(!nzchar(V)) || length(test_variable) != 1L || is.na(test_variable) ||
      !test_variable %in% V) stop("V must contain distinct variable names, including test_variable")
}

# For coalition S, evaluation contribution i is
# nu_hat_S(X_Si) K(.,X_i) + {psi_hat_i-nu_hat_S(X_Si)} kappa_hat_S(X_Si).
# H contains conditional-embedding coefficients in the combined kernel basis:
# training sections first, evaluation sections last. Each column is one
# evaluation observation. Add nu_i K(., X_eval_i) to its embedding residual.
.vim_coefficient <- function(alpha, beta, H) {
  C <- sweep(H, 2L, as.numeric(beta), `*`)
  n_eval <- length(alpha)
  positions <- cbind(nrow(C) - n_eval + seq_len(n_eval), seq_len(n_eval))
  C[positions] <- C[positions] + as.numeric(alpha)
  C
}

.vim_bootstrap <- function(C, K, n_boot, batch_size) {
  .vim_integer(n_boot, "n_boot"); .vim_integer(batch_size, "batch_size")
  # C has one column per evaluation contribution; K is its kernel-basis Gram matrix.
  # This computes the squared norm of sqrt(n_eval)(P_n^sharp-P_n)phi_hat.
  # No nuisance estimation or permutation resampling occurs inside this function.
  n <- ncol(C)
  if (nrow(C) != nrow(K) || nrow(K) != ncol(K)) stop("Invalid bootstrap dimensions")

  # Compute the inner products between evaluation contributions once.
  # For bootstrap weights w, (Cw)' K (Cw) equals w' gram w.
  gram <- crossprod(C, K %*% C)
  boot <- numeric(n_boot)
  for (start in seq.int(1L, n_boot, by = batch_size)) {
    indices <- seq.int(start, min(n_boot, start + batch_size - 1L))
    # These are P_n^*-P_n weights, not raw bootstrap counts. They sum to zero,
    # eliminating the constant centering term in the fitted influence function.
    weights <- (rmultinom(length(indices), n, rep(1 / n, n)) - 1) / n
    # Columnwise quadratic forms give one squared norm per bootstrap draw.
    # The factor n supplies the squared sqrt(n) scaling of the approximation.
    boot[indices] <- pmax(0, n * colSums(weights * (gram %*% weights)))
  }
  boot
}

# Represent Shapley by signed weights on unique coalitions. Each exact
# predecessor set S of size k has probability k!(d-k-1)!/d!=1/[d*choose(d-1,k)].
# MC instead uses each sampled occurrence's weight 1/m. Combining repeated
# coalitions preserves their frequencies while fitting each coalition only once.
.vim_coalition_weights <- function(V, test_variable, VIM_method, n_MC) {
  weights <- numeric()
  key <- function(S) paste(sort(S), collapse = ",")
  add <- function(S, value) {
    name <- key(S); position <- match(name, names(weights))
    if (is.na(position)) weights <<- c(weights, setNames(value, name))
    else weights[position] <<- weights[position] + value
  }
  others <- setdiff(V, test_variable)
  if (VIM_method == "LOCO") {
    add(V, 1); add(others, -1)
  } else {
    if (length(n_MC) != 1L || is.na(n_MC) || n_MC <= 0) stop("Invalid n_MC")
    if (is.infinite(n_MC) || n_MC == factorial(length(V))) {
      # Both d! and Inf request exact Shapley via subset enumeration.
      # The number of subsets grows exponentially with the dimension.
      if (length(V) > 12L) stop("Exact Shapley is too large; use n_MC=40")
      for (k in 0:length(others)) {
        subsets <- if (k == 0L) list(character()) else combn(others, k, simplify = FALSE)
        for (S in subsets) {
          weight <- 1 / (length(V) * choose(length(others), k))
          add(c(S, test_variable), weight); add(S, -weight)
        }
      }
    } else {
      .vim_integer(n_MC, "n_MC")
      for (j in seq_len(n_MC)) {
        permutation <- sample(V, length(V))
        position <- match(test_variable, permutation)
        S <- if (position == 1L) character() else permutation[seq_len(position - 1L)]
        add(c(S, test_variable), 1 / n_MC); add(S, -1 / n_MC)
      }
    }
  }
  weights[abs(weights) > 1e-15]
}

# Cholesky returns upper-triangular R with t(R)%*%R=A. Solve A x=rhs via two
# triangular solves. Reuse the same factor for every right-hand side.
.vim_solve <- function(R, rhs) backsolve(R, forwardsolve(t(R), rhs))

# One block per covariate keeps each factor together in coalition fits.
# Each factor is one coalition player. Distinct levels contribute one unit
# to squared distance; levels are not treated as ordered numeric measurements.
.vim_kernel_blocks <- function(X) {
  lapply(X, function(column) {
    if (!is.factor(column)) return(as.matrix(column))
    outer(as.integer(column), seq_along(levels(column)), "==") / sqrt(2)
  })
}

# One-step estimator of gamma_omega^K(P)=sum_S omega_S E[K(.,X)nu_P(S)(X_S)].
# The empirical average uses evaluation observations only. An evaluation kernel
# section may enter the representation without using that observation to fit a nuisance.
# Simulated train/evaluation samples are generated independently; supplying data
# instead uses the explicit split prepared by the empirical entry script.
# Return squared norms, bootstrap critical values, p-values, and optional bands.
# batch_size controls bootstrap memory. Random draws use the current RNG state.
# Auto Shapley returns paired exact/MC rows for d<=6, and MC rows for d>6.
# Shapley rows are labelled by replication and calculation.
# VIM_method="all" shares fits for LOO, KOI and automatic Shapley calculations.
# options(vim.num_threads=1L) sets the number of threads used by ranger.
# data supplies a shared training/evaluation dataset without generating new draws.
# band_grid supplies covariate rows for the simultaneous band in Section 3.3.
importance_test <- function(V, test_variable, X_dim, n, n_sims, n_boot, alpha,
                            n_MC, sigma, beta, alternative_type, VIM_method,
                            nuisance_learner, sim_scenario,
                            batch_size = 250L, train_fraction = 0.5, bandwidth = NULL,
                            shapley_mode = "auto", data = NULL, band_grid = NULL) {
  .vim_integer(n, "n"); .vim_integer(n_sims, "n_sims"); .vim_integer(n_boot, "n_boot")
  .vim_integer(batch_size, "batch_size"); .vim_alpha(alpha)
  .vim_variables(V, test_variable)
  VIM_method <- match.arg(VIM_method, c("LOCO", "Shapley", "all"))
  nuisance_learner <- match.arg(nuisance_learner, c("ranger", "HAL", "SL", "oracle"))
  dimensions <- c(reduced = 3L, regular = 5L, HD10 = 10L, HD = 20L, empirical = 6L)
  if (length(sim_scenario) != 1L || !sim_scenario %in% names(dimensions)) stop("Unknown sim_scenario")
  if (length(X_dim) != 1L || !is.finite(X_dim) || X_dim != dimensions[[sim_scenario]])
    stop("X_dim disagrees with sim_scenario")
  covariates <- paste0("X", seq_len(X_dim))
  if (!is.null(band_grid)) {
    if (!(is.matrix(band_grid) || is.data.frame(band_grid)) || !nrow(band_grid) ||
        anyDuplicated(colnames(band_grid)) || !setequal(colnames(band_grid), covariates))
      stop("band_grid must have one column for each covariate and at least one row")
    band_grid <- as.data.frame(band_grid[, covariates, drop=FALSE])
    valid_grid <- vapply(band_grid, function(column) {
      if (is.factor(column)) return(sim_scenario == "empirical" && !anyNA(column))
      is.numeric(column) && all(is.finite(column))
    }, logical(1))
    if (!all(valid_grid)) stop("Invalid band_grid covariates")
  }
  if (n < 4L || !all(V %in% covariates)) stop("Invalid sample size or coalition names")
  if (VIM_method %in% c("Shapley", "all") && !setequal(V, covariates)) stop("Shapley/all requires V to contain all covariates")
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= -1 / (X_dim - 1) || sigma >= 1)
    stop("sigma must lie in (-1/(X_dim-1),1)")
  if (length(beta) != 1L || !is.finite(beta)) stop("beta must be finite")
  alternative_type <- match.arg(alternative_type, c("smooth", "rough"))
  if (sim_scenario == "empirical" && (is.null(data) || nuisance_learner == "oracle"))
    stop("The empirical setup requires supplied data and a fitted nuisance learner")
  if (is.null(data) && !is.function(get0("sim.data", mode = "function"))) stop("Source sim_data.R before calling importance_test()")
  if (nuisance_learner == "oracle" && !is.function(get0("sim_nuisance", mode = "function")))
    stop("Source sim_data.R to use the oracle nuisance learner")
  .vim_require("KRLS")
  # Small dimensions support paired exact/MC comparisons on each dataset.
  calculations <- "LOCO"
  if (VIM_method %in% c("Shapley", "all")) {
    shapley_mode <- match.arg(shapley_mode, c("auto", "exact", "MC"))
    calculations <- if (shapley_mode == "auto") {
      if (X_dim <= 6L) c("exact", "MC") else "MC"
    } else shapley_mode
    if ("exact" %in% calculations && X_dim > 12L)
      stop("Exact Shapley is too large; use shapley_mode='MC'")
    if ("MC" %in% calculations) {
      .vim_integer(n_MC, "n_MC")
      if (n_MC == factorial(X_dim))
        stop("Choose n_MC different from X_dim! to distinguish MC from exact calculation")
    }
  }

  if (VIM_method == "all") calculations <- c("LOO", "KOI", calculations)

  if (length(train_fraction) != 1L || !is.finite(train_fraction) ||
      train_fraction <= 0 || train_fraction >= 1) stop("train_fraction must lie in (0,1)")
  n_train <- floor(n * train_fraction)
  n_eval <- n - n_train
  if (n_train < 4L || n_eval < 2L) stop("Need at least 4 training and 2 evaluation observations")
  if (!is.null(bandwidth) && (length(bandwidth) != 1L || !is.finite(bandwidth) || bandwidth <= 0))
    stop("bandwidth must be positive, or NULL for the training median heuristic")

  # For empirical analysis, supply the training and evaluation samples directly.
  # Data are supplied for one replication; their order defines the outer split.
  if (!is.null(data)) {
    if (n_sims != 1L || !is.list(data) || !all(c("train", "evaluation") %in% names(data)))
      stop("data must contain train/evaluation samples for a single replication")
    for (part in c("train", "evaluation")) {
      sample <- data[[part]]
      size <- if (part == "train") n_train else n_eval
      if (!is.data.frame(sample$X) || nrow(sample$X) != size ||
          !identical(names(sample$X), covariates) ||
          length(sample$Y) != size || length(sample$A) != size ||
          any(!is.finite(sample$Y)) ||
          any(!sample$A %in% c(0, 1))) stop("Invalid supplied ", part, " sample")
      valid_columns <- vapply(sample$X, function(column) {
        if (is.factor(column))
          return(sim_scenario == "empirical" && nuisance_learner == "ranger" && !anyNA(column))
        is.numeric(column) && all(is.finite(column))
      }, logical(1))
      if (!all(valid_columns)) stop("Invalid supplied ", part, " covariates")
    }
  }

  # Section 4: fixed, scenario-specific KRR penalties evaluated at n_train.
  # The finite-sample matrix convention is K_train + lambda*I, not n_train*lambda*I.
  # This applies to the CATE fit and each nonempty proper coalition regression.
  lambda <- if (sim_scenario == "HD10") log(n_train)^2 / sqrt(n_train) else sqrt(log(n_train) / n_train)
  n_calculations <- length(calculations)
  res <- data.frame(one_step_RKHSnorm_squared = numeric(n_sims*n_calculations),
                    zeta_hat = numeric(n_sims*n_calculations))
  if (VIM_method %in% c("Shapley", "all")) {
    res$replication <- rep(seq_len(n_sims), each=n_calculations)
    res$calculation <- rep(calculations, times=n_sims)
    if (VIM_method == "all")
      res$method <- ifelse(res$calculation %in% c("exact", "MC"),
                           paste0("Shapley_", res$calculation), res$calculation)
  }
  bandwidths <- numeric(n_sims)
  if (!is.null(band_grid)) {
    bands <- vector("list", nrow(res))
    band_methods <- if (VIM_method == "LOCO") {
      if (length(V) == 1L) "KOI" else if (setequal(V, covariates)) "LOO" else "LOCO"
    } else {
      ifelse(calculations %in% c("exact", "MC"), paste0("Shapley_", calculations), calculations)
    }
  }
  for (i in seq_len(n_sims)) {
    start_time <- Sys.time()
    train <- if (is.null(data)) sim.data(n_train, sigma, beta, alternative_type, sim_scenario) else data$train
    evaluation <- if (is.null(data)) sim.data(n_eval, sigma, beta, alternative_type, sim_scenario) else data$evaluation
    X <- rbind(train$X, evaluation$X)
    kernel_blocks <- .vim_kernel_blocks(X)
    basis <- do.call(cbind, kernel_blocks)
    tr <- seq_len(n_train)
    ev <- n_train + seq_len(n_eval)
    # KRLS uses K(x,x')=exp(-||x-x'||^2/bw). One training-selected bw is
    # shared by the embedding kernel and its restrictions to coalition covariates.
    bw <- if (is.null(bandwidth)) median(dist(basis[tr, , drop=FALSE])^2) / 2 else bandwidth
    if (!is.finite(bw) || bw <= 0) stop("Invalid kernel bandwidth")
    bandwidths[i] <- bw

    if (nuisance_learner == "oracle") {
      # Oracle replaces only g and mu; CATE and coalition regressions are still estimated.
      pred_train <- sim_nuisance(train$X, beta, alternative_type, sim_scenario)
      pred_eval <- sim_nuisance(evaluation$X, beta, alternative_type, sim_scenario)
    } else {
      # Twofold cross-fitting occurs inside training only. The two contiguous
      # folds preserve row order; simulation rows and the empirical training
      # sample are already randomly ordered.
      first <- seq_len(floor(n_train / 2))
      second <- setdiff(seq_len(n_train), first)
      pred_first <- comp_nuisance_params(train$Y[second], train$A[second],
        train$X[second, , drop=FALSE], train$X[first, , drop=FALSE], nuisance_learner)
      pred_second <- comp_nuisance_params(train$Y[first], train$A[first],
        train$X[first, , drop=FALSE], train$X[second, , drop=FALSE], nuisance_learner)
      pred_train <- Map(c, pred_first, pred_second)

      # Fit on the full training sample for predictions on the evaluation sample.
      pred_eval <- comp_nuisance_params(train$Y, train$A, train$X,
                                      evaluation$X, nuisance_learner)
    }
    psi_train <- .vim_pseudo_outcome(train$Y, train$A, pred_train)
    psi_eval <- .vim_pseudo_outcome(evaluation$Y, evaluation$A, pred_eval)

    # Fit the CATE by KRR on the pooled, cross-fitted training pseudo-outcomes.
    # Combined kernel basis permits inner products between training-supported
    # conditional embeddings and kernel sections at evaluation observations.
    K <- KRLS::gausskernel(basis, sigma=bw)
    if (!is.null(band_grid)) {
      # Evaluate the same Gaussian kernel between grid points and basis rows.
      grid <- band_grid
      for (variable in covariates) {
        if (is.factor(X[[variable]])) {
          grid[[variable]] <- factor(as.character(grid[[variable]]), levels=levels(X[[variable]]))
          if (anyNA(grid[[variable]])) stop("Unknown level in band_grid for ", variable)
        } else if (!is.numeric(grid[[variable]])) {
          stop("band_grid must be numeric for ", variable)
        }
      }
      grid_basis <- do.call(cbind, .vim_kernel_blocks(grid))
      squared_distances <- outer(rowSums(grid_basis^2), rowSums(basis^2), "+") -
        2 * tcrossprod(grid_basis, basis)
      grid_kernel <- exp(-pmax(squared_distances, 0) / bw)
    }
    K_train <- K[tr, tr, drop=FALSE]
    cate_coef <- .vim_solve(.vim_ridge_factor(K_train, lambda), psi_train)
    tau_train <- as.numeric(K_train %*% cate_coef)
    tau_eval <- as.numeric(K[ev, tr, drop=FALSE] %*% cate_coef)

    # LOO: full minus leave-one-out; KOI: singleton minus empty coalition.
    # Shapley: signed averages of CATE contrasts, not variance/error reductions.
    # Compute each distinct coalition once, sharing all fits between exact/MC.
    weight_sets <- lapply(calculations, function(calculation) {
      if (calculation == "LOO")
        return(.vim_coalition_weights(covariates, test_variable, "LOCO", n_MC))
      if (calculation == "KOI")
        return(.vim_coalition_weights(test_variable, test_variable, "LOCO", n_MC))
      .vim_coalition_weights(V, test_variable,
        if (VIM_method == "all") "Shapley" else VIM_method,
        if (calculation == "exact") Inf else n_MC)
    })
    coalitions <- unique(unlist(lapply(weight_sets, names), use.names=FALSE))
    operators <- lapply(calculations, function(x) matrix(0, n, n_eval))
    for (coalition in coalitions) {
      S <- if (coalition == "") character() else
        strsplit(coalition, ",", fixed=TRUE)[[1L]]
      H <- matrix(0, n, n_eval)
      if (!length(S)) {
        # Unconditional projections use training means, evaluated as constants.
        nu <- rep(mean(tau_train), n_eval)
        H[tr, ] <- 1 / n_train
      } else if (setequal(S, covariates)) {
        # Full conditioning gives the exact section at each evaluation point.
        nu <- tau_eval
        H[cbind(ev, seq_len(n_eval))] <- 1
      } else {
        KV <- KRLS::gausskernel(do.call(cbind, kernel_blocks[S]), sigma=bw)
        # Column i represents kappa_hat_S(X_eval_Si) in the training basis.
        H[tr, ] <- .vim_solve(.vim_ridge_factor(KV[tr, tr, drop=FALSE], lambda),
                               KV[tr, ev, drop=FALSE])
        nu <- as.numeric(crossprod(H[tr, , drop=FALSE], tau_train))
      }
      contribution <- .vim_coefficient(nu, psi_eval - nu, H)
      for (k in seq_along(calculations)) {
        position <- match(coalition, names(weight_sets[[k]]))
        if (!is.na(position))
          operators[[k]] <- operators[[k]] + weight_sets[[k]][position] * contribution
      }
    }
    # Average only evaluation contributions. The kernel basis size is not the
    # effective sample size for either the statistic or its bootstrap.
    for (k in seq_along(calculations)) {
      C <- operators[[k]]
      row <- (i-1L)*n_calculations + k
      term <- rowSums(C) / n_eval
      res$one_step_RKHSnorm_squared[row] <- max(0, sum(term * as.numeric(K %*% term)))
      bootstrap <- .vim_bootstrap(C, K, n_boot, batch_size)
      res$zeta_hat[row] <- unname(quantile(bootstrap, 1-alpha))
      # Plus-one Monte Carlo p-value. The test itself uses the empirical
      # quantile (R's default type 7), so p<alpha and the cutoff rule need not
      # agree exactly for finite, particularly small, numbers of bootstrap draws.
      res$p_value[row] <- (1 + sum(bootstrap >= n_eval * res$one_step_RKHSnorm_squared[row])) / (n_boot + 1)
      if (!is.null(band_grid)) {
        center <- as.numeric(grid_kernel %*% term)
        # Section 3.3 uses sup_x K(x,x) = 1 for this Gaussian kernel.
        radius <- sqrt(res$zeta_hat[row] / n_eval)
        bands[[row]] <- data.frame(replication=i, method=band_methods[k], band_grid,
          estimate=center, lower=center-radius, upper=center+radius, radius=radius)
      }
    }
    message(sprintf("  Replication %d/%d completed in %.1f seconds.",
                    i, n_sims, as.numeric(difftime(Sys.time(), start_time, units="secs"))))
  }
  attr(res, "lambda") <- lambda
  attr(res, "n_train") <- n_train
  attr(res, "n_eval") <- n_eval
  attr(res, "bandwidth") <- bandwidths
  attr(res, "construction") <- "independent_training_evaluation"
  if (!is.null(band_grid)) attr(res, "confidence_band") <- do.call(rbind, bands)
  res
}

# Doubly robust pseudo-outcome using predictions fitted without these outcomes.
.vim_pseudo_outcome <- function(Y, A, predictions) {
  g <- predictions$gn
  if (any(g <= 0 | g >= 1)) stop("Propensity predictions must be strictly between 0 and 1")
  predictions$Q1n - predictions$Q0n + A/g * (Y-predictions$Q1n) -
    (1-A)/(1-g) * (Y-predictions$Q0n)
}

# Factor a ridge system without forming its inverse.
.vim_ridge_factor <- function(K, lambda) {
  diag(K) <- diag(K) + lambda
  chol(K)
}

# Build the grid of simulation configurations.

simulation_grid <- function(sim_scenario, n, sigma, beta, alternative_type,
                            train_fraction, test_variable) {
  if (length(train_fraction) != 1L || !is.finite(train_fraction) ||
      train_fraction <= 0 || train_fraction >= 1) stop("train_fraction must be in (0,1)")
  dimensions <- c(regular=5L, HD10=10L, reduced=3L)
  grid <- expand.grid(sim_scenario=sim_scenario, n=n, sigma=sigma, beta=beta,
                      alternative_type=alternative_type, stringsAsFactors=FALSE)
  # The smooth and rough data-generating processes coincide at beta = 0.
  grid <- subset(grid, beta != 0 | alternative_type != "rough")
  grid$X_dim <- unname(dimensions[grid$sim_scenario])
  if (!nrow(grid) || anyDuplicated(grid) || anyNA(grid$X_dim) ||
      any(!grid$alternative_type %in% c("smooth", "rough")) ||
      any(!is.finite(grid$beta)) || any(!is.finite(grid$sigma)) ||
      any(grid$sigma <= -1 / (grid$X_dim-1) | grid$sigma >= 1)) stop("Check the simulation grid")
  for (size in grid$n) .vim_integer(size, "n")
  grid$n_train <- floor(grid$n * train_fraction)
  grid$n_eval <- grid$n - grid$n_train
  if (any(grid$n_train < 4L | grid$n_eval < 2L)) stop("Sample sizes are too small")
  .vim_variables(paste0("X", seq_len(min(grid$X_dim))), test_variable)
  grid$config_id <- with(grid,
    paste0(sim_scenario, "_n", n, "_sigma", sigma, "_beta", beta, "_", alternative_type))
  if (anyDuplicated(grid$config_id)) stop("Configuration filenames must be unique")
  rownames(grid) <- NULL
  grid
}

# Write the complete result file before making it visible.
save_run_file <- function(value, path) {
  temporary <- tempfile(tmpdir=dirname(path))
  on.exit(unlink(temporary))
  saveRDS(value, temporary)
  if (file.exists(path) || !file.rename(temporary, path)) stop("Cannot save a new file at ", path)
}

