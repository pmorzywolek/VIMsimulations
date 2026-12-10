# Simulation data: uniform marginal covariates joined by an exchangeable
# Gaussian copula. sigma is the latent Gaussian correlation parameter.
# n is the size of one supplied sample, not the combined training/evaluation size.
# regular: 5 covariates; HD10: 10; reduced: 3 (an additional illustration).

# Sections 4.1--4.2: g(x)=expit(-0.4*x1+0.1*x1*x2),
# mu_0(x)=x1*x2+2*x2^2-x1, and mu_1(x)=mu_0(x)+tau(x).
# In HD10, X6,...,X10 do not enter these functions but may be correlated with X1:5.
# True propensity and treatment-specific outcome means used by the simulator
# and by the oracle nuisance learner.
sim_nuisance <- function(X, beta, alternative_type, sim_scenario) {
  log_odds <- -0.4*X$X1 + 0.1*X$X1*X$X2
  odds <- exp(log_odds)
  gn <- odds / (1 + odds)
  Q0n <- X$X1*X$X2 + 2*X$X2^2 - X$X1

  tau <- if (alternative_type == "smooth") beta*X$X1 else beta*sin(5*pi*X$X1)
  if (sim_scenario != "reduced") {
    tau <- tau + (X$X2^2 + X$X3 - 2*X$X3*X$X4 + 4*X$X5)/5
  }
  list(gn=gn, Q0n=Q0n, Q1n=Q0n+tau, tau=tau)
}

sim.data <- function(n, sigma, beta, alternative_type, sim_scenario) {
  X_dim <- switch(sim_scenario, reduced=3L, regular=5L, HD10=10L, HD=20L)
  if (is.null(X_dim)) stop("Unknown sim_scenario")
  X <- as.data.frame(copula::rCopula(n, copula::normalCopula(sigma, dim=X_dim)))
  names(X) <- paste0("X", seq_len(X_dim))

  truth <- sim_nuisance(X, beta, alternative_type, sim_scenario)
  A <- rbinom(n, size=1, prob=truth$gn)
  Y <- rnorm(n, mean=truth$Q0n + A*truth$tau, sd=1)
  list(X=X, A=A, Y=Y, tau=truth$tau)
}
