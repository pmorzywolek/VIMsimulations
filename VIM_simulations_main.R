
library(hal9001)
library(KRLS)
library(ranger)
library(copula)
library(SuperLearner)

source('./sim_data.R')
source('./functions.R')

################################################################################
##### Input
################################################################################

start_time <- Sys.time()

# Number of simulations to compute the probability of rejection
n_sims <- 100

# Sample size
n <- 250

# Level of correlation between covariates (sigma = 0, 0.4, 0.8)
sigma <- 0

# Variable importance (beta = 0, 1, 5)
beta <- 0 

# Type of the local alternative ("smooth" or "rough")
alternative_type = "smooth" 

# Variable importance measure ("LOCO" or "Shapley")
VIM_method = "LOCO" 

# Learner for nuisance parameter estimation ("HAL" or "SL" or "ranger")
nuisance_learner = "ranger" 

# Simulation scenario ("regular" or "reduced" or "HD")
sim_scenario = "regular"

# The dimension of the covariate vector (X_dim) corresponding to the chosen simulation set-up
if (sim_scenario == "reduced"){
  X_dim <- 3
} else if (sim_scenario == "regular"){
  X_dim <- 5
} else if (sim_scenario == "HD10"){
  X_dim <- 10
} else if (sim_scenario == "HD"){
  X_dim <- 20
}

# Choose a variable for which we will test zero-importance
test_variable <- "X1"

# Set the number of Monte Carlo simulations to approximate the Shapley value (n_MC = factorial(X_dim) computes the exact values)
n_MC <- factorial(X_dim)

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 5000

# Subvector of covariates defining the variable importance of interest. 
# For LOCO variables this corresponds to V1 (see definition of gamma_LOCO in Section 2.2) and V2 is obtained as V1\{X1},
# i.e. to compute LOO set V1 = X, to compute KOI set V1 = {X1}.
# For Shapley value, set V1 = X. 
V1 <- c("X1","X2","X3","X4","X5")

# Run the test
res <- importance_test(V=V1, test_variable=test_variable,
                       X_dim=X_dim, n=n, n_sims=n_sims, n_boot=n_boot,
                       alpha=alpha, n_MC=n_MC, sigma=sigma, beta=beta,
                       alternative_type=alternative_type,
                       VIM_method=VIM_method,
                       nuisance_learner=nuisance_learner,
                       sim_scenario=sim_scenario)

# Compute bootstrap based confidence intervals  
CI_low <- res$one_step_RKHSnorm_squared - res$zeta_hat/n
CI_up <- res$one_step_RKHSnorm_squared + res$zeta_hat/n

# Compute probability of rejecting null hypothesis  
test_outcome <- as.numeric(res$one_step_RKHSnorm_squared > res$zeta_hat/n)
prob_reject <- sum(test_outcome)/n_sims

# Save the file with the results from the simulation run
#saveRDS(res, paste0("/results/VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n_sims,".rds"))

end_time <- Sys.time()
print(end_time - start_time)
