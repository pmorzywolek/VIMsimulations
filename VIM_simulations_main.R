
# load the packages
library(hal9001)
library(KRLS)
library(KRLS2)
library(ranger)
library(copula)
library(rlearner)
library(doParallel)
library(SuperLearner)
library(gtools)

source('./VIM/sim_data.R')
source('./VIM/functions.R')

################################################################################
##### Input
################################################################################

start_time <- Sys.time()

# Number of simulations to compute the probability of rejection
n_sims <- 2

# Sample size
n <- 120

# Level of correlation between covariates (sigma = 0, 0.4, 0.8)
sigma <- 0 

# Variable importance (beta = 0, 1, 5)
beta <- 0 

# Type of the local alternative ("smooth" or "rough")
alternative_type = "smooth" 

# Variable importance measure ("LOCO" or "Shapley")
VIM_method = "LOCO" 

# Learner for nuisance parameter estimation ("HAL" or "SL" or "ranger")
nuisance_learner = "HAL" 

# Simulation scenario ("regular" or "reduced")
sim_scenario = "reduced"

if (sim_scenario == "reduced"){
  W_dim <- 3
} else {
  W_dim <- 5
}

# Define set of covariates S1
S <- c("W1","W2")

# Choose a variable for which we will test zero-importance
test_variable <- "W1"

# Set the number of Monte Carlo simulations to approximate the Shapley value
n_MC <- factorial(W_dim)

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 1000

# Run the test
res <- importance_test(S,test_variable,W_dim,n,n_sims,n_boot,alpha,n_MC,sigma,beta,alternative_type,VIM_method,nuisance_learner,sim_scenario)

# Compute bootstrap based confidence intervals  
CI_low <- res$one_step_RKHSnorm_squared - res$zeta_hat/n
CI_up <- res$one_step_RKHSnorm_squared + res$zeta_hat/n

# Compute probability of rejecting null hypothesis  
test_outcome <- as.numeric(res$one_step_RKHSnorm_squared > res$zeta_hat/n)
prob_reject <- sum(test_outcome)/n_sims

# Save the out file for the simulation run
#saveRDS(res, paste0("/home/pmorzywo/VIM/results/VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n_sims,".rds"))

end_time <- Sys.time()
print(end_time - start_time)
