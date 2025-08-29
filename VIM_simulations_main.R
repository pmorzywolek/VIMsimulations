
# load the packages
#library(hal9001)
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
n_sims <- 10
HPC_run <- 1

# Sample size
n <- 500

# Level of correlation between covariates (sigma = 0, 0.4, 0.8)
sigma <- 0.8

# Variable importance (beta = 0, 1, 5)
beta <- 0 

# Type of the local alternative ("smooth" or "rough")
alternative_type = "smooth" 

# Variable importance measure ("LOCO" or "Shapley")
VIM_method = "LOCO" 

# Learner for nuisance parameter estimation ("HAL" or "SL" or "ranger")
nuisance_learner = "ranger" 

# Simulation scenario ("regular" or "reduced" or "HD")
sim_scenario = "HD10"

if (sim_scenario == "reduced"){
  W_dim <- 3
  S <- c("W1","W2","W3")
} else if (sim_scenario == "regular"){
  W_dim <- 5
  S <- c("W1","W2")
} else if (sim_scenario == "HD10"){
  W_dim <- 10
  S <- c("W1","W2","W3","W4","W5","W6","W7","W8","W9","W10")
} else if (sim_scenario == "HD"){
  W_dim <- 20
  S <- c("W1","W2","W3","W4","W5","W6","W7","W8","W9","W10","W11","W12","W13","W14","W15","W16","W17","W18","W19","W20")
}

# Choose a variable for which we will test zero-importance
test_variable <- "W1"

# Set the number of Monte Carlo simulations to approximate the Shapley value
n_MC <- factorial(W_dim)
#n_MC <- 30

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 5000

# Run the test

start_time0 <- Sys.time()

set.seed(123)
res <- importance_test_oracle2(S=S, test_variable=test_variable,
                          W_dim=W_dim, n=n, n_sims=n_sims, n_boot=n_boot,
                          alpha=alpha, n_MC=n_MC, sigma=sigma, beta=beta,
                          alternative_type=alternative_type,
                          VIM_method=VIM_method,
                          nuisance_learner=nuisance_learner,
                          sim_scenario=sim_scenario)
print(res)

end_time0 <- Sys.time()
print(end_time0 - start_time0)

# start_time00 <- Sys.time()
# 
# set.seed(123)
# res1 <- importance_test(S=S, test_variable=test_variable,
#                            W_dim=W_dim, n=n, n_sims=n_sims, n_boot=n_boot,
#                            alpha=alpha, n_MC=n_MC, sigma=sigma, beta=beta,
#                            alternative_type=alternative_type,
#                            VIM_method=VIM_method,
#                            nuisance_learner=nuisance_learner,
#                            sim_scenario=sim_scenario)
# print(res1)
# 
# end_time00 <- Sys.time()
# print(end_time00 - start_time00)
# 
# print(res$one_step_RKHSnorm_squared - res1$one_step_RKHSnorm_squared)
# print(res$zeta_hat - res1$zeta_hat)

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
