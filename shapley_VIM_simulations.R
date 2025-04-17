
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

source('./sim_data.R')
source('./sim_settings.R')
source('./functions.R')
#source('./functions_test2.R')

################################################################################
##### Inputs
################################################################################

start_time <- Sys.time()

# Number of simulations to compute the probability of rejection
n.sims <- 1

# Sample size
n <- 120

# Level of correlation between covariates
sigma <- 0 # sigma = 0, 0.4, 0.8

# Variable importance
beta <- 0 # beta = 0, 1, 5

alternative.type = "smooth" # "smooth" or "rough"alternative

# Define set of variables S
S <- c("W1", "W2", "W3")
W.dim <- length(S)

# Choose a variable (for which Shapley value will be computed)
var.index <- "W1"

# Set the number of Monte Carlo simulations to approximate the Shapley value
N.MC <- factorial(W.dim)

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n.boot <- 1000

# Run the test
res <- test_Shapley_HPC_crossfit_pm(S,var.index,W.dim,n,n.sims,n.boot,alpha,N.MC,sigma,beta,alternative.type)

CI_low <- res$one_step_RKHSnorm_squared - res$zeta_hat/n
CI_up <- res$one_step_RKHSnorm_squared + res$zeta_hat/n

test.outcome <- as.numeric(res$one_step_RKHSnorm_squared > res$zeta_hat/n)

prob_reject <- sum(test.outcome)/n.sims

# Save the out file for the simulation run
#saveRDS(res, paste0("/home/pmorzywo/VIM/results/VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n.sims,".rds"))

end_time <- Sys.time()
print(end_time - start_time)

