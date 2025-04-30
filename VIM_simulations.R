
# load the packages
library(hal9001)
library(KRLS)
library(KRLS2)
library(ranger)
library(copula)
library(rlearner)
library(doParallel)

source('./sim_data.R')
source('./sim_settings.R')
#source('./functions_test2.R')
source('./functions.R')

################################################################################
##### Input
################################################################################

start_time <- Sys.time()

# Number of simulations to compute the probability of rejection
n.sims <- 20

# Sample size
n <- 120
W.dim <- 3

# Level of correlation between covariates
sigma <- 0 # sigma = 0, 0.4, 0.8

# Variable importance
beta <- 0 # beta = 0, 1, 5

alternative.type = "smooth" # "smooth" or "rough"alternative

# Define S1 and S2
S1 <- c("W1")
S2 <- c()
#S1 <- c("W1", "W2", "W3", "W4", "W5")
#S2 <- c("W2", "W3", "W4", "W5")


# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 1000

# Run the test
res <- test_gamma_HPC_crossfit_pm(S1=S1,S2=S2,n=n,n.sims=n.sims,n.boot=n_boot,alpha=alpha,W.dim=W.dim,sigma=sigma,beta=beta,alternative.type=alternative.type)

CI_low <- res$one_step_RKHSnorm_squared - res$zeta_hat/n
CI_up <- res$one_step_RKHSnorm_squared + res$zeta_hat/n
  
test.outcome <- as.numeric(res$one_step_RKHSnorm_squared > res$zeta_hat/n)
  
prob_reject <- sum(test.outcome)/n.sims

# Save the out file for the simulation run
#saveRDS(res, paste0("/home/pmorzywo/VIM/results/VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n.sims,".rds"))

end_time <- Sys.time()
print(end_time - start_time)





