
# load the packages
library(hal9001)
library(KRLS)
library(KRLS2)
library(ranger)
library(rlearner)
library(SuperLearner)
library(copula)

source('./VIM/sim_data.R')
source('./VIM/sim_settings.R')
source('./VIM/functions_test2.R')

################################################################################
##### Input
################################################################################

start_time <- Sys.time()

# Choose the simulation scenarios (Number from 1 to 8)
#sim.num <- 4

# Number of simulations to compute the probability of rejection
n.sims <- 3

# Sample size
n <- 120
W.dim <- 5

# Level of correlation between covariates
sigma <- 0 #sigma = 0, 0.4, 0.8

# Variable importance
beta <- 0 # beta = 0, 0.25, 0.5, 0.75, 1

alternative.type = "smooth"

# Define S1 and S2
S1 <- c("W1", "W2", "W3", "W4", "W5")
S2 <- c("W2", "W3", "W4", "W5")

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 10000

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





