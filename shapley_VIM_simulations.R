
# load the packages
library(KRLS)
library(KRLS2)
library(ranger)
library(rlearner)
library(SuperLearner)
library(gtools)

source('./VIM/sim_settings.R')
source('./VIM/functions_test2.R')

################################################################################
##### Inputs
################################################################################

start_time <- Sys.time()

# Choose the simulation scenarios (Number from 1 to 8)
sim.num <- 4

# Number of simulations to compute the probability of rejection
n.sims <- 5

# Sample size
n <- 125

# Define set of variables S
S <- c("W1", "W2", "W3", "W4", "W5")

# Choose a variable (for which Shapley value will be computed)
var.index <- "W1"

# Set the number of Monte Carlo simulations to approximate the Shapley value
N.MC <- 120

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n.boot <- 1000

# Run the test
res <- test_Shapley_HPC(S=S,var.index=var.index,n=n,n.sims=n.sims,sim.num=sim.num,n.boot=n.boot,alpha=alpha,N.MC=N.MC)

CI_low <- res$one_step_RKHSnorm_squared - res$zeta_hat/n
CI_up <- res$one_step_RKHSnorm_squared + res$zeta_hat/n

test.outcome <- as.numeric(res$one_step_RKHSnorm_squared > res$zeta_hat/n)

prob_reject <- sum(test.outcome)/n.sims

# Save the out file for the simulation run
#saveRDS(res, paste0("/home/pmorzywo/VIM/results/VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n.sims,".rds"))

end_time <- Sys.time()
print(end_time - start_time)

