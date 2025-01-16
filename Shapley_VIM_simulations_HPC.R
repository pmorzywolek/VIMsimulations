
# load the packages
library(KRLS)
library(KRLS2)
library(ranger)
library(rlearner)
library(SuperLearner)
library(foreach)
library(doParallel)

source('./sim_settings.R')
source('./functions_test2.R')

################################################################################
##### Inputs
################################################################################

start_time <- Sys.time()

touse <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
this_time = touse 

# Set number of cores
registerDoParallel(1)

# Choose the simulation scenarios (Number from 1 to 8)
sim.num <- 4

# Number of simulations to compute the probability of rejection
n.sims.single.job <- 50
n.jobs <- 20
n.sims_list <- rep(n.sims.single.job,n.jobs)

n.sims <- n.sims_list[this_time]

# Sample size
n <- 125

# Define set of variables S
S <- c("W1", "W2", "W3", "W4", "W5")

# Choose a variable (for which Shapley value will be computed)
var.index <- "W1"

# Set the number of Monte Carlo simulations to approximate the Shapley value
N.MC <- 100

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n.boot <- 1000

# Run the test
res <- test_Shapley_HPC(S=S,var.index=var.index,n=n,n.sims=n.sims,sim.num=sim.num,n.boot=n.boot,alpha=alpha,N.MC=N.MC)

# Save the out file for the simulation run
saveRDS(res, paste0("results/Shapley_VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n.sims,"_ranger",this_time,".rds"))

end_time <- Sys.time()
print(end_time - start_time)

