
# load the packages
library(hal9001)
library(KRLS)
library(KRLS2)
library(rlearner)
library(ranger)
library(SuperLearner)
library(foreach)
library(doParallel)

options(java.parameters = "-Xmx5g")
library(bartMachine)

source('./sim_settings.R')
source('./functions_test2.R')

################################################################################
##### Input
################################################################################

start_time <- Sys.time()

touse <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
this_time = touse 

# Set number of cores
registerDoParallel(1)

# Choose the simulation scenarios (Number from 1 to 8)
sim.num <- 4

# Number of simulations to compute the probability of rejection
n.sims.single.job <- 250
n.jobs <- 20
n.sims_list <- rep(n.sims.single.job,n.jobs)

n.sims <- n.sims_list[this_time]

# Sample size
n <- 250

# Define S1 and S2
S1 <- c("W1", "W2", "W3")
S2 <- c("W2", "W3")
#S1 <- c("W1", "W2", "W3", "W4", "W5")
#S2 <- c("W2", "W3", "W4", "W5")

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 2000

# Run the test
#output_list <- test_gamma_HPC(S1=S1,S2=S2,sigma_kernel_S1=sigma_kernel_S1,sigma_kernel_S2=sigma_kernel_S2,n=n,sim.num=sim.num,n.boot=n_boot,alpha=alpha)
res <- test_gamma_HPC(S1=S1,S2=S2,n=n,n.sims=n.sims,sim.num=sim.num,n.boot=n_boot,alpha=alpha)

# Save the out file for the simulation run
saveRDS(res, paste0("results/VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n.sims,"_ranger",this_time,".rds"))

end_time <- Sys.time()
print(end_time - start_time)


