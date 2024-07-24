
# load the packages
library(kernlab)
library(KRLS2)
library(ranger)
library(foreach)
library(doParallel)

source('./sim_settings.R')
source('./functions.R')

################################################################################
##### Input
################################################################################

start_time <- Sys.time()

touse <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
this_time = touse 

# Set number of cores
registerDoParallel(1)

# Choose the simulation scenarios (Number from 1 to 8)
sim.num <- 5

# Number of simulations to compute the probability of rejection
n.sims.single.job <- 1000
n.jobs <- 10
n.sims_list <- rep(n.sims.single.job,n.jobs)
n.sims <- n.sims_list[this_time]

# Sample size
n <- 125

# Define S1 and S2
S1 <- c("W1", "W2", "W3", "W4", "W5")
S2 <- c("W2", "W3", "W4", "W5")

# Parameters for computation of one-step estimator
sigma_kernel_S1 <- 0.1 # Parameter of Gaussian kernel for the covariates S1
sigma_kernel_S2 <- 0.2 # Parameter of Gaussian kernel for the covariates S2

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 1000

# Run the test
#output_list <- test_gamma_HPC(S1=S1,S2=S2,sigma_kernel_S1=sigma_kernel_S1,sigma_kernel_S2=sigma_kernel_S2,n=n,sim.num=sim.num,n.boot=n_boot,alpha=alpha)
res <- test_gamma_HPC_array(S1=S1,S2=S2,sigma_kernel_S1=sigma_kernel_S1,sigma_kernel_S2=sigma_kernel_S2,n=n,n.sims=n.sims,sim.num=sim.num,n.boot=n_boot,alpha=alpha)

# Save the out file for the simulation run
saveRDS(res, paste0("results/VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n.sims,"_test",this_time,".rds"))

end_time <- Sys.time()
print(end_time - start_time)


