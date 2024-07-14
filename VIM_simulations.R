
# load the packages
library(kernlab)
library(KRLS)
library(SuperLearner)

source('./sim_settings.R')
source('./functions.R')

################################################################################
##### Input
################################################################################

touse <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
#start.time <- Sys.time()

# Choose the simulation scenarios (Number from 1 to 8)
sim.num <- 5

# Sample size
n <- 200

# Number of simulations to compute the probability of rejection
#n.sims <- 5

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

# Set-up the library of models for the SuperLearner
SL.library=c('SL.ranger')

prob_of_rejection <- test_gamma_HPC(S1=S1,S2=S2,sigma_kernel_S1=sigma_kernel_S1,sigma_kernel_S2=sigma_kernel_S2,n=n,sim.num=sim.num,n.boot=n_boot,alpha=alpha)
prob_of_rejection

#end.time <- Sys.time()
#time.taken <- end.time - start.time
#time.taken



