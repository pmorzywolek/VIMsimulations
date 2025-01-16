
# load the packages
library(hal9001)
library(KRLS)
library(KRLS2)
library(rlearner)
library(ranger)
library(SuperLearner)
library(copula)

source('./sim_data.R')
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

# Number of simulations to compute the probability of rejection
n.sims.single.job <- 50
n.jobs <- 20
n.sims_list <- rep(n.sims.single.job,n.jobs)

n.sims <- n.sims_list[this_time]

W.dim <- 5
alternative.type = "smooth"

# Sample size
#n <- 120 # n = 120, 250, 500, 1000, 2000

# Level of correlation between covariates
#sigma <- 0 # sigma = 0, 0.4, 0.8

# Variable importance
#beta <- 0 # beta = 0, 0.25, 0.5, 0.75, 1

# Define S1 and S2
S1 <- c("W1", "W2", "W3", "W4", "W5")
S2 <- c("W2", "W3", "W4", "W5")

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n.boot <- 10000

for (n in c(120, 250, 500)){
  for (sigma in c(0, 0.4, 0.8)){
    for (beta in c(0)){
      
      # Run the test
      #res <- test_gamma_HPC(S1=S1,S2=S2,n=n,n.sims=n.sims,sim.num=sim.num,n.boot=n.boot,alpha=alpha)
      res <- test_gamma_HPC_crossfit_pm(S1=S1,S2=S2,n=n,n.sims=n.sims,n.boot=n.boot,alpha=alpha,W.dim=W.dim,sigma=sigma,beta=beta,alternative.type=alternative.type)
      
      # Save the out file for the simulation run
      saveRDS(res, paste0("results/VIM_sim_output_n", n, "_sigma", sigma, "_beta", beta, "_", alternative.type, "_nsims", n.sims, "_nboot", n.boot,"_HALranger",this_time,".rds"))
      
    }
  }
}


end_time <- Sys.time()
print(end_time - start_time)


