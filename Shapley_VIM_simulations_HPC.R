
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
source('./functions_test2.R')

################################################################################
##### Inputs
################################################################################

start_time <- Sys.time()

touse <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
this_time = touse 

# Set number of cores
registerDoParallel(1)

# Number of simulations to compute the probability of rejection
n.sims.single.job <- 10
n.jobs <- 20
n.sims_list <- rep(n.sims.single.job,n.jobs)

n.sims <- n.sims_list[this_time]

alternative.type = "smooth" # "smooth" or "rough" alternative

# Sample size
#n <- 120 # n = 120, 250, 500, 1000, 2000

# Level of correlation between covariates
#sigma <- 0 # sigma = 0, 0.4, 0.8

# Variable importance
#beta <- 0 # beta = 0, 1, 5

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

for (n in c(120)){
  for (sigma in c(0)){
    for (beta in c(5)){
      
      # Run the test
      res <- test_Shapley_HPC_crossfit_pm(S=S,var.index=var.index,W.dim=W.dim,n=n,n.sims=n.sims,n.boot=n.boot,alpha=alpha,N.MC=N.MC,sigma=sigma,beta=beta,alternative.type=alternative.type)
      
      # Save the out file for the simulation run
      saveRDS(res, paste0("results/Shapley_VIM_sim_output_n", n, "_sigma", sigma, "_beta", beta, "_", alternative.type, "_nsims", n.sims, "_nboot", n.boot,"_ranger",this_time,".rds"))

    }
  }
}

end_time <- Sys.time()
print(end_time - start_time)

