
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
source('./functions.R')

################################################################################
##### Inputs
################################################################################

# Sample size
#n <- 120 # n = 120, 250, 500, 1000, 2000

# Level of correlation between covariates
#sigma <- 0 # sigma = 0, 0.4, 0.8

# Variable importance
#beta <- 0 # beta = 0, 1, 5

start_time <- Sys.time()

touse <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
this_time = touse 

# Set number of cores
registerDoParallel(1)

# Number of simulations to compute the probability of rejection
n_sims_single_job <- 25
n_jobs <- 25
n_sims_list <- rep(n_sims_single_job,n_jobs)

n_sims <- n_sims_list[this_time]

# Type of the local alternative ("smooth" or "rough")
alternative_type = "smooth" 

# Variable importance measure ("LOCO" or "Shapley")
VIM_method = "Shapley" 

# Learner for nuisance parameter estimation ("HAL" or "SL" or "ranger")
nuisance_learner = "ranger" 

# Simulation scenario ("regular" or "reduced")
sim_scenario = "reduced"

# Define set of variables S
if (sim_scenario == "reduced"){
  W_dim <- 3
  } else {
    W_dim <- 5
    }

# Choose a variable (for which Shapley value will be computed)
test_variable <- "W1"

# Set the number of Monte Carlo simulations to approximate the Shapley value
n_MC <- factorial(W_dim)

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 5000

#S_list <- list(c("W1"),c("W1","W2"),c("W1","W2","W3"),c("W1","W2","W3","W4"),c("W1","W2","W3","W4","W5"))
S_list <- list(c("W1","W2","W3"))

for (i in 1:length(S_list)){
  for (n in c(250, 500, 1000, 2000)){
    for (sigma in c(0, 0.4, 0.8)){
      for (beta in c(0, 1, 5)){
        
        # Run the test
        res <- importance_test_new(S=S_list[[i]], test_variable=test_variable,
                                   W_dim=W_dim, n=n, n_sims=n_sims, n_boot=n_boot,
                                   alpha=alpha, n_MC=n_MC, sigma=sigma, beta=beta,
                                   alternative_type=alternative_type,
                                   VIM_method=VIM_method,
                                   nuisance_learner=nuisance_learner,
                                   sim_scenario=sim_scenario)

        # Save the out file for the simulation run
        saveRDS(res, paste0("results/Shapley_VIM_sim_output_n", n, "_sigma", sigma, "_beta", beta, "_", alternative_type, "_nsims", n_sims, "_nboot", n_boot,"_ranger_",length(S_list[[i]]),"_", sim_scenario,"_0",this_time,".rds"))
        
      }
    }
  }
}

end_time <- Sys.time()
print(end_time - start_time)

