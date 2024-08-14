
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

# Set number of cores
registerDoParallel(1)

# Choose the simulation scenarios (Number from 1 to 8)
sim.num <- 4

# Number of simulations to compute the probability of rejection
n.sims <- 10

# Sample size
n <- 125

# Define set of variables S
S <- c("W1", "W2", "W3", "W4", "W5")

# Set the number of Monte Carlo simulations to approximate the Shapley value
N.MC <- 20

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 1000

# Data frame for the output
res <- data.frame(matrix(nrow=1,ncol=3))
colnames(res) <- c("Shapley_one_step_RKHSnorm_squared", "Shapley_zeta_hat", "n_times_Shapley_one_step_RKHSnorm_squared")

res <- foreach (i=1:n.sims,
                 .combine=rbind,
                 .packages=c("ranger","SuperLearner","KRLS","KRLS2","rlearner")) %dopar% {
                  
                start_time <- Sys.time()
                  
                ################################################################################
                ##### Simulate the data
                ################################################################################

                  # Simulate the data from the chosen simulation scenario
                  Qbar = sim.funs[[sim.num]][[1]]
                  sim.data = sim.funs[[sim.num]][[2]]

                  # Simulate train dataset
                  dt_train <- sim.data(n)
                  W_train <- dt_train$W
                  A_train <- dt_train$A
                  Y_train <- dt_train$Y

                  # Simulate test dataset
                  dt_val <- sim.data(n)
                  W_val <- dt_val$W
                  A_val <- dt_val$A
                  Y_val <- dt_val$Y
                  
                  # Simulate the permutations
                  my_list <- sample_permutations(S,N.MC)
                  S1_list <- my_list$S1_list
                  S2_list <- my_list$S2_list
                  
                  alphaS1_matrix <- c()
                  alphaS2_matrix <- c()
                  
                  betaS1_W_S1_matrix <- c()
                  betaS2_W_S2_matrix <- c()
                  
                  ################################################################################
                  ##### Compute nuisance parameters and kernel Gramm matrices for a list of subsets S1=Su{i} and S2=S 
                  ##### sampled from the set of permutations and used for the Monte Carlo approximation of the Shapley value.
                  ################################################################################
                  
                  for (j in 1:N.MC){
                    
                    S1 <- S1_list[[j]]
                    S2 <- S2_list[[j]]
  
                    S1_train <- W_train[names(W_train) %in% S1]
                    S2_train <- W_train[names(W_train) %in% S2]
                    S1_val <- W_val[names(W_val) %in% S1]
                    S2_val <- W_val[names(W_val) %in% S2]
                    
                    
                    
                    # Choose the sigma for the kernel based on the "median heuristic"
                    bandwidth_S1 <- median(as.matrix(dist(S1_train)^2))/2
                    if(!identical(S2,"empty")){
                      bandwidth_S2 <- median(as.matrix(dist(S2_train)^2))/2
                    } else {
                      bandwidth_S2 <- 0
                      }
                    
                    # Compute the Gram matrix for K_S1, K_S2 and K
                    kernelMatrixS1_val <- KRLS::gausskernel(S1_val,sigma=bandwidth_S1)
                    if(!identical(S2,"empty")){
                      kernelMatrixS2_val <- KRLS::gausskernel(S2_val,sigma=bandwidth_S2)
                    } else {
                      kernelMatrixS2_val <- matrix(0,dim(kernelMatrixS1_val)[1],dim(kernelMatrixS1_val)[2])
                      }
                    
                    ################################################################################
                    ##### Compute nuisance parameters and pseudooutcome
                    ################################################################################
                    
                    nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2)
                    gn_val <- nuisance_parameters$gn
                    Q1n_val <- nuisance_parameters$Q1n
                    Q0n_val <- nuisance_parameters$Q0n
                    nuS1_val <- nuisance_parameters$nuS1
                    nuS2_val <- nuisance_parameters$nuS2
                    
                    ### CATE pseudooutcome
                    psi_val <- A_val/gn_val * (Y_val - Q1n_val) - (1-A_val)/(1-gn_val) * (Y_val - Q0n_val) + Q1n_val - Q0n_val
                    
                    ### Compute betas
                    betaS1_val <- psi_val - nuS1_val
                    if(!identical(S2,"empty")){
                      betaS2_val <- psi_val - nuS2_val
                      } else {
                        betaS2_val <- rep(0,length(betaS1_val))
                        }
                    
                    ### Compute alphas
                    alphaS1_val <- nuS1_val
                    if(!identical(S2,"empty")){
                      alphaS2_val <- nuS2_val
                    } else {
                      alphaS2_val <- psi_val
                      }
                    
                    # Compute conditional mean embedding (using kernel ridge regression)
                    Y_S1 <- kernelMatrixS1_val %*% betaS1_val
                    Y_S2 <- kernelMatrixS2_val %*% betaS2_val
                    
                    klrs_S1 <- cv_klrs(x = S1_val, y = Y_S1, k_folds = 5, b=bandwidth_S1)
                    if(!identical(S2,"empty")){
                      klrs_S2 <- cv_klrs(x = S2_val, y = Y_S2, k_folds = 5, b=bandwidth_S2)
                    } else {
                      klrs_S2 <- NULL 
                      }
                    
                    betaS1_W_S1_val <- klrs_S1$model$coeffs
                    if(!identical(S2,"empty")){
                      betaS2_W_S2_val <- klrs_S2$model$coeffs
                    } else {
                      betaS2_W_S2_val <- rep(0,n)
                    }
                    
                    alphaS1_matrix <- cbind(alphaS1_matrix, alphaS1_val)
                    alphaS2_matrix <- cbind(alphaS2_matrix, alphaS2_val)
                    
                    betaS1_W_S1_matrix <- cbind(betaS1_W_S1_matrix, betaS1_W_S1_val)
                    betaS2_W_S2_matrix <- cbind(betaS2_W_S2_matrix, betaS2_W_S2_val)
                    
                  }

                  bandwidth_K <- median(as.matrix(dist(W_train)^2))/2
                  kernelMatrix_val <- KRLS::gausskernel(W_val,sigma=bandwidth_K)
                  
                  ################################################################################
                  ##### Compute the squared RKHS norm of the one-step estimator
                  ################################################################################
                  
                  # Vector of ones to facilitate summation below. 
                  ones <- rep(1,N.MC)
                  
                  # Compute the "matrix formula" for the squared norm of the Shapley value
                  term_alphaS1_alphaS1 <- t(ones) %*% t(alphaS1_matrix) %*% kernelMatrix_val %*% alphaS1_matrix %*% ones
                  term_betaS1_betaS1 <- t(ones) %*% t(betaS1_W_S1_matrix) %*% kernelMatrix_val %*% betaS1_W_S1_matrix %*% ones
                  term_betaS1_alphaS1 <- t(ones) %*% t(betaS1_W_S1_matrix) %*% kernelMatrix_val %*% alphaS1_matrix %*% ones
                      
                  term_alphaS2_alphaS2 <- t(ones) %*% t(alphaS2_matrix) %*% kernelMatrix_val %*% alphaS2_matrix %*% ones
                  term_betaS2_betaS2 <- t(ones) %*% t(betaS2_W_S2_matrix) %*% kernelMatrix_val %*% betaS2_W_S2_matrix %*% ones
                  term_betaS2_alphaS2 <- t(ones) %*% t(betaS2_W_S2_matrix) %*% kernelMatrix_val %*% alphaS2_matrix %*% ones
                      
                  term_alphaS1_alphaS2 <-  t(ones) %*% t(alphaS1_matrix) %*% kernelMatrix_val %*% alphaS2_matrix %*% ones
                  term_betaS1_betaS2 <- t(ones) %*% t(betaS1_W_S1_matrix) %*% kernelMatrix_val %*% betaS2_W_S2_matrix %*% ones
                  term_betaS2_alphaS1 <- t(ones) %*% t(betaS2_W_S2_matrix) %*% kernelMatrix_val %*% alphaS1_matrix %*% ones
                  term_betaS1_alphaS2 <- t(ones) %*% t(betaS1_W_S1_matrix) %*% kernelMatrix_val %*% alphaS2_matrix %*% ones
                      
                  term_S1_S1 <- term_alphaS1_alphaS1 + term_betaS1_betaS1 + 2 * term_betaS1_alphaS1
                  term_S2_S2 <- term_alphaS2_alphaS2 + term_betaS2_betaS2 + 2 * term_betaS2_alphaS2
                  term_S1_S2 <- term_alphaS1_alphaS2 + term_betaS1_betaS2 + term_betaS2_alphaS1 + term_betaS1_alphaS2
                  
                  Shapley_one_step_RKHSnorm_squared <- (term_S1_S1 + term_S2_S2 - 2 * term_S1_S2) / n^2
                  
                  ################################################################################
                  ##### Compute the threshold using bootstrap
                  ################################################################################
                  
                  # Compute the bootstrap
                  boot <- c()
                  for (k in 1:n_boot){
                    
                    # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
                    wgt = c(rmultinom(1,n,rep(1/n,n))-1) / n
  
                    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
                    
                    ### Compute betas tilde
                    betaS1_W_S1_tilde_matrix <- wgt * betaS1_W_S1_matrix
                    betaS2_W_S2_tilde_matrix <- wgt * betaS2_W_S2_matrix
                    
                    ### Compute alphas tilde
                    alphaS1tilde_matrix <- wgt * alphaS1_matrix
                    alphaS2tilde_matrix <- wgt * alphaS2_matrix
                    
                    # Compute the "matrix formula" for the bootstrap threshold for the Shapley value
                    term_alphaS1tilde_alphaS1tilde <- t(ones) %*% t(alphaS1tilde_matrix) %*% kernelMatrix_val %*% alphaS1tilde_matrix %*% ones
                    term_betaS1tilde_betaS1tilde <- t(ones) %*% t(betaS1_W_S1_tilde_matrix) %*% kernelMatrix_val %*% betaS1_W_S1_tilde_matrix %*% ones
                    term_betaS1tilde_alphaS1tilde <- t(ones) %*% t(betaS1_W_S1_tilde_matrix) %*% kernelMatrix_val %*% alphaS1tilde_matrix %*% ones
                        
                    term_alphaS2tilde_alphaS2tilde <- t(ones) %*% t(alphaS2tilde_matrix) %*% kernelMatrix_val %*% alphaS2tilde_matrix %*% ones
                    term_betaS2tilde_betaS2tilde <- t(ones) %*% t(betaS2_W_S2_tilde_matrix) %*% kernelMatrix_val %*% betaS2_W_S2_tilde_matrix %*% ones
                    term_betaS2tilde_alphaS2tilde <- t(ones) %*% t(betaS2_W_S2_tilde_matrix) %*% kernelMatrix_val %*% alphaS2tilde_matrix %*% ones
                        
                    term_alphaS1tilde_alphaS2tilde <-  t(ones) %*% t(alphaS1tilde_matrix) %*% kernelMatrix_val %*% alphaS2tilde_matrix %*% ones
                    term_betaS1tilde_betaS2tilde <- t(ones) %*% t(betaS1_W_S1_tilde_matrix) %*% kernelMatrix_val %*% betaS2_W_S2_tilde_matrix %*% ones
                    term_betaS2tilde_alphaS1tilde <- t(ones) %*% t(betaS2_W_S2_tilde_matrix) %*% kernelMatrix_val %*% alphaS1tilde_matrix %*% ones
                    term_betaS1tilde_alphaS2tilde <- t(ones) %*% t(betaS1_W_S1_tilde_matrix) %*% kernelMatrix_val %*% alphaS2tilde_matrix %*% ones

                    
                    term_S1tilde_S1tilde <- term_alphaS1tilde_alphaS1tilde + term_betaS1tilde_betaS1tilde + 2 * term_betaS1tilde_alphaS1tilde
                    term_S2tilde_S2tilde <- term_alphaS2tilde_alphaS2tilde + term_betaS2tilde_betaS2tilde + 2 * term_betaS2tilde_alphaS2tilde
                    term_S1tilde_S2tilde <- term_alphaS1tilde_alphaS2tilde + term_betaS1tilde_betaS2tilde + term_betaS2tilde_alphaS1tilde + term_betaS1tilde_alphaS2tilde
                    
                    boot <- c( boot, (term_S1tilde_S1tilde + term_S2tilde_S2tilde - 2 * term_S1tilde_S2tilde) * n )
                    
                    }

                    # Compute the threshold estimate
                    zeta_hat <- quantile(boot, 1-alpha)
                    
                    # Compute the RKHS norm of the one-step estimator
                    res$Shapley_one_step_RKHSnorm_squared <- Shapley_one_step_RKHSnorm_squared
                    res$n_times_Shapley_one_step_RKHSnorm_squared <- n * res$Shapley_one_step_RKHSnorm_squared
                    
                    # Compute the threshold estimate using bootstrap
                    res$Shapley_zeta_hat <- zeta_hat
                    
                    end_time <- Sys.time()
                    
                    cat(end_time - start_time, n, i, "\n")
                    
                    res
                    }

test.outcome <- as.numeric(res$Shapley_one_step_RKHSnorm_squared > res$Shapley_zeta_hat/n)

prob_reject <- sum(test.outcome)/n.sims

# Save the out file for the simulation run
#saveRDS(res, paste0("results/Shapley_VIM_sim_output", "_sim", sim.num,  "_n", n, "_nsims", n.sims,"_test",this_time,".rds"))