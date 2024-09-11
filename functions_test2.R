
library(KRLS)
library(KRLS2)
library(SuperLearner)
library(ranger)
library(foreach)
library(doParallel)


### Function to compute nuisance parameters using ranger
comp_nuisance_params_ranger = function(Y,newY,A,newA,W,newW,S1,S2){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n=length(A)
  
  # Estimate the propensity score
  gn_train = predict(ranger(y=A,x=W), W)$predict
  gn_val = predict(ranger(y=A,x=W), newW)$predict
  # Oracle propensity score
  #gn_train = rep(g0(W),n)
  #gn_val = rep(g0(newW),n)
  
  # Estimate outcome regressions
  Qn_train = predict(ranger(y=Y,x=data.frame(W=W,A=A)), data.frame(W=rbind(W,W),A=rep(c(0,1),each=n)))$predict
  Q0n_train = Qn_train[1:n]
  Q1n_train = Qn_train[(n+1):(2*n)]
  
  Qn_val = predict(ranger(y=Y,x=data.frame(W=W,A=A)), data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n)))$predict
  Q0n_val = Qn_val[1:n]
  Q1n_val = Qn_val[(n+1):(2*n)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_train <- Q1n_train - Q0n_train
  Tn_val <- Q1n_val - Q0n_val

  if(!setequal(S1,names(W))){
    nuS1_val = predict(ranger(y=Tn_train,x=S1_train), S1_val)$predict
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,"empty")){
    nuS2_val = predict(ranger(y=Tn_train,x=S2_train), S2_val)$predict
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
  }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

### Function to compute nuisance parameters using SuperLearner
comp_nuisance_params_SL = function(Y,newY,A,newA,W,newW,S1,S2,SL.library=c('SL.glm','SL.ranger','SL.xgboost')){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n=length(A)
  
  # Estimate the propensity score
  gn_train = SuperLearner(Y=A,X=W,newX=W,SL.library=SL.library,family='binomial')$SL.predict[,1]
  gn_val = SuperLearner(Y=A,X=W,newX=newW,SL.library=SL.library,family='binomial')$SL.predict[,1]
  
  # Estimate outcome regressions
  Qn_train = tryCatch(SuperLearner(Y=Y,X=data.frame(W=W,A=A),newX=data.frame(W=rbind(W,W),A=rep(c(0,1),each=n)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
  Q0n_train = Qn_train[1:n]
  Q1n_train = Qn_train[(n+1):(2*n)]
  
  Qn_val = tryCatch(SuperLearner(Y=Y,X=data.frame(W=W,A=A),newX=data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
  Q0n_val = Qn_val[1:n]
  Q1n_val = Qn_val[(n+1):(2*n)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_train <- Q1n_train - Q0n_train
  Tn_val <- Q1n_val - Q0n_val
  
  if(!setequal(S1,names(W))){
    nuS1_val = SuperLearner(Y=Tn_train,X=S1_train,newX=S1_val,SL.library=SL.library)$SL.predict[,1]
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,"empty")){
    nuS2_val = SuperLearner(Y=Tn_train,X=S2_train,newX=S2_val,SL.library=SL.library)$SL.predict[,1]
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
    }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

### Function to compute nuisance parameters using ranger
comp_nuisance_params_oracle = function(Y,A,W,newW,S1,S2,sim.num){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n=length(A)
  
  # Estimate the propensity score
  gn_val = rep(g0(newW),n)
  
  # Estimate outcome regressions
  Qn_train = c(sim.funs[[sim.num]][[1]](0*A,W),sim.funs[[sim.num]][[1]](0*A+1,W))
  Q0n_train = Qn_train[1:n]
  Q1n_train = Qn_train[(n+1):(2*n)]
  
  Qn_val = c(sim.funs[[sim.num]][[1]](0*A,newW),sim.funs[[sim.num]][[1]](0*A+1,newW))
  Q0n_val = Qn_val[1:n]
  Q1n_val = Qn_val[(n+1):(2*n)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_train <- Q1n_train - Q0n_train
  Tn_val <- Q1n_val - Q0n_val
  
  if(!setequal(S1,names(W))){
    nuS1_val = predict(ranger(y=Tn_train,x=S1_train), S1_val)$predict
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,"empty")){
    nuS2_val = predict(ranger(y=Tn_train,x=S2_train), S2_val)$predict
  } else {
    nuS2_val = mean(Tn_train)
  }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

# Function to compute KRR (Kernel Ridge Regression) matrix
comp_KRR_matrix = function(W, S, kernelMatrix.S, bandwidth.S, betaS){
  
  X_S <- W[names(W) %in% S]
  Y_S <- kernelMatrix.S %*% betaS
    
  betaS_W_S <- KRLS2::krls(X_S, Y_S, b = bandwidth.S,truncate = TRUE)$coeffs

  return(betaS_W_S)
}

# Function to compute squared RKHS norm of the one-step estimator of gamma
comp_one_step_RKHSnorm_squared = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix){
  
  n <- length(alphaS1)
    
  term_alphaS1_alphaS1 <-  t(alphaS1) %*% kernelMatrix %*% alphaS1
  term_betaS1_betaS1 <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S1 %*% K_S1 %*% betaS1
  term_betaS1_alphaS1 <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS1
  term_S1_S1 <- term_alphaS1_alphaS1 + term_betaS1_betaS1 + 2 * term_betaS1_alphaS1
  
  term_alphaS2_alphaS2 <-  t(alphaS2) %*% kernelMatrix %*% alphaS2
  term_betaS2_betaS2 <- t(betaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% W_S2 %*% K_S2 %*% betaS2
  term_betaS2_alphaS2 <- t(betaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS2
  term_S2_S2 <- term_alphaS2_alphaS2 + term_betaS2_betaS2 + 2 * term_betaS2_alphaS2
  
  term_alphaS1_alphaS2 <-  t(alphaS1) %*% kernelMatrix %*% alphaS2
  term_betaS1_betaS2 <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S2 %*% K_S2 %*% betaS2 
  term_betaS2_alphaS1 <- t(betaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS1
  term_betaS1_alphaS2 <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS2
  term_S1_S2 <- term_alphaS1_alphaS2 + term_betaS1_betaS2 + term_betaS2_alphaS1 + term_betaS1_alphaS2
  
  one_step_RKHSnorm_squared <- (term_S1_S1 + term_S2_S2 - 2 * term_S1_S2) / n^2 # PM: Fix scaling!
  return(one_step_RKHSnorm_squared)
}

# Function to compute zeta_hat via bootstrap
comp_zeta_hat = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,n_boot,alpha){
  
  n <- length(alphaS1)
    
  # Compute the bootstrap
  boot <- c()
  for (i in 1:n_boot){
    
    # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
    wgt = c(rmultinom(1,n,rep(1/n,n))-1) / n
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    ### Compute betas W_S tilde
    betaS1tilde <- wgt * betaS1
    betaS2tilde <- wgt * betaS2
    
    ### Compute alphas tilde
    alphaS1tilde <- wgt * alphaS1
    alphaS2tilde <- wgt * alphaS2
    
    term_alphaS1tilde_alphaS1tilde <-  t(alphaS1tilde) %*% kernelMatrix %*% alphaS1tilde
    term_betaS1tilde_betaS1tilde <- t(betaS1tilde) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S1 %*% K_S1 %*% betaS1tilde
    term_betaS1tilde_alphaS1tilde <- t(betaS1tilde) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS1tilde
    term_S1tilde_S1tilde <- term_alphaS1tilde_alphaS1tilde + term_betaS1tilde_betaS1tilde + 2 * term_betaS1tilde_alphaS1tilde
    
    term_alphaS2tilde_alphaS2tilde <-  t(alphaS2tilde) %*% kernelMatrix %*% alphaS2tilde
    term_betaS2tilde_betaS2tilde <- t(betaS2tilde) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% W_S2 %*% K_S2 %*% betaS2tilde
    term_betaS2tilde_alphaS2tilde <- t(betaS2tilde) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS2tilde
    term_S2tilde_S2tilde <- term_alphaS2tilde_alphaS2tilde + term_betaS2tilde_betaS2tilde + 2 * term_betaS2tilde_alphaS2tilde
    
    term_alphaS1tilde_alphaS2tilde <-  t(alphaS1tilde) %*% kernelMatrix %*% alphaS2tilde
    term_betaS1tilde_betaS2tilde <- t(betaS1tilde) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S2 %*% K_S2 %*% betaS2tilde 
    term_betaS2tilde_alphaS1tilde <- t(betaS2tilde) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS1tilde
    term_betaS1tilde_alphaS2tilde <- t(betaS1tilde) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS2tilde
    term_S1tilde_S2tilde <- term_alphaS1tilde_alphaS2tilde + term_betaS1tilde_betaS2tilde + term_betaS2tilde_alphaS1tilde + term_betaS1tilde_alphaS2tilde
    
    boot <- c( boot, (term_S1tilde_S1tilde + term_S2tilde_S2tilde - 2 * term_S1tilde_S2tilde) * n) # PM: Fix scaling!
  }
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  #print(summary(boot))

  return(zeta_hat)
}


# Function to compute the test of zero-importance on HPC
test_gamma_HPC = function(S1,S2,n,n.sims,sim.num,n.boot,alpha){
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=3))
  colnames(res) <- c("one_step_RKHSnorm_squared", "zeta_hat", "n_times_one_step_RKHSnorm_squared")
  
  res <- foreach (i=1:n.sims,
                  .combine=rbind,
                  .packages=c("ranger","SuperLearner","KRLS","KRLS2","rlearner")) %dopar% {
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
                    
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
    
    S1_train <- W_train[names(W_train) %in% S1]
    S2_train <- W_train[names(W_train) %in% S2]
    S1_val <- W_val[names(W_val) %in% S1]
    S2_val <- W_val[names(W_val) %in% S2]
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth_S1 <- sqrt(median(as.matrix(dist(S1_train)^2))/2) # It can be also without sqrt() - similar result. 
    bandwidth_S2 <- bandwidth_S1 # We're evaluating whether two elements of the same RKHS space are equal to each other, so bandwidths need to be the same.

    ################################################################################
    ##### Compute nuisance parameters and pseudooutcome
    ################################################################################

    nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,newY=Y_val,A=A_train,newA=A_val,W=W_train,newW=W_val,S1=S1,S2=S2)
    #nuisance_parameters <- comp_nuisance_params_SL(Y=Y_train,newY=Y_val,A=A_train,newA=A_val,W=W_train,newW=W_val,S1=S1,S2=S2,SL.library=c('SL.glm','SL.ranger','SL.xgboost'))
    #nuisance_parameters <- comp_nuisance_params_oracle(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,sim.num=sim.num)
    gn_val <- nuisance_parameters$gn
    Q1n_val <- nuisance_parameters$Q1n
    Q0n_val <- nuisance_parameters$Q0n
    nuS1_val <- nuisance_parameters$nuS1
    nuS2_val <- nuisance_parameters$nuS2

    ### CATE pseudooutcome
    psi_val <- A_val/gn_val * (Y_val - Q1n_val) - (1-A_val)/(1-gn_val) * (Y_val - Q0n_val) + Q1n_val - Q0n_val

    ### Compute betas
    betaS1_val <- psi_val - nuS1_val
    betaS2_val <- psi_val - nuS2_val
    
    ### Compute alphas
    alphaS1_val <- nuS1_val
    alphaS2_val <- nuS2_val

    ################################################################################
    ##### Compute the squared RKHS norm of the one-step estimator
    ################################################################################

    # Compute the Gram matrix for K_S1, K_S2 and K
    kernelMatrixS1_val <- KRLS::gausskernel(S1_val,sigma=bandwidth_S1)
    kernelMatrixS2_val <- KRLS::gausskernel(S2_val,sigma=bandwidth_S2)
    kernelMatrix_val <- kernelMatrixS1_val 

    Y_S1 <- kernelMatrixS1_val %*% betaS1_val
    Y_S2 <- kernelMatrixS2_val %*% betaS2_val
    
    klrs_S1 <- cv_klrs(x = S1_val, y = Y_S1, k_folds = 5, b=bandwidth_S1)
    klrs_S2 <- cv_klrs(x = S2_val, y = Y_S2, k_folds = 5, b=bandwidth_S2)
    
    lambda_S1 <- klrs_S1$lambda
    lambda_S2 <- klrs_S2$lambda
    
    W_S1_val <- chol2inv(chol((kernelMatrixS1_val + lambda_S1 * diag(rep(1,n)))))
    W_S2_val <- chol2inv(chol((kernelMatrixS2_val + lambda_S2 * diag(rep(1,n)))))
    
    cfS1_1 <- klrs_S1$model$coeffs
    cfS1_2 <- W_S1_val %*% Y_S1
    cfS2_1 <- klrs_S2$model$coeffs
    cfS2_2 <- W_S2_val %*% Y_S2
    print(head(cfS1_1))
    print(head(cfS1_2))
    print(head(cfS2_1))
    print(head(cfS2_2))
    
    # Compute the RKHS norm of the one-step estimator
    res$one_step_RKHSnorm_squared <-  as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val))
    
    res$n_times_one_step_RKHSnorm_squared <- n * res$one_step_RKHSnorm_squared
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    res$zeta_hat <- as.numeric(comp_zeta_hat(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val,n_boot=n_boot,alpha=alpha))
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
    res
    
  }

}

# Function to generate the permutation of the set of variables for the Monte Carlo simulation of the Shapley value
sample_permutations = function(S, N.MC){
  
  index <- 1:length(S) # vector of indices to permute
  
  permutations_sample <- Rfast::colShuffle(matrix(index, length(index), N.MC))
  S_permutations <- matrix(S[permutations_sample], length(index), N.MC)
  print(S_permutations)
  
  specified_element <- "W1"
  
  S1_list <- list()
  S2_list <- list()
  
  # Find the position of the specified element
  for (i in 1:N.MC){
    position <- match(specified_element, S_permutations[,i])
    if(position > 1){
      S2 <- S_permutations[1:(position - 1),i]
    } else {
      S2 <- c("empty")
    }
    
    S1 <- c(S2, specified_element)
    
    S1_list[[i]] <- S1
    S2_list[[i]] <- S2
  }
  my_list <- list(S1_list=S1_list, S2_list=S2_list)
  return(my_list)
}

# Function to compute the test of zero-importance on HPC
test_Shapley_HPC = function(S,var.index,n,n.sims,sim.num,n.boot,alpha,N.MC){
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=3))
  colnames(res) <- c("Shapley_one_step_RKHSnorm_squared", "Shapley_zeta_hat", "n_times_Shapley_one_step_RKHSnorm_squared")
  
  res <- foreach (i=1:n.sims,
                  .combine=rbind,
                  .packages=c("ranger","SuperLearner","KRLS","KRLS2","rlearner")) %dopar% {
                    
                    ################################################################################
                    ##### Simulate the data
                    ################################################################################
                    
                    start_time <- Sys.time()
                    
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
                    
                    for (j in 1:N.MC){
                      
                      S1 <- S1_list[j]
                      S2 <- S2_list[j] 
                      
                      S1_train <- W_train[names(W_train) %in% S1]
                      S2_train <- W_train[names(W_train) %in% S2]
                      S1_val <- W_val[names(W_val) %in% S1]
                      S2_val <- W_val[names(W_val) %in% S2]
                      
                      # Choose the sigma for the kernel based on the "median heuristic"
                      bandwidth_S1 <- median(as.matrix(dist(S1_train)^2))/2
                      bandwidth_S2 <- median(as.matrix(dist(S2_train)^2))/2
                      
                      # Compute the Gram matrix for K_S1, K_S2 and K
                      kernelMatrixS1_val <- KRLS::gausskernel(S1_val,sigma=bandwidth_S1)
                      kernelMatrixS2_val <- KRLS::gausskernel(S2_val,sigma=bandwidth_S2)
                      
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
                      betaS2_val <- psi_val - nuS2_val
                      
                      ### Compute alphas
                      alphaS1_val <- nuS1_val
                      alphaS2_val <- nuS2_val
                      
                      # Compute conditional mean embedding (using kernel ridge regression)
                      Y_S1 <- kernelMatrixS1_val %*% betaS1_val
                      Y_S2 <- kernelMatrixS2_val %*% betaS2_val
                      
                      klrs_S1 <- cv_klrs(x = S1_val, y = Y_S1, k_folds = 5, b=bandwidth_S1)
                      klrs_S2 <- cv_klrs(x = S2_val, y = Y_S2, k_folds = 5, b=bandwidth_S2)
                      
                      lambda_S1 <- klrs_S1$lambda
                      lambda_S2 <- klrs_S2$lambda
                      
                      W_S1_val <- chol2inv(chol((kernelMatrixS1_val + lambda_S1 * diag(rep(1,n)))))
                      W_S2_val <- chol2inv(chol((kernelMatrixS2_val + lambda_S2 * diag(rep(1,n)))))
                      
                      cfS1_1 <- klrs_S1$model$coeffs
                      cfS1_2 <- W_S1_val %*% Y_S1
                      cfS2_1 <- klrs_S2$model$coeffs
                      cfS2_2 <- W_S2_val %*% Y_S2
                      print(head(cfS1_1))
                      print(head(cfS1_2))
                      print(head(cfS2_1))
                      print(head(cfS2_2))
                      
                      alphaS1_list[[j]] <- alphaS1_val
                      alphaS2_list[[j]] <- alphaS2_val
                        
                      betaS1_list[[j]] <- betaS1_val
                      betaS2_list[[j]] <- betaS2_val
                        
                      K_S1_list[[j]] <- KRLS::gausskernel(S1_val,sigma=bandwidth_S1)
                      K_S2_list[[j]] <- KRLS::gausskernel(S2_val,sigma=bandwidth_S2)
                        
                      W_S1_list[[j]] <- W_S1_val
                      W_S2_list[[j]] <- W_S2_val
                      
                    }
                    
                    bandwidth_K <- median(as.matrix(dist(W_train)^2))/2
                    kernelMatrix_val <- KRLS::gausskernel(W_val,sigma=bandwidth_K)
                    
                 
                    
                    
                    
                    ################################################################################
                    ##### Compute the squared RKHS norm of the one-step estimator
                    ################################################################################
                    
                    
                    # Compute the RKHS norm of the one-step estimator
                    res$one_step_RKHSnorm_squared <-  as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val))
                    
                    res$n_times_one_step_RKHSnorm_squared <- n * res$one_step_RKHSnorm_squared
                    
                    ################################################################################
                    ##### Compute the threshold using bootstrap
                    ################################################################################
                    
                    # Compute the threshold estimate using bootstrap
                    res$zeta_hat <- as.numeric(comp_zeta_hat(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val,n_boot=n_boot,alpha=alpha))
                    
                    end_time <- Sys.time()
                    cat(end_time - start_time, n,i,"\n")
                    
                    res
                    
                  }
  
}
