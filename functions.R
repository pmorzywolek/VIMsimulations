
library(KRLS)
library(KRLS2)
library(rlearner)
library(SuperLearner)
library(ranger)
library(foreach)
library(doParallel)


### Function to compute nuisance parameters using ranger
comp_nuisance_params_ranger = function(Y,A,W,newW,S1,S2){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n=length(A)
  
  # Estimate the propensity score
  gn_val = predict(ranger(y=A,x=W), newW)$predict
  
  # Estimate outcome regressions
  Qn_train = predict(ranger(y=Y,x=data.frame(W=W,A=A)), data.frame(W=rbind(W,W),A=rep(c(0,1),each=n)))$predict
  Q0n_train = Qn_train[1:n]
  Q1n_train = Qn_train[(n+1):(2*n)]
  
  Qn_val = predict(ranger(y=Y,x=data.frame(W=W,A=A)), data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n)))$predict
  Q0n_val = Qn_val[1:n]
  Q1n_val = Qn_val[(n+1):(2*n)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_train <- Q1n_train - Q0n_train
  
  nuS1_val = predict(ranger(y=Tn_train,x=S1_train), S1_val)$predict
  nuS2_val = predict(ranger(y=Tn_train,x=S2_train), S2_val)$predict
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

### Function to compute nuisance parameters using SuperLearner
comp_nuisance_params_SL = function(Y,A,W,newW,S1,S2,SL.library=c('SL.glm', 'SL.ranger')){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n=length(A)
  
  # Estimate the propensity score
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
  
  nuS1_val = SuperLearner(Y=Tn_train,X=S1_train,newX=S1_val,SL.library=SL.library)$SL.predict[,1]
  nuS2_val = SuperLearner(Y=Tn_train,X=S2_train,newX=S2_val,SL.library=SL.library)$SL.predict[,1]
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

# Function to compute KRR (Kernel Ridge Regression) matrix
comp_KRR_matrix = function(W, S, kernelMatrix.S, bandwidth.S, betaS){
  
  X_S <- W[names(W) %in% S]
  Y_S <- kernelMatrix.S %*% betaS
  
  # Parameter b is the bandwidth sigma^2 of the Gaussian kernel exp(-(x-y)^2 / sigma^2)
  #betaS_W_S <- KRLS2::krls(X = X_S, y = Y_S, b = bandwidth.S, whichkernel = "gaussian", truncate = TRUE)$coeffs
  betaS_W_S <- cv_klrs(x = X_S, y = Y_S, k_folds = 5, b=bandwidth.S)$model$coeffs

  return(betaS_W_S)
}

# Function to compute intermediate steps (matrix formula) for the computation of squared RKHS norm of the one-step estimator of gamma and bootstrap threshold zeta_hat
comp_matrix_formula = function(alphaS1,alphaS2,betaS1_W_S1,betaS2_W_S2,kernelMatrix){
  
  term_alphaS1_alphaS1 <-  t(alphaS1) %*% kernelMatrix %*% alphaS1
  term_betaS1_betaS1 <- t(betaS1_W_S1) %*% kernelMatrix %*% betaS1_W_S1 
  term_betaS1_alphaS1 <- t(betaS1_W_S1) %*% kernelMatrix %*% alphaS1
  term_S1_S1 <- term_alphaS1_alphaS1 + term_betaS1_betaS1 + 2 * term_betaS1_alphaS1
  
  term_alphaS2_alphaS2 <-  t(alphaS2) %*% kernelMatrix %*% alphaS2
  term_betaS2_betaS2 <- t(betaS2_W_S2) %*% kernelMatrix %*% betaS2_W_S2 
  term_betaS2_alphaS2 <- t(betaS2_W_S2) %*% kernelMatrix %*% alphaS2
  term_S2_S2 <- term_alphaS2_alphaS2 + term_betaS2_betaS2 + 2 * term_betaS2_alphaS2
  
  term_alphaS1_alphaS2 <-  t(alphaS1) %*% kernelMatrix %*% alphaS2
  term_betaS1_betaS2 <- t(betaS1_W_S1) %*% kernelMatrix %*% betaS2_W_S2 
  term_betaS2_alphaS1 <- t(betaS2_W_S2) %*% kernelMatrix %*% alphaS1
  term_betaS1_alphaS2 <- t(betaS1_W_S1) %*% kernelMatrix %*% alphaS2
  term_S1_S2 <- term_alphaS1_alphaS2 + term_betaS1_betaS2 + term_betaS2_alphaS1 + term_betaS1_alphaS2
  
  matrix_formula <- term_S1_S1 + term_S2_S2 - 2 * term_S1_S2
  return(matrix_formula)
}

# Function to compute squared RKHS norm of the one-step estimator of gamma
comp_one_step_RKHSnorm_squared = function(alphaS1,alphaS2,betaS1_W_S1,betaS2_W_S2,kernelMatrix){
  
  n <- length(alphaS1)
  
  matrix_formula <- as.numeric(comp_matrix_formula(alphaS1=alphaS1,alphaS2=alphaS2,betaS1_W_S1=betaS1_W_S1,betaS2_W_S2=betaS2_W_S2,kernelMatrix=kernelMatrix))
  
  one_step_RKHSnorm_squared <- matrix_formula / n^2
  return(one_step_RKHSnorm_squared)
}

# Function to compute zeta_hat via bootstrap
comp_zeta_hat = function(alphaS1,alphaS2,betaS1_W_S1,betaS2_W_S2,kernelMatrix,n_boot,alpha){
  
  n <- length(alphaS1)
    
  # Compute the bootstrap
  boot <- c()
  for (i in 1:n_boot){
    
    # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
    wgt = c(rmultinom(1,n,rep(1/n,n))-1) / n
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    ### Compute betas W_S tilde
    betaS1_W_S1_tilde <- wgt * betaS1_W_S1
    betaS2_W_S2_tilde <- wgt * betaS2_W_S2
    
    ### Compute alphas tilde
    alphaS1tilde <- wgt * alphaS1
    alphaS2tilde <- wgt * alphaS2
    
    matrix_formula_boot <- as.numeric(comp_matrix_formula(alphaS1 = alphaS1tilde, alphaS2 = alphaS2tilde, betaS1_W_S1 = betaS1_W_S1_tilde, betaS2_W_S2 = betaS2_W_S2_tilde, kernelMatrix = kernelMatrix))
    
    boot <- c(boot, matrix_formula_boot * n)
  }
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  print(summary(boot))
  hist(boot)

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
                  .packages=c("SuperLearner","ranger","KRLS","KRLS2","rlearner")) %dopar% {
    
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
    
    # W_train[,1] <- W_train[,1] - mean(W_train[,1])
    # W_train[,2] <- W_train[,2] - mean(W_train[,2])
    # W_train[,3] <- W_train[,3] - mean(W_train[,3])
    # W_train[,4] <- W_train[,4] - mean(W_train[,4])
    # W_train[,5] <- W_train[,5] - mean(W_train[,5])
    # 
    # W_train[,1] <- W_train[,1]/sd(W_train[,1])
    # W_train[,2] <- W_train[,2]/sd(W_train[,2])
    # W_train[,3] <- W_train[,3]/sd(W_train[,3])
    # W_train[,4] <- W_train[,4]/sd(W_train[,4])
    # W_train[,5] <- W_train[,5]/sd(W_train[,5])
    # 
    # Y_train <- Y_train - mean(Y_train)
    # Y_train <- Y_train/sd(Y_train)

    # Simulate test dataset
    dt_val <- sim.data(n)
    W_val <- dt_val$W
    A_val <- dt_val$A
    Y_val <- dt_val$Y
    
    # W_val[,1] <- W_val[,1] - mean(W_val[,1])
    # W_val[,2] <- W_val[,2] - mean(W_val[,2])
    # W_val[,3] <- W_val[,3] - mean(W_val[,3])
    # W_val[,4] <- W_val[,4] - mean(W_val[,4])
    # W_val[,5] <- W_val[,5] - mean(W_val[,5])
    # 
    # W_val[,1] <- W_val[,1]/sd(W_val[,1])
    # W_val[,2] <- W_val[,2]/sd(W_val[,2])
    # W_val[,3] <- W_val[,3]/sd(W_val[,3])
    # W_val[,4] <- W_val[,4]/sd(W_val[,4])
    # W_val[,5] <- W_val[,5]/sd(W_val[,5])
    # 
    # Y_val <- Y_val - mean(Y_val)
    # Y_val <- Y_val/sd(Y_val)

    S1_train <- W_train[names(W_train) %in% S1]
    S2_train <- W_train[names(W_train) %in% S2]
    S1_val <- W_val[names(W_val) %in% S1]
    S2_val <- W_val[names(W_val) %in% S2]
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth_S1 <- median(as.matrix(dist(S1_train)^2))/2
    bandwidth_S2 <- median(as.matrix(dist(S2_train)^2))/2
    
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

    ################################################################################
    ##### Compute the squared RKHS norm of the one-step estimator
    ################################################################################

    # Compute the Gram matrix for K_S1, K_S2 and K
    kernelMatrixS1_val <- KRLS::gausskernel(S1_val,sigma=bandwidth_S1)
    kernelMatrixS2_val <- KRLS::gausskernel(S2_val,sigma=bandwidth_S2)
    kernelMatrix_val <- kernelMatrixS1_val 
    
    
    Y_S1 <- kernelMatrixS1_val %*% betaS1_val
    Y_S2 <- kernelMatrixS2_val %*% betaS2_val

    lambda_S1 <- cv_klrs(x = S1_val, y = Y_S1, k_folds = 5, b=bandwidth_S1)$lambda
    lambda_S2 <- cv_klrs(x = S2_val, y = Y_S2, k_folds = 5, b=bandwidth_S2)$lambda

    W_S1_val <- chol2inv(chol((kernelMatrixS1_val + lambda_S1 * diag(rep(1,n)))))
    W_S2_val <- chol2inv(chol((kernelMatrixS2_val + lambda_S2 * diag(rep(1,n)))))

    betaS1_W_S1_val <- W_S1_val %*% kernelMatrixS1_val %*% betaS1_val
    betaS2_W_S2_val <- W_S2_val %*% kernelMatrixS2_val %*% betaS2_val
    
    ### Compute kernel conditional mean embedding using kernel ridge regression
    #betaS1_W_S1_val <- comp_KRR_matrix(W = W_val, S = S1, kernelMatrix.S = kernelMatrixS1_val, bandwidth.S = bandwidth_S1, betaS = betaS1_val)
    #betaS2_W_S2_val <- comp_KRR_matrix(W = W_val, S = S2, kernelMatrix.S = kernelMatrixS2_val, bandwidth.S = bandwidth_S2, betaS = betaS2_val)
    
    # Compute the EIC
    #EIC <- betaS1_W_S1_val + kernelMatrixS1_val %*% alphaS1_val - mean(kernelMatrixS1_val %*% alphaS1_val)
    #print(EIC)
    
    # Compute the RKHS norm of the one-step estimator
    res$one_step_RKHSnorm_squared <-  as.numeric(comp_one_step_RKHSnorm_squared(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val))
    
    res$n_times_one_step_RKHSnorm_squared <- n * res$one_step_RKHSnorm_squared
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    res$zeta_hat <- as.numeric(comp_zeta_hat(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val,n_boot = n_boot, alpha = alpha))
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
    res
    
  }

}

