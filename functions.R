
library(kernlab)
library(KRLS2)
library(SuperLearner)
library(ranger)
library(foreach)
library(doParallel)

# Functions for computing the test

comp_nuisance_params_ranger = function(Y,A,W,newW,S1,S2){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n_A=length(A)
  
  # Estimate the propensity score
  gn_val = predict(ranger(y=A,x=W), newW)$predict
  #gn_val = SuperLearner(Y=A,X=W,newX=newW,SL.library=SL.library,family='binomial')$SL.predict[,1]
  
  # Estimate outcome regressions
  Qn_train = predict(ranger(y=Y,x=data.frame(W=W,A=A)), data.frame(W=rbind(W,W),A=rep(c(0,1),each=n_A)))$predict
  #Qn_train = tryCatch(SuperLearner(Y=Y,X=data.frame(W=W,A=A),newX=data.frame(W=rbind(W,W),A=rep(c(0,1),each=n_A)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
  Q0n_train = Qn_train[1:n]
  Q1n_train = Qn_train[(n+1):(2*n)]
  
  Qn_val = predict(ranger(y=Y,x=data.frame(W=W,A=A)), data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_A)))$predict
  #Qn_val = tryCatch(SuperLearner(Y=Y,X=data.frame(W=W,A=A),newX=data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_A)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
  Q0n_val = Qn_val[1:n]
  Q1n_val = Qn_val[(n+1):(2*n)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_train <- Q1n_train - Q0n_train
  
  nuS1_val = predict(ranger(y=Tn_train,x=S1_train), S1_val)$predict
  nuS2_val = predict(ranger(y=Tn_train,x=S2_train), S2_val)$predict
  #nuS1_val = SuperLearner(Y=Tn_train,X=S1_train,newX=S1_val,SL.library=SL.library)$SL.predict[,1]
  #nuS2_val = SuperLearner(Y=Tn_train,X=S2_train,newX=S2_val,SL.library=SL.library)$SL.predict[,1]
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

comp_nuisance_params = function(Y,A,W,newW,S1,S2,SL.library=c('SL.glm', 'SL.ranger')){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n_A=length(A)
  
  # Estimate the propensity score
  gn_val = SuperLearner(Y=A,X=W,newX=newW,SL.library=SL.library,family='binomial')$SL.predict[,1]
  
  # Estimate outcome regressions
  Qn_train = tryCatch(SuperLearner(Y=Y,X=data.frame(W=W,A=A),newX=data.frame(W=rbind(W,W),A=rep(c(0,1),each=n_A)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
  Q0n_train = Qn_train[1:n]
  Q1n_train = Qn_train[(n+1):(2*n)]
  
  Qn_val = tryCatch(SuperLearner(Y=Y,X=data.frame(W=W,A=A),newX=data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_A)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
  Q0n_val = Qn_val[1:n]
  Q1n_val = Qn_val[(n+1):(2*n)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_train <- Q1n_train - Q0n_train
  
  nuS1_val = SuperLearner(Y=Tn_train,X=S1_train,newX=S1_val,SL.library=SL.library)$SL.predict[,1]
  nuS2_val = SuperLearner(Y=Tn_train,X=S2_train,newX=S2_val,SL.library=SL.library)$SL.predict[,1]
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}



# Compute KRR (Kernel Ridge Regression) matrix
comp_KRR_matrix = function(W, S, kernelMatrix.S, sigma_kernel_S, betaS){
  
  X_S <- W[names(W) %in% S]
  Y_S <- kernelMatrix.S %*% betaS
    
  betaS_W_S <- KRLS2::krls(X_S, Y_S, sigma = sigma_kernel_S,truncate = TRUE)$coeffs

  return(betaS_W_S)
}



# Compute RKHS norm of the one-step estimator of gamma
comp_one_step_RKHSnorm = function(alphaS1,alphaS2,betaS1_W_S1,betaS2_W_S2,kernelMatrix){
  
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
  
  one_step_RKHSnorm_sq <- (term_S1_S1 + term_S2_S2 - 2 * term_S1_S2) / n^2
  one_step_RKHSnorm <-sqrt(one_step_RKHSnorm_sq)
  return(one_step_RKHSnorm)
}



# Compute zeta_hat via bootstrap
comp_zeta_hat = function(alphaS1,alphaS2,betaS1_W_S1,betaS2_W_S2,kernelMatrix,n_boot,alpha){
  
  # Compute the bootstrap
  boot <- c()
  for (i in 1:n_boot){
    
    # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
    wgt = c(rmultinom(1,n,rep(1/n,n))-1)
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    ### Compute betas W_S tilde
    betaS1_W_S1_tilde <- wgt * betaS1_W_S1
    betaS2_W_S2_tilde <- wgt * betaS2_W_S2
    
    ### Compute alphas tilde
    alphaS1tilde <- wgt * alphaS1
    alphaS2tilde <- wgt * alphaS2
    
    term_alphaS1tilde_alphaS1tilde <-  t(alphaS1tilde) %*% kernelMatrix %*% alphaS1tilde
    term_betaS1tilde_betaS1tilde <- t(betaS1_W_S1_tilde) %*% kernelMatrix %*% betaS1_W_S1_tilde
    term_betaS1tilde_alphaS1tilde <- t(betaS1_W_S1_tilde) %*% kernelMatrix %*% alphaS1tilde
    term_S1tilde_S1tilde <- term_alphaS1tilde_alphaS1tilde + term_betaS1tilde_betaS1tilde + 2 * term_betaS1tilde_alphaS1tilde
    
    term_alphaS2tilde_alphaS2tilde <-  t(alphaS2tilde) %*% kernelMatrix %*% alphaS2tilde
    term_betaS2tilde_betaS2tilde <- t(betaS2_W_S2_tilde) %*% kernelMatrix %*% betaS2_W_S2_tilde
    term_betaS2tilde_alphaS2tilde <- t(betaS2_W_S2_tilde) %*% kernelMatrix %*% alphaS2tilde
    term_S2tilde_S2tilde <- term_alphaS2tilde_alphaS2tilde + term_betaS2tilde_betaS2tilde + 2 * term_betaS2tilde_alphaS2tilde
    
    term_alphaS1tilde_alphaS2tilde <-  t(alphaS1tilde) %*% kernelMatrix %*% alphaS2tilde
    term_betaS1tilde_betaS2tilde <- t(betaS1_W_S1_tilde) %*% kernelMatrix %*% betaS2_W_S2_tilde 
    term_betaS2tilde_alphaS1tilde <- t(betaS2_W_S2_tilde) %*% kernelMatrix %*% alphaS1tilde
    term_betaS1tilde_alphaS2tilde <- t(betaS1_W_S1_tilde) %*% kernelMatrix %*% alphaS2tilde
    term_S1tilde_S2tilde <- term_alphaS1tilde_alphaS2tilde + term_betaS1tilde_betaS2tilde + term_betaS2tilde_alphaS1tilde + term_betaS1tilde_alphaS2tilde
    
    boot <- c( boot, (term_S1tilde_S1tilde + term_S2tilde_S2tilde - 2 * term_S1tilde_S2tilde) / n )
  }
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  return(zeta_hat)
}



test_gamma = function(S1,S2,sigma_kernel_S1,sigma_kernel_S2,n,n.sims,sim.num,n.boot,alpha,SL.library=c('SL.glm', 'SL.ranger')){
  
  test.outcome <- c()
  for (i in 1:n.sims){
    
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
    
    S1_train <- W_train[names(W_train) %in% S1]
    S2_train <- W_train[names(W_train) %in% S2]
    S1_val <- W_val[names(W_val) %in% S1]
    S2_val <- W_val[names(W_val) %in% S2]
    
    ################################################################################
    ##### Compute nuisance parameters and pseudooutcome
    ################################################################################
    
    nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2) 
    #nuisance_parameters <- comp_nuisance_params(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,SL.library=SL.library) 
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
    
    ### One-step estimator for kernel conditional mean embedding
    # Initiate the Gaussian kernels (for each covariate)
    rbfkernel_S1 <- rbfdot(sigma = sigma_kernel_S1)
    rbfkernel_S2 <- rbfdot(sigma = sigma_kernel_S2)
    
    # Compute the Gram matrix for K_S1, K_S2 and K
    kernelMatrixS1_val <- kernelMatrix(rbfkernel_S1, as.matrix(S1_val))
    kernelMatrixS2_val <- kernelMatrix(rbfkernel_S2, as.matrix(S2_val))
    kernelMatrix_val <- kernelMatrixS1_val * kernelMatrixS2_val
    
    ### Compute kernel conditional mean embedding using kernel ridge regression
    betaS1_W_S1_val <- comp_KRR_matrix(W = W_val, S = S1, kernelMatrix.S = kernelMatrixS1_val, sigma_kernel_S = sigma_kernel_S1, betaS = betaS1_val)
    betaS2_W_S2_val <- comp_KRR_matrix(W = W_val, S = S2, kernelMatrix.S = kernelMatrixS2_val, sigma_kernel_S = sigma_kernel_S2, betaS = betaS2_val)
    
    # Compute the RKHS norm of the one-step estimator
    one_step_RKHSnorm <-  comp_one_step_RKHSnorm(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val)
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat <- comp_zeta_hat(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val,n_boot = n_boot, alpha = alpha)
    
    # Compute the (1-alpha)-level confidence interval using the bootstrap
    CI_low <- one_step_RKHSnorm - sqrt(zeta_hat / n)
    CI_up <- one_step_RKHSnorm + sqrt(zeta_hat / n)
    
    ### Reject H0 if test statistic is larger than the threshold.
    #print(paste0("Lower limit of the condifence interval: ", round(CI_low,2)))
    #print(paste0("RKHS norm of one-step estimator: ", round(one_step_RKHSnorm,2)))
    #print(paste0("Upper limit of the condifence interval: ", round(CI_up,2)))
    #print(paste0("Reject the null hypothesis: ", (one_step_RKHSnorm > sqrt(zeta_hat / n))))
    
    test.outcome <- c(test.outcome, as.numeric(one_step_RKHSnorm > sqrt(zeta_hat / n)))
  }
  
  prob_of_rejection <- sum(test.outcome)/n.sims
  return(prob_of_rejection)
}


test_gamma_HPC = function(S1,S2,sigma_kernel_S1,sigma_kernel_S2,n,sim.num,n.boot,alpha){
  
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
    
    S1_train <- W_train[names(W_train) %in% S1]
    S2_train <- W_train[names(W_train) %in% S2]
    S1_val <- W_val[names(W_val) %in% S1]
    S2_val <- W_val[names(W_val) %in% S2]
    
    ################################################################################
    ##### Compute nuisance parameters and pseudooutcome
    ################################################################################
    
    nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2) 
    #nuisance_parameters <- comp_nuisance_params(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,SL.library=SL.library) 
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
    
    ### One-step estimator for kernel conditional mean embedding
    # Initiate the Gaussian kernels (for each covariate)
    rbfkernel_S1 <- rbfdot(sigma = sigma_kernel_S1)
    rbfkernel_S2 <- rbfdot(sigma = sigma_kernel_S2)
    
    # Compute the Gram matrix for K_S1, K_S2 and K
    kernelMatrixS1_val <- kernelMatrix(rbfkernel_S1, as.matrix(S1_val))
    kernelMatrixS2_val <- kernelMatrix(rbfkernel_S2, as.matrix(S2_val))
    kernelMatrix_val <- kernelMatrixS1_val * kernelMatrixS2_val
    
    ### Compute kernel conditional mean embedding using kernel ridge regression
    betaS1_W_S1_val <- comp_KRR_matrix(W = W_val, S = S1, kernelMatrix.S = kernelMatrixS1_val, sigma_kernel_S = sigma_kernel_S1, betaS = betaS1_val)
    betaS2_W_S2_val <- comp_KRR_matrix(W = W_val, S = S2, kernelMatrix.S = kernelMatrixS2_val, sigma_kernel_S = sigma_kernel_S2, betaS = betaS2_val)
    
    # Compute the RKHS norm of the one-step estimator
    one_step_RKHSnorm <-  comp_one_step_RKHSnorm(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val)
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat <- comp_zeta_hat(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val,n_boot = n_boot, alpha = alpha)
    
    my_list <- list(one_step_RKHSnorm = one_step_RKHSnorm,zeta_hat = zeta_hat)
    return(my_list)
}


test_gamma_HPC2 = function(S1,S2,sigma_kernel_S1,sigma_kernel_S2,n,n.sims,sim.num,n.boot,alpha){
  
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=2))
  colnames(res) <- c("one_step_RKHSnorm", "zeta_hat")
  
  res <- foreach (i=1:n.sims,
                  .combine=rbind,
                  .packages=c("ranger","kernlab","KRLS")) %dopar% {
    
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

    S1_train <- W_train[names(W_train) %in% S1]
    S2_train <- W_train[names(W_train) %in% S2]
    S1_val <- W_val[names(W_val) %in% S1]
    S2_val <- W_val[names(W_val) %in% S2]

    ################################################################################
    ##### Compute nuisance parameters and pseudooutcome
    ################################################################################

    nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2)
    #nuisance_parameters <- comp_nuisance_params(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,SL.library=SL.library)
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

    ### One-step estimator for kernel conditional mean embedding
    # Initiate the Gaussian kernels (for each covariate)
    rbfkernel_S1 <- rbfdot(sigma = sigma_kernel_S1)
    rbfkernel_S2 <- rbfdot(sigma = sigma_kernel_S2)

    # Compute the Gram matrix for K_S1, K_S2 and K
    kernelMatrixS1_val <- kernelMatrix(rbfkernel_S1, as.matrix(S1_val))
    kernelMatrixS2_val <- kernelMatrix(rbfkernel_S2, as.matrix(S2_val))
    kernelMatrix_val <- kernelMatrixS1_val * kernelMatrixS2_val

    ### Compute kernel conditional mean embedding using kernel ridge regression
    betaS1_W_S1_val <- comp_KRR_matrix(W = W_val, S = S1, kernelMatrix.S = kernelMatrixS1_val, sigma_kernel_S = sigma_kernel_S1, betaS = betaS1_val)
    betaS2_W_S2_val <- comp_KRR_matrix(W = W_val, S = S2, kernelMatrix.S = kernelMatrixS2_val, sigma_kernel_S = sigma_kernel_S2, betaS = betaS2_val)
    
    # Compute the RKHS norm of the one-step estimator
    res$one_step_RKHSnorm <-  as.numeric(comp_one_step_RKHSnorm(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val))
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    res$zeta_hat <- as.numeric(comp_zeta_hat(alphaS1 = alphaS1_val,alphaS2 = alphaS2_val,betaS1_W_S1 = betaS1_W_S1_val,betaS2_W_S2 = betaS2_W_S2_val,kernelMatrix = kernelMatrix_val,n_boot = n_boot, alpha = alpha))
    
    res
  }

}

