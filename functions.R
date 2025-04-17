
# load the packages
library(hal9001)
library(KRLS)
library(KRLS2)
library(ranger)
library(doParallel)

### Function to compute nuisance parameters using HAL
comp_nuisance_params = function(Y,A,W,newW,S1,S2,method){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  # Sample splitting for nuisance parameter estimation
  split <- floor((nrow(W)/2))                         # define % of training A and training B set
  v <- as.vector(c(rep(TRUE,split),rep(FALSE,split))) # create 50% TRUE, 50% FALSE
  ind <- sample(v)                                    # Sample them randomly. 
  
  W_trainA <- W[ind,] 
  W_trainB <- W[!ind,]
  
  A_trainA <- A[ind] 
  A_trainB <- A[!ind]
  
  Y_trainA <- Y[ind] 
  Y_trainB <- Y[!ind]
  
  S1_trainA <- S1_train[ind, ,drop=FALSE]
  S1_trainB <- S1_train[!ind, ,drop=FALSE]
  
  S2_trainA <- S2_train[ind, ,drop=FALSE] 
  S2_trainB <- S2_train[!ind, ,drop=FALSE]
  
  n_train=nrow(W)
  n_trainA=nrow(W_trainA)
  n_trainB=nrow(W_trainB)
  n_val=nrow(newW)
  
  # Estimate the propensity score
  if(method=="HAL"){
    # Set the max_degree k for HAL
    k <- 2
    gn_model <- fit_hal(Y=A,X=W, family = "binomial", max_degree = k, fit_control = list(maxit = 10^6))
    gn_val <- predict(gn_model, new_data = newW)
  } else if (method=="ranger"){
    gn_model = ranger(y=A,x=W)
    gn_val = predict(gn_model, newW)$predict
  } else if (method=="SL"){
    SL.library=c('SL.ranger','SL.earth','SL.gam','SL.glm','SL.hal9001')
    gn_model = SuperLearner(Y=A,X=W,SL.library=SL.library,family='binomial',cvControl = list(V = 2))
    gn_val = as.vector(predict(gn_model, newdata = newW, onlySL = TRUE)$pred)
  }
  
  # Estimate outcome regressions
  if(method=="HAL"){
    # Set the max_degree k for HAL
    k <- 2
    Qn_modelA <- fit_hal(Y=Y_trainA,X=data.frame(W=W_trainA,A=A_trainA), max_degree = k, fit_control = list(maxit = 10^6))
    Qn_modelB <- fit_hal(Y=Y_trainB,X=data.frame(W=W_trainB,A=A_trainB), max_degree = k, fit_control = list(maxit = 10^6))
    Qn_model <- fit_hal(Y=Y,X=data.frame(W=W,A=A), max_degree = k, fit_control = list(maxit = 10^6))
    
    Qn_trainA <- predict(Qn_modelB, new_data = data.frame(W=rbind(W_trainA,W_trainA),A=rep(c(0,1),each=n_trainA)))
    Qn_trainB <- predict(Qn_modelA, new_data = data.frame(W=rbind(W_trainB,W_trainB),A=rep(c(0,1),each=n_trainB)))
    Qn_val <- predict(Qn_model, new_data = data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)))
  } else if (method=="ranger"){
    Qn_modelA = ranger(y=Y_trainA,x=data.frame(W=W_trainA,A=A_trainA))
    Qn_modelB = ranger(y=Y_trainB,x=data.frame(W=W_trainB,A=A_trainB))
    Qn_model = ranger(y=Y,x=data.frame(W=W,A=A))
    
    Qn_trainA = predict(Qn_modelB, data.frame(W=rbind(W_trainA,W_trainA),A=rep(c(0,1),each=n_trainA)))$predict
    Qn_trainB = predict(Qn_modelA, data.frame(W=rbind(W_trainB,W_trainB),A=rep(c(0,1),each=n_trainB)))$predict
    Qn_val = predict(Qn_model, data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)))$predict
  } else if (method=="SL"){
    SL.library=c('SL.ranger','SL.earth','SL.gam','SL.glm','SL.hal9001')
    Qn_modelA <- SuperLearner(Y=Y_trainA,X=data.frame(W=W_trainA,A=A_trainA),SL.library=SL.library, cvControl = list(V = 2))
    Qn_modelB <- SuperLearner(Y=Y_trainB,X=data.frame(W=W_trainB,A=A_trainB),SL.library=SL.library, cvControl = list(V = 2))
    Qn_model <- SuperLearner(Y=Y,X=data.frame(W=W,A=A),SL.library=SL.library, cvControl = list(V = 2))
    
    Qn_trainA <- as.vector(predict(Qn_modelB, newdata = data.frame(W=rbind(W_trainA,W_trainA),A=rep(c(0,1),each=n_trainA)), onlySL = TRUE)$pred)
    Qn_trainB <- as.vector(predict(Qn_modelA, newdata = data.frame(W=rbind(W_trainB,W_trainB),A=rep(c(0,1),each=n_trainB)), onlySL = TRUE)$pred)
    Qn_val <- as.vector(predict(Qn_model, newdata = data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)), onlySL = TRUE)$pred)
  }
  
  Q0n_trainA = Qn_trainA[1:n_trainA]
  Q1n_trainA = Qn_trainA[(n_trainA+1):(2*n_trainA)]
  
  Q0n_trainB = Qn_trainB[1:n_trainB]
  Q1n_trainB = Qn_trainB[(n_trainB+1):(2*n_trainB)]
  
  Q0n_val = Qn_val[1:n_val]
  Q1n_val = Qn_val[(n_val+1):(2*n_val)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_trainA <- Q1n_trainA - Q0n_trainA
  Tn_trainB <- Q1n_trainB - Q0n_trainB
  Tn_trainAB <- c(Tn_trainA, Tn_trainB)
  Tn_val <- Q1n_val - Q0n_val
  
  S1_trainAB <- rbind(S1_trainA,S1_trainB) 
  S2_trainAB <- rbind(S2_trainA,S2_trainB)   
  
  if(!setequal(S1,names(W))){
    nuS1_val = predict(ranger(y=Tn_trainAB,x=S1_trainAB), S1_val)$predict
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,NULL)){
    nuS2_val = predict(ranger(y=Tn_trainAB,x=S2_trainAB), S2_val)$predict
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
  }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}


# Function to compute the matrix expression
matrix_expression = function(alphaS1,alphaS1prime,alphaS2,alphaS2prime,betaS1,betaS1prime,betaS2,betaS2prime,W_S1,W_S1prime,W_S2,W_S2prime,K_S1,K_S1prime,K_S2,K_S2prime,kernelMatrix){
  
  term_alphaS1_alphaS1prime <-  t(alphaS1) %*% kernelMatrix %*% alphaS1prime
  term_betaS1_betaS1prime <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S1prime %*% K_S1prime %*% betaS1prime
  term_betaS1prime_alphaS1 <- t(betaS1prime) %*% t(K_S1prime) %*% W_S1prime %*% kernelMatrix %*% alphaS1
  term_betaS1_alphaS1prime <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS1prime
  
  term_alphaS2_alphaS2prime <-  t(alphaS2) %*% kernelMatrix %*% alphaS2prime
  term_betaS2_betaS2prime <- t(betaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% W_S2prime %*% K_S2prime %*% betaS2prime
  term_betaS2prime_alphaS2 <- t(betaS2prime) %*% t(K_S2prime) %*% W_S2prime %*% kernelMatrix %*% alphaS2
  term_betaS2_alphaS2prime <- t(betaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS2prime
  
  term_alphaS1_alphaS2prime <-  t(alphaS1) %*% kernelMatrix %*% alphaS2prime
  term_betaS1_betaS2prime <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S2prime %*% K_S2prime %*% betaS2prime
  term_betaS2prime_alphaS1 <- t(betaS2prime) %*% t(K_S2prime) %*% W_S2prime %*% kernelMatrix %*% alphaS1
  term_betaS1_alphaS2prime <- t(betaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS2prime
  
  term_alphaS1prime_alphaS2 <-  t(alphaS1prime) %*% kernelMatrix %*% alphaS2
  term_betaS1prime_betaS2 <- t(betaS1prime) %*% t(K_S1prime) %*% W_S1prime %*% kernelMatrix %*% W_S2 %*% K_S2 %*% betaS2 
  term_betaS2_alphaS1prime <- t(betaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS1prime
  term_betaS1prime_alphaS2 <- t(betaS1prime) %*% t(K_S1prime) %*% W_S1prime %*% kernelMatrix %*% alphaS2
  
  term_S1_S1prime <- term_alphaS1_alphaS1prime + term_betaS1_betaS1prime + term_betaS1prime_alphaS1 + term_betaS1_alphaS1prime
  term_S2_S2prime <- term_alphaS2_alphaS2prime + term_betaS2_betaS2prime + term_betaS2prime_alphaS2 + term_betaS2_alphaS2prime
  term_S1_S2prime <- term_alphaS1_alphaS2prime + term_betaS1_betaS2prime + term_betaS2prime_alphaS1 + term_betaS1_alphaS2prime
  term_S1prime_S2 <- term_alphaS1prime_alphaS2 + term_betaS1prime_betaS2 + term_betaS2_alphaS1prime + term_betaS1prime_alphaS2
  
  result <- term_S1_S1prime + term_S2_S2prime - term_S1_S2prime - term_S1prime_S2
  return(result)
}
  
  
# Function to compute squared RKHS norm of the one-step estimator of gamma
comp_one_step_RKHSnorm_squared = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix){
  
  n <- length(alphaS1)
  one_step_RKHSnorm_squared <- matrix_expression(alphaS1=alphaS1,alphaS1prime=alphaS1,alphaS2=alphaS2,alphaS2prime=alphaS2,betaS1=betaS1,betaS1prime=betaS1,betaS2=betaS2,betaS2prime=betaS2,W_S1=W_S1,W_S1prime=W_S1,W_S2=W_S2,W_S2prime=W_S2,K_S1=K_S1,K_S1prime=K_S1,K_S2=K_S2,K_S2prime=K_S2,kernelMatrix=kernelMatrix) / n^2
  return(one_step_RKHSnorm_squared)
}

# Function to compute zeta_hat via bootstrap
comp_zeta_hat = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,n.boot,alpha){
  
  n <- length(alphaS1)
    
  # Compute the bootstrap
  boot <- c()
  for (i in 1:n.boot){
    
    # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
    wgt = c(rmultinom(1,n,rep(1/n,n))-1) / n
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    ### Compute betas W_S tilde
    betaS1tilde <- wgt * betaS1
    betaS2tilde <- wgt * betaS2
    
    ### Compute alphas tilde
    alphaS1tilde <- wgt * alphaS1
    alphaS2tilde <- wgt * alphaS2
    
    # Compute the matrix expression
    result <- matrix_expression(alphaS1=alphaS1tilde,alphaS1prime=alphaS1tilde,alphaS2=alphaS2tilde,alphaS2prime=alphaS2tilde,betaS1=betaS1tilde,betaS1prime=betaS1tilde,betaS2=betaS2tilde,betaS2prime=betaS2tilde,W_S1=W_S1,W_S1prime=W_S1,W_S2=W_S2,W_S2prime=W_S2,K_S1=K_S1,K_S1prime=K_S1,K_S2=K_S2,K_S2prime=K_S2,kernelMatrix=kernelMatrix)
    boot <- c( boot, result * n) 
  }
  
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  return(zeta_hat)
}


# Function to compute the test of zero-importance on HPC
test_gamma_HPC_crossfit_pm = function(S1,S2,n,n.sims,n.boot,alpha,W.dim,sigma,beta,alternative.type){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=2))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat")
  
  for(i in 1:n.sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    # Simulate dataset A
    dt_setA <- sim.data.Shapley.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    #dt_setA <- sim.data.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    dt_setB <- sim.data.Shapley.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    #dt_setB <- sim.data.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    S1_setA <- W_setA[names(W_setA) %in% S1]
    S2_setA <- W_setA[names(W_setA) %in% S2]
    S1_setB <- W_setB[names(W_setB) %in% S1]
    S2_setB <- W_setB[names(W_setB) %in% S2]
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    S1_vars <- rbind(S1_setA, S1_setB)
    S2_vars <- rbind(S2_setA, S2_setB)
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W)^2)/2  
    
    ################################################################################
    ##### Compute nuisance parameters and pseudooutcome
    ################################################################################

    nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,method="HAL")
    nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,method="HAL")
    
    gn_setA <- nuisance_parameters_setA$gn
    Q1n_setA <- nuisance_parameters_setA$Q1n
    Q0n_setA <- nuisance_parameters_setA$Q0n
    nuS1_setA <- nuisance_parameters_setA$nuS1
    nuS2_setA <- nuisance_parameters_setA$nuS2
    
    gn_setB <- nuisance_parameters_setB$gn
    Q1n_setB <- nuisance_parameters_setB$Q1n
    Q0n_setB <- nuisance_parameters_setB$Q0n
    nuS1_setB <- nuisance_parameters_setB$nuS1
    nuS2_setB <- nuisance_parameters_setB$nuS2
    
    gn <- c(gn_setA, gn_setB)
    Q1n <- c(Q1n_setA, Q1n_setB)
    Q0n <- c(Q0n_setA, Q0n_setB)
    nuS1 <- c(nuS1_setA, nuS1_setB)
    nuS2 <- c(nuS2_setA, nuS2_setB)
    
    ### CATE pseudooutcome
    psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
    
    ### Compute betas
    betaS1 <- psi - nuS1
    betaS2 <- psi - nuS2
    
    ### Compute alphas
    alphaS1 <- nuS1
    alphaS2 <- nuS2
    
    ################################################################################
    ##### Compute the squared RKHS norm of the one-step estimator
    ################################################################################
    
    # Compute the Gram matrix for K_S1, K_S2 and K
    kernelMatrix <- KRLS::gausskernel(W,sigma=bandwidth)
    kernelMatrixS1 <- KRLS::gausskernel(S1_vars,sigma=bandwidth)
    if(!identical(S2,NULL)){
      kernelMatrixS2 <- KRLS::gausskernel(S2_vars,sigma=bandwidth)
    } else {
      kernelMatrixS2 <- matrix(1,n,n)
    }
    
    Y_S1 <- kernelMatrixS1 %*% rep(1/n,n)
    Y_S2 <- kernelMatrixS2 %*% rep(1/n,n)
    
    klrs_S1 <- cv_klrs(x = S1_vars, y = Y_S1, k_folds = 5, b=bandwidth)
    if(!identical(S2,NULL)){
      klrs_S2 <- cv_klrs(x = S2_vars, y = Y_S2, k_folds = 5, b=bandwidth)
    } 
    
    if(!setequal(S1,names(W))){
      lambda_S1 <- klrs_S1$lambda
    } else {
      lambda_S1 <- 0
    }
    if(!identical(S2,NULL)){
      lambda_S2 <- klrs_S2$lambda
    } 
    
    W_S1 <- chol2inv(chol((kernelMatrixS1 + lambda_S1 * diag(rep(1,n)))))
    if(!identical(S2,NULL)){
      W_S2 <- chol2inv(chol((kernelMatrixS2 + lambda_S2 * diag(rep(1,n)))))
    } else {
      W_S2 <- diag(rep(1,n))/n
    }
    
    # Compute the RKHS norm of the one-step estimator
    one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1,alphaS2=alphaS2,betaS1=betaS1,betaS2=betaS2,W_S1=W_S1,W_S2=W_S2,K_S1=kernelMatrixS1,K_S2=kernelMatrixS2,kernelMatrix=kernelMatrix))
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1,alphaS2=alphaS2,betaS1=betaS1,betaS2=betaS2,W_S1=W_S1,W_S2=W_S2,K_S1=kernelMatrixS1,K_S2=kernelMatrixS2,kernelMatrix=kernelMatrix,n.boot=n.boot,alpha=alpha))
    
    res[i,] <-c(one_step_RKHSnorm_squared0,zeta_hat0)
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
  }
  
  return(res)
  
}

# Function to generate the permutation of the set of variables for the Monte Carlo simulation of the Shapley value
sample_permutations = function(S, N.MC, var.index){
  
  index <- 1:length(S) # vector of indices to permute
  
  print(N.MC==factorial(length(S)))
  
  if(N.MC==factorial(length(S))){
    permutations_sample <- t(permutations(length(index),length(index),index))
    S_permutations <- matrix(S[permutations_sample], length(index), N.MC)
  } else {
    permutations_sample <- Rfast::colShuffle(matrix(index, length(index), N.MC))
    S_permutations <- matrix(S[permutations_sample], length(index), N.MC)
  }

  S1_list <- list()
  S2_list <- list()
  
  # Find the position of the specified element
  for (i in 1:N.MC){
    position <- match(var.index, S_permutations[,i])
    if(position > 1){
      S2 <- S_permutations[1:(position - 1),i]
    } else {
      S2 <- NULL
    }
    
    S1 <- c(S2, var.index)
    
    S1_list[i] <- list(S1)
    S2_list[i] <- list(S2)
  }
  my_list <- list(S1_list=S1_list, S2_list=S2_list)
  return(my_list)
}


# Function to compute the test of zero-importance on HPC
test_Shapley_HPC_crossfit_pm = function(S,var.index,W.dim,n,n.sims,n.boot,alpha,N.MC,sigma,beta,alternative.type){
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=2))
  colnames(res) <- c("Shapley_one_step_RKHSnorm_squared", "Shapley_zeta_hat")
  
  for(i in 1:n.sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    # Simulate dataset A
    dt_setA <- sim.data.Shapley.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    dt_setB <- sim.data.Shapley.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    # Simulate the permutations
    my_list <- sample_permutations(S=S,N.MC=N.MC,var.index=var.index)
    
    S1_list <- my_list$S1_list; print(S1_list)
    S2_list <- my_list$S2_list; print(S2_list)
    
    alphaS1_list <- c()
    alphaS2_list <- c()
    betaS1_list <- c()
    betaS2_list <- c()
    K_S1_list <- c()
    K_S2_list <- c()
    W_S1_list <- c()
    W_S2_list <- c()
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W)^2)/2
    
    for (j in 1:N.MC){
      
      print(j)
      
      S1 <- S1_list[[j]]; print(S1)
      S2 <- S2_list[[j]]; print(S2)
      
      S1_setA <- W_setA[names(W_setA) %in% S1]
      S2_setA <- W_setA[names(W_setA) %in% S2]
      S1_setB <- W_setB[names(W_setB) %in% S1]
      S2_setB <- W_setB[names(W_setB) %in% S2]
      
      S1_vars <- rbind(S1_setA, S1_setB)
      S2_vars <- rbind(S2_setA, S2_setB)
      
      # Compute the Gram matrix for K_S1, K_S2 and K
      kernelMatrix <- KRLS::gausskernel(W,sigma=bandwidth)
      kernelMatrixS1 <- KRLS::gausskernel(S1_vars,sigma=bandwidth)
      if(!identical(S2,NULL)){
        kernelMatrixS2 <- KRLS::gausskernel(S2_vars,sigma=bandwidth)
      } else {
        kernelMatrixS2 <- matrix(1,n,n)
      }
      
      ################################################################################
      ##### Compute nuisance parameters and pseudooutcome
      ################################################################################
      
      nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,method="HAL")
      nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,method="HAL")
      
      gn_setA <- nuisance_parameters_setA$gn
      Q1n_setA <- nuisance_parameters_setA$Q1n
      Q0n_setA <- nuisance_parameters_setA$Q0n
      nuS1_setA <- nuisance_parameters_setA$nuS1
      nuS2_setA <- nuisance_parameters_setA$nuS2
      
      gn_setB <- nuisance_parameters_setB$gn
      Q1n_setB <- nuisance_parameters_setB$Q1n
      Q0n_setB <- nuisance_parameters_setB$Q0n
      nuS1_setB <- nuisance_parameters_setB$nuS1
      nuS2_setB <- nuisance_parameters_setB$nuS2
      
      gn <- c(gn_setA, gn_setB)
      Q1n <- c(Q1n_setA, Q1n_setB)
      Q0n <- c(Q0n_setA, Q0n_setB)
      nuS1 <- c(nuS1_setA, nuS1_setB)
      nuS2 <- c(nuS2_setA, nuS2_setB)
      
      ### CATE pseudooutcome
      psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
      
      ### Compute betas
      betaS1 <- psi - nuS1
      #print(head(S2))
      if(!identical(S2,NULL)){
        betaS2 <- psi - nuS2
      } else {
        betaS2 <- rep(0,length(betaS1))
      }
      
      ### Compute alphas
      alphaS1 <- nuS1
      alphaS2 <- nuS2
      
      # Compute conditional mean embedding (using kernel ridge regression)
      Y_S1 <- kernelMatrixS1 %*% rep(1/n,n)
      Y_S2 <- kernelMatrixS2 %*% rep(1/n,n)
      
      # Run kernel ridge regression to compute the regularization parameter lambda
      klrs_S1 <- cv_klrs(x = S1_vars, y = Y_S1, k_folds = 5, b=bandwidth)
      if(!identical(S2,NULL)){
        klrs_S2 <- cv_klrs(x = S2_vars, y = Y_S2, k_folds = 5, b=bandwidth)
      } 
      
      # Setting parameter lambda for S1 and S2
      if(!setequal(S1,names(W))){
        lambda_S1 <- klrs_S1$lambda
      } else {
        lambda_S1 <- 0
      }
      if(!identical(S2,NULL)){
        lambda_S2 <- klrs_S2$lambda
      } 
      
      # Compute matrices W_S1 and W_S2 manually using obtained 
      W_S1 <- chol2inv(chol((kernelMatrixS1 + lambda_S1 * diag(rep(1,n)))))
      if(!identical(S2,NULL)){
        W_S2 <- chol2inv(chol((kernelMatrixS2 + lambda_S2 * diag(rep(1,n)))))
      } else {
        W_S2 <- diag(rep(1,n))/n
      }
      
      alphaS1_list[[j]] <- alphaS1
      alphaS2_list[[j]] <- alphaS2
      
      betaS1_list[[j]] <- betaS1
      betaS2_list[[j]] <- betaS2
      
      K_S1_list[[j]] <- kernelMatrixS1
      K_S2_list[[j]] <- kernelMatrixS2
      
      W_S1_list[[j]] <- W_S1
      W_S2_list[[j]] <- W_S2
      
    }
    
    ################################################################################
    ##### Compute the squared RKHS norm of the one-step estimator
    ################################################################################
    
    # Compute the RKHS norm of the one-step estimator
    one_step_RKHSnorm_squared0 <- as.numeric(comp_Shapley_one_step_RKHSnorm_squared(alphaS1=alphaS1_list,alphaS2=alphaS2_list,betaS1=betaS1_list,betaS2=betaS2_list,W_S1=W_S1_list,W_S2=W_S2_list,K_S1=K_S1_list,K_S2=K_S2_list,kernelMatrix=kernelMatrix,d=length(names(W))))
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat0 <- as.numeric(comp_Shapley_zeta_hat(alphaS1=alphaS1_list,alphaS2=alphaS2_list,betaS1=betaS1_list,betaS2=betaS2_list,W_S1=W_S1_list,W_S2=W_S2_list,K_S1=K_S1_list,K_S2=K_S2_list,kernelMatrix=kernelMatrix,n.boot=n.boot,alpha=alpha,d=length(names(W))))
    
    res[i,] <-c(one_step_RKHSnorm_squared0,zeta_hat0)
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(res)
  
}


# Function to compute squared RKHS norm of the one-step estimator of gamma
comp_Shapley_one_step_RKHSnorm_squared = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,d){
  
  n <- dim(kernelMatrix)[1]
  result <- 0
  
  for (i in 1:N.MC){
    for (j in 1:N.MC){
      result <- result + matrix_expression(alphaS1=alphaS1[[i]],alphaS1prime=alphaS1[[j]],alphaS2=alphaS2[[i]],alphaS2prime=alphaS2[[j]],betaS1=betaS1[[i]],betaS1prime=betaS1[[j]],betaS2=betaS2[[i]],betaS2prime=betaS2[[j]],W_S1=W_S1[[i]],W_S1prime=W_S1[[j]],W_S2=W_S2[[i]],W_S2prime=W_S2[[j]],K_S1=K_S1[[i]],K_S1prime=K_S1[[j]],K_S2=K_S2[[i]],K_S2prime=K_S2[[j]],kernelMatrix=kernelMatrix)
    }
  }
  
  Shapley_one_step_RKHSnorm_squared <- result / (factorial(d) * n)^2
  
  return(Shapley_one_step_RKHSnorm_squared)
  
}

##### Work in progress #####################
# Function to compute zeta_hat via bootstrap
comp_Shapley_zeta_hat = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,n.boot,alpha,d){
  
 ### Work in progress 
  n <- dim(kernelMatrix)[1]
  
  # Compute the bootstrap
  boot <- c()
  for (i in 1:n.boot){
    
    # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
    wgt = c(rmultinom(1,n,rep(1/n,n))-1) / n
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    
    alphaS1tilde <- c()
    alphaS2tilde <- c()
    betaS1tilde <- c()
    betaS2tilde <- c()
    
    
    for (k in 1:N.MC){
      
      ### Compute alphas tilde
      alphaS1tilde[[k]] <- wgt * alphaS1[[k]]
      alphaS2tilde[[k]] <- wgt * alphaS2[[k]]
      
      ### Compute betas W_S tilde
      betaS1tilde[[k]] <- wgt * betaS1[[k]]
      betaS2tilde[[k]] <- wgt * betaS2[[k]]
      
      }
    
    result <- 0

    for (i in 1:N.MC){
      for (j in 1:N.MC){
        result <- result + matrix_expression(alphaS1=alphaS1tilde[[i]],alphaS1prime=alphaS1tilde[[j]],alphaS2=alphaS2tilde[[i]],alphaS2prime=alphaS2tilde[[j]],betaS1=betaS1tilde[[i]],betaS1prime=betaS1tilde[[j]],betaS2=betaS2tilde[[i]],betaS2prime=betaS2tilde[[j]],W_S1=W_S1[[i]],W_S1prime=W_S1[[j]],W_S2=W_S2[[i]],W_S2prime=W_S2[[j]],K_S1=K_S1[[i]],K_S1prime=K_S1[[j]],K_S2=K_S2[[i]],K_S2prime=K_S2[[j]],kernelMatrix=kernelMatrix)
      }
    }

    boot <- c( boot, n * result / (factorial(d))^2 )
    
  }
  
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha); print(zeta_hat)
  
  return(zeta_hat)
  
}

