
### Function to compute nuisance parameters (propensity score and outcome regressions)
comp_nuisance_params = function(Y,A,W,newW,S1,S2,nuisance_learner){
  
  n_val=nrow(newW)
  
  # Estimate the propensity score
  if(nuisance_learner=="HAL"){
    # Set the max_degree k for HAL
    k <- 2
    gn_model <- fit_hal(Y=A,X=W, family = "binomial", max_degree = k, fit_control = list(maxit = 10^6))
    gn_val <- predict(gn_model, new_data = newW)
  } else if (nuisance_learner=="ranger"){
    gn_model = ranger(y=A,x=W)
    gn_val = predict(gn_model, newW)$predict
  } else if (nuisance_learner=="SL"){
    SL.library=c('SL.ranger','SL.earth','SL.gam','SL.glm','SL.hal9001')
    gn_model = SuperLearner(Y=A,X=W,SL.library=SL.library,family='binomial',cvControl = list(V = 2))
    gn_val = as.vector(predict(gn_model, newdata = newW, onlySL = TRUE)$pred)
  }
  
  # Estimate outcome regressions
  if(nuisance_learner=="HAL"){
    # Set the max_degree k for HAL
    k <- 2
    Qn_model <- fit_hal(Y=Y,X=data.frame(W=W,A=A), max_degree = k, fit_control = list(maxit = 10^6))
    Qn_val <- predict(Qn_model, new_data = data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)))
  } else if (nuisance_learner=="ranger"){
    Qn_model = ranger(y=Y,x=data.frame(W=W,A=A))
    Qn_val = predict(Qn_model, data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)))$predict
  } else if (nuisance_learner=="SL"){
    SL.library=c('SL.ranger','SL.earth','SL.gam','SL.glm','SL.hal9001')
    Qn_model <- SuperLearner(Y=Y,X=data.frame(W=W,A=A),SL.library=SL.library, cvControl = list(V = 2))
    Qn_val <- as.vector(predict(Qn_model, newdata = data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)), onlySL = TRUE)$pred)
  }
  
  Q0n_val = Qn_val[1:n_val]
  Q1n_val = Qn_val[(n_val+1):(2*n_val)]
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val)
  return(my_list)
}


# Function to generate the permutation of the set of variables for the Monte Carlo simulation of the Shapley value
sample_permutations = function(S, n_MC, test_variable){
  
  index <- 1:length(S) # vector of indices to permute
  
  print(n_MC==factorial(length(S)))
  
  if(n_MC==factorial(length(S))){
    permutations_sample <- t(permutations(length(index),length(index),index))
    S_permutations <- matrix(S[permutations_sample], length(index), n_MC)
  } else {
    permutations_sample <- Rfast::colShuffle(matrix(index, length(index), n_MC))
    S_permutations <- matrix(S[permutations_sample], length(index), n_MC)
  }
  
  S1_list <- list()
  S2_list <- list()
  
  # Find the position of the specified element
  for (i in 1:n_MC){
    position <- match(test_variable, S_permutations[,i])
    if(position > 1){
      S2 <- S_permutations[1:(position - 1),i]
    } else {
      S2 <- NULL
    }
    
    S1 <- c(S2, test_variable)
    
    S1_list[i] <- list(S1)
    S2_list[i] <- list(S2)
  }
  my_list <- list(S1_list=S1_list, S2_list=S2_list)
  return(my_list)
}


# Function to compute squared RKHS norm of the one-step estimator 
comp_one_step_RKHSnorm_squared_new = function(alphaS1, alphaS2, 
                                              betaS1, betaS2, 
                                              W_S1, W_S2, 
                                              K_S1, K_S2, 
                                              kernelMatrix, VIM_method, W_dim, n_MC){
  
  n <- dim(kernelMatrix)[1]
  
  if (VIM_method=="LOCO"){
  
    W_S1_K_S1_betaS1 <- W_S1 %*% (K_S1 %*% betaS1)
    W_S2_K_S2_betaS2 <- W_S2 %*% (K_S2 %*% betaS2)
    
    termS1 <- alphaS1 + W_S1_K_S1_betaS1
    termS2 <- alphaS2 + W_S2_K_S2_betaS2
    term <- termS1 - termS2
     
    one_step_RKHSnorm_squared <- ( t(term) %*% kernelMatrix %*% term ) / n^2
    
  } else if (VIM_method=="Shapley"){
    
    W_S1_K_S1_betaS1 <- c()
    W_S2_K_S2_betaS2 <- c()
    
    for (j in 1:n_MC){
      
      W_S1_K_S1_betaS1[[j]] <- W_S1[[j]] %*% K_S1[[j]] %*% betaS1[[j]]
      W_S2_K_S2_betaS2[[j]] <- W_S2[[j]] %*% K_S2[[j]] %*% betaS2[[j]]
      
      }
  
  ################################################################################
  ##### Compute the squared RKHS norm of the one-step estimator
  ################################################################################
  
  sum_alphaS1 <- Reduce(`+`, alphaS1) 
  sum_alphaS2 <- Reduce(`+`, alphaS2) 
  
  sum_W_S1_K_S1_betaS1 <- Reduce(`+`, W_S1_K_S1_betaS1) 
  sum_W_S2_K_S2_betaS2 <- Reduce(`+`, W_S2_K_S2_betaS2)
  
  termS1 <- sum_alphaS1 + sum_W_S1_K_S1_betaS1
  termS2 <- sum_alphaS2 + sum_W_S2_K_S2_betaS2
  term <- termS1 - termS2
  
  one_step_RKHSnorm_squared <- ( t(term) %*% kernelMatrix %*% term ) / (factorial(W_dim) * n)^2

  }
  
  return(one_step_RKHSnorm_squared)
}


# Function to compute zeta_hat via bootstrap
# Use matrix multiplication instead of a for loop to speed up the computation
comp_zeta_hat_fast_new = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,n_boot,alpha,VIM_method,W_dim,n_MC){
  
  n <- nrow(kernelMatrix)
  boot <- numeric(n_boot)
  
  # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
  wgt = matrix(c(rmultinom(n_boot,n,rep(1/n,n))-1) / n, nrow = n)
  
  if (VIM_method == "LOCO"){
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    ### Compute betas W_S tilde
    
    betaS1tilde <- wgt * as.vector(betaS1)
    betaS2tilde <- wgt * as.vector(betaS2)
    
    ### Compute alphas tilde
    alphaS1tilde <- wgt * as.vector(alphaS1)
    alphaS2tilde <- wgt * as.vector(alphaS2)
    
    W_S1_K_S1_betaS1tilde <- W_S1 %*% K_S1 %*% betaS1tilde
    W_S2_K_S2_betaS2tilde <- W_S2 %*% K_S2 %*% betaS2tilde
    
    termS1 <- alphaS1tilde + W_S1_K_S1_betaS1tilde
    termS2 <- alphaS2tilde + W_S2_K_S2_betaS2tilde
    term <- termS1 - termS2
    
    result <- t(term) %*% kernelMatrix %*% term
    
  } else if (VIM_method == "Shapley"){
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    alphaS1tilde <- c()
    alphaS2tilde <- c()
    betaS1tilde <- c()
    betaS2tilde <- c()
    
    W_S1_K_S1_betaS1tilde <- c()
    W_S2_K_S2_betaS2tilde <- c()
    
    for (k in 1:n_MC){
      
      ### Compute alphas tilde
      alphaS1tilde[[k]] <- wgt * as.vector(alphaS1[[k]])
      alphaS2tilde[[k]] <- wgt * as.vector(alphaS2[[k]])
      
      ### Compute betas W_S tilde
      betaS1tilde[[k]] <- wgt * as.vector(betaS1[[k]])
      betaS2tilde[[k]] <- wgt * as.vector(betaS2[[k]])
      
      W_S1_K_S1_betaS1tilde[[k]] <- W_S1[[k]] %*% K_S1[[k]] %*% betaS1tilde[[k]]
      W_S2_K_S2_betaS2tilde[[k]] <- W_S2[[k]] %*% K_S2[[k]] %*% betaS2tilde[[k]]
      
    }

    
    ################################################################################
    ##### Compute the squared RKHS norm of the one-step estimator
    ################################################################################
    
    sum_alphaS1tilde <- Reduce(`+`, alphaS1tilde) 
    sum_alphaS2tilde <- Reduce(`+`, alphaS2tilde) 
    
    sum_W_S1_K_S1_betaS1tilde <- Reduce(`+`, W_S1_K_S1_betaS1tilde) 
    sum_W_S2_K_S2_betaS2tilde <- Reduce(`+`, W_S2_K_S2_betaS2tilde)
    
    termS1 <- sum_alphaS1tilde + sum_W_S1_K_S1_betaS1tilde
    termS2 <- sum_alphaS2tilde + sum_W_S2_K_S2_betaS2tilde
    term <- termS1 - termS2
    
    result <- ( t(term) %*% kernelMatrix %*% term ) / (factorial(W_dim))^2
    
  }
  
  boot <- diag(result) * n 
  
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  return(zeta_hat)
  
}


# Function to compute the test of zero-importance
importance_test_new = function(S,test_variable,W_dim,n,n_sims,n_boot,alpha,n_MC,sigma,beta,alternative_type,VIM_method,nuisance_learner,sim_scenario){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=6))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","mse_gn","mse_Q0n","mse_Q1n","mse_tau")
  
  for(i in 1:n_sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    res0 <- numeric(6)
    
    # Simulate dataset A
    dt_setA <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    dt_setB <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    # Oracle nuisance parameters
    tau_0 <- c(tau_setA, tau_setB)
    pi_0 <- exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2))
    Q1_0 <- W$W1*W$W2+2*W$W2^2-W$W1 + tau_0
    Q0_0 <- W$W1*W$W2+2*W$W2^2-W$W1
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W)^2)/2
    
    if (VIM_method=="LOCO"){
      
      S1 <- S
      if (length(S1)>1){
        S2 <- S1[!S1==test_variable]
      } else {
        S2 <- NULL
      }
      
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
      
      nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
      nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
      
      gn_setA <- nuisance_parameters_setA$gn
      Q1n_setA <- nuisance_parameters_setA$Q1n
      Q0n_setA <- nuisance_parameters_setA$Q0n
      
      gn_setB <- nuisance_parameters_setB$gn
      Q1n_setB <- nuisance_parameters_setB$Q1n
      Q0n_setB <- nuisance_parameters_setB$Q0n
      
      gn <- c(gn_setA, gn_setB)
      Q1n <- c(Q1n_setA, Q1n_setB)
      Q0n <- c(Q0n_setA, Q0n_setB)
      
      ### CATE pseudooutcome
      psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
      
      ################################################################################
      # Compute kappa
      ################################################################################
      
      # Construct the outcomes for the kernel ridge regression
      KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
      KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
      
      # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!setequal(S1,names(W))){
        
        #klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
        #lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
        lambda_S1 <- 1
        
        K_S1 <- kernelMatrixS1
        #W_S1 <- chol2inv(chol((K_S1 + lambda_S1 * diag(rep(1,n)))))
        #W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
        W_S1 <- chol2inv(chol((K_S1 + (log(n))^2/sqrt(n) * lambda_S1 * diag(rep(1,n)))))
        
        
      } else {
        
        K_S1 <- diag(rep(1,n))
        W_S1 <- diag(rep(1,n))
        
      }
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        
        #klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
        #lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
        lambda_S2 <- 1
        
        K_S2 <- kernelMatrixS2
        #W_S2 <- chol2inv(chol((K_S2 + lambda_S2 * diag(rep(1,n)))))
        #W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
        W_S2 <- chol2inv(chol((K_S2 + (log(n))^2/sqrt(n) * lambda_S2 * diag(rep(1,n)))))
        
      } else {
        
        K_S2 <- kernelMatrixS2
        W_S2 <- diag(rep(1,n))/n
        
      }
      
      # KRLS test
      # cfS1_1 <- klrs_S1$model$coeffs
      # cfS1_2 <- W_S1 %*% KRR_outcome_S1
      # if(!identical(S2,NULL)){
      #   cfS2_1 <- klrs_S2$model$coeffs
      # }
      # cfS2_2 <- W_S2 %*% KRR_outcome_S2
      # print(head(cfS1_1))
      # print(head(cfS1_2))
      # if(!identical(S2,NULL)){
      #   print(head(cfS2_1))
      # }
      # print(head(cfS2_2))
      
      ################################################################################
      ##### Compute CATE nuisance parameter (\nu_n) (new)
      ################################################################################
      
      #klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
      #lambda_tau <- klrs_psi$lambda; print(lambda_tau)
      lambda_tau <- 1
      
      #M <-  chol2inv(chol((kernelMatrix + lambda_tau * diag(rep(1,n)))))
      #M <-  chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n)))))
      M <-  chol2inv(chol((kernelMatrix + (log(n))^2/sqrt(n) * lambda_tau * diag(rep(1,n)))))
      
      tau_n <- kernelMatrix %*% M %*% psi
      
      Q0n_new <- Q0n
      Q1n_new <- Q0n + tau_n
      
      ### CATE pseudooutcome
      psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
      
      nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        nuS2 <- K_S2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
      } else {
        nuS2 <- rep(mean(psi_new), length(psi_new))
      }
      
      ################################################################################
      ##### Compute the the MSE for nuisance parameters
      ################################################################################
      
      mse0_gn <- mean((gn-pi_0)^2)
      mse0_Q0n <- mean((Q0n-Q0_0)^2)
      mse0_Q1n <- mean((Q1n-Q1_0)^2)
      mse0_tau <- mean((tau_n-tau_0)^2)
      
      ################################################################################
      ##### Compute alphas and betas
      ################################################################################
      
      ### Compute betas
      betaS1 <- psi_new - nuS1
      betaS2 <- psi_new - nuS2
      
      ### Compute alphas
      alphaS1 <- nuS1
      alphaS2 <- nuS2
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared_new(alphaS1=alphaS1, alphaS2=alphaS2,
                                                                                  betaS1=betaS1, betaS2=betaS2,
                                                                                  W_S1=W_S1, W_S2=W_S2, 
                                                                                  K_S1=K_S1, K_S2=K_S2,
                                                                                  kernelMatrix=kernelMatrix,
                                                                                  VIM_method=VIM_method, 
                                                                                  W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- as.numeric(comp_zeta_hat_fast_new(alphaS1=alphaS1, alphaS2=alphaS2,
                                                     betaS1=betaS1, betaS2=betaS2,
                                                     W_S1=W_S1, W_S2=W_S2,
                                                     K_S1=K_S1, K_S2=K_S2,
                                                     kernelMatrix=kernelMatrix,
                                                     n_boot=n_boot, alpha=alpha,
                                                     VIM_method=VIM_method,
                                                     W_dim=W_dim, n_MC=n_MC))
      
    } else if (VIM_method=="Shapley"){
      
      ### Shapley -> Work in progress
      
      # Simulate the permutations
      my_list <- sample_permutations(S=S,n_MC=n_MC,test_variable=test_variable)
      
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
      
      for (j in 1:n_MC){
        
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
        
        nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        
        gn_setA <- nuisance_parameters_setA$gn
        Q1n_setA <- nuisance_parameters_setA$Q1n
        Q0n_setA <- nuisance_parameters_setA$Q0n
        
        gn_setB <- nuisance_parameters_setB$gn
        Q1n_setB <- nuisance_parameters_setB$Q1n
        Q0n_setB <- nuisance_parameters_setB$Q0n
        
        gn <- c(gn_setA, gn_setB)
        Q1n <- c(Q1n_setA, Q1n_setB)
        Q0n <- c(Q0n_setA, Q0n_setB)
        
        ### CATE pseudooutcome
        psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
        
        ################################################################################
        # Compute kappa
        ################################################################################
        
        # Construct the outcomes for the kernel ridge regression
        KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
        KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
        
        # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!setequal(S1,names(W))){
          
          #klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
          lambda_S1 <- 1
          
          K_S1 <- kernelMatrixS1
          #W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
          W_S1 <- chol2inv(chol((K_S1 + (log(n))^2/sqrt(n) * lambda_S1 * diag(rep(1,n)))))
          
        } else {
          
          K_S1 <- diag(rep(1,n))
          W_S1 <- diag(rep(1,n))
          
        }
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          
          #klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
          lambda_S2 <- 1
          
          K_S2 <- kernelMatrixS2
          #W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
          W_S2 <- chol2inv(chol((K_S2 + (log(n))^2/sqrt(n) * lambda_S2 * diag(rep(1,n)))))
          
        } else {
          
          K_S2 <- kernelMatrixS2
          W_S2 <- diag(rep(1,n))/n
          
        }
        
        ################################################################################
        ##### Compute CATE nuisance parameter (\nu_n) 
        ################################################################################
        
        #klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
        #lambda_tau <- klrs_psi$lambda
        lambda_tau <- 1
        #M <-  chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n)))))
        M <-  chol2inv(chol((kernelMatrix + (log(n))^2/sqrt(n) * lambda_tau * diag(rep(1,n)))))
        
        tau_n <- kernelMatrix %*% M %*% psi
        Q0n_new <- Q0n
        Q1n_new <- Q0n + tau_n
        
        ### CATE pseudooutcome
        psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
        
        nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          nuS2 <- K_S2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
        } else {
          nuS2 <- rep(mean(psi_new), length(psi_new))
        }
        
        ################################################################################
        ##### Compute the the MSE for nuisance parameters
        ################################################################################
        
        mse0_gn <- mean((gn-pi_0)^2)
        mse0_Q0n <- mean((Q0n-Q0_0)^2)
        mse0_Q1n <- mean((Q1n-Q1_0)^2)
        mse0_tau <- mean((tau_n-tau_0)^2)
        
        ### Compute betas
        betaS1 <- psi_new - nuS1
        betaS2 <- psi_new - nuS2
        
        ### Compute alphas
        alphaS1 <- nuS1
        alphaS2 <- nuS2
        
        alphaS1_list[[j]] <- alphaS1
        alphaS2_list[[j]] <- alphaS2
      
        betaS1_list[[j]] <- betaS1
        betaS2_list[[j]] <- betaS2
      
        K_S1_list[[j]] <- K_S1
        K_S2_list[[j]] <- K_S2
      
        W_S1_list[[j]] <- W_S1
        W_S2_list[[j]] <- W_S2
      
    }
    
    ################################################################################
    ##### Compute the squared RKHS norm of the one-step estimator
    ################################################################################
    
    # Compute the RKHS norm of the one-step estimator
    one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared_new(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                                                betaS1=betaS1_list, betaS2=betaS2_list,
                                                                                W_S1=W_S1_list, W_S2=W_S2_list,
                                                                                K_S1=K_S1_list, K_S2=K_S2_list,
                                                                                kernelMatrix=kernelMatrix,
                                                                                VIM_method=VIM_method,
                                                                                W_dim=W_dim, n_MC=n_MC))
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat0 <- as.numeric(comp_zeta_hat_fast_new(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                   betaS1=betaS1_list, betaS2=betaS2_list,
                                                   W_S1=W_S1_list, W_S2=W_S2_list,
                                                   K_S1=K_S1_list, K_S2=K_S2_list,
                                                   kernelMatrix=kernelMatrix,
                                                   n_boot=n_boot, alpha=alpha,
                                                   VIM_method=VIM_method,
                                                   W_dim=W_dim, n_MC=n_MC))
      
    }
    
    res0 <- c(one_step_RKHSnorm_squared0, zeta_hat0, mse0_gn, mse0_Q0n, mse0_Q1n, mse0_tau)
    
    res[i,] <- res0
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(res)
  
}


# Function to compute the test of zero-importance
importance_test_oracle = function(S,test_variable,W_dim,n,n_sims,n_boot,alpha,n_MC,sigma,beta,alternative_type,VIM_method,nuisance_learner,sim_scenario){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=6))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","mse_gn","mse_Q0n","mse_Q1n","mse_tau")
  
  for(i in 1:n_sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    res0 <- numeric(6)
    
    # Simulate dataset A
    dt_setA <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    dt_setB <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    # Oracle nuisance parameters
    tau_0 <- c(tau_setA, tau_setB)
    pi_0 <- exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2))
    Q1_0 <- W$W1*W$W2+2*W$W2^2-W$W1 + tau_0
    Q0_0 <- W$W1*W$W2+2*W$W2^2-W$W1
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W)^2)/2
    
    if (VIM_method=="LOCO"){
      
      S1 <- S
      if (length(S1)>1){
        S2 <- S1[!S1==test_variable]
      } else {
        S2 <- NULL
      }
      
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
      
      # nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
      # nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
      # 
      # gn_setA <- nuisance_parameters_setA$gn
      # Q1n_setA <- nuisance_parameters_setA$Q1n
      # Q0n_setA <- nuisance_parameters_setA$Q0n
      # 
      # gn_setB <- nuisance_parameters_setB$gn
      # Q1n_setB <- nuisance_parameters_setB$Q1n
      # Q0n_setB <- nuisance_parameters_setB$Q0n
      
      gn <- pi_0
      Q1n <- Q1_0
      Q0n <- Q0_0
      
      ### CATE pseudooutcome
      psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
      
      ################################################################################
      # Compute kappa
      ################################################################################
      
      # Construct the outcomes for the kernel ridge regression
      KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
      KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
      
      # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!setequal(S1,names(W))){
        
        lambda_S1 <- 1
        K_S1 <- kernelMatrixS1
        W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
        
      } else {
        
        K_S1 <- diag(rep(1,n))
        W_S1 <- diag(rep(1,n))
        
      }
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        
        lambda_S2 <- 1
        K_S2 <- kernelMatrixS2
        W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
        
      } else {
        
        K_S2 <- kernelMatrixS2
        W_S2 <- diag(rep(1,n))/n
        
      }
      
      ################################################################################
      ##### Compute CATE nuisance parameter (\nu_n) (new)
      ################################################################################
      
      lambda_tau <- 1
      M <-  chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n)))))
      
      tau_n <- tau_0
      
      Q0n_new <- Q0n
      Q1n_new <- Q0n + tau_n
      
      ### CATE pseudooutcome
      psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
      
      nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        nuS2 <- K_S2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
      } else {
        nuS2 <- rep(mean(psi_new), length(psi_new))
      }
      
      ################################################################################
      ##### Compute the the MSE for nuisance parameters
      ################################################################################
      
      mse0_gn <- mean((gn-pi_0)^2)
      mse0_Q0n <- mean((Q0n-Q0_0)^2)
      mse0_Q1n <- mean((Q1n-Q1_0)^2)
      mse0_tau <- mean((tau_n-tau_0)^2)
      
      ################################################################################
      ##### Compute alphas and betas
      ################################################################################
      
      ### Compute betas
      betaS1 <- psi_new - nuS1
      betaS2 <- psi_new - nuS2
      
      ### Compute alphas
      alphaS1 <- nuS1
      alphaS2 <- nuS2
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared_new(alphaS1=alphaS1, alphaS2=alphaS2,
                                                                                  betaS1=betaS1, betaS2=betaS2,
                                                                                  W_S1=W_S1, W_S2=W_S2, 
                                                                                  K_S1=K_S1, K_S2=K_S2,
                                                                                  kernelMatrix=kernelMatrix,
                                                                                  VIM_method=VIM_method, 
                                                                                  W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- 0
      
    } else if (VIM_method=="Shapley"){
      
      ### Shapley -> Work in progress
      
      # Simulate the permutations
      my_list <- sample_permutations(S=S,n_MC=n_MC,test_variable=test_variable)
      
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
      
      for (j in 1:n_MC){
        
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
        
        nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        
        gn_setA <- nuisance_parameters_setA$gn
        Q1n_setA <- nuisance_parameters_setA$Q1n
        Q0n_setA <- nuisance_parameters_setA$Q0n
        
        gn_setB <- nuisance_parameters_setB$gn
        Q1n_setB <- nuisance_parameters_setB$Q1n
        Q0n_setB <- nuisance_parameters_setB$Q0n
        
        gn <- c(gn_setA, gn_setB)
        Q1n <- c(Q1n_setA, Q1n_setB)
        Q0n <- c(Q0n_setA, Q0n_setB)
        
        ### CATE pseudooutcome
        psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
        
        ################################################################################
        # Compute kappa
        ################################################################################
        
        # Construct the outcomes for the kernel ridge regression
        KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
        KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
        
        # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!setequal(S1,names(W))){
          
          #klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
          lambda_S1 <- 1
          
          K_S1 <- kernelMatrixS1
          W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
          
        } else {
          
          K_S1 <- diag(rep(1,n))
          W_S1 <- diag(rep(1,n))
          
        }
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          
          #klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
          lambda_S2 <- 1
          
          K_S2 <- kernelMatrixS2
          W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
          
        } else {
          
          K_S2 <- kernelMatrixS2
          W_S2 <- diag(rep(1,n))/n
          
        }
        
        ################################################################################
        ##### Compute CATE nuisance parameter (\nu_n) 
        ################################################################################
        
        #klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
        #lambda_tau <- klrs_psi$lambda
        lambda_tau <- 1
        M <-  chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n)))))
        tau_n <- kernelMatrix %*% M %*% psi
        
        Q0n_new <- Q0n
        Q1n_new <- Q0n + tau_n
        
        ### CATE pseudooutcome
        psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
        
        nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          nuS2 <- K_S2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
        } else {
          nuS2 <- rep(mean(psi_new), length(psi_new))
        }
        
        ################################################################################
        ##### Compute the the MSE for nuisance parameters
        ################################################################################
        
        mse0_gn <- mean((gn-pi_0)^2)
        mse0_Q0n <- mean((Q0n-Q0_0)^2)
        mse0_Q1n <- mean((Q1n-Q1_0)^2)
        mse0_tau <- mean((tau_n-tau_0)^2)
        
        ### Compute betas
        betaS1 <- psi_new - nuS1
        betaS2 <- psi_new - nuS2
        
        ### Compute alphas
        alphaS1 <- nuS1
        alphaS2 <- nuS2
        
        alphaS1_list[[j]] <- alphaS1
        alphaS2_list[[j]] <- alphaS2
        
        betaS1_list[[j]] <- betaS1
        betaS2_list[[j]] <- betaS2
        
        K_S1_list[[j]] <- K_S1
        K_S2_list[[j]] <- K_S2
        
        W_S1_list[[j]] <- W_S1
        W_S2_list[[j]] <- W_S2
        
      }
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared_new(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                                                  betaS1=betaS1_list, betaS2=betaS2_list,
                                                                                  W_S1=W_S1_list, W_S2=W_S2_list,
                                                                                  K_S1=K_S1_list, K_S2=K_S2_list,
                                                                                  kernelMatrix=kernelMatrix,
                                                                                  VIM_method=VIM_method,
                                                                                  W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- as.numeric(comp_zeta_hat_fast_new(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                     betaS1=betaS1_list, betaS2=betaS2_list,
                                                     W_S1=W_S1_list, W_S2=W_S2_list,
                                                     K_S1=K_S1_list, K_S2=K_S2_list,
                                                     kernelMatrix=kernelMatrix,
                                                     n_boot=n_boot, alpha=alpha,
                                                     VIM_method=VIM_method,
                                                     W_dim=W_dim, n_MC=n_MC))
      
    }
    
    res0 <- c(one_step_RKHSnorm_squared0, zeta_hat0, mse0_gn, mse0_Q0n, mse0_Q1n, mse0_tau)
    
    res[i,] <- res0
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(res)
  
}



# Function to compute the test of zero-importance
importance_test_oracle2 = function(S,test_variable,W_dim,n,n_sims,n_boot,alpha,n_MC,sigma,beta,alternative_type,VIM_method,nuisance_learner,sim_scenario){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=6))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","mse_gn","mse_Q0n","mse_Q1n","mse_tau")
  
  for(i in 1:n_sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    res0 <- numeric(6)
    
    # Simulate dataset A
    dt_setA <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    dt_setB <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    # Oracle nuisance parameters
    tau_0 <- c(tau_setA, tau_setB)
    pi_0 <- exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2))
    Q1_0 <- W$W1*W$W2+2*W$W2^2-W$W1 + tau_0
    Q0_0 <- W$W1*W$W2+2*W$W2^2-W$W1
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W)^2)/2
    
    if (VIM_method=="LOCO"){
      
      S1 <- S
      if (length(S1)>1){
        S2 <- S1[!S1==test_variable]
      } else {
        S2 <- NULL
      }
      
      S1_setA <- W_setA[names(W_setA) %in% S1]
      S2_setA <- W_setA[names(W_setA) %in% S2]
      S1_setB <- W_setB[names(W_setB) %in% S1]
      S2_setB <- W_setB[names(W_setB) %in% S2]
      
      S1_vars <- rbind(S1_setA, S1_setB)
      S2_vars <- rbind(S2_setA, S2_setB)
      
      gn <- pi_0
      Q1n <- Q1_0
      Q0n <- Q0_0
    
      ### CATE pseudooutcome
      psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
      
      nuS1_model = ranger(y=tau_0,x=S1_vars)
      nuS1 = predict(nuS1_model, S1_vars)$predict
      
      nuS2_model = ranger(y=tau_0,x=S2_vars)
      nuS2 = predict(nuS2_model, S2_vars)$predict
      
      ################################################################################
      ##### Compute the the MSE for nuisance parameters
      ################################################################################
      
      mse0_gn <- mean((gn-pi_0)^2)
      mse0_Q0n <- mean((Q0n-Q0_0)^2)
      mse0_Q1n <- mean((Q1n-Q1_0)^2)
      mse0_tau <- 0 #mean((tau_n-tau_0)^2)
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- mean(nuS1 - nuS2)
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- 0
      
    } else if (VIM_method=="Shapley"){
      
      ### Shapley -> Work in progress
      
      # Simulate the permutations
      my_list <- sample_permutations(S=S,n_MC=n_MC,test_variable=test_variable)
      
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
      
      for (j in 1:n_MC){
        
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
        
        nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        
        gn_setA <- nuisance_parameters_setA$gn
        Q1n_setA <- nuisance_parameters_setA$Q1n
        Q0n_setA <- nuisance_parameters_setA$Q0n
        
        gn_setB <- nuisance_parameters_setB$gn
        Q1n_setB <- nuisance_parameters_setB$Q1n
        Q0n_setB <- nuisance_parameters_setB$Q0n
        
        gn <- c(gn_setA, gn_setB)
        Q1n <- c(Q1n_setA, Q1n_setB)
        Q0n <- c(Q0n_setA, Q0n_setB)
        
        ### CATE pseudooutcome
        psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
        
        ################################################################################
        # Compute kappa
        ################################################################################
        
        # Construct the outcomes for the kernel ridge regression
        KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
        KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
        
        # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!setequal(S1,names(W))){
          
          #klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
          lambda_S1 <- 1
          
          K_S1 <- kernelMatrixS1
          W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
          
        } else {
          
          K_S1 <- diag(rep(1,n))
          W_S1 <- diag(rep(1,n))
          
        }
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          
          #klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
          lambda_S2 <- 1
          
          K_S2 <- kernelMatrixS2
          W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
          
        } else {
          
          K_S2 <- kernelMatrixS2
          W_S2 <- diag(rep(1,n))/n
          
        }
        
        ################################################################################
        ##### Compute CATE nuisance parameter (\nu_n) 
        ################################################################################
        
        #klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
        #lambda_tau <- klrs_psi$lambda
        lambda_tau <- 1
        M <-  chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n)))))
        tau_n <- kernelMatrix %*% M %*% psi
        
        Q0n_new <- Q0n
        Q1n_new <- Q0n + tau_n
        
        ### CATE pseudooutcome
        psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
        
        nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          nuS2 <- K_S2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
        } else {
          nuS2 <- rep(mean(psi_new), length(psi_new))
        }
        
        ################################################################################
        ##### Compute the the MSE for nuisance parameters
        ################################################################################
        
        mse0_gn <- mean((gn-pi_0)^2)
        mse0_Q0n <- mean((Q0n-Q0_0)^2)
        mse0_Q1n <- mean((Q1n-Q1_0)^2)
        mse0_tau <- mean((tau_n-tau_0)^2)
        
        ### Compute betas
        betaS1 <- psi_new - nuS1
        betaS2 <- psi_new - nuS2
        
        ### Compute alphas
        alphaS1 <- nuS1
        alphaS2 <- nuS2
        
        alphaS1_list[[j]] <- alphaS1
        alphaS2_list[[j]] <- alphaS2
        
        betaS1_list[[j]] <- betaS1
        betaS2_list[[j]] <- betaS2
        
        K_S1_list[[j]] <- K_S1
        K_S2_list[[j]] <- K_S2
        
        W_S1_list[[j]] <- W_S1
        W_S2_list[[j]] <- W_S2
        
      }
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared_new(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                                                  betaS1=betaS1_list, betaS2=betaS2_list,
                                                                                  W_S1=W_S1_list, W_S2=W_S2_list,
                                                                                  K_S1=K_S1_list, K_S2=K_S2_list,
                                                                                  kernelMatrix=kernelMatrix,
                                                                                  VIM_method=VIM_method,
                                                                                  W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- as.numeric(comp_zeta_hat_fast_new(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                     betaS1=betaS1_list, betaS2=betaS2_list,
                                                     W_S1=W_S1_list, W_S2=W_S2_list,
                                                     K_S1=K_S1_list, K_S2=K_S2_list,
                                                     kernelMatrix=kernelMatrix,
                                                     n_boot=n_boot, alpha=alpha,
                                                     VIM_method=VIM_method,
                                                     W_dim=W_dim, n_MC=n_MC))
      
    }
    
    res0 <- c(one_step_RKHSnorm_squared0, zeta_hat0, mse0_gn, mse0_Q0n, mse0_Q1n, mse0_tau)
    
    res[i,] <- res0
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(res)
  
}

################################################################################
#### Old functions
################################################################################

# Function to compute the matrix expression
matrix_expression_new = function(alphaS1, alphaS2, 
                                 betaS1_K_S1_W_S1, betaS2_K_S2_W_S2, 
                                 kernelMatrix){
  
  # Precompute repeating expressions
  alphaS1_kernelMatrix <- t(alphaS1) %*% kernelMatrix
  betaS1_K_S1_W_S1_kernelMatrix <- betaS1_K_S1_W_S1 %*% kernelMatrix
  betaS1prime_K_S1prime_W_S1prime_kernelMatrix <- betaS1prime_K_S1prime_W_S1prime %*% kernelMatrix
  betaS2_K_S2_W_S2_kernelMatrix <- betaS2_K_S2_W_S2 %*% kernelMatrix
  kernelMatrix_alphaS2 <- kernelMatrix %*% alphaS2
  
  term_alphaS1_alphaS1prime <-  alphaS1_kernelMatrix %*% alphaS1prime
  term_betaS1_betaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% t(betaS1prime_K_S1prime_W_S1prime)
  term_betaS1prime_alphaS1 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS1
  term_betaS1_alphaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS1prime
  
  term_alphaS2_alphaS2prime <-  t(alphaS2) %*% kernelMatrix %*% alphaS2prime
  term_betaS2_betaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% t(betaS2prime_K_S2prime_W_S2prime)
  term_betaS2prime_alphaS2 <- betaS2prime_K_S2prime_W_S2prime %*% kernelMatrix_alphaS2
  term_betaS2_alphaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS2prime
  
  term_alphaS1_alphaS2prime <-  alphaS1_kernelMatrix %*% alphaS2prime
  term_betaS1_betaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% t(betaS2prime_K_S2prime_W_S2prime)
  term_betaS2prime_alphaS1 <- betaS2prime_K_S2prime_W_S2prime %*% kernelMatrix %*% alphaS1
  term_betaS1_alphaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS2prime
  
  term_alphaS1prime_alphaS2 <-  t(alphaS1prime) %*% kernelMatrix_alphaS2
  term_betaS1prime_betaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% t(betaS2_K_S2_W_S2)
  term_betaS2_alphaS1prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS1prime
  term_betaS1prime_alphaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS2
  
  term_S1_S1prime <- term_alphaS1_alphaS1prime + term_betaS1_betaS1prime + term_betaS1prime_alphaS1 + term_betaS1_alphaS1prime
  term_S2_S2prime <- term_alphaS2_alphaS2prime + term_betaS2_betaS2prime + term_betaS2prime_alphaS2 + term_betaS2_alphaS2prime
  term_S1_S2prime <- term_alphaS1_alphaS2prime + term_betaS1_betaS2prime + term_betaS2prime_alphaS1 + term_betaS1_alphaS2prime
  term_S1prime_S2 <- term_alphaS1prime_alphaS2 + term_betaS1prime_betaS2 + term_betaS2_alphaS1prime + term_betaS1prime_alphaS2
  
  result <- term_S1_S1prime + term_S2_S2prime - term_S1_S2prime - term_S1prime_S2
  return(result)
  
}


# Function to compute the matrix expression
matrix_expression_test = function(alphaS1, alphaS1prime,
                                  alphaS2, alphaS2prime,
                                  betaS1_K_S1_W_S1, betaS1prime_K_S1prime_W_S1prime,
                                  betaS2_K_S2_W_S2, betaS2prime_K_S2prime_W_S2prime,
                                  kernelMatrix){
  
  # Precompute repeating expressions
  alphaS1_kernelMatrix <- t(alphaS1) %*% kernelMatrix
  betaS1_K_S1_W_S1_kernelMatrix <- betaS1_K_S1_W_S1 %*% kernelMatrix
  betaS1prime_K_S1prime_W_S1prime_kernelMatrix <- betaS1prime_K_S1prime_W_S1prime %*% kernelMatrix
  betaS2_K_S2_W_S2_kernelMatrix <- betaS2_K_S2_W_S2 %*% kernelMatrix
  kernelMatrix_alphaS2 <- kernelMatrix %*% alphaS2
  
  term_alphaS1_alphaS1prime <-  alphaS1_kernelMatrix %*% alphaS1prime
  term_betaS1_betaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% t(betaS1prime_K_S1prime_W_S1prime)
  term_betaS1prime_alphaS1 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS1
  term_betaS1_alphaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS1prime
  
  term_alphaS2_alphaS2prime <-  t(alphaS2) %*% kernelMatrix %*% alphaS2prime
  term_betaS2_betaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% t(betaS2prime_K_S2prime_W_S2prime)
  term_betaS2prime_alphaS2 <- betaS2prime_K_S2prime_W_S2prime %*% kernelMatrix_alphaS2
  term_betaS2_alphaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS2prime
  
  term_alphaS1_alphaS2prime <-  alphaS1_kernelMatrix %*% alphaS2prime
  term_betaS1_betaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% t(betaS2prime_K_S2prime_W_S2prime)
  term_betaS2prime_alphaS1 <- betaS2prime_K_S2prime_W_S2prime %*% kernelMatrix %*% alphaS1
  term_betaS1_alphaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS2prime
  
  term_alphaS1prime_alphaS2 <-  t(alphaS1prime) %*% kernelMatrix_alphaS2
  term_betaS1prime_betaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% t(betaS2_K_S2_W_S2)
  term_betaS2_alphaS1prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS1prime
  term_betaS1prime_alphaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS2
  
  term_S1_S1prime <- term_alphaS1_alphaS1prime + term_betaS1_betaS1prime + term_betaS1prime_alphaS1 + term_betaS1_alphaS1prime
  term_S2_S2prime <- term_alphaS2_alphaS2prime + term_betaS2_betaS2prime + term_betaS2prime_alphaS2 + term_betaS2_alphaS2prime
  term_S1_S2prime <- term_alphaS1_alphaS2prime + term_betaS1_betaS2prime + term_betaS2prime_alphaS1 + term_betaS1_alphaS2prime
  term_S1prime_S2 <- term_alphaS1prime_alphaS2 + term_betaS1prime_betaS2 + term_betaS2_alphaS1prime + term_betaS1prime_alphaS2
  
  result <- term_S1_S1prime + term_S2_S2prime - term_S1_S2prime - term_S1prime_S2
  return(result)
  
}


# Function to compute the matrix expression
matrix_expression = function(alphaS1, alphaS1prime,
                             alphaS2, alphaS2prime,
                             betaS1, betaS1prime,
                             betaS2, betaS2prime,
                             W_S1, W_S1prime,
                             W_S2, W_S2prime,
                             K_S1, K_S1prime,
                             K_S2, K_S2prime,
                             kernelMatrix){
  
  # Perform matrix multiplication in different order (depending on the size of matrices) to speed up the computation
  
  if (dim(alphaS1)[2] < dim(kernelMatrix)[2]) {
    
    # Precompute repeating expressions
    alphaS1_kernelMatrix <- t(alphaS1) %*% kernelMatrix
    betaS1_K_S1_W_S1_kernelMatrix <- t(betaS1) %*% K_S1 %*% W_S1 %*% kernelMatrix
    betaS1prime_K_S1prime_W_S1prime_kernelMatrix <- t(betaS1prime) %*% K_S1prime %*% W_S1prime %*% kernelMatrix
    betaS2_K_S2_W_S2_kernelMatrix <- t(betaS2) %*% K_S2 %*% W_S2 %*% kernelMatrix
    K_S2prime_betaS2prime <- K_S2prime %*% betaS2prime
    kernelMatrix_alphaS2 <- kernelMatrix %*% alphaS2
    
    term_alphaS1_alphaS1prime <-  alphaS1_kernelMatrix %*% alphaS1prime
    term_betaS1_betaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% W_S1prime %*% K_S1prime %*% betaS1prime
    term_betaS1prime_alphaS1 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS1
    term_betaS1_alphaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS1prime
    
    term_alphaS2_alphaS2prime <-  t(alphaS2) %*% kernelMatrix %*% alphaS2prime
    term_betaS2_betaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% W_S2prime %*% K_S2prime_betaS2prime
    term_betaS2prime_alphaS2 <- t(betaS2prime) %*% K_S2prime %*% W_S2prime %*% kernelMatrix_alphaS2
    term_betaS2_alphaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS2prime
    
    term_alphaS1_alphaS2prime <-  alphaS1_kernelMatrix %*% alphaS2prime
    term_betaS1_betaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% W_S2prime %*% K_S2prime_betaS2prime
    term_betaS2prime_alphaS1 <- t(betaS2prime) %*% K_S2prime %*% W_S2prime %*% kernelMatrix %*% alphaS1
    term_betaS1_alphaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS2prime
    
    term_alphaS1prime_alphaS2 <-  t(alphaS1prime) %*% kernelMatrix_alphaS2
    term_betaS1prime_betaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% W_S2 %*% K_S2 %*% betaS2 
    term_betaS2_alphaS1prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS1prime
    term_betaS1prime_alphaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS2
    
  } else {
    
    # Precompute repeating expressions
    alphaS1_kernelMatrix <- t(alphaS1) %*% kernelMatrix
    betaS1_K_S1_W_S1_kernelMatrix <- t(betaS1) %*% (K_S1 %*% W_S1 %*% kernelMatrix)
    betaS1prime_K_S1prime_W_S1prime_kernelMatrix <- t(betaS1prime) %*% (K_S1prime %*% W_S1prime %*% kernelMatrix)
    betaS2_K_S2_W_S2_kernelMatrix <- t(betaS2) %*% (K_S2 %*% W_S2 %*% kernelMatrix)
    K_S2prime_betaS2prime <- K_S2prime %*% betaS2prime
    kernelMatrix_alphaS2 <- kernelMatrix %*% alphaS2
    
    term_alphaS1_alphaS1prime <-  alphaS1_kernelMatrix %*% alphaS1prime
    term_betaS1_betaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% (W_S1prime %*% K_S1prime) %*% betaS1prime
    term_betaS1prime_alphaS1 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS1
    term_betaS1_alphaS1prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS1prime
    
    term_alphaS2_alphaS2prime <-  t(alphaS2) %*% kernelMatrix %*% alphaS2prime
    term_betaS2_betaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% W_S2prime %*% K_S2prime_betaS2prime
    term_betaS2prime_alphaS2 <- t(betaS2prime) %*% (K_S2prime %*% W_S2prime) %*% kernelMatrix_alphaS2
    term_betaS2_alphaS2prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS2prime
    
    term_alphaS1_alphaS2prime <-  alphaS1_kernelMatrix %*% alphaS2prime
    term_betaS1_betaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% W_S2prime %*% K_S2prime_betaS2prime
    term_betaS2prime_alphaS1 <- t(betaS2prime) %*% K_S2prime %*% (W_S2prime %*% kernelMatrix) %*% alphaS1
    term_betaS1_alphaS2prime <- betaS1_K_S1_W_S1_kernelMatrix %*% alphaS2prime
    
    term_alphaS1prime_alphaS2 <-  t(alphaS1prime) %*% kernelMatrix_alphaS2
    term_betaS1prime_betaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% (W_S2 %*% K_S2) %*% betaS2 
    term_betaS2_alphaS1prime <- betaS2_K_S2_W_S2_kernelMatrix %*% alphaS1prime
    term_betaS1prime_alphaS2 <- betaS1prime_K_S1prime_W_S1prime_kernelMatrix %*% alphaS2
    
  }
  
  term_S1_S1prime <- term_alphaS1_alphaS1prime + term_betaS1_betaS1prime + term_betaS1prime_alphaS1 + term_betaS1_alphaS1prime
  term_S2_S2prime <- term_alphaS2_alphaS2prime + term_betaS2_betaS2prime + term_betaS2prime_alphaS2 + term_betaS2_alphaS2prime
  term_S1_S2prime <- term_alphaS1_alphaS2prime + term_betaS1_betaS2prime + term_betaS2prime_alphaS1 + term_betaS1_alphaS2prime
  term_S1prime_S2 <- term_alphaS1prime_alphaS2 + term_betaS1prime_betaS2 + term_betaS2_alphaS1prime + term_betaS1prime_alphaS2
  
  result <- term_S1_S1prime + term_S2_S2prime - term_S1_S2prime - term_S1prime_S2
  return(result)
  
}


# Function to compute squared RKHS norm of the one-step estimator 
comp_one_step_RKHSnorm_squared_test = function(alphaS1,alphaS1prime,
                                               alphaS2,alphaS2prime,
                                               betaS1_K_S1_W_S1,betaS1prime_K_S1prime_W_S1prime,
                                               betaS2_K_S2_W_S2,betaS2prime_K_S2prime_W_S2prime,
                                               kernelMatrix,VIM_method,W_dim,n_MC){
  
  n <- dim(kernelMatrix)[1]
  
  one_step_RKHSnorm_squared <- matrix_expression_test(alphaS1=alphaS1, alphaS1prime=alphaS1prime,
                                                      alphaS2=alphaS2, alphaS2prime=alphaS2prime,
                                                      betaS1_K_S1_W_S1=betaS1_K_S1_W_S1, betaS1prime_K_S1prime_W_S1prime=betaS1prime_K_S1prime_W_S1prime,
                                                      betaS2_K_S2_W_S2=betaS2_K_S2_W_S2, betaS2prime_K_S2prime_W_S2prime=betaS2prime_K_S2prime_W_S2prime,
                                                      kernelMatrix=kernelMatrix) 
  
  if (VIM_method=="LOCO"){
    one_step_RKHSnorm_squared <- one_step_RKHSnorm_squared / n^2
  } else if (VIM_method=="Shapley"){
    one_step_RKHSnorm_squared <- one_step_RKHSnorm_squared / (factorial(W_dim) * n)^2
  }
  
  return(one_step_RKHSnorm_squared)
}


# Function to compute squared RKHS norm of the one-step estimator 
comp_one_step_RKHSnorm_squared = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,VIM_method,W_dim,n_MC){
  
  n <- dim(kernelMatrix)[1]
  
  if (VIM_method=="LOCO"){
    
    one_step_RKHSnorm_squared <- matrix_expression(alphaS1=alphaS1, alphaS1prime=alphaS1,
                                                   alphaS2=alphaS2, alphaS2prime=alphaS2,
                                                   betaS1=betaS1, betaS1prime=betaS1,
                                                   betaS2=betaS2, betaS2prime=betaS2,
                                                   W_S1=W_S1, W_S1prime=W_S1,
                                                   W_S2=W_S2, W_S2prime=W_S2,
                                                   K_S1=K_S1, K_S1prime=K_S1,
                                                   K_S2=K_S2, K_S2prime=K_S2,
                                                   kernelMatrix=kernelMatrix) / n^2
    
    
  } else if (VIM_method=="Shapley"){
    result <- 0
    
    for (i in 1:n_MC){
      for (j in 1:n_MC){
        
        result <- result + matrix_expression(alphaS1=alphaS1[[i]], alphaS1prime=alphaS1[[j]],
                                             alphaS2=alphaS2[[i]], alphaS2prime=alphaS2[[j]],
                                             betaS1=betaS1[[i]], betaS1prime=betaS1[[j]],
                                             betaS2=betaS2[[i]], betaS2prime=betaS2[[j]],
                                             W_S1=W_S1[[i]], W_S1prime=W_S1[[j]],
                                             W_S2=W_S2[[i]], W_S2prime=W_S2[[j]],
                                             K_S1=K_S1[[i]], K_S1prime=K_S1[[j]],
                                             K_S2=K_S2[[i]], K_S2prime=K_S2[[j]],
                                             kernelMatrix=kernelMatrix)
        
      }
    }
    
    one_step_RKHSnorm_squared <- result / (factorial(W_dim) * n)^2
    
  }
  
  return(one_step_RKHSnorm_squared)
}


# Function to compute zeta_hat via bootstrap
# Use matrix multiplication instead of a for loop to speed up the computation
comp_zeta_hat_fast_test = function(alphaS1, alphaS1prime,
                                   alphaS2, alphaS2prime, 
                                   betaS1_K_S1_W_S1, betaS1prime_K_S1prime_W_S1prime,
                                   betaS2_K_S2_W_S2, betaS2prime_K_S2prime_W_S2prime,
                                   kernelMatrix, n_boot, alpha, VIM_method, W_dim, n_MC){
  
  n <- nrow(kernelMatrix)
  boot <- numeric(n_boot)
  
  # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
  wgt = matrix(c(rmultinom(n_boot,n,rep(1/n,n))-1) / n, nrow = n)
  
  # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
  ### Compute betas W_S tilde
  print(dim(betaS1_K_S1_W_S1))
  print(dim(betaS2_K_S2_W_S2))
  print(mean(wgt * as.vector(betaS1_K_S1_W_S1)))
  print(mean(wgt * as.vector(betaS2_K_S2_W_S2)))
  betaS1_K_S1_W_S1_tilde <- t(wgt * as.vector(betaS1_K_S1_W_S1)); print(mean(betaS1_K_S1_W_S1_tilde))
  betaS1prime_K_S1prime_W_S1prime_tilde <- t(wgt * as.vector(betaS1prime_K_S1prime_W_S1prime)); print(mean(betaS1prime_K_S1prime_W_S1prime_tilde))
  betaS2_K_S2_W_S2_tilde <- t(wgt * as.vector(betaS2_K_S2_W_S2)); print(mean(betaS2_K_S2_W_S2_tilde))
  betaS2prime_K_S2prime_W_S2prime_tilde <- t(wgt * as.vector(betaS2prime_K_S2prime_W_S2prime)); print(mean(betaS2prime_K_S2prime_W_S2prime_tilde))
  
  ### Compute alphas tilde
  alphaS1_tilde <- wgt * as.vector(alphaS1)
  alphaS1prime_tilde <- wgt * as.vector(alphaS1prime)
  alphaS2_tilde <- wgt * as.vector(alphaS2)
  alphaS2prime_tilde <- wgt * as.vector(alphaS2prime)
  
  # Compute the matrix expression
  result <- matrix_expression_test(alphaS1=alphaS1_tilde, alphaS1prime=alphaS1prime_tilde,
                                   alphaS2=alphaS2_tilde, alphaS2prime=alphaS2prime_tilde,
                                   betaS1_K_S1_W_S1=betaS1_K_S1_W_S1_tilde, betaS1prime_K_S1prime_W_S1prime=betaS1prime_K_S1prime_W_S1prime_tilde,
                                   betaS2_K_S2_W_S2=betaS2_K_S2_W_S2_tilde, betaS2prime_K_S2prime_W_S2prime=betaS2prime_K_S2prime_W_S2prime_tilde,
                                   kernelMatrix=kernelMatrix)
  
  if (VIM_method == "LOCO"){
    boot <- diag(result) * n 
  } else if (VIM_method == "Shapley"){
    boot <- diag(result) * n / (factorial(W_dim))^2
  }
  
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  return(zeta_hat)
  
}


# Function to compute the test of zero-importance
importance_test_bands = function(S,test_variable,W_dim,n,n_sims,n_boot,alpha,n_MC,sigma,beta,alternative_type,VIM_method,nuisance_learner,sim_scenario){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  
  # Define a list to store the results
  #mylist <- list()
  res <- data.frame(matrix(nrow=1,ncol=6))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","mse_gn","mse_Q0n","mse_Q1n","mse_tau")
  
  # Each element of the list stores the results for different bandwidth choice
  mylist[[1]] <- res
  mylist[[2]] <- res
  mylist[[3]] <- res
  
  for(i in 1:n_sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    #res0 <- numeric(6)
    
    # Simulate dataset A
    dt_setA <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    dt_setB <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    # Oracle nuisance parameters
    tau_0 <- c(tau_setA, tau_setB)
    pi_0 <- exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2))
    Q1_0 <- W$W1*W$W2+2*W$W2^2-W$W1 + tau_0
    Q0_0 <- W$W1*W$W2+2*W$W2^2-W$W1
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth0 <- median(dist(W)^2)/2
    
    bandwidth_list <- c(bandwidth0/2, bandwidth0, bandwidth0 *2)
    
    for (b in 1:length(bandwidth_list)){
      
      bandwidth <- bandwidth_list[b]
      
      if (VIM_method=="LOCO"){
        
        S1 <- S
        
        if (length(S1)>1){
          S2 <- S1[!S1==test_variable]
        } else {
          S2 <- NULL
        }
        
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
        
        nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        
        gn_setA <- nuisance_parameters_setA$gn
        Q1n_setA <- nuisance_parameters_setA$Q1n
        Q0n_setA <- nuisance_parameters_setA$Q0n
        
        gn_setB <- nuisance_parameters_setB$gn
        Q1n_setB <- nuisance_parameters_setB$Q1n
        Q0n_setB <- nuisance_parameters_setB$Q0n
        
        gn <- c(gn_setA, gn_setB)
        Q1n <- c(Q1n_setA, Q1n_setB)
        Q0n <- c(Q0n_setA, Q0n_setB)
        
        ### CATE pseudooutcome
        psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
        
        ################################################################################
        # Compute kappa
        ################################################################################
        
        # Construct the outcomes for the kernel ridge regression
        KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
        KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
        
        # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!setequal(S1,names(W))){
          
          klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
          
          K_S1 <- kernelMatrixS1
          W_S1 <- chol2inv(chol((K_S1 + lambda_S1 * diag(rep(1,n)))))
          
        } else {
          
          K_S1 <- diag(rep(1,n))
          W_S1 <- diag(rep(1,n))
          
        }
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          
          klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
          
          K_S2 <- kernelMatrixS2
          W_S2 <- chol2inv(chol((K_S2 + lambda_S2 * diag(rep(1,n)))))
          
        } else {
          
          K_S2 <- kernelMatrixS2
          W_S2 <- diag(rep(1,n))/n
          
        }
        
        # KRLS test
        # cfS1_1 <- klrs_S1$model$coeffs
        # cfS1_2 <- W_S1 %*% KRR_outcome_S1
        # if(!identical(S2,NULL)){
        #   cfS2_1 <- klrs_S2$model$coeffs
        # }
        # cfS2_2 <- W_S2 %*% KRR_outcome_S2
        # print(head(cfS1_1))
        # print(head(cfS1_2))
        # if(!identical(S2,NULL)){
        #   print(head(cfS2_1))
        # }
        # print(head(cfS2_2))
        
        ################################################################################
        ##### Compute CATE nuisance parameter (\nu_n) (new)
        ################################################################################
        
        klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
        lambda_tau <- klrs_psi$lambda; print(lambda_tau)
        M <-  chol2inv(chol((kernelMatrix + lambda_tau * diag(rep(1,n)))))
        tau_n <- kernelMatrix %*% M %*% psi
        
        Q0n_new <- Q0n
        Q1n_new <- Q0n + tau_n
        
        ### CATE pseudooutcome
        psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
        
        nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          nuS2 <- kernelMatrixS2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
        } else {
          nuS2 <- rep(mean(psi_new), length(psi_new))
        }
        
        ################################################################################
        ##### Compute the the MSE for nuisance parameters
        ################################################################################
        
        mse0_gn <- mean((gn-pi_0)^2)
        mse0_Q0n <- mean((Q0n-Q0_0)^2)
        mse0_Q1n <- mean((Q1n-Q1_0)^2)
        mse0_tau <- mean((tau_n-tau_0)^2)
        
        ################################################################################
        ##### Compute alphas and betas
        ################################################################################
        
        ### Compute betas
        betaS1 <- psi_new - nuS1
        betaS2 <- psi_new - nuS2
        
        ### Compute alphas
        alphaS1 <- nuS1
        alphaS2 <- nuS2
        
        ################################################################################
        ##### Compute the squared RKHS norm of the one-step estimator
        ################################################################################
        
        # Compute the RKHS norm of the one-step estimator
        one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1, alphaS2=alphaS2,
                                                                                betaS1=betaS1, betaS2=betaS2,
                                                                                W_S1=W_S1, W_S2=W_S2, 
                                                                                K_S1=K_S1, K_S2=K_S2,
                                                                                kernelMatrix=kernelMatrix,
                                                                                VIM_method=VIM_method, 
                                                                                W_dim=W_dim, n_MC=n_MC))
        
        ################################################################################
        ##### Compute the threshold using bootstrap
        ################################################################################
        
        # Compute the threshold estimate using bootstrap
        zeta_hat0 <- as.numeric(comp_zeta_hat_fast(alphaS1=alphaS1, alphaS2=alphaS2,
                                                   betaS1=betaS1, betaS2=betaS2,
                                                   W_S1=W_S1, W_S2=W_S2,
                                                   K_S1=K_S1, K_S2=K_S2,
                                                   kernelMatrix=kernelMatrix,
                                                   n_boot=n_boot, alpha=alpha,
                                                   VIM_method=VIM_method,
                                                   W_dim=W_dim, n_MC=n_MC))
        
        
      } else if (VIM_method=="Shapley"){
        
        ### Shapley -> Work in progress
        
        # Simulate the permutations
        my_list <- sample_permutations(S=S,n_MC=n_MC,test_variable=test_variable)
        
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
        
        for (j in 1:n_MC){
          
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
          
          nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
          nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
          
          gn_setA <- nuisance_parameters_setA$gn
          Q1n_setA <- nuisance_parameters_setA$Q1n
          Q0n_setA <- nuisance_parameters_setA$Q0n
          
          gn_setB <- nuisance_parameters_setB$gn
          Q1n_setB <- nuisance_parameters_setB$Q1n
          Q0n_setB <- nuisance_parameters_setB$Q0n
          
          gn <- c(gn_setA, gn_setB)
          Q1n <- c(Q1n_setA, Q1n_setB)
          Q0n <- c(Q0n_setA, Q0n_setB)
          
          ### CATE pseudooutcome
          psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
          
          ################################################################################
          # Compute kappa
          ################################################################################
          
          # Construct the outcomes for the kernel ridge regression
          KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
          KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
          
          klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          
          if(!identical(S2,NULL)){
            klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          } 
          
          if(!setequal(S1,names(W))){
            lambda_S1 <- klrs_S1$lambda
          } else {
            lambda_S1 <- 0
          }
          #lambda_S1 <- klrs_S1$lambda
          
          if(!identical(S2,NULL)){
            lambda_S2 <- klrs_S2$lambda
          } 
          
          W_S1 <- chol2inv(chol((kernelMatrixS1 + lambda_S1 * diag(rep(1,n)))))
          
          if(!identical(S2,NULL)){
            W_S2 <- chol2inv(chol((kernelMatrixS2 + lambda_S2 * diag(rep(1,n)))))
          } else {
            W_S2 <- diag(rep(1,n))/n
          }
          
          ################################################################################
          ##### Compute CATE nuisance parameter (\nu_n) 
          ################################################################################
          
          klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
          lambda_tau <- klrs_psi$lambda
          M <-  chol2inv(chol((kernelMatrix + lambda_tau * diag(rep(1,n)))))
          tau <- kernelMatrix %*% M %*% psi
          
          Q0n_new <- Q0n
          Q1n_new <- Q0n + tau
          
          ### CATE pseudooutcome
          psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
          
          nuS1 <- kernelMatrixS1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
          nuS2 <- kernelMatrixS2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
          
          ################################################################
          
          ### Compute betas
          betaS1 <- psi_new - nuS1
          if(!identical(S2,NULL)){
            betaS2 <- psi_new - nuS2
          } else {
            betaS2 <- rep(0,length(betaS1))
          }
          
          ### Compute alphas
          alphaS1 <- nuS1
          alphaS2 <- nuS2
          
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
        one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                                                betaS1=betaS1_list, betaS2=betaS2_list,
                                                                                W_S1=W_S1_list, W_S2=W_S2_list,
                                                                                K_S1=K_S1_list, K_S2=K_S2_list,
                                                                                kernelMatrix=kernelMatrix,
                                                                                VIM_method=VIM_method,
                                                                                W_dim=W_dim, n_MC=n_MC))
        
        ################################################################################
        ##### Compute the threshold using bootstrap
        ################################################################################
        
        # Compute the threshold estimate using bootstrap
        zeta_hat0 <- as.numeric(comp_zeta_hat_fast(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                   betaS1=betaS1_list, betaS2=betaS2_list,
                                                   W_S1=W_S1_list, W_S2=W_S2_list,
                                                   K_S1=K_S1_list, K_S2=K_S2_list,
                                                   kernelMatrix=kernelMatrix, 
                                                   n_boot=n_boot, alpha=alpha,
                                                   VIM_method=VIM_method,
                                                   W_dim=W_dim, n_MC=n_MC))
        
      }
      
      res0 <- c(one_step_RKHSnorm_squared0, zeta_hat0, mse0_gn, mse0_Q0n, mse0_Q1n, mse0_tau)
      mylist[[b]][i,] <- res0
    }
    
    #res[i,] <- res0
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(mylist)
  
}


# Function to compute the test of zero-importance
importance_test_prefit = function(S,test_variable,W_dim,n,n_sims,n_boot,alpha,n_MC,sigma,beta,alternative_type,VIM_method,nuisance_learner,sim_scenario,HPC_run){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=6))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","mse_gn","mse_Q0n","mse_Q1n","mse_tau")
  
  for(i in 1:n_sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    simulation_number <- (HPC_run-1) * n_sims + i
    
    # Simulate dataset A
    if (sim_scenario == "reduced"){
      dt_setA <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"/sim",simulation_number,"/dt_setA_sigma0_beta0_smooth.rds"))
    } else {
      dt_setA <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"_large/sim",simulation_number,"/dt_setA_sigma0_beta0_smooth.rds"))
    }
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    if (sim_scenario == "reduced"){
      dt_setB <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"/sim",simulation_number,"/dt_setB_sigma0_beta0_smooth.rds"))
    } else {
      dt_setB <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"_large/sim",simulation_number,"/dt_setB_sigma0_beta0_smooth.rds"))
    }
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    # Oracle nuisance parameters
    tau_0 <- c(tau_setA, tau_setB)
    pi_0 <- exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2))
    Q1_0 <- W$W1*W$W2+2*W$W2^2-W$W1 + tau_0
    Q0_0 <- W$W1*W$W2+2*W$W2^2-W$W1
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W)^2)/2
    
    if (VIM_method=="LOCO"){
      
      S1 <- S
      if (length(S1)>1){
        S2 <- S1[!S1==test_variable]
      } else {
        S2 <- NULL
      }
      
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
      
      n_setA=nrow(W_setA)
      n_setB=nrow(W_setB)
      
      if (sim_scenario == "reduced"){
        gn_modelA <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"/sim",simulation_number,"/gn_modelA_sigma0_beta0_smooth.rds"))
        gn_modelB <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"/sim",simulation_number,"/gn_modelB_sigma0_beta0_smooth.rds"))
        
        Qn_modelA <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"/sim",simulation_number,"/Qn_modelA_sigma0_beta0_smooth.rds"))
        Qn_modelB <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"/sim",simulation_number,"/Qn_modelB_sigma0_beta0_smooth.rds"))
      } else {
        gn_modelA <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"_large/sim",simulation_number,"/gn_modelA_sigma0_beta0_smooth.rds"))
        gn_modelB <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"_large/sim",simulation_number,"/gn_modelB_sigma0_beta0_smooth.rds"))
        
        Qn_modelA <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"_large/sim",simulation_number,"/Qn_modelA_sigma0_beta0_smooth.rds"))
        Qn_modelB <- readRDS(paste0("/home/pmorzywo/VIM/sim_data/n",n,"_large/sim",simulation_number,"/Qn_modelB_sigma0_beta0_smooth.rds"))
      }
      
      gn_setA <- predict(gn_modelB, new_data = W_setA)
      gn_setB <- predict(gn_modelA, new_data = W_setB)
      
      Qn_setA <- predict(Qn_modelB, new_data = data.frame(W=rbind(W_setA,W_setA),A=rep(c(0,1),each=n_setA)))
      Qn_setB <- predict(Qn_modelA, new_data = data.frame(W=rbind(W_setB,W_setB),A=rep(c(0,1),each=n_setB)))
      
      Q0n_setA = Qn_setA[1:n_setA]
      Q1n_setA = Qn_setA[(n_setA+1):(2*n_setA)]
      
      Q0n_setB = Qn_setB[1:n_setB]
      Q1n_setB = Qn_setB[(n_setB+1):(2*n_setB)]
      
      gn <- c(gn_setA, gn_setB)
      Q1n <- c(Q1n_setA, Q1n_setB)
      Q0n <- c(Q0n_setA, Q0n_setB)
      
      ### CATE pseudooutcome
      psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
      
      ################################################################################
      # Compute kappa
      ################################################################################
      
      # Construct the outcomes for the kernel ridge regression
      KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
      KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
      
      # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!setequal(S1,names(W))){
        
        klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
        lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
        
        K_S1 <- kernelMatrixS1
        W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
        
      } else {
        
        K_S1 <- diag(rep(1,n))
        W_S1 <- diag(rep(1,n))
        
      }
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        
        klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
        lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
        
        K_S2 <- kernelMatrixS2
        W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
        
      } else {
        
        K_S2 <- kernelMatrixS2
        W_S2 <- diag(rep(1,n))/n
        
      }
      
      # # KRLS test
      # cfS1_1 <- klrs_S1$model$coeffs
      # cfS1_2 <- W_S1 %*% KRR_outcome_S1
      # if(!identical(S2,NULL)){
      #   cfS2_1 <- klrs_S2$model$coeffs
      # }
      # cfS2_2 <- W_S2 %*% KRR_outcome_S2
      # print(head(cfS1_1))
      # print(head(cfS1_2))
      # if(!identical(S2,NULL)){
      #   print(head(cfS2_1))
      # }
      # print(head(cfS2_2))
      
      ################################################################################
      ##### Compute CATE nuisance parameter (\nu_n) (new)
      ################################################################################
      
      klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
      lambda_tau <- klrs_psi$lambda; print(lambda_tau)
      M <- chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n))))) 
      tau_n <- kernelMatrix %*% M %*% psi
      
      Q0n_new <- Q0n
      Q1n_new <- Q0n + tau_n
      
      ### CATE pseudooutcome
      psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
      
      nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        nuS2 <- kernelMatrixS2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
      } else {
        nuS2 <- rep(mean(psi_new), length(psi_new))
      }
      
      ################################################################################
      ##### Compute the the MSE for nuisance parameters
      ################################################################################
      
      mse0_gn <- mean((gn-pi_0)^2)
      mse0_Q0n <- mean((Q0n-Q0_0)^2)
      mse0_Q1n <- mean((Q1n-Q1_0)^2)
      mse0_tau <- mean((tau_n-tau_0)^2)
      
      ################################################################################
      ##### Compute alphas and betas
      ################################################################################
      
      ### Compute betas
      betaS1 <- psi_new - nuS1
      betaS2 <- psi_new - nuS2
      
      ### Compute alphas
      alphaS1 <- nuS1
      alphaS2 <- nuS2
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1, alphaS2=alphaS2,
                                                                              betaS1=betaS1, betaS2=betaS2,
                                                                              W_S1=W_S1, W_S2=W_S2,
                                                                              K_S1=K_S1, K_S2=K_S2,
                                                                              kernelMatrix=kernelMatrix,
                                                                              VIM_method=VIM_method,
                                                                              W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1, alphaS2=alphaS2,
                                            betaS1=betaS1, betaS2=betaS2,
                                            W_S1=W_S1, W_S2=W_S2,
                                            K_S1=K_S1, K_S2=K_S2,
                                            kernelMatrix=kernelMatrix,
                                            n_boot=n_boot, alpha=alpha,
                                            VIM_method=VIM_method,
                                            W_dim=W_dim, n_MC=n_MC))
      
    } else if (VIM_method=="Shapley"){
      
      ### Shapley -> Work in progress
      
      # Simulate the permutations
      my_list <- sample_permutations(S=S,n_MC=n_MC,test_variable=test_variable)
      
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
      
      for (j in 1:n_MC){
        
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
        
        nuisance_parameters_setA <- comp_nuisance_params_compatible(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        nuisance_parameters_setB <- comp_nuisance_params_compatible(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        
        gn_setA <- nuisance_parameters_setA$gn
        Q1n_setA <- nuisance_parameters_setA$Q1n
        Q0n_setA <- nuisance_parameters_setA$Q0n
        
        gn_setB <- nuisance_parameters_setB$gn
        Q1n_setB <- nuisance_parameters_setB$Q1n
        Q0n_setB <- nuisance_parameters_setB$Q0n
        
        gn <- c(gn_setA, gn_setB)
        Q1n <- c(Q1n_setA, Q1n_setB)
        Q0n <- c(Q0n_setA, Q0n_setB)
        
        ### CATE pseudooutcome
        psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
        
        ### Compute betas
        betaS1 <- psi - nuS1
        if(!identical(S2,NULL)){
          betaS2 <- psi - nuS2
        } else {
          betaS2 <- rep(0,length(betaS1))
        }
        
        ### Compute alphas
        alphaS1 <- nuS1
        alphaS2 <- nuS2
        
        # Compute conditional mean embedding (using kernel ridge regression)
        
        # Construct the outcomes for the kernel ridge regression
        KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
        KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
        
        # Run kernel ridge regression to compute the regularization parameter lambda
        klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, b=bandwidth)
        if(!identical(S2,NULL)){
          klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, b=bandwidth)
        } 
        
        # Setting parameter lambda for S1 and S2
        if(!setequal(S1,names(W))){
          lambda_S1 <- klrs_S1$lambda
        } else {
          lambda_S1 <- 0
        }
        #lambda_S1 <- klrs_S1$lambda
        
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
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                                              betaS1=betaS1_list, betaS2=betaS2_list,
                                                                              W_S1=W_S1_list, W_S2=W_S2_list,
                                                                              K_S1=K_S1_list, K_S2=K_S2_list,
                                                                              kernelMatrix=kernelMatrix,
                                                                              VIM_method=VIM_method,
                                                                              W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                            betaS1=betaS1_list, betaS2=betaS2_list,
                                            W_S1=W_S1_list, W_S2=W_S2_list,
                                            K_S1=K_S1_list, K_S2=K_S2_list,
                                            kernelMatrix=kernelMatrix,
                                            n_boot=n_boot, alpha=alpha,
                                            VIM_method=VIM_method,
                                            W_dim=W_dim, n_MC=n_MC))
      
    }
    
    res0 <- c(one_step_RKHSnorm_squared0, zeta_hat0, mse0_gn, mse0_Q0n, mse0_Q1n, mse0_tau)
    res[i,] <- res0
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(res)
  
}


# Function to compute zeta_hat via bootstrap
comp_zeta_hat = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,n_boot,alpha,VIM_method,W_dim,n_MC){
  
  n <- nrow(kernelMatrix)
  boot <- numeric(n_boot)
  
  # Compute the bootstrap
  #boot <- c()
  for (i in seq_len(n_boot)){
    
    # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
    wgt = c(rmultinom(1,n,rep(1/n,n))-1) / n
    
    if (VIM_method == "LOCO"){
      
      # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
      ### Compute betas W_S tilde
      betaS1tilde <- wgt * betaS1
      betaS2tilde <- wgt * betaS2
      
      ### Compute alphas tilde
      alphaS1tilde <- wgt * alphaS1
      alphaS2tilde <- wgt * alphaS2
      
      # Compute the matrix expression
      result <- matrix_expression(alphaS1=alphaS1tilde, alphaS1prime=alphaS1tilde,
                                  alphaS2=alphaS2tilde, alphaS2prime=alphaS2tilde,
                                  betaS1=betaS1tilde, betaS1prime=betaS1tilde,
                                  betaS2=betaS2tilde, betaS2prime=betaS2tilde,
                                  W_S1=W_S1, W_S1prime=W_S1,
                                  W_S2=W_S2, W_S2prime=W_S2,
                                  K_S1=K_S1, K_S1prime=K_S1,
                                  K_S2=K_S2, K_S2prime=K_S2,
                                  kernelMatrix=kernelMatrix)
      
    } else if (VIM_method == "Shapley"){
      
      # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
      alphaS1tilde <- c()
      alphaS2tilde <- c()
      betaS1tilde <- c()
      betaS2tilde <- c()
      
      
      for (k in 1:n_MC){
        
        ### Compute alphas tilde
        alphaS1tilde[[k]] <- wgt * alphaS1[[k]]
        alphaS2tilde[[k]] <- wgt * alphaS2[[k]]
        
        ### Compute betas W_S tilde
        betaS1tilde[[k]] <- wgt * betaS1[[k]]
        betaS2tilde[[k]] <- wgt * betaS2[[k]]
        
      }
      
      result <- 0
      
      for (i in 1:n_MC){
        for (j in 1:n_MC){
          result <- result + matrix_expression(alphaS1=alphaS1tilde[[i]], alphaS1prime=alphaS1tilde[[j]],
                                               alphaS2=alphaS2tilde[[i]], alphaS2prime=alphaS2tilde[[j]],
                                               betaS1=betaS1tilde[[i]], betaS1prime=betaS1tilde[[j]],
                                               betaS2=betaS2tilde[[i]], betaS2prime=betaS2tilde[[j]],
                                               W_S1=W_S1[[i]], W_S1prime=W_S1[[j]],
                                               W_S2=W_S2[[i]], W_S2prime=W_S2[[j]],
                                               K_S1=K_S1[[i]], K_S1prime=K_S1[[j]],
                                               K_S2=K_S2[[i]], K_S2prime=K_S2[[j]],
                                               kernelMatrix=kernelMatrix)
          
        }
      }
      
      result <- result / (factorial(W_dim))^2 
      
    }
    
    boot[i] <- result * n 
    
  }
  
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  return(zeta_hat)
}


# Function to compute zeta_hat via bootstrap
# Use matrix multiplication instead of a for loop to speed up the computation
comp_zeta_hat_fast = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,n_boot,alpha,VIM_method,W_dim,n_MC){
  
  n <- nrow(kernelMatrix)
  boot <- numeric(n_boot)
  
  # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
  wgt = matrix(c(rmultinom(n_boot,n,rep(1/n,n))-1) / n, nrow = n)
  
  if (VIM_method == "LOCO"){
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    ### Compute betas W_S tilde
    
    betaS1tilde <- wgt * as.vector(betaS1)
    betaS2tilde <- wgt * as.vector(betaS2)
    
    ### Compute alphas tilde
    alphaS1tilde <- wgt * as.vector(alphaS1)
    alphaS2tilde <- wgt * as.vector(alphaS2)
    
    # Compute the matrix expression
    result <- matrix_expression(alphaS1=alphaS1tilde, alphaS1prime=alphaS1tilde,
                                alphaS2=alphaS2tilde, alphaS2prime=alphaS2tilde,
                                betaS1=betaS1tilde, betaS1prime=betaS1tilde,
                                betaS2=betaS2tilde, betaS2prime=betaS2tilde,
                                W_S1=W_S1, W_S1prime=W_S1,
                                W_S2=W_S2, W_S2prime=W_S2,
                                K_S1=K_S1, K_S1prime=K_S1,
                                K_S2=K_S2, K_S2prime=K_S2,
                                kernelMatrix=kernelMatrix)
    
  } else if (VIM_method == "Shapley"){
    
    # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
    alphaS1tilde <- c()
    alphaS2tilde <- c()
    betaS1tilde <- c()
    betaS2tilde <- c()
    
    for (k in 1:n_MC){
      
      ### Compute alphas tilde
      alphaS1tilde[[k]] <- wgt * as.vector(alphaS1[[k]])
      alphaS2tilde[[k]] <- wgt * as.vector(alphaS2[[k]])
      
      ### Compute betas W_S tilde
      betaS1tilde[[k]] <- wgt * as.vector(betaS1[[k]])
      betaS2tilde[[k]] <- wgt * as.vector(betaS2[[k]])
      
    }
    
    result <- 0
    
    for (i in 1:n_MC){
      for (j in 1:n_MC){
        
        result <- result + matrix_expression(alphaS1=alphaS1tilde[[i]], alphaS1prime=alphaS1tilde[[j]],
                                             alphaS2=alphaS2tilde[[i]], alphaS2prime=alphaS2tilde[[j]],
                                             betaS1=betaS1tilde[[i]], betaS1prime=betaS1tilde[[j]],
                                             betaS2=betaS2tilde[[i]], betaS2prime=betaS2tilde[[j]],
                                             W_S1=W_S1[[i]], W_S1prime=W_S1[[j]],
                                             W_S2=W_S2[[i]], W_S2prime=W_S2[[j]],
                                             K_S1=K_S1[[i]], K_S1prime=K_S1[[j]],
                                             K_S2=K_S2[[i]], K_S2prime=K_S2[[j]],
                                             kernelMatrix=kernelMatrix)
        
      }
    }
    
    result <- result / (factorial(W_dim))^2
    
  }
  
  boot <- diag(result) * n 
  
  # Compute the threshold estimate
  zeta_hat <- quantile(boot, 1-alpha)
  return(zeta_hat)
  
}


# Function to compute the test of zero-importance
importance_test = function(S,test_variable,W_dim,n,n_sims,n_boot,alpha,n_MC,sigma,beta,alternative_type,VIM_method,nuisance_learner,sim_scenario){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=6))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","mse_gn","mse_Q0n","mse_Q1n","mse_tau")
  
  for(i in 1:n_sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    res0 <- numeric(6)
    
    # Simulate dataset A
    dt_setA <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    tau_setA <- dt_setA$tau
    
    # Simulate dataset B
    dt_setB <- sim.data.pm(n=n/2, sigma=sigma, beta=beta, alternative_type=alternative_type, sim_scenario=sim_scenario)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    tau_setB <- dt_setB$tau
    
    # Combine datasets
    W <- rbind(W_setA, W_setB)
    A <- c(A_setA, A_setB)
    Y <- c(Y_setA, Y_setB)
    
    # Oracle nuisance parameters
    tau_0 <- c(tau_setA, tau_setB)
    pi_0 <- exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2))
    Q1_0 <- W$W1*W$W2+2*W$W2^2-W$W1 + tau_0
    Q0_0 <- W$W1*W$W2+2*W$W2^2-W$W1
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W)^2)/2
    
    if (VIM_method=="LOCO"){
      
      S1 <- S
      if (length(S1)>1){
        S2 <- S1[!S1==test_variable]
      } else {
        S2 <- NULL
      }
      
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
      
      nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
      nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
      
      gn_setA <- nuisance_parameters_setA$gn
      Q1n_setA <- nuisance_parameters_setA$Q1n
      Q0n_setA <- nuisance_parameters_setA$Q0n
      
      gn_setB <- nuisance_parameters_setB$gn
      Q1n_setB <- nuisance_parameters_setB$Q1n
      Q0n_setB <- nuisance_parameters_setB$Q0n
      
      gn <- c(gn_setA, gn_setB)
      Q1n <- c(Q1n_setA, Q1n_setB)
      Q0n <- c(Q0n_setA, Q0n_setB)
      
      ### CATE pseudooutcome
      psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
      
      ################################################################################
      # Compute kappa
      ################################################################################
      
      # Construct the outcomes for the kernel ridge regression
      KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
      KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
      
      # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!setequal(S1,names(W))){
        
        #klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
        #lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
        lambda_S1 <- 1
        
        K_S1 <- kernelMatrixS1
        #W_S1 <- chol2inv(chol((K_S1 + lambda_S1 * diag(rep(1,n)))))
        W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
        
        
      } else {
        
        K_S1 <- diag(rep(1,n))
        W_S1 <- diag(rep(1,n))
        
      }
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        
        #klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
        #lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
        lambda_S2 <- 1
        
        K_S2 <- kernelMatrixS2
        #W_S2 <- chol2inv(chol((K_S2 + lambda_S2 * diag(rep(1,n)))))
        W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
        
      } else {
        
        K_S2 <- kernelMatrixS2
        W_S2 <- diag(rep(1,n))/n
        
      }
      
      # KRLS test
      # cfS1_1 <- klrs_S1$model$coeffs
      # cfS1_2 <- W_S1 %*% KRR_outcome_S1
      # if(!identical(S2,NULL)){
      #   cfS2_1 <- klrs_S2$model$coeffs
      # }
      # cfS2_2 <- W_S2 %*% KRR_outcome_S2
      # print(head(cfS1_1))
      # print(head(cfS1_2))
      # if(!identical(S2,NULL)){
      #   print(head(cfS2_1))
      # }
      # print(head(cfS2_2))
      
      ################################################################################
      ##### Compute CATE nuisance parameter (\nu_n) (new)
      ################################################################################
      
      #klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
      #lambda_tau <- klrs_psi$lambda; print(lambda_tau)
      lambda_tau <- 1
      
      #M <-  chol2inv(chol((kernelMatrix + lambda_tau * diag(rep(1,n)))))
      M <-  chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n)))))
      
      tau_n <- kernelMatrix %*% M %*% psi
      
      Q0n_new <- Q0n
      Q1n_new <- Q0n + tau_n
      
      ### CATE pseudooutcome
      psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
      
      nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
      
      # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
      if(!identical(S2,NULL)){
        nuS2 <- K_S2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
      } else {
        nuS2 <- rep(mean(psi_new), length(psi_new))
      }
      
      ################################################################################
      ##### Compute the the MSE for nuisance parameters
      ################################################################################
      
      mse0_gn <- mean((gn-pi_0)^2)
      mse0_Q0n <- mean((Q0n-Q0_0)^2)
      mse0_Q1n <- mean((Q1n-Q1_0)^2)
      mse0_tau <- mean((tau_n-tau_0)^2)
      
      ################################################################################
      ##### Compute alphas and betas
      ################################################################################
      
      ### Compute betas
      betaS1 <- psi_new - nuS1
      betaS2 <- psi_new - nuS2
      
      ### Compute alphas
      alphaS1 <- nuS1
      alphaS2 <- nuS2
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1, alphaS2=alphaS2,
                                                                              betaS1=betaS1, betaS2=betaS2,
                                                                              W_S1=W_S1, W_S2=W_S2, 
                                                                              K_S1=K_S1, K_S2=K_S2,
                                                                              kernelMatrix=kernelMatrix,
                                                                              VIM_method=VIM_method, 
                                                                              W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- as.numeric(comp_zeta_hat_fast(alphaS1=alphaS1, alphaS2=alphaS2,
                                                 betaS1=betaS1, betaS2=betaS2,
                                                 W_S1=W_S1, W_S2=W_S2,
                                                 K_S1=K_S1, K_S2=K_S2,
                                                 kernelMatrix=kernelMatrix,
                                                 n_boot=n_boot, alpha=alpha,
                                                 VIM_method=VIM_method,
                                                 W_dim=W_dim, n_MC=n_MC))
      
    } else if (VIM_method=="Shapley"){
      
      ### Shapley -> Work in progress
      
      # Simulate the permutations
      my_list <- sample_permutations(S=S,n_MC=n_MC,test_variable=test_variable)
      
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
      
      for (j in 1:n_MC){
        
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
        
        nuisance_parameters_setA <- comp_nuisance_params(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        nuisance_parameters_setB <- comp_nuisance_params(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,nuisance_learner=nuisance_learner)
        
        gn_setA <- nuisance_parameters_setA$gn
        Q1n_setA <- nuisance_parameters_setA$Q1n
        Q0n_setA <- nuisance_parameters_setA$Q0n
        
        gn_setB <- nuisance_parameters_setB$gn
        Q1n_setB <- nuisance_parameters_setB$Q1n
        Q0n_setB <- nuisance_parameters_setB$Q0n
        
        gn <- c(gn_setA, gn_setB)
        Q1n <- c(Q1n_setA, Q1n_setB)
        Q0n <- c(Q0n_setA, Q0n_setB)
        
        ### CATE pseudooutcome
        psi <- A/gn * (Y - Q1n) - (1-A)/(1-gn) * (Y - Q0n) + Q1n - Q0n
        
        ################################################################################
        # Compute kappa
        ################################################################################
        
        # Construct the outcomes for the kernel ridge regression
        KRR_outcome_S1 <- kernelMatrixS1 %*% rep(1/n,n)
        KRR_outcome_S2 <- kernelMatrixS2 %*% rep(1/n,n)
        
        # Compute kernel ridge regression unless S1 is full vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!setequal(S1,names(W))){
          
          #klrs_S1 <- cv_klrs(x = S1_vars, y = KRR_outcome_S1, k_folds = 5, weights=rep(1,length(KRR_outcome_S1)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S1 <- klrs_S1$lambda; print(lambda_S1)
          lambda_S1 <- 1
          
          K_S1 <- kernelMatrixS1
          W_S1 <- chol2inv(chol((K_S1 + sqrt(log(n)/n) * lambda_S1 * diag(rep(1,n)))))
          
        } else {
          
          K_S1 <- diag(rep(1,n))
          W_S1 <- diag(rep(1,n))
          
        }
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          
          #klrs_S2 <- cv_klrs(x = S2_vars, y = KRR_outcome_S2, k_folds = 5, weights=rep(1,length(KRR_outcome_S2)), b=bandwidth, lambda_range = 10^(seq(0, 2, 0.5)))
          #lambda_S2 <- klrs_S2$lambda; print(lambda_S2)
          lambda_S2 <- 1
          
          K_S2 <- kernelMatrixS2
          W_S2 <- chol2inv(chol((K_S2 + sqrt(log(n)/n) * lambda_S2 * diag(rep(1,n)))))
          
        } else {
          
          K_S2 <- kernelMatrixS2
          W_S2 <- diag(rep(1,n))/n
          
        }
        
        ################################################################################
        ##### Compute CATE nuisance parameter (\nu_n) 
        ################################################################################
        
        #klrs_psi <- cv_klrs(x = W, y = psi, k_folds = 5, weights= rep(1,length(psi)), b=bandwidth, lambda_range = 10^(seq(0, 3, 0.5)))
        #lambda_tau <- klrs_psi$lambda
        lambda_tau <- 1
        M <-  chol2inv(chol((kernelMatrix + sqrt(log(n)/n) * lambda_tau * diag(rep(1,n)))))
        tau_n <- kernelMatrix %*% M %*% psi
        
        Q0n_new <- Q0n
        Q1n_new <- Q0n + tau_n
        
        ### CATE pseudooutcome
        psi_new <- A/gn * (Y - Q1n_new) - (1-A)/(1-gn) * (Y - Q0n_new) + Q1n_new - Q0n_new
        
        nuS1 <- K_S1 %*% W_S1 %*% kernelMatrix %*% M %*% psi_new
        
        # Compute kernel ridge regression unless S2 is empty vector of covariates (in this case the estimator simplifies and no need to perform KRR)
        if(!identical(S2,NULL)){
          nuS2 <- K_S2 %*% W_S2 %*% kernelMatrix %*% M %*% psi_new
        } else {
          nuS2 <- rep(mean(psi_new), length(psi_new))
        }
        
        ################################################################################
        ##### Compute the the MSE for nuisance parameters
        ################################################################################
        
        mse0_gn <- mean((gn-pi_0)^2)
        mse0_Q0n <- mean((Q0n-Q0_0)^2)
        mse0_Q1n <- mean((Q1n-Q1_0)^2)
        mse0_tau <- mean((tau_n-tau_0)^2)
        
        ### Compute betas
        betaS1 <- psi_new - nuS1
        betaS2 <- psi_new - nuS2
        
        ### Compute alphas
        alphaS1 <- nuS1
        alphaS2 <- nuS2
        
        alphaS1_list[[j]] <- alphaS1
        alphaS2_list[[j]] <- alphaS2
        
        betaS1_list[[j]] <- betaS1
        betaS2_list[[j]] <- betaS2
        
        K_S1_list[[j]] <- K_S1
        K_S2_list[[j]] <- K_S2
        
        W_S1_list[[j]] <- W_S1
        W_S2_list[[j]] <- W_S2
        
      }
      
      ################################################################################
      ##### Compute the squared RKHS norm of the one-step estimator
      ################################################################################
      
      # Compute the RKHS norm of the one-step estimator
      one_step_RKHSnorm_squared0 <- as.numeric(comp_one_step_RKHSnorm_squared(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                                              betaS1=betaS1_list, betaS2=betaS2_list,
                                                                              W_S1=W_S1_list, W_S2=W_S2_list,
                                                                              K_S1=K_S1_list, K_S2=K_S2_list,
                                                                              kernelMatrix=kernelMatrix,
                                                                              VIM_method=VIM_method,
                                                                              W_dim=W_dim, n_MC=n_MC))
      
      ################################################################################
      ##### Compute the threshold using bootstrap
      ################################################################################
      
      # Compute the threshold estimate using bootstrap
      zeta_hat0 <- as.numeric(comp_zeta_hat_fast(alphaS1=alphaS1_list, alphaS2=alphaS2_list,
                                                 betaS1=betaS1_list, betaS2=betaS2_list,
                                                 W_S1=W_S1_list, W_S2=W_S2_list,
                                                 K_S1=K_S1_list, K_S2=K_S2_list,
                                                 kernelMatrix=kernelMatrix,
                                                 n_boot=n_boot, alpha=alpha,
                                                 VIM_method=VIM_method,
                                                 W_dim=W_dim, n_MC=n_MC))
      
    }
    
    res0 <- c(one_step_RKHSnorm_squared0, zeta_hat0, mse0_gn, mse0_Q0n, mse0_Q1n, mse0_tau)
    
    
    res[i,] <- res0
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(res)
  
}

