library(hal9001)
library(KRLS)
library(KRLS2)
library(SuperLearner)
library(ranger)
library(foreach)
library(doParallel)

### Function to compute nuisance parameters using ranger
comp_nuisance_params_ranger = function(Y,A,W,newW,S1,S2){
  
  S1_train <- W[names(W) %in% S1]; print(head(S1_train))
  S2_train <- W[names(W) %in% S2]; print(head(S2_train))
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
  
  n_train <- nrow(W)
  n_trainA <- nrow(W_trainA)
  n_trainB <- nrow(W_trainB)
  n_val <- nrow(newW)
  
  # Estimate the propensity score
  gn_model = ranger(y=A,x=W)
  gn_val = predict(gn_model, newW)$predict
  # Compute the oracle propensity score
  #gn_val = exp(-0.4*newW$W1+0.1*newW$W1*newW$W2)/(1+exp(-0.4*newW$W1+0.1*newW$W1*newW$W2))
  
  # Estimate outcome regressions
  Qn_modelA = ranger(y=Y_trainA,x=data.frame(W=W_trainA,A=A_trainA))
  Qn_modelB = ranger(y=Y_trainB,x=data.frame(W=W_trainB,A=A_trainB))
  Qn_model = ranger(y=Y,x=data.frame(W=W,A=A))
  
  Qn_trainA = predict(Qn_modelB, data.frame(W=rbind(W_trainA,W_trainA),A=rep(c(0,1),each=n_trainA)))$predict
  Q0n_trainA = Qn_trainA[1:n_trainA]
  Q1n_trainA = Qn_trainA[(n_trainA+1):(2*n_trainA)]
  
  Qn_trainB = predict(Qn_modelA, data.frame(W=rbind(W_trainB,W_trainB),A=rep(c(0,1),each=n_trainB)))$predict
  Q0n_trainB = Qn_trainB[1:n_trainB]
  Q1n_trainB = Qn_trainB[(n_trainB+1):(2*n_trainB)]
  
  Qn_val = predict(Qn_model, data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)))$predict
  Q0n_val = Qn_val[1:n_val]
  Q1n_val = Qn_val[(n_val+1):(2*n_val)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_trainA <- Q1n_trainA - Q0n_trainA
  Tn_trainB <- Q1n_trainB - Q0n_trainB
  Tn_train <- c(Tn_trainA, Tn_trainB)
  Tn_val <- Q1n_val - Q0n_val
  
  if(!setequal(S1,names(W))){
    nuS1_val = predict(ranger(y=Tn_train,x=rbind(S1_trainA,S1_trainB)), S1_val)$predict
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,NULL)){
    nuS2_val = predict(ranger(y=Tn_train,x=rbind(S2_trainA,S2_trainB)), S2_val)$predict
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
  }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

### Function to compute nuisance parameters using HAL
comp_nuisance_params_HAL = function(Y,A,W,newW,S1,S2){
  
  # Set the max_degree k for HAL
  k <- 2
  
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
  
  S1_trainA <- S1_train[ind,] 
  S1_trainB <- S1_train[!ind,]
  
  S2_trainA <- S2_train[ind,] 
  S2_trainB <- S2_train[!ind,]
  
  n_train=nrow(W)
  n_trainA=nrow(W_trainA)
  n_trainB=nrow(W_trainB)
  n_val=nrow(newW)
  
  # Estimate the propensity score
  gn_model <- fit_hal(Y=A,X=W, family = "binomial", max_degree = k)
  gn_val <- predict(gn_model, new_data = newW)
  
  # Estimate outcome regressions
  Qn_modelA <- fit_hal(Y=Y_trainA,X=data.frame(W=W_trainA,A=A_trainA), max_degree = k)
  Qn_modelB <- fit_hal(Y=Y_trainB,X=data.frame(W=W_trainB,A=A_trainB), max_degree = k)
  Qn_model <- fit_hal(Y=Y,X=data.frame(W=W,A=A), max_degree = k)
  
  Qn_trainA <- predict(Qn_modelB, new_data = data.frame(W=rbind(W_trainA,W_trainA),A=rep(c(0,1),each=n_trainA)))
  Q0n_trainA = Qn_trainA[1:n_trainA]
  Q1n_trainA = Qn_trainA[(n_trainA+1):(2*n_trainA)]
  
  Qn_trainB <- predict(Qn_modelA, new_data = data.frame(W=rbind(W_trainB,W_trainB),A=rep(c(0,1),each=n_trainB)))
  Q0n_trainB = Qn_trainB[1:n_trainB]
  Q1n_trainB = Qn_trainB[(n_trainB+1):(2*n_trainB)]
  
  Qn_val <- predict(Qn_model, new_data = data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)))
  Q0n_val = Qn_val[1:n_val]
  Q1n_val = Qn_val[(n_val+1):(2*n_val)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_trainA <- Q1n_trainA - Q0n_trainA
  Tn_trainB <- Q1n_trainB - Q0n_trainB
  Tn_train <- c(Tn_trainA, Tn_trainB)
  Tn_val <- Q1n_val - Q0n_val
  
  if(!setequal(S1,names(W))){
    #nuS1_model <- fit_hal(Y=Tn_train,X=rbind(S1_trainA,S1_trainB), max_degree = k)
    #nuS1_val <- predict(nuS1_model, new_data = S1_val)
    nuS1_val = predict(ranger(y=Tn_train,x=rbind(S1_trainA,S1_trainB)), S1_val)$predict
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,NULL)){
    #nuS2_model <- fit_hal(Y=Tn_train,X=rbind(S2_trainA,S2_trainB), max_degree = k)
    #nuS2_val <- predict(nuS2_model, new_data = S2_val)
    nuS2_val = predict(ranger(y=Tn_train,x=rbind(S2_trainA,S2_trainB)), S2_val)$predict
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
  }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

### Function to compute nuisance parameters using SuperLearner
comp_nuisance_params_SL = function(Y,A,W,newW,S1,S2,SL.library=NULL){
  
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

  S1_trainA <- S1_train[ind,] 
  S1_trainB <- S1_train[!ind,]
  
  S2_trainA <- S2_train[ind,] 
  S2_trainB <- S2_train[!ind,]
  
  n_train=nrow(W)
  n_trainA=nrow(W_trainA)
  n_trainB=nrow(W_trainB)
  n_val=nrow(newW)
  
  # Estimate the propensity score
  gn_model = SuperLearner(Y=A,X=W,SL.library=SL.library,family='binomial',cvControl = list(V = 2))
  gn_val = as.vector(predict(gn_model, newdata = newW, onlySL = TRUE)$pred)
  # Compute the oracle propensity score
  #gn_val = exp(-0.4*newW$W1+0.1*newW$W1*newW$W2)/(1+exp(-0.4*newW$W1+0.1*newW$W1*newW$W2))
  
  # Estimate outcome regressions
  Qn_modelA <- SuperLearner(Y=Y_trainA,X=data.frame(W=W_trainA,A=A_trainA),SL.library=SL.library, cvControl = list(V = 2))
  Qn_modelB <- SuperLearner(Y=Y_trainB,X=data.frame(W=W_trainB,A=A_trainB),SL.library=SL.library, cvControl = list(V = 2))
  Qn_model <- SuperLearner(Y=Y,X=data.frame(W=W,A=A),SL.library=SL.library, cvControl = list(V = 2))

  Qn_trainA <- as.vector(predict(Qn_modelB, newdata = data.frame(W=rbind(W_trainA,W_trainA),A=rep(c(0,1),each=n_trainA)), onlySL = TRUE)$pred)
  Q0n_trainA = Qn_trainA[1:n_trainA]
  Q1n_trainA = Qn_trainA[(n_trainA+1):(2*n_trainA)]

  Qn_trainB <- as.vector(predict(Qn_modelA, newdata = data.frame(W=rbind(W_trainB,W_trainB),A=rep(c(0,1),each=n_trainB)), onlySL = TRUE)$pred)
  Q0n_trainB = Qn_trainB[1:n_trainB]
  Q1n_trainB = Qn_trainB[(n_trainB+1):(2*n_trainB)]

  Qn_val <- as.vector(predict(Qn_model, newdata = data.frame(W=rbind(newW,newW),A=rep(c(0,1),each=n_val)), onlySL = TRUE)$pred)
  Q0n_val = Qn_val[1:n_val]
  Q1n_val = Qn_val[(n_val+1):(2*n_val)]
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_trainA <- Q1n_trainA - Q0n_trainA
  Tn_trainB <- Q1n_trainB - Q0n_trainB
  Tn_train <- c(Tn_trainA, Tn_trainB)
  Tn_val <- Q1n_val - Q0n_val
  
  if(!setequal(S1,names(W))){
    #nuS1_model <- SuperLearner(Y=Tn_train,X=rbind(S1_trainA,S1_trainB),SL.library=SL.library,cvControl = list(V = 5))
    #nuS1_val <- as.vector(predict(nuS1_model, newdata = S1_val, onlySL = TRUE)$pred)
    nuS1_val = predict(ranger(y=Tn_train,x=rbind(S1_trainA,S1_trainB)), S1_val)$predict
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,NULL)){
    #nuS2_model <- SuperLearner(Y=Tn_train,X=rbind(S2_trainA,S2_trainB),SL.library=SL.library,cvControl = list(V = 5))
    #nuS2_val <- as.vector(predict(nuS2_model, newdata = S2_val, onlySL = TRUE)$pred)
    nuS2_val = predict(ranger(y=Tn_train,x=rbind(S2_trainA,S2_trainB)), S2_val)$predict
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
    }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

### Function to compute oracle nuisance parameters
comp_nuisance_params_oracle_pm = function(Y,A,W,newW,S1,S2,beta){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n=length(A)
  
  # Oracle propensity score
  #gn_val = exp(-0.4*newW$W1+0.1*newW$W1*newW$W2)/(1+exp(-0.4*newW$W1+0.1*newW$W1*newW$W2))
  gn_model = ranger(y=A,x=W)
  gn_val = predict(gn_model, newW)$predict
  
  # Oracle outcome regressions
  f = function(W2,W3,W4,W5){(W2^2 + W3 - 2*W3*W4 + 4*(W5))/5}
  
  tau_train <- beta * W$W1 + f(W$W2,W$W3,W$W4,W$W5) 
  tau_val <- beta * newW$W1 + f(newW$W2,newW$W3,newW$W4,newW$W5) 
  
  Q1n_train <- W$W1*W$W2+2*W$W2^2-W$W1 + tau_train
  Q1n_val <- newW$W1*newW$W2+2*newW$W2^2-newW$W1 + tau_val
  
  Q0n_train <- W$W1*W$W2+2*W$W2^2-W$W1
  Q0n_val <- newW$W1*newW$W2+2*newW$W2^2-newW$W1
  
  # Compute CATE nuisance parameter (\nu_n)
  Tn_train <- Q1n_train - Q0n_train
  Tn_val <- Q1n_val - Q0n_val
  
  if(!setequal(S1,names(W))){
    nuS1_val = predict(ranger(y=Tn_train,x=S1_train), S1_val)$predict
  } else {
    nuS1_val = Tn_val
  }
  
  if(!identical(S2,NULL)){
    nuS2_val = predict(ranger(y=Tn_train,x=S2_train), S2_val)$predict
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
  }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
}

### Function to compute oracle nuisance parameters
comp_nuisance_params_oracle = function(Y,A,W,newW,S1,S2,sim.num){
  
  S1_train <- W[names(W) %in% S1]
  S2_train <- W[names(W) %in% S2]
  S1_val <- newW[names(newW) %in% S1]
  S2_val <- newW[names(newW) %in% S2]
  
  n=length(A)
  
  # Oracle propensity score
  gn_val = rep(g0(newW),n)
  
  # Oracle outcome regressions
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
  
  if(!identical(S2,NULL)){
    nuS2_val = predict(ranger(y=Tn_train,x=S2_train), S2_val)$predict
  } else {
    nuS2_val = rep(mean(Tn_val),length(Tn_val))
  }
  
  my_list <- list(gn = gn_val,Q0n = Q0n_val,Q1n = Q1n_val,nuS1 = nuS1_val,nuS2 = nuS2_val)
  return(my_list)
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
  
  one_step_RKHSnorm_squared <- (term_S1_S1 + term_S2_S2 - 2 * term_S1_S2) / n^2 
  
  remainder1 <- (t(alphaS1) %*% kernelMatrix %*% alphaS1 + t(alphaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S1 %*% K_S1 %*% alphaS1 - 2 * t(alphaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS1) / n^2
  remainder2 <- (t(alphaS2) %*% kernelMatrix %*% alphaS2 + t(alphaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% W_S2 %*% K_S2 %*% alphaS2 - 2 * t(alphaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS2) / n^2
  remainder3 <- (t(alphaS1) %*% kernelMatrix %*% alphaS2 + t(alphaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% W_S2 %*% K_S2 %*% alphaS2 - t(alphaS1) %*% t(K_S1) %*% W_S1 %*% kernelMatrix %*% alphaS2 - t(alphaS2) %*% t(K_S2) %*% W_S2 %*% kernelMatrix %*% alphaS1) / n^2
  remainder <- remainder1 + remainder2 + remainder3
  #print(remainder)
  
  mylist <- list(one_step_RKHSnorm_squared=one_step_RKHSnorm_squared,remainder=remainder)
  return(mylist)
  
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
    
    boot <- c( boot, (term_S1tilde_S1tilde + term_S2tilde_S2tilde - 2 * term_S1tilde_S2tilde) * n) 
  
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
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","remainder")
  
  for(i in 1:n.sims){
    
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
    bandwidth <- median(dist(W_train)^2)/2  

    ################################################################################
    ##### Compute nuisance parameters and pseudooutcome
    ################################################################################
    
    #SL.library=c('SL.ranger','SL.earth','SL.glmnet','SL.gam','SL.glm','SL.hal9001')
    nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2)
    #nuisance_parameters <- comp_nuisance_params_SL(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,SL.library=SL.library)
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
    kernelMatrix_val <- KRLS::gausskernel(W_val,sigma=bandwidth)
    kernelMatrixS1_val <- KRLS::gausskernel(S1_val,sigma=bandwidth)
    kernelMatrixS2_val <- KRLS::gausskernel(S2_val,sigma=bandwidth)
    
    Y_S1 <- kernelMatrixS1_val %*% rep(1/n,n)
    Y_S2 <- kernelMatrixS2_val %*% rep(1/n,n)
    
    klrs_S1 <- cv_klrs(x = S1_val, y = Y_S1, k_folds = 5, b=bandwidth)
    klrs_S2 <- cv_klrs(x = S2_val, y = Y_S2, k_folds = 5, b=bandwidth)

    if(!setequal(S1,names(W_train))){
      lambda_S1 <- klrs_S1$lambda
    } else {
      lambda_S1 <- 0
    }
    lambda_S2 <- klrs_S2$lambda

    W_S1_val <- chol2inv(chol((kernelMatrixS1_val + lambda_S1 * diag(rep(1,n)))))
    W_S2_val <- chol2inv(chol((kernelMatrixS2_val + lambda_S2 * diag(rep(1,n)))))
    
    # Compute the RKHS norm of the one-step estimator
    output_list <- comp_one_step_RKHSnorm_squared(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val)
    
    one_step_RKHSnorm_squared0 <-  as.numeric(output_list$one_step_RKHSnorm_squared)
    remainder0 <-  as.numeric(output_list$remainder)
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val,n.boot=n.boot,alpha=alpha))
    
    res[i,] <-c(one_step_RKHSnorm_squared0,zeta_hat0,remainder0)
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
  }
  
  return(res)
  
}

# Function to compute the test of zero-importance on HPC
test_gamma_HPC_crossfit = function(S1,S2,n,n.sims,sim.num,n.boot,alpha){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=3))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","remainder")
  
  for(i in 1:n.sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    # Simulate the data from the chosen simulation scenario
    Qbar = sim.funs[[sim.num]][[1]]
    sim.data = sim.funs[[sim.num]][[2]]
    
    # Simulate dataset A
    dt_setA <- sim.data(n/2)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    
    # Simulate test dataset
    dt_setB <- sim.data(n/2)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    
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
    
    nuisance_parameters_setA <- comp_nuisance_params_ranger(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2)
    nuisance_parameters_setB <- comp_nuisance_params_ranger(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2)
    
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
    kernelMatrix <- KRLS::gausskernel(W_val,sigma=bandwidth)
    kernelMatrixS1 <- KRLS::gausskernel(S1_vars,sigma=bandwidth)
    kernelMatrixS2 <- KRLS::gausskernel(S2_vars,sigma=bandwidth)
    
    Y_S1 <- kernelMatrixS1 %*% rep(1/n,n)
    Y_S2 <- kernelMatrixS2 %*% rep(1/n,n)
    
    klrs_S1 <- cv_klrs(x = S1_vars, y = Y_S1, k_folds = 5, b=bandwidth)
    klrs_S2 <- cv_klrs(x = S2_vars, y = Y_S2, k_folds = 5, b=bandwidth)
    
    if(!setequal(S1,names(W))){
      lambda_S1 <- klrs_S1$lambda
    } else {
      lambda_S1 <- 0
    }
    lambda_S2 <- klrs_S2$lambda
    
    W_S1 <- chol2inv(chol((kernelMatrixS1 + lambda_S1 * diag(rep(1,n)))))
    W_S2 <- chol2inv(chol((kernelMatrixS2 + lambda_S2 * diag(rep(1,n)))))
    
    # Compute the RKHS norm of the one-step estimator
    output_list <- comp_one_step_RKHSnorm_squared(alphaS1=alphaS1,alphaS2=alphaS2,betaS1=betaS1,betaS2=betaS2,W_S1=W_S1,W_S2=W_S2,K_S1=kernelMatrixS1,K_S2=kernelMatrixS2,kernelMatrix=kernelMatrix)
    
    one_step_RKHSnorm_squared0 <-  as.numeric(output_list$one_step_RKHSnorm_squared)
    remainder0 <-  as.numeric(output_list$remainder)
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1,alphaS2=alphaS2,betaS1=betaS1,betaS2=betaS2,W_S1=W_S1,W_S2=W_S2,K_S1=kernelMatrixS1,K_S2=kernelMatrixS2,kernelMatrix=kernelMatrix,n.boot=n.boot,alpha=alpha))
    
    res[i,] <-c(one_step_RKHSnorm_squared0,zeta_hat0,remainder0)
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
  }
  
  return(res)
  
}

# Function to compute the test of zero-importance on HPC
test_gamma_HPC_pm = function(S1,S2,n,n.sims,n.boot,alpha,W.dim,sigma,beta,alternative.type){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=3))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","remainder")
  
  for(i in 1:n.sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()

    # Simulate train dataset
    dt_train <- sim.data.pm(n=n, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_train <- dt_train$W
    A_train <- dt_train$A
    Y_train <- dt_train$Y
    
    # Simulate test dataset
    dt_val <- sim.data.pm(n=n, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_val <- dt_val$W
    A_val <- dt_val$A
    Y_val <- dt_val$Y
    
    S1_train <- W_train[names(W_train) %in% S1]
    S2_train <- W_train[names(W_train) %in% S2]
    S1_val <- W_val[names(W_val) %in% S1]
    S2_val <- W_val[names(W_val) %in% S2]
    
    # Choose the sigma for the kernel based on the "median heuristic"
    bandwidth <- median(dist(W_train)^2)/2  
    
    ################################################################################
    ##### Compute nuisance parameters and pseudooutcome
    ################################################################################
    
    #SL.library=c('SL.ranger','SL.earth','SL.gam','SL.glm','SL.hal9001')
    nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2)
    #nuisance_parameters <- comp_nuisance_params_SL(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,SL.library=SL.library)
    #nuisance_parameters <- comp_nuisance_params_oracle_pm(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,beta=beta)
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
    kernelMatrix_val <- KRLS::gausskernel(W_val,sigma=bandwidth)
    kernelMatrixS1_val <- KRLS::gausskernel(S1_val,sigma=bandwidth)
    kernelMatrixS2_val <- KRLS::gausskernel(S2_val,sigma=bandwidth)
    
    Y_S1 <- kernelMatrixS1_val %*% rep(1/n,n)
    Y_S2 <- kernelMatrixS2_val %*% rep(1/n,n)
    
    klrs_S1 <- cv_klrs(x = S1_val, y = Y_S1, k_folds = 5, b=bandwidth)
    klrs_S2 <- cv_klrs(x = S2_val, y = Y_S2, k_folds = 5, b=bandwidth)
    
    if(!setequal(S1,names(W_train))){
      lambda_S1 <- klrs_S1$lambda
    } else {
      lambda_S1 <- 0
    }
    lambda_S2 <- klrs_S2$lambda
    
    W_S1_val <- chol2inv(chol((kernelMatrixS1_val + lambda_S1 * diag(rep(1,n)))))
    W_S2_val <- chol2inv(chol((kernelMatrixS2_val + lambda_S2 * diag(rep(1,n)))))
    
    # Compute the RKHS norm of the one-step estimator
    output_list <- comp_one_step_RKHSnorm_squared(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val)
    
    one_step_RKHSnorm_squared0 <-  as.numeric(output_list$one_step_RKHSnorm_squared)
    remainder0 <-  as.numeric(output_list$remainder)
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val,n.boot=n.boot,alpha=alpha))
    
    res[i,] <-c(one_step_RKHSnorm_squared0,zeta_hat0,remainder0)
    
    end_time <- Sys.time()
    cat(end_time - start_time, n,i,"\n")
    
  }
  
  return(res)
  
}


# Function to compute the test of zero-importance on HPC
test_gamma_HPC_crossfit_pm = function(S1,S2,n,n.sims,n.boot,alpha,W.dim,sigma,beta,alternative.type){
  
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=3))
  colnames(res) <- c("one_step_RKHSnorm_squared","zeta_hat","remainder")
  
  for(i in 1:n.sims){
    
    ################################################################################
    ##### Simulate the data
    ################################################################################
    
    start_time <- Sys.time()
    
    # Simulate dataset A
    dt_setA <- sim.data.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_setA <- dt_setA$W
    A_setA <- dt_setA$A
    Y_setA <- dt_setA$Y
    
    # Simulate dataset B
    dt_setB <- sim.data.pm(n=n/2, W.dim=W.dim, sigma=sigma, beta=beta, alternative.type=alternative.type)
    W_setB <- dt_setB$W
    A_setB <- dt_setB$A
    Y_setB <- dt_setB$Y
    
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
    
    #nuisance_parameters_setA <- comp_nuisance_params_ranger(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2)
    #nuisance_parameters_setB <- comp_nuisance_params_ranger(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2)
    #nuisance_parameters_setA <- comp_nuisance_params_oracle_pm(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,beta=beta)
    #nuisance_parameters_setB <- comp_nuisance_params_oracle_pm(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,beta=beta)
    
    #SL.library=c('SL.ranger','SL.earth','SL.gam','SL.glm','SL.hal9001')
    #nuisance_parameters_setA <- comp_nuisance_params_SL(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2,SL.library=SL.library)
    #nuisance_parameters_setB <- comp_nuisance_params_SL(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2,SL.library=SL.library)
    
    nuisance_parameters_setA <- comp_nuisance_params_HAL(Y=Y_setB,A=A_setB,W=W_setB,newW=W_setA,S1=S1,S2=S2)
    nuisance_parameters_setB <- comp_nuisance_params_HAL(Y=Y_setA,A=A_setA,W=W_setA,newW=W_setB,S1=S1,S2=S2)
    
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
    kernelMatrixS2 <- KRLS::gausskernel(S2_vars,sigma=bandwidth)
    
    Y_S1 <- kernelMatrixS1 %*% rep(1/n,n)
    Y_S2 <- kernelMatrixS2 %*% rep(1/n,n)
    
    klrs_S1 <- cv_klrs(x = S1_vars, y = Y_S1, k_folds = 5, b=bandwidth)
    klrs_S2 <- cv_klrs(x = S2_vars, y = Y_S2, k_folds = 5, b=bandwidth)
    
    if(!setequal(S1,names(W))){
      lambda_S1 <- klrs_S1$lambda
    } else {
      lambda_S1 <- 0
    }
    lambda_S2 <- klrs_S2$lambda
    
    W_S1 <- chol2inv(chol((kernelMatrixS1 + lambda_S1 * diag(rep(1,n)))))
    W_S2 <- chol2inv(chol((kernelMatrixS2 + lambda_S2 * diag(rep(1,n)))))
    
    # Compute the RKHS norm of the one-step estimator
    output_list <- comp_one_step_RKHSnorm_squared(alphaS1=alphaS1,alphaS2=alphaS2,betaS1=betaS1,betaS2=betaS2,W_S1=W_S1,W_S2=W_S2,K_S1=kernelMatrixS1,K_S2=kernelMatrixS2,kernelMatrix=kernelMatrix)
    
    one_step_RKHSnorm_squared0 <-  as.numeric(output_list$one_step_RKHSnorm_squared)
    remainder0 <-  as.numeric(output_list$remainder)
    
    ################################################################################
    ##### Compute the threshold using bootstrap
    ################################################################################
    
    # Compute the threshold estimate using bootstrap
    zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1,alphaS2=alphaS2,betaS1=betaS1,betaS2=betaS2,W_S1=W_S1,W_S2=W_S2,K_S1=kernelMatrixS1,K_S2=kernelMatrixS2,kernelMatrix=kernelMatrix,n.boot=n.boot,alpha=alpha))
    
    res[i,] <-c(one_step_RKHSnorm_squared0,zeta_hat0,remainder0)
    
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

  print(S_permutations)
  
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
test_Shapley_HPC = function(S,var.index,n,n.sims,sim.num,n.boot,alpha,N.MC){
  # The function allows for running the simulations for different sample sizes through "array" in slurm
  
  # Data frame for the output
  res <- data.frame(matrix(nrow=1,ncol=2))
  colnames(res) <- c("Shapley_one_step_RKHSnorm_squared", "Shapley_zeta_hat")
  
  for(i in 1:n.sims){
                    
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
                    
                    for (j in 1:N.MC){
                      
                      S1 <- S1_list[[j]]; print(S1)
                      S2 <- S2_list[[j]]; print(S2)
                      
                      S1_train <- W_train[names(W_train) %in% S1]
                      S2_train <- W_train[names(W_train) %in% S2]
                      S1_val <- W_val[names(W_val) %in% S1]
                      S2_val <- W_val[names(W_val) %in% S2]
                      
                      # Choose the sigma for the kernel based on the "median heuristic"
                      bandwidth <- median(dist(W_train)^2)/2
                      
                      # Compute the Gram matrix for K_S1, K_S2 and K
                      kernelMatrix_val <- KRLS::gausskernel(W_val,sigma=bandwidth)
                      kernelMatrixS1_val <- KRLS::gausskernel(S1_val,sigma=bandwidth)

                      if(!identical(S2,NULL)){
                        kernelMatrixS2_val <- KRLS::gausskernel(S2_val,sigma=bandwidth)
                      } else {
                        kernelMatrixS2_val <- matrix(1,n,n)
                      }
                      
                      ################################################################################
                      ##### Compute nuisance parameters and pseudooutcome
                      ################################################################################
                      
                      #nuisance_parameters <- comp_nuisance_params_ranger(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2)
                      nuisance_parameters <- comp_nuisance_params_oracle(Y=Y_train,A=A_train,W=W_train,newW=W_val,S1=S1,S2=S2,sim.num=sim.num)
                      gn_val <- nuisance_parameters$gn
                      Q1n_val <- nuisance_parameters$Q1n
                      Q0n_val <- nuisance_parameters$Q0n
                      nuS1_val <- nuisance_parameters$nuS1
                      nuS2_val <- nuisance_parameters$nuS2
                      
                      ### CATE pseudooutcome
                      psi_val <- A_val/gn_val * (Y_val - Q1n_val) - (1-A_val)/(1-gn_val) * (Y_val - Q0n_val) + Q1n_val - Q0n_val
                      
                      ### Compute betas
                      betaS1_val <- psi_val - nuS1_val
                      #print(head(S2))
                      if(!identical(S2,NULL)){
                        betaS2_val <- psi_val - nuS2_val
                      } else {
                        betaS2_val <- rep(0,length(betaS1_val))
                      }
                      
                      ### Compute alphas
                      alphaS1_val <- nuS1_val
                      alphaS2_val <- nuS2_val
                      
                      # Compute conditional mean embedding (using kernel ridge regression)
                      Y_S1 <- kernelMatrixS1_val %*% rep(1/n,n)
                      Y_S2 <- kernelMatrixS2_val %*% rep(1/n,n)
                      
                      klrs_S1 <- cv_klrs(x = S1_val, y = Y_S1, k_folds = 5, b=bandwidth)
                      
                      if(!identical(S2,NULL)){
                        klrs_S2 <- cv_klrs(x = S2_val, y = Y_S2, k_folds = 5, b=bandwidth)
                      } 
                      
                      
                      if(!setequal(S1,names(W_train))){
                        lambda_S1 <- klrs_S1$lambda
                      } else {
                        lambda_S1 <- 0
                      }
                      
                      if(!identical(S2,NULL)){
                        lambda_S2 <- klrs_S2$lambda
                      } 
                      
                      W_S1_val <- chol2inv(chol((kernelMatrixS1_val + lambda_S1 * diag(rep(1,n)))))
                      
                      if(!identical(S2,NULL)){
                        W_S2_val <- chol2inv(chol((kernelMatrixS2_val + lambda_S2 * diag(rep(1,n)))))
                      } else {
                        W_S2_val <- diag(rep(1,n))/n
                      }
                      
                      alphaS1_list[[j]] <- alphaS1_val
                      alphaS2_list[[j]] <- alphaS2_val
                        
                      betaS1_list[[j]] <- betaS1_val
                      betaS2_list[[j]] <- betaS2_val
                        
                      K_S1_list[[j]] <- kernelMatrixS1_val
                      K_S2_list[[j]] <- kernelMatrixS2_val
                        
                      W_S1_list[[j]] <- W_S1_val
                      W_S2_list[[j]] <- W_S2_val
                      
                    }
                    
                    kernelMatrix_val <- KRLS::gausskernel(W_val,sigma=bandwidth)
                    
                    ################################################################################
                    ##### Compute the squared RKHS norm of the one-step estimator
                    ################################################################################
                    
                    # Compute the RKHS norm of the one-step estimator
                    output_list <- comp_Shapley_one_step_RKHSnorm_squared(alphaS1=alphaS1_list,alphaS2=alphaS2_list,betaS1=betaS1_list,betaS2=betaS2_list,W_S1=W_S1_list,W_S2=W_S2_list,K_S1=K_S1_list,K_S2=K_S2_list,kernelMatrix=kernelMatrix_val,d=length(names(W_val)))
                    
                    one_step_RKHSnorm_squared0 <-  as.numeric(output_list$Shapley_one_step_RKHSnorm_squared)
                    
                    ################################################################################
                    ##### Compute the threshold using bootstrap
                    ################################################################################
                    
                    # Compute the threshold estimate using bootstrap
                    zeta_hat0 <- as.numeric(comp_zeta_hat(alphaS1=alphaS1_val,alphaS2=alphaS2_val,betaS1=betaS1_val,betaS2=betaS2_val,W_S1=W_S1_val,W_S2=W_S2_val,K_S1=kernelMatrixS1_val,K_S2=kernelMatrixS2_val,kernelMatrix=kernelMatrix_val,n.boot=n.boot,alpha=alpha))
                    
                    res[i,] <-c(one_step_RKHSnorm_squared0,zeta_hat0)
                    #print(res)
                    
                    end_time <- Sys.time()
                    cat(end_time - start_time, n,i,"\n")
                    
  }
  
  return(res)
  
}


# Function to compute squared RKHS norm of the one-step estimator of gamma
comp_Shapley_one_step_RKHSnorm_squared = function(alphaS1,alphaS2,betaS1,betaS2,W_S1,W_S2,K_S1,K_S2,kernelMatrix,d){
  
  n <- dim(kernelMatrix[1])
  
  term_alphaS1_alphaS1 <- c()
  term_betaS1_betaS1 <- c()
  term1_betaS1_alphaS1 <- c()
  term2_betaS1_alphaS1 <- c()
  
  term_alphaS2_alphaS2 <- c()
  term_betaS2_betaS2 <- c()
  term1_betaS2_alphaS2 <- c()
  term2_betaS2_alphaS2 <- c()
  
  term1_alphaS1_alphaS2 <- c()
  term1_betaS1_betaS2 <- c()
  term1_betaS2_alphaS1 <- c()
  term1_betaS1_alphaS2 <- c()
  
  term2_alphaS1_alphaS2 <- c()
  term2_betaS1_betaS2 <- c()
  term2_betaS2_alphaS1 <- c()
  term2_betaS1_alphaS2 <- c()
  
  for (i in 1:N.MC){
    for (j in 1:N.MC){
      
      print(dim(alphaS1[[i]]))
      print(dim(kernelMatrix))
      
      term_alphaS1_alphaS1 <-  term_alphaS1_alphaS1 + t(alphaS1[[i]]) %*% kernelMatrix %*% alphaS1[[j]]
      term_betaS1_betaS1 <- term_betaS1_betaS1 + t(betaS1[[i]]) %*% t(K_S1[[i]]) %*% W_S1[[i]] %*% kernelMatrix %*% W_S1[[j]] %*% K_S1[[j]] %*% betaS1[[j]]
      term1_betaS1_alphaS1 <- term1_betaS1_alphaS1 + t(betaS1[[i]]) %*% t(K_S1[[i]]) %*% W_S1[[i]] %*% kernelMatrix %*% alphaS1[[j]]
      term2_betaS1_alphaS1 <- term2_betaS1_alphaS1 + t(betaS1[[j]]) %*% t(K_S1[[j]]) %*% W_S1[[j]] %*% kernelMatrix %*% alphaS1[[i]]
      
      term_alphaS2_alphaS2 <-  term_alphaS2_alphaS2 + t(alphaS2[[i]]) %*% kernelMatrix %*% alphaS2[[j]]
      term_betaS2_betaS2 <- term_betaS2_betaS2 + t(betaS2[[i]]) %*% t(K_S2[[i]]) %*% W_S2[[i]] %*% kernelMatrix %*% W_S2[[j]] %*% K_S2[[j]] %*% betaS2[[j]]
      term1_betaS2_alphaS2 <- term1_betaS2_alphaS2 + t(betaS2[[i]]) %*% t(K_S2[[i]]) %*% W_S2[[i]] %*% kernelMatrix %*% alphaS2[[j]]
      term2_betaS2_alphaS2 <- term2_betaS2_alphaS2 + t(betaS2[[j]]) %*% t(K_S2[[j]]) %*% W_S2[[j]] %*% kernelMatrix %*% alphaS2[[i]]
      
      term1_alphaS1_alphaS2 <-  term1_alphaS1_alphaS2 + t(alphaS1[[i]]) %*% kernelMatrix %*% alphaS2[[j]]
      term1_betaS1_betaS2 <- term1_betaS1_betaS2 + t(betaS1[[i]]) %*% t(K_S1[[i]]) %*% W_S1[[i]] %*% kernelMatrix %*% W_S2[[j]] %*% K_S2[[j]] %*% betaS2[[j]] 
      term1_betaS2_alphaS1 <- term1_betaS2_alphaS1 + t(betaS2[[i]]) %*% t(K_S2[[i]]) %*% W_S2[[i]] %*% kernelMatrix %*% alphaS1[[j]]
      term1_betaS1_alphaS2 <- term1_betaS1_alphaS2 + t(betaS1[[i]]) %*% t(K_S1[[i]]) %*% W_S1[[i]] %*% kernelMatrix %*% alphaS2[[j]]
      
      term2_alphaS1_alphaS2 <-  term2_alphaS1_alphaS2 + t(alphaS1[[j]]) %*% kernelMatrix %*% alphaS2[[i]]
      term2_betaS1_betaS2 <- term2_betaS1_betaS2 + t(betaS1[[j]]) %*% t(K_S1[[j]]) %*% W_S1[[j]] %*% kernelMatrix %*% W_S2[[i]] %*% K_S2[[i]] %*% betaS2[[i]] 
      term2_betaS2_alphaS1 <- term2_betaS2_alphaS1 + t(betaS2[[j]]) %*% t(K_S2[[j]]) %*% W_S2[[j]] %*% kernelMatrix %*% alphaS1[[i]]
      term2_betaS1_alphaS2 <- term2_betaS1_alphaS2 + t(betaS1[[j]]) %*% t(K_S1[[j]]) %*% W_S1[[j]] %*% kernelMatrix %*% alphaS2[[i]]
      
    }
  }
  
  term_S1_S1 <- term_alphaS1_alphaS1 + term_betaS1_betaS1 + term1_betaS1_alphaS1 + term2_betaS1_alphaS1
  term_S2_S2 <- term_alphaS2_alphaS2 + term_betaS2_betaS2 + term1_betaS2_alphaS2 + term2_betaS2_alphaS2
  term1_S1_S2 <- term1_alphaS1_alphaS2 + term1_betaS1_betaS2 + term1_betaS2_alphaS1 + term1_betaS1_alphaS2
  term2_S1_S2 <- term2_alphaS1_alphaS2 + term2_betaS1_betaS2 + term2_betaS2_alphaS1 + term2_betaS1_alphaS2
  
  Shapley_one_step_RKHSnorm_squared <- (term_S1_S1 + term_S2_S2 - term1_S1_S2 - term2_S1_S2) / (factorial(d) * n)^2 
  
  mylist <- list(Shapley_one_step_RKHSnorm_squared=Shapley_one_step_RKHSnorm_squared)
  return(mylist)
  
}



compute_kernel_MC = function(W,S1,S2,n,sim.num,bandwidth){
  
  # Simulate the data from the chosen simulation scenario
  Qbar = sim.funs[[sim.num]][[1]]
  sim.data = sim.funs[[sim.num]][[2]]
  
  S1_dt <- W[names(W) %in% S1]
  S2_dt <- W[names(W) %in% S2]
  
  # Simulate independent set of covariates
  dt_ind_1 <- sim.data(n)
  W_ind_1 <- dt_ind_1$W
  
  dt_ind_2 <- sim.data(n)
  W_ind_2 <- dt_ind_2$W
  
  cond_matrix_S1_ind_1 <- cbind(W[names(W) %in% S1], W_ind_1[!(names(W_ind_1) %in% S1)])
  cond_matrix_S1_ind_2 <- cbind(W[names(W) %in% S1], W_ind_2[!(names(W_ind_2) %in% S1)])
  
  cond_matrix_S2_ind_1 <- cbind(W[names(W) %in% S2], W_ind_1[!(names(W_ind_1) %in% S2)])
  cond_matrix_S2_ind_2 <- cbind(W[names(W) %in% S2], W_ind_2[!(names(W_ind_2) %in% S2)])
  
  M_S1 <- rbind(W,cond_matrix_S1_ind_1,cond_matrix_S1_ind_2)
  M_S2 <- rbind(W,cond_matrix_S2_ind_1,cond_matrix_S2_ind_2)
  
  kernelMatrixS1 <- KRLS::gausskernel(M_S1,sigma=bandwidth)
  kernelMatrixS2 <- KRLS::gausskernel(M_S2,sigma=bandwidth)
  
  kernel_S1_1 <- kernelMatrixS1[1:n,(n+1):(2*n)]
  kernel_S1_2 <- kernelMatrixS1[1:n,(2*n+1):(3*n)]
  kernel_S1_3 <- kernelMatrixS1[(n+1):(2*n),(2*n+1):(3*n)]
  
  kernel_S2_1 <- kernelMatrixS2[1:n,(n+1):(2*n)]
  kernel_S2_2 <- kernelMatrixS2[1:n,(2*n+1):(3*n)]
  kernel_S2_3 <- kernelMatrixS2[(n+1):(2*n),(2*n+1):(3*n)]
  
  mylist <- list(kernel_S1_1=kernel_S1_1,kernel_S1_2=kernel_S1_2,kernel_S1_3=kernel_S1_3,kernel_S2_1=kernel_S2_1,kernel_S2_2=kernel_S2_2,kernel_S2_3=kernel_S2_3)
  return(mylist)
  
}

