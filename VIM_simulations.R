
# load the packages
library(ranger)
library(kernlab)
library(KRLS)
library(SuperLearner)

source('./sim_settings.R')

################################################################################
##### Input
################################################################################

# Choose the simulation scenarios (Number from 1 to 8)
sim.num <- 3

# Sample size
n <- 200

# Define S1 and S2
S1 <- c("W1", "W2", "W3", "W4", "W5")
S2 <- c("W1", "W2", "W3", "W4")

# Parameters for computation of one-step estimator
sigma_kernel_S1 <- 0.1 # Parameter of Gaussian kernel for the covariates S1
sigma_kernel_S2 <- 0.2 # Parameter of Gaussian kernel for the covariates S2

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
##### Compute nuisance parameters
################################################################################

SL.library=c('SL.glm', 'SL.ranger')
n_A=length(A_train)

# Estimate the propensity score
gn_val = SuperLearner(Y=A_train,X=W_train,newX=W_val,SL.library=SL.library,family='binomial')$SL.predict[,1]

# Estimate outcome regressions
Qn_train = tryCatch(SuperLearner(Y=Y_train,X=data.frame(W=W_train,A=A_train),newX=data.frame(W=rbind(W_train,W_train),A=rep(c(0,1),each=n_A)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
Q0n_train = Qn_train[1:n]
Q1n_train = Qn_train[(n+1):(2*n)]

Qn_val = tryCatch(SuperLearner(Y=Y_train,X=data.frame(W=W_train,A=A_train),newX=data.frame(W=rbind(W_val,W_val),A=rep(c(0,1),each=n_A)),SL.library=SL.library)$SL.predict[,1],error=function(e){print("all SL coefficients 0");rep(0,2*n)})
Q0n_val = Qn_val[1:n]
Q1n_val = Qn_val[(n+1):(2*n)]

# Compute CATE nuisance parameter (\nu_n)
Tn_train <- Q1n_train - Q0n_train

nuS1_val = SuperLearner(Y=Tn_train,X=S1_train,newX=S1_val,SL.library=SL.library)$SL.predict[,1]
nuS2_val = SuperLearner(Y=Tn_train,X=S2_train,newX=S2_val,SL.library=SL.library)$SL.predict[,1]

################################################################################
##### Compute CATE pseudooutcome
################################################################################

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
W_S1 <- c()
for (i in 1:ncol(kernelMatrixS1_val)) {
  W_S1 <- cbind(W_S1, krls(S1_val, kernelMatrixS1_val[,i], sigma = sigma_kernel_S1)$coeffs)
}

W_S2 <- c()
for (i in 1:ncol(kernelMatrixS2_val)) {
  W_S2 <- cbind(W_S2, krls(S2_val, kernelMatrixS2_val[,i], sigma = sigma_kernel_S2)$coeffs)
}

term_alphaS1_alphaS1 <-  t(alphaS1_val) %*% kernelMatrix_val %*% alphaS1_val
term_betaS1_betaS1 <- t(betaS1_val) %*% t(W_S1) %*% kernelMatrix_val %*% W_S1 %*% betaS1_val
term_betaS1_alphaS1 <- t(betaS1_val) %*% t(W_S1) %*% kernelMatrix_val %*% alphaS1_val
term_S1_S1 <- term_alphaS1_alphaS1 + term_betaS1_betaS1 + 2 * term_betaS1_alphaS1

term_alphaS2_alphaS2 <-  t(alphaS2_val) %*% kernelMatrix_val %*% alphaS2_val
term_betaS2_betaS2 <- t(betaS2_val) %*% t(W_S2) %*% kernelMatrix_val %*% W_S2 %*% betaS2_val
term_betaS2_alphaS2 <- t(betaS2_val) %*% t(W_S2) %*% kernelMatrix_val %*% alphaS2_val
term_S2_S2 <- term_alphaS2_alphaS2 + term_betaS2_betaS2 + 2 * term_betaS2_alphaS2

term_alphaS1_alphaS2 <-  t(alphaS1_val) %*% kernelMatrix_val %*% alphaS2_val
term_betaS1_betaS2 <- t(betaS1_val) %*% t(W_S1) %*% kernelMatrix_val %*% W_S2 %*% betaS2_val
term_betaS2_alphaS1 <- t(betaS2_val) %*% t(W_S2) %*% kernelMatrix_val %*% alphaS1_val
term_betaS1_alphaS2 <- t(betaS1_val) %*% t(W_S1) %*% kernelMatrix_val %*% alphaS2_val
term_S1_S2 <- term_alphaS1_alphaS2 + term_betaS1_betaS2 + term_betaS2_alphaS1 + term_betaS1_alphaS2

one_step_RKHSnorm_sq <- (term_S1_S1 + term_S2_S2 - 2 * term_S1_S2) / n^2
one_step_RKHSnorm <-sqrt(one_step_RKHSnorm_sq)

################################################################################
##### Compute the threshold using bootstrap
################################################################################

### Reject H0 if test statistic is larger than the threshold.

# Set the level of the test
alpha <- 0.05

# Set the number of bootstrap samples.
n_boot <- 1000
boot <- c()

# Compute the bootstrap
for (i in 1:n_boot){

  # Weights are given as a difference of the empirical distribution of bootstrapped sample and the empirical distribution of the original sample.
  wgt = c(rmultinom(1,n,rep(1/n,n))-1)
  
  # Compute the squared RKHS norm of the bootstrap approximation of the Gaussian element.
  ### Compute betas tilde
  betaS1tilde_val <- wgt * betaS1_val
  betaS2tilde_val <- wgt * betaS2_val
  
  ### Compute alphas
  alphaS1tilde_val <- wgt * alphaS1_val
  alphaS2tilde_val <- wgt * alphaS2_val
  
  term_alphaS1tilde_alphaS1tilde <-  t(alphaS1tilde_val) %*% kernelMatrix_val %*% alphaS1tilde_val
  term_betaS1tilde_betaS1tilde <- t(betaS1tilde_val) %*% t(W_S1) %*% kernelMatrix_val %*% W_S1 %*% betaS1tilde_val
  term_betaS1tilde_alphaS1tilde <- t(betaS1tilde_val) %*% t(W_S1) %*% kernelMatrix_val %*% alphaS1tilde_val
  term_S1tilde_S1tilde <- term_alphaS1tilde_alphaS1tilde + term_betaS1tilde_betaS1tilde + 2 * term_betaS1tilde_alphaS1tilde
  
  term_alphaS2tilde_alphaS2tilde <-  t(alphaS2tilde_val) %*% kernelMatrix_val %*% alphaS2tilde_val
  term_betaS2tilde_betaS2tilde <- t(betaS2tilde_val) %*% t(W_S2) %*% kernelMatrix_val %*% W_S2 %*% betaS2tilde_val
  term_betaS2tilde_alphaS2tilde <- t(betaS2tilde_val) %*% t(W_S2) %*% kernelMatrix_val %*% alphaS2tilde_val
  term_S2tilde_S2tilde <- term_alphaS2tilde_alphaS2tilde + term_betaS2tilde_betaS2tilde + 2 * term_betaS2tilde_alphaS2tilde
  
  term_alphaS1tilde_alphaS2tilde <-  t(alphaS1tilde_val) %*% kernelMatrix_val %*% alphaS2tilde_val
  term_betaS1tilde_betaS2tilde <- t(betaS1tilde_val) %*% t(W_S1) %*% kernelMatrix_val %*% W_S2 %*% betaS2tilde_val
  term_betaS2tilde_alphaS1tilde <- t(betaS2tilde_val) %*% t(W_S2) %*% kernelMatrix_val %*% alphaS1tilde_val
  term_betaS1tilde_alphaS2tilde <- t(betaS1tilde_val) %*% t(W_S1) %*% kernelMatrix_val %*% alphaS2tilde_val
  term_S1tilde_S2tilde <- term_alphaS1tilde_alphaS2tilde + term_betaS1tilde_betaS2tilde + term_betaS2tilde_alphaS1tilde + term_betaS1tilde_alphaS2tilde
  
  boot <- c( boot, (term_S1tilde_S1tilde + term_S2tilde_S2tilde - 2 * term_S1tilde_S2tilde) / n )
}

# Compute the threshold estimate
zeta_hat <- quantile(boot, 1-alpha)

# Compute the (1-alpha)-level confidence interval using the bootstrap
CI_low <- one_step_RKHSnorm - sqrt(zeta_hat / n)
CI_up <- one_step_RKHSnorm + sqrt(zeta_hat / n)
CI_low
one_step_RKHSnorm
CI_up







