
# load the packages
library(ranger)
library(kernlab)
library(KRLS)

################################################################################
##### Input
################################################################################

# sample size
n = 100

# Dimension of covariates (parameters for data-generation)
p = 6
sigma = 0.5

# Define S1 and S2
S1 <- c("X1", "X2", "X3", "X4", "X5", "X6")
S2 <- c("X1", "X2", "X3", "X4", "X5")

# Parameters for computation of one-step estimator
sigma_kernel_S1 <- 0.1 # Parameter of Gaussian kernel for the covariates S1
sigma_kernel_S2 <- 0.2 # Parameter of Gaussian kernel for the covariates S2

################################################################################
##### Simulate the data (two covariates "X", treatment "A" and outcome "Y")
################################################################################

# Data generating mechanisms (from Nie and Wager)
get.params = function() {
  X = matrix(runif(n*p, min=-1, max=1), n, p)
  b = sin(pi * X[,1] * X[,2] * X[,3] * X[,4])
  eta = 0.1
  e = pmax(eta, pmin(sin(pi * X[,1] * X[,2] * X[,3] * X[,4]), 1-eta))
  tau = (X[,1] + X[,2] + X[,3] + X[,4] ) / 2
  list(X=X, b=b, tau=tau, e=e)
}

# Simulate the training data set
params_train = get.params()
A_train = rbinom(n, 1, params_train$e)
Y_train = params_train$b + (A_train - 0.5) * params_train$tau + sigma * rnorm(n)
X_train = data.frame(params_train$X)
data_train = as.data.frame(cbind(Y_train, A_train, X_train))
names(data_train)[1:2] <-  c("Y", "A")

# Simulate the validation data set
params_val = get.params()
A_val = rbinom(n, 1, params_val$e)
Y_val = params_val$b + (A_val - 0.5) * params_val$tau + sigma * rnorm(n)
X_val = data.frame(params_val$X)
data_val = as.data.frame(cbind(Y_val, A_val, X_val))
names(data_val)[1:2] <-  c("Y", "A")

Z_train <- data_train[,-1]
Z_a0_train <- Z_train
Z_a0_train$A <- 0
Z_a1_train <- Z_train
Z_a1_train$A <- 1

Z_val <- data_val[,-1]
Z_a0_val <- Z_val
Z_a0_val$A <- 0
Z_a1_val <- Z_val
Z_a1_val$A <- 1

S1_train <- data_train[names(data_train) %in% S1]
S2_train <- data_train[names(data_train) %in% S2]
S1_val <- data_val[names(data_val) %in% S1]
S2_val <- data_val[names(data_val) %in% S2]

################################################################################
##### Compute nuisance parameters
################################################################################

# estimate the propensity
gn_model = ranger(A ~ ., data=Z_train)
gn_train = predict(gn_model,X_train)$predictions
gn_val = predict(gn_model,X_val)$predictions

# predict Y^1 and Y^0
Qn_model <- ranger(Y ~ ., data=data_train)
Q1n_train = predict(Qn_model,Z_a1_train)$predictions
Q0n_train = predict(Qn_model,Z_a0_train)$predictions
Q1n_val = predict(Qn_model,Z_a1_val)$predictions
Q0n_val = predict(Qn_model,Z_a0_val)$predictions

# Compute CATE nuisance parameter (\nu_n)
Tn_train <- Q1n_train - Q0n_train

nuS1_model <- ranger(Tn_train ~ ., data=S1_train)
nuS1_train = predict(nuS1_model,S1_train)$predictions
nuS1_val = predict(nuS1_model,S1_val)$predictions

nuS2_model <- ranger(Tn_train ~ ., data=S2_train)
nuS2_train = predict(nuS2_model,S2_train)$predictions
nuS2_val = predict(nuS2_model,S2_val)$predictions

################################################################################
##### Compute CATE pseudooutcomes
################################################################################

psi_train <- data_train$A/gn_train * (data_train$Y - Q1n_train) - (1-data_train$A)/(1-gn_train) * (data_train$Y - Q0n_train) + Q1n_train - Q0n_train
psi_val <- data_val$A/gn_val * (data_val$Y - Q1n_val) - (1-data_val$A)/(1-gn_val) * (data_val$Y - Q0n_val) + Q1n_val - Q0n_val

### Compute betas
betaS1_train <- psi_train - nuS1_train
betaS1_val <- psi_val - nuS1_val
betaS2_train <- psi_train - nuS2_train
betaS2_val <- psi_val - nuS2_val

### Compute alphas
alphaS1_train <- nuS1_train
alphaS1_val <- nuS1_val

alphaS2_train <- nuS2_train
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
one_step_RKHSnorm_sq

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
zeta_hat

# Compute the (1-alpha)-level confidence interval using the bootstrap
CI_low <- sqrt(one_step_RKHSnorm_sq) - sqrt(zeta_hat / n)
CI_up <- sqrt(one_step_RKHSnorm_sq) + sqrt(zeta_hat / n)
CI_low
CI_up







