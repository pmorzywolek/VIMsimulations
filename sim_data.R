
################################################################################
### Simulations scenarios for the simulation study for the paper 
### "Inference on local variable measures for heterogeneous treatment effects"
################################################################################


### Input ######################################################################

## n - sample size
## sigma - correlatin between covariates
## beta - coefficient of X1 (which is a covariate whose importance we are testing in the simulation study) 
# in the in the partially linear model generating tau (treatment effect). Parameter beta controls variable importance of X1.
## alternative type - specifies form of tau, i.e. treatment effect function, and sets the alternative type (eithr "smooth" or "rough")
## sim_scenario - sets the dimensionality of the covariates in a given set-up. We considered four set-ups:
# "reduced" (X_dim = 3), "regular" (X_dim = 5), "HD10" (X_dim = 10) and "HD" (X_dim = 20).

################################################################################

sim.data = function(n, sigma, beta, alternative_type, sim_scenario){
  
  # Define the function to for the rough alternative 
  g = function(X){return(sin(5*pi*X))}
  
  if (sim_scenario == "reduced"){
    
    # Number of covariates in the simulation setting
    X_dim <- 3
    
    # Simulate covariates and treatment variable
    X <- as.data.frame(rCopula(n, normalCopula(sigma, dim = X_dim)))
    names(X) <- c("X1","X2","X3")
    
    # Treatment variable
    A <- rbinom(n, size=1, exp(-0.4*X$X1+0.1*X$X1*X$X2)/(1+exp(-0.4*X$X1+0.1*X$X1*X$X2)))
    
    # Conditional Average Treatment Effect (CATE) function
    if(alternative_type=="smooth"){
      # Smooth alternative
      tau <- beta * X$X1 
    } else {
      # Rough alternative (g rough function)
      tau <- beta * g(X$X1) 
    }
    
    # Simulate the outcome variable
    Y <- rnorm(n, mean = X$X1*X$X2+2*X$X2^2-X$X1 + A*tau, sd = 1)
    
  } else if (sim_scenario == "regular"){
    
    # Number of covariates in the simulation setting
    X_dim <- 5
    
    # Function used for generating CATE function tau 
    f = function(X2,X3,X4,X5){(X2^2 + X3 - 2*X3*X4 + 4*(X5))/5}
    
    # Simulate covariates and treatment variable
    X <- as.data.frame(rCopula(n, normalCopula(sigma, dim = X_dim)))
    names(X) <- c("X1","X2","X3","X4","X5")
    
    # Treatment variable
    A <- rbinom(n, size=1, exp(-0.4*X$X1+0.1*X$X1*X$X2)/(1+exp(-0.4*X$X1+0.1*X$X1*X$X2)))
    
    # CATE function
    if(alternative_type=="smooth"){
      # Smooth alternative
      tau <- beta * X$X1 + f(X$X2,X$X3,X$X4,X$X5) 
    } else {
      # Rough alternative (g rough function)
      tau <- beta * g(X$X1) + f(X$X2,X$X3,X$X4,X$X5) 
    }
    
    # Simulate the outcome variable
    Y <- rnorm(n, mean = X$X1*X$X2+2*X$X2^2-X$X1 + A*tau, sd = 1)
    
  } else if (sim_scenario == "HD10"){
    
    # Number of covariates in the simulation setting
    X_dim <- 10
    
    # Function used for generating CATE function tau
    f = function(X2,X3,X4,X5){(X2^2 + X3 - 2*X3*X4 + 4*(X5))/5}
    
    # Simulate covariates and treatment variable
    X <- as.data.frame(rCopula(n, normalCopula(sigma, dim = X_dim)))
    names(X) <- c("X1","X2","X3","X4","X5","X6","X7","X8","X9","X10")
    
    # Treatment variable
    A <- rbinom(n, size=1, exp(-0.4*X$X1+0.1*X$X1*X$X2)/(1+exp(-0.4*X$X1+0.1*X$X1*X$X2)))
    
    # Form of CATE function
    if(alternative_type=="smooth"){
      # Smooth alternative
      tau <- beta * X$X1 + f(X$X2,X$X3,X$X4,X$X5) 
    } else {
      # Rough alternative (g rough function)
      tau <- beta * g(X$X1) + f(X$X2,X$X3,X$X4,X$X5) 
    }
    
    # Simulate the outcome variable
    Y <- rnorm(n, mean = X$X1*X$X2+2*X$X2^2-X$X1 + A*tau, sd = 1)
    
  } else if (sim_scenario == "HD"){
    
    # Number of covariates in the simulation setting
    X_dim <- 20
    
    # Function used for generating CATE function tau  
    f = function(X2,X3,X4,X5){(X2^2 + X3 - 2*X3*X4 + 4*(X5))/5}
    
    # Simulate covariates and treatment variable
    X <- as.data.frame(rCopula(n, normalCopula(sigma, dim = X_dim)))
    names(X) <- c("X1","X2","X3","X4","X5","X6","X7","X8","X9","X10","X11","X12","X13","X14","X15","X16","X17","X18","X19","X20")
    
    # Treatment variable
    A <- rbinom(n, size=1, exp(-0.4*X$X1+0.1*X$X1*X$X2)/(1+exp(-0.4*X$X1+0.1*X$X1*X$X2)))
    
    # CATE function
    if(alternative_type=="smooth"){
      # Smooth alternative
      tau <- beta * X$X1 + f(X$X2,X$X3,X$X4,X$X5) 
    } else {
      # Rough alternative (g rough function)
      tau <- beta * g(X$X1) + f(X$X2,X$X3,X$X4,X$X5) 
    }
    
    # Simulate the outcome variable
    Y <- rnorm(n, mean = X$X1*X$X2+2*X$X2^2-X$X1 + A*tau, sd = 1)
    
  }
  
  return(list(X=X,A=A,Y=Y, tau=tau))
  
}
