
#############################
### Simulations scenarios for variable importance
### by PM et al. 
#############################

sim.data.pm = function(n, sigma, beta, alternative_type, sim_scenario){
  
  # Define the rough alternative function 
  g = function(W){return(sin(5*pi*W))}
  
  if (sim_scenario == "reduced"){
    
    # Number of covariates in the simulation setting
    W_dim <- 3
    
    # Simulate the reduced simulation setting
    f = function(W2,W3){(W2^2 + W3 - 2*W3)/5}
    
    # Simulate covariates and treatment variable
    W <- as.data.frame(rCopula(n, normalCopula(sigma, dim = W_dim)))
    names(W) <- c("W1","W2","W3")
    
    # Treatment variable
    A <- rbinom(n, size=1, exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2)))
    
    # Form of CATE function
    if(alternative_type=="smooth"){
      # Smooth alternative
      tau <- beta * W$W1 + f(W$W2,W$W3) 
    } else {
      # Rough alternative (g rough function)
      tau <- beta * g(W$W1) + f(W$W2,W$W3) 
    }
    
    # Simulate the outcome variable
    Y <- rnorm(n, mean = W$W1*W$W2+2*W$W2^2-W$W1 + A*tau, sd = 1)
    
  } else {
    
    # Number of covariates in the simulation setting
    W_dim <- 5
    
    # Simulate the normal simulation setting  
    f = function(W2,W3,W4,W5){(W2^2 + W3 - 2*W3*W4 + 4*(W5))/5}
    
    # Simulate covariates and treatment variable
    W <- as.data.frame(rCopula(n, normalCopula(sigma, dim = W_dim)))
    names(W) <- c("W1","W2","W3","W4","W5")
    
    # Treatment variable
    A <- rbinom(n, size=1, exp(-0.4*W$W1+0.1*W$W1*W$W2)/(1+exp(-0.4*W$W1+0.1*W$W1*W$W2)))
    
    # Form of CATE function
    if(alternative_type=="smooth"){
      # Smooth alternative
      tau <- beta * W$W1 + f(W$W2,W$W3,W$W4,W$W5) 
    } else {
      # Rough alternative (g rough function)
      tau <- beta * g(W$W1) + f(W$W2,W$W3,W$W4,W$W5) 
    }
    
    # Simulate the outcome variable
    Y <- rnorm(n, mean = W$W1*W$W2+2*W$W2^2-W$W1 + A*tau, sd = 1)
    
  }
  
  return(list(W=W,A=A,Y=Y, tau=tau))
  
}
