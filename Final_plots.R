
# Load necessary libraries
library(ggplot2)
library(gridExtra)

n.sims <- 1000
n.boot <- 5000

#sigma <- 0.6
#beta <- 0

VIM_method <- "Shapley"

alternative.type <- "smooth"

# Simulation scenario ("regular" or "reduced" or "HD")
sim_scenario = "HD10"

nuisance_learner <- "ranger"

data_plot <- c()

for (sigma in c(0)){
  for (beta in c(0)){
    dt_250 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/Shapley_VIM_sim_output_n250_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_",nuisance_learner,"_10_",sim_scenario,"_updated_new.rds"))    
    dt_500 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/Shapley_VIM_sim_output_n500_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_",nuisance_learner,"_10_",sim_scenario,"_updated_new.rds"))
    dt_1000 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/Shapley_VIM_sim_output_n1000_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_",nuisance_learner,"_10_",sim_scenario,"_updated_new.rds"))
    dt_2000 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/Shapley_VIM_sim_output_n2000_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_",nuisance_learner,"_10_",sim_scenario,"_updated_new.rds"))

    ########################################
    ########## ranger
    ########################################
    
    dt_list <- list(dt_250, dt_500, dt_1000, dt_2000)
    sample_sizes <- c(250,500,1000,2000)
    
    CI_low <- c()
    CI_up <- c()
    
    test.outcome <- c()
    
    prob_reject <- c()
    
    upper <- c()
    lower <- c()
    
    for (i in 1:length(sample_sizes)){
      
      CI_low[[i]] <- dt_list[[i]]$one_step_RKHSnorm_squared - dt_list[[i]]$zeta_hat/sample_sizes[i]
      CI_up[[i]] <- dt_list[[i]]$one_step_RKHSnorm_squared + dt_list[[i]]$zeta_hat/sample_sizes[i]
      
      test.outcome[[i]] <- as.numeric(dt_list[[i]]$one_step_RKHSnorm_squared > dt_list[[i]]$zeta_hat/sample_sizes[i])
      
      prob_reject0 <- sum(test.outcome[[i]])/n.sims
      prob_reject <- c(prob_reject, prob_reject0)
      
      # Compute Monte Carlo uncertainty around the estimates
      st.error <- sqrt((0.05 * 0.95) / n.sims) 
      
      upper <- c(upper, prob_reject0 + st.error * 1.96)
      lower <- c(lower, prob_reject0 - st.error * 1.96)
      
    }
    
    # Create a data frame for ggplot
    data_plot0 <- data.frame(sample_size = sample_sizes, prob_reject = prob_reject, upper = upper, lower = lower, method = paste0("sigma",sigma,"_beta",beta,"_",alternative.type))
    
    ########################################
    ########## Plot Probability of Test Rejection
    ########################################
    
    data_plot <-  rbind(data_plot,data_plot0)
    
  }
}


# Plotting with ggplot2
ggplot(data_plot, aes(x = sample_size, y = prob_reject, color = method)) +
  geom_point() +
  geom_line() +
  #geom_errorbar(aes(ymax = upper, ymin = lower)) +
  geom_hline(yintercept=0.05,linetype = 'dashed', col = 'black') +
  labs(x = "Sample Size", y = "Probability of rejection",
       title = "Sample Size vs Probability of Test Rejection") 

#ggsave(paste0("/Users/pawel/Documents/UW/Projects/Variable_importance/Sim_results/Figure_sim",sim_number,".png"))

# par(mfrow = c(2,2),
#      mar = c(4,4,4,4))
# 
# qqplot(4000 * dt_4000$one_step_RKHSnorm_squared, 2000 * dt_2000$one_step_RKHSnorm_squared, xlim=c(0,10), ylim=c(0,10))
# abline(0, 1, col = 'red')
# qqplot(4000 * dt_4000$one_step_RKHSnorm_squared, 250 * dt_250$one_step_RKHSnorm_squared, xlim=c(0,10), ylim=c(0,10))
# abline(0, 1, col = 'red')
# qqplot(4000 * dt_4000$one_step_RKHSnorm_squared, 500 * dt_500$one_step_RKHSnorm_squared, xlim=c(0,10), ylim=c(0,10))
# abline(0, 1, col = 'red')
# qqplot(4000 * dt_4000$one_step_RKHSnorm_squared, 1000 * dt_1000$one_step_RKHSnorm_squared, xlim=c(0,10), ylim=c(0,10))
# abline(0, 1, col = 'red')









