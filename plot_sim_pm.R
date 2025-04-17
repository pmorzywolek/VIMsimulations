
# Load necessary libraries
library(ggplot2)
library(gridExtra)

n.sims <- 2000
n.boot <- 10000

#sigma <- 0.6
#beta <- 0
  
alternative.type <- "smooth"

data_plot <- c()

for (sigma in c(0,0.4,0.8)){
  for (beta in c(0)){
    dt_120 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/VIM_sim_output_n120_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_HALranger.rds"))
    dt_250 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/VIM_sim_output_n250_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_HALranger.rds"))
    dt_500 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/VIM_sim_output_n500_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_HALranger.rds"))
    #dt_750 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/VIM_sim_output_n750_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_HALranger_test.rds"))
    dt_1000 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/VIM_sim_output_n1000_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot",n.boot,"_HALranger.rds"))

    ########################################
    ########## ranger
    ########################################
    
    dt_list <- list(dt_120, dt_250, dt_500, dt_1000)
    sample_sizes <- c(120,250,500,1000)
    
    CI_low <- c()
    CI_up <- c()
    test.outcome <- c()
    prob_reject <- c()
    
    for (i in 1:length(sample_sizes)){
      CI_low[[i]] <- dt_list[[i]]$one_step_RKHSnorm_squared - dt_list[[i]]$zeta_hat/sample_sizes[i]
      CI_up[[i]] <- dt_list[[i]]$one_step_RKHSnorm_squared + dt_list[[i]]$zeta_hat/sample_sizes[i]
      
      test.outcome[[i]] <- as.numeric(dt_list[[i]]$one_step_RKHSnorm_squared > dt_list[[i]]$zeta_hat/sample_sizes[i])
      
      prob_reject <- c(prob_reject, sum(test.outcome[[i]])/n.sims)
      
    }
    
    # Create a data frame for ggplot
    data_plot0 <- data.frame(sample_size = sample_sizes, prob_reject = prob_reject, method = paste0("sigma",sigma,"_beta",beta,"_",alternative.type))
    
    ########################################
    ########## Plot Probability of Test Rejection
    ########################################
    
    data_plot <-  rbind(data_plot,data_plot0)
    
  }
}


# Plotting with ggplot2
ggplot(data_plot, aes(x = sample_size, y = prob_reject, color = method)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept=0.05,linetype = 'dashed', col = 'black') +
  labs(x = "Sample Size", y = "Probability of rejection",
       title = "Sample Size vs Probability of Test Rejection (Null)") 

#ggsave(paste0("/Users/pawel/Documents/UW/Projects/Variable_importance/Sim_results/Figure_sim",sim_number,".png"))

# par(mfrow = c(2,2), 
#      mar = c(4,4,4,4))
#  
# qqplot(1000 * dt_1000$one_step_RKHSnorm_squared, 125 * dt_125$one_step_RKHSnorm_squared)
# abline(0, 1, col = 'red')
# qqplot(1000 * dt_1000$one_step_RKHSnorm_squared, 250 * dt_250$one_step_RKHSnorm_squared)
# abline(0, 1, col = 'red')
# qqplot(1000 * dt_1000$one_step_RKHSnorm_squared, 500 * dt_500$one_step_RKHSnorm_squared)
# abline(0, 1, col = 'red')
# #qqplot(250 * dt_250$one_step_RKHSnorm_squared, 2000 * dt_2000$one_step_RKHSnorm_squared)










