
# Load necessary libraries
library(ggplot2)
library(gridExtra)


sim_number <- 4

dt_125_oracle <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims1000_oracle_3.rds"))
dt_250_oracle <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims1000_oracle_3.rds"))
dt_500_oracle <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims1000_oracle_3.rds"))
dt_1000_oracle <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n1000_nsims1000_oracle_3.rds"))
#dt_2000_oracle <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n2000_nsims1000_oracle_3.rds"))

dt_125_SL <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims1000_SL_3.rds"))
dt_250_SL <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims1000_SL_3.rds"))
dt_500_SL <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims1000_SL_3.rds"))
dt_1000_SL <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n1000_nsims1000_SL_3.rds"))
# dt_2000_SL <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n2000_nsims1000_SL.rds"))

dt_125_ranger <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims1000_ranger_3.rds"))
dt_250_ranger <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims1000_ranger_3.rds"))
dt_500_ranger <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims1000_ranger_3.rds"))
#dt_1000_ranger <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n1000_nsims1000_ranger_3.rds"))
#dt_2000_ranger <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n2000_nsims1000_ranger.rds"))

n.sims <- nrow(dt_125_ranger)
#sample_sizes <- c(125,250)

########################################
########## Oracle
########################################

dt_list_oracle <- list(dt_125_oracle,dt_250_oracle,dt_500_oracle,dt_1000_oracle)
sample_sizes_oracle <- c(125,250,500,1000)

CI_low_oracle <- c()
CI_up_oracle <- c()
test.outcome_oracle <- c()
prob_reject_oracle <- c()
remainder_oracle <- c()
remainder_S1_oracle <- c()
remainder_S2_oracle <- c()

for (i in 1:length(sample_sizes_oracle)){
  CI_low_oracle[[i]] <- dt_list_oracle[[i]]$one_step_RKHSnorm_squared - dt_list_oracle[[i]]$zeta_hat/sample_sizes_oracle[i]
  CI_up_oracle[[i]] <- dt_list_oracle[[i]]$one_step_RKHSnorm_squared + dt_list_oracle[[i]]$zeta_hat/sample_sizes_oracle[i]
  
  test.outcome_oracle[[i]] <- as.numeric(dt_list_oracle[[i]]$one_step_RKHSnorm_squared > dt_list_oracle[[i]]$zeta_hat/sample_sizes_oracle[i])
  
  prob_reject_oracle <- c(prob_reject_oracle, sum(test.outcome_oracle[[i]])/n.sims)
  
  remainder_oracle <- c(remainder_oracle, sum(dt_list_oracle[[i]]$remainder)/n.sims)
  remainder_S1_oracle <- c(remainder_S1_oracle, sum(dt_list_oracle[[i]]$remainder_S1)/n.sims)
  remainder_S2_oracle <- c(remainder_S2_oracle, sum(dt_list_oracle[[i]]$remainder_S2)/n.sims)
}

# Create a data frame for ggplot
data_plot_oracle <- data.frame(sample_size = sample_sizes_oracle, prob_reject = prob_reject_oracle, remainder = remainder_oracle, remainder_S1 = remainder_S1_oracle, remainder_S2 = remainder_S2_oracle, method = "oracle")

########################################
########## SL
########################################

dt_list_SL <- list(dt_125_SL,dt_250_SL,dt_500_SL,dt_1000_SL)
sample_sizes_SL <- c(125,250,500,1000)

CI_low_SL <- c()
CI_up_SL <- c()
test.outcome_SL <- c()
prob_reject_SL <- c()
remainder_SL <- c()
remainder_S1_SL <- c()
remainder_S2_SL <- c()

for (i in 1:length(sample_sizes_SL)){
  
  CI_low_SL[[i]] <- dt_list_SL[[i]]$one_step_RKHSnorm_squared - dt_list_SL[[i]]$zeta_hat/sample_sizes_SL[i]
  CI_up_SL[[i]] <- dt_list_SL[[i]]$one_step_RKHSnorm_squared + dt_list_SL[[i]]$zeta_hat/sample_sizes_SL[i]
  
  test.outcome_SL[[i]] <- as.numeric(dt_list_SL[[i]]$one_step_RKHSnorm_squared > dt_list_SL[[i]]$zeta_hat/sample_sizes_SL[i])
  
  prob_reject_SL <- c(prob_reject_SL, sum(test.outcome_SL[[i]])/n.sims)
  
  remainder_SL <- c(remainder_SL, sum(dt_list_SL[[i]]$remainder)/n.sims)
  remainder_S1_SL <- c(remainder_S1_SL, sum(dt_list_SL[[i]]$remainder_S1)/n.sims)
  remainder_S2_SL <- c(remainder_S2_SL, sum(dt_list_SL[[i]]$remainder_S2)/n.sims)

}

# Create a data frame for ggplot
data_plot_SL <- data.frame(sample_size = sample_sizes_SL, prob_reject = prob_reject_SL, remainder = remainder_SL, remainder_S1 = remainder_S1_SL, remainder_S2 = remainder_S2_SL, method = "SL")

########################################
########## ranger
########################################

dt_list_ranger <- list(dt_125_ranger,dt_250_ranger,dt_500_ranger)
sample_sizes_ranger <- c(125,250,500)

CI_low_ranger <- c()
CI_up_ranger <- c()
test.outcome_ranger <- c()
prob_reject_ranger <- c()
remainder_ranger <- c()
remainder_S1_ranger <- c()
remainder_S2_ranger <- c()

for (i in 1:length(sample_sizes_ranger)){
  CI_low_ranger[[i]] <- dt_list_ranger[[i]]$one_step_RKHSnorm_squared - dt_list_ranger[[i]]$zeta_hat/sample_sizes_ranger[i]
  CI_up_ranger[[i]] <- dt_list_ranger[[i]]$one_step_RKHSnorm_squared + dt_list_ranger[[i]]$zeta_hat/sample_sizes_ranger[i]

  test.outcome_ranger[[i]] <- as.numeric(dt_list_ranger[[i]]$one_step_RKHSnorm_squared > dt_list_ranger[[i]]$zeta_hat/sample_sizes_ranger[i])

  prob_reject_ranger <- c(prob_reject_ranger, sum(test.outcome_ranger[[i]])/n.sims)

  remainder_ranger <- c(remainder_ranger, sum(dt_list_ranger[[i]]$remainder)/n.sims)
  remainder_S1_ranger <- c(remainder_S1_ranger, sum(dt_list_ranger[[i]]$remainder_S1)/n.sims)
  remainder_S2_ranger <- c(remainder_S2_ranger, sum(dt_list_ranger[[i]]$remainder_S2)/n.sims)
}

# Create a data frame for ggplot
data_plot_ranger <- data.frame(sample_size = sample_sizes_ranger, prob_reject = prob_reject_ranger, remainder = remainder_ranger, remainder_S1 = remainder_S1_ranger, remainder_S2 = remainder_S2_ranger, method = "ranger")

########################################
########## Plot Probability of Test Rejection
########################################

data_plot <-  rbind(data_plot_oracle, data_plot_SL, data_plot_ranger)
#data_plot <-  rbind(data_plot_ranger)

# Plotting with ggplot2
ggplot(data_plot, aes(x = sample_size, y = prob_reject, color = method)) +
  geom_line() +
  geom_point() +
  labs(x = "Sample Size", y = "Probability of rejection",
       title = "Sample Size vs Probability of Test Rejection") 

#ggsave(paste0("/Users/pawel/Documents/UW/Projects/Variable_importance/Sim_results/Figure_sim",sim_number,".png"))

# # Plotting with ggplot2
# ggplot(data_plot, aes(x = sample_size, y = remainder, color = method)) +
#   geom_line() +
#   geom_point() +
#   labs(x = "Sample Size", y = "Remainder",
#        title = "Sample Size vs Remainder") 
# 
# # Plotting with ggplot2
# ggplot(data_plot, aes(x = sample_size, y = remainder_S1, color = method)) +
#   geom_line() +
#   geom_point() +
#   labs(x = "Sample Size", y = "Remainder_S1",
#        title = "Sample Size vs Remainder") 
# 
# # Plotting with ggplot2
# ggplot(data_plot, aes(x = sample_size, y = remainder_S2, color = method)) +
#   geom_line() +
#   geom_point() +
#   labs(x = "Sample Size", y = "Remainder_S2",
#        title = "Sample Size vs Remainder") 
# 
# #ggsave(paste0("/Users/pawel/Documents/UW/Projects/Variable_importance/Sim_results/Figure_sim",sim_number,".png"))
# 
#  
# par(mfrow = c(2,2), 
#     mar = c(4,4,4,4))
# 
# qqplot(250 * dt_250_oracle$one_step_RKHSnorm_squared, 125 * dt_125_oracle$one_step_RKHSnorm_squared)
# qqplot(250 * dt_250_oracle$one_step_RKHSnorm_squared, 500 * dt_500_oracle$one_step_RKHSnorm_squared)
# qqplot(250 * dt_250_oracle$one_step_RKHSnorm_squared, 1000 * dt_1000_oracle$one_step_RKHSnorm_squared)
# qqplot(250 * dt_250_oracle$one_step_RKHSnorm_squared, 2000 * dt_2000_oracle$one_step_RKHSnorm_squared)
# 
# par(mfrow = c(2,2), 
#     mar = c(4,4,4,4))
# 
#qqplot(250 * dt_250_ranger$one_step_RKHSnorm_squared, 125 * dt_125_ranger$one_step_RKHSnorm_squared)
#qqplot(250 * dt_250_ranger$one_step_RKHSnorm_squared, 500 * dt_500_ranger$one_step_RKHSnorm_squared)
# qqplot(250 * dt_250_ranger$one_step_RKHSnorm_squared, 1000 * dt_1000_ranger$one_step_RKHSnorm_squared)
# 

# par(mfrow = c(2,2), 
#     mar = c(4,4,4,4))
# 
# qqplot(250 * dt_250_SL$one_step_RKHSnorm_squared, 125 * dt_125_SL$one_step_RKHSnorm_squared)
# qqplot(250 * dt_250_SL$one_step_RKHSnorm_squared, 500 * dt_500_SL$one_step_RKHSnorm_squared)
# qqplot(250 * dt_250_SL$one_step_RKHSnorm_squared, 1000 * dt_1000_SL$one_step_RKHSnorm_squared)
# qqplot(250 * dt_250_SL$one_step_RKHSnorm_squared, 2000 * dt_2000_SL$one_step_RKHSnorm_squared)
# 
#  
# grid.arrange(plot1, plot2, plot3, plot4, nrow = 2, ncol = 2)
# 
# hist(dt_125$zeta_hat,breaks = 100)
# hist(dt_250$zeta_hat,breaks = 100)
# hist(dt_500$zeta_hat,breaks = 100)









