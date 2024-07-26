
# Load necessary libraries
library(ggplot2)

n.sims <- 1000
sim_number <- 4

dt_125_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test1.rds"))
dt_125_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test2.rds"))
dt_125_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test3.rds"))
dt_125_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test4.rds"))
dt_125_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test5.rds"))
dt_125_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test6.rds"))
dt_125_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test7.rds"))
dt_125_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test8.rds"))
dt_125_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test9.rds"))
dt_125_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n125_nsims100_test10.rds"))

dt_250_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test1.rds"))
dt_250_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test2.rds"))
dt_250_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test3.rds"))
dt_250_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test4.rds"))
dt_250_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test5.rds"))
dt_250_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test6.rds"))
dt_250_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test7.rds"))
dt_250_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test8.rds"))
dt_250_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test9.rds"))
dt_250_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n250_nsims100_test10.rds"))

dt_500_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test1.rds"))
dt_500_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test2.rds"))
dt_500_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test3.rds"))
dt_500_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test4.rds"))
dt_500_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test5.rds"))
dt_500_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test6.rds"))
dt_500_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test7.rds"))
dt_500_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test8.rds"))
dt_500_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test9.rds"))
dt_500_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim",sim_number,"/VIM_sim_output_sim",sim_number,"_n500_nsims100_test10.rds"))

dt_125 <-  rbind(dt_125_1, dt_125_2, dt_125_3, dt_125_4, dt_125_5, dt_125_6, dt_125_7, dt_125_8, dt_125_9, dt_125_10) 
dt_250 <-  rbind(dt_250_1, dt_250_2, dt_250_3, dt_250_4, dt_250_5, dt_250_6, dt_250_7, dt_250_8, dt_250_9, dt_250_10)
dt_500 <-  rbind(dt_500_1, dt_500_2, dt_500_3, dt_500_4, dt_500_5, dt_500_6, dt_500_7, dt_500_8, dt_500_9, dt_500_10) 

  
dt_list <- list(dt_125,dt_250,dt_500)

hist(dt_125$n_times_one_step_RKHSnorm_squared)
hist(dt_250$n_times_one_step_RKHSnorm_squared)
hist(dt_500$n_times_one_step_RKHSnorm_squared)

qqplot(dt_125$n_times_one_step_RKHSnorm_squared, dt_250$n_times_one_step_RKHSnorm_squared)
qqplot(dt_125$n_times_one_step_RKHSnorm_squared, dt_500$n_times_one_step_RKHSnorm_squared)
qqplot(dt_250$n_times_one_step_RKHSnorm_squared, dt_500$n_times_one_step_RKHSnorm_squared)

hist(dt_125$zeta_hat,breaks = 100)
hist(dt_250$zeta_hat,breaks = 100)
hist(dt_500$zeta_hat,breaks = 100)

qqplot(dt_125$zeta_hat, dt_250$zeta_hat)
qqplot(dt_125$zeta_hat, dt_500$zeta_hat)
qqplot(dt_250$zeta_hat, dt_500$zeta_hat)
 
sample_sizes <- c(125,250,500)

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
data_plot <- data.frame(sample_size = sample_sizes, prob_reject = prob_reject)

# Plotting with ggplot2
ggplot(data_plot, aes(x = sample_size, y = prob_reject)) +
  geom_line() +
  geom_point() +
  labs(x = "Sample Size", y = "Probability of rejection",
       title = "Sample Size vs Probability of Test Rejection") 

#ggsave(paste0("/Users/pawel/Documents/UW/Projects/Variable_importance/Sim_results/Figure_sim",sim_number,".png"))











