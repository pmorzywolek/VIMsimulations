
alternative.type <- "smooth"

for (n in c(120, 250, 500)){
  for (sigma in c(0, 0.4, 0.8)){
    for (beta in c(0.5, 1)){
      
      dt_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.1.rds"))
      dt_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.2.rds"))
      dt_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.3.rds"))
      dt_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.4.rds"))
      dt_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.5.rds"))
      dt_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.6.rds"))
      dt_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.7.rds"))
      dt_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.8.rds"))
      dt_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.9.rds"))
      dt_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.10.rds"))
      dt_11 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.11.rds"))
      dt_12 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.12.rds"))
      dt_13 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.13.rds"))
      dt_14 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.14.rds"))
      #dt_15 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.15.rds"))
      dt_16 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.16.rds"))
      dt_17 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.17.rds"))
      dt_18 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.18.rds"))
      dt_19 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.19.rds"))
      dt_20 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_SL.HALonly.CV2.20.rds"))
      
      
      dt <-  rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_6, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_13, dt_14, dt_16, dt_17, dt_18, dt_19, dt_20)
      
      n.sims <- nrow(dt)
      
      # Save the out file for the simulation run
      #saveRDS(dt,paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_SL.HALonly.CV2.rds"))
      
    }
  }
}



