
alternative.type <- "smooth"

for (n in c(120)){
  for (sigma in c(0)){
    for (beta in c(5)){
      
      dt_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger1.rds"))
      dt_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger2.rds"))
      dt_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger3.rds"))
      dt_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger4.rds"))
      dt_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger5.rds"))
      dt_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger6.rds"))
      dt_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger7.rds"))
      dt_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger8.rds"))
      dt_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger9.rds"))
      dt_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger10.rds"))
      dt_11 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger11.rds"))
      dt_12 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger12.rds"))
      dt_13 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger13.rds"))
      dt_14 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger14.rds"))
      dt_15 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger15.rds"))
      dt_16 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger16.rds"))
      dt_17 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger17.rds"))
      dt_18 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger18.rds"))
      dt_19 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger19.rds"))
      dt_20 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger20.rds"))
      
      # dt_21 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger01.rds"))
      # dt_22 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger02.rds"))
      # dt_23 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger03.rds"))
      # dt_24 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger04.rds"))
      # dt_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger05.rds"))
      # dt_26 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger06.rds"))
      # dt_27 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger07.rds"))
      # dt_28 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger08.rds"))
      # dt_29 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger09.rds"))
      # dt_30 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger010.rds"))
      # dt_31 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger011.rds"))
      # dt_32 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger012.rds"))
      # dt_33 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger013.rds"))
      # dt_34 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger014.rds"))
      # dt_35 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger015.rds"))
      # dt_36 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger016.rds"))
      # dt_37 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger017.rds"))
      # dt_38 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger018.rds"))
      # dt_39 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger019.rds"))
      # dt_40 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims10_nboot1000_ranger020.rds"))

      
      dt <-  rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_6, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_13, dt_14, dt_15, dt_16, dt_17, dt_18, dt_19, dt_20)
      
      n.sims <- nrow(dt)
      
      # Save the out file for the simulation run
      #saveRDS(dt,paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley_sim_pm/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot1000_ranger.rds"))
      
    }
  }
}






