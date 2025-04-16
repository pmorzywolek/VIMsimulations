
alternative.type <- "smooth"

for (n in c(1000)){
  for (sigma in c(0, 0.4)){
    for (beta in c(1, 5)){
      
      dt_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger1.rds"))
      dt_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger2.rds"))
      dt_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger3.rds"))
      dt_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger4.rds"))
      dt_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger5.rds"))
      dt_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger6.rds"))
      dt_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger7.rds"))
      dt_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger8.rds"))
      dt_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger9.rds"))
      dt_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger10.rds"))
      dt_11 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger11.rds"))
      dt_12 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger12.rds"))
      dt_13 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger13.rds"))
      dt_14 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger14.rds"))
      dt_15 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger15.rds"))
      dt_16 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger16.rds"))
      dt_17 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger17.rds"))
      dt_18 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger18.rds"))
      dt_19 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger19.rds"))
      dt_20 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger20.rds"))
      
      dt_21 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger01.rds"))
      dt_22 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger02.rds"))
      dt_23 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger03.rds"))
      dt_24 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger04.rds"))
      dt_25 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger05.rds"))
      dt_26 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger06.rds"))
      dt_27 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger07.rds"))
      dt_28 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger08.rds"))
      dt_29 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger09.rds"))
      dt_30 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger010.rds"))
      dt_31 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger011.rds"))
      dt_32 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger012.rds"))
      dt_33 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger013.rds"))
      dt_34 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger014.rds"))
      dt_35 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger015.rds"))
      dt_36 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger016.rds"))
      dt_37 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger017.rds"))
      dt_38 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger018.rds"))
      dt_39 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger019.rds"))
      dt_40 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger020.rds"))

      
      dt <-  rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_6, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_13, dt_14, dt_15, dt_16, dt_17, dt_18, dt_19, dt_20,
                   dt_21, dt_22, dt_23, dt_24, dt_25, dt_26, dt_27, dt_28, dt_29, dt_30, dt_31, dt_32, dt_33, dt_34, dt_35, dt_36, dt_37, dt_38, dt_39, dt_40)
      
      n.sims <- nrow(dt)
      
      # Save the out file for the simulation run
      #saveRDS(dt,paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims",n.sims,"_nboot10000_HALranger.rds"))
      
    }
  }
}



# beta <- 1
# sigma <- 0
# n <- 1000
# 
# alternative.type <- "rough"
# 
# for (i in 1:20){
#       
#       dt_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/Sims_intermediate/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims25_nboot10000_HALranger00",i,".rds"))
#       dt_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/Sims_intermediate/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims25_nboot10000_HALranger000",i,".rds"))
#       
#       dt <-  rbind(dt_1, dt_2)
#       
#       n.sims <- nrow(dt)
#       
#       # Save the out file for the simulation run
#       saveRDS(dt,paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/Sim_pm/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative.type,"_nsims50_nboot10000_HALranger",i,".rds"))
# 
# }



