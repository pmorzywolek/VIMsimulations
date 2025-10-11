
VIM_method <- "LOCO"

alternative_type <- "smooth"

# Simulation scenario ("regular" or "reduced" or "HD")
sim_scenario = "HD10"

nuisance_learner <- "ranger"

for (n in c(2000, 1000, 500, 250)){
  for (sigma in c(0, 0.4, 0.8)){
    for (beta in c(0)){
      
      dt_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test1.rds"))
      dt_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test2.rds"))
      dt_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test3.rds"))
      dt_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test4.rds"))
      dt_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test5.rds"))
      dt_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test6.rds"))
      dt_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test7.rds"))
      dt_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test8.rds"))
      dt_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test9.rds"))
      dt_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test10.rds"))
      dt_11 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test11.rds"))
      dt_12 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test12.rds"))
      dt_13 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test13.rds"))
      dt_14 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test14.rds"))
      dt_15 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test15.rds"))
      dt_16 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test16.rds"))
      dt_17 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test17.rds"))
      dt_18 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test18.rds"))
      dt_19 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test19.rds"))
      dt_20 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test20.rds"))
      dt_21 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test21.rds"))
      dt_22 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test22.rds"))
      dt_23 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test23.rds"))
      dt_24 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test24.rds"))
      dt_25 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test25.rds"))

      dt_26 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test01.rds"))
      dt_27 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test02.rds"))
      dt_28 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test03.rds"))
      dt_29 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test04.rds"))
      dt_30 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test05.rds"))
      dt_31 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test06.rds"))
      dt_32 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test07.rds"))
      dt_33 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test08.rds"))
      dt_34 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test09.rds"))
      dt_35 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test010.rds"))
      dt_36 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test011.rds"))
      dt_37 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test012.rds"))
      dt_38 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test013.rds"))
      dt_39 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test014.rds"))
      dt_40 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test015.rds"))
      dt_41 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test016.rds"))
      dt_42 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test017.rds"))
      dt_43 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test018.rds"))
      dt_44 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test019.rds"))
      dt_45 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test020.rds"))
      dt_46 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test021.rds"))
      dt_47 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test022.rds"))
      dt_48 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test023.rds"))
      dt_49 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test024.rds"))
      dt_50 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test025.rds"))
      
      
      #dt <- rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_6, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_13, dt_14, dt_15, dt_16, dt_17, dt_18, dt_19, dt_20, dt_21, dt_22, dt_23, dt_24, dt_25, 
      #            dt_26, dt_27, dt_28, dt_29, dt_30, dt_31, dt_32, dt_33, dt_34, dt_35, dt_36, dt_37, dt_38, dt_39, dt_40, dt_41, dt_42, dt_43, dt_44, dt_45, dt_46, dt_47, dt_48, dt_49, dt_50)


      dt <- rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_6, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_13, dt_14, dt_15, dt_16, dt_17, dt_18, dt_19, dt_20, dt_21, dt_22, dt_23, dt_24, dt_25, 
                  dt_26, dt_27, dt_28, dt_29, dt_30, dt_31, dt_32, dt_33, dt_34, dt_35, dt_36, dt_37, dt_38, dt_39, dt_40)
      
      
      n.sims <- nrow(dt)
      
      # Save the out file for the simulation run
      #saveRDS(dt,paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims",n.sims,"_nboot5000_",nuisance_learner,"_1_",sim_scenario,"_test.rds"))
      
    }
  }
}

