
VIM_method <- "Shapley"

alternative_type <- "smooth"

# Simulation scenario ("regular" or "reduced" or "HD")
sim_scenario = "HD10"

nuisance_learner <- "ranger"

for (n in c(2000, 1000, 500, 250)){
  for (sigma in c(0, 0.4, 0.8)){
    for (beta in c(0,1,5)){
      
      dt_1 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new1.rds"))
      dt_2 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new2.rds"))
      dt_3 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new3.rds"))
      dt_4 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new4.rds"))
      dt_5 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new5.rds"))
      #dt_6 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new6.rds"))
      dt_7 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new7.rds"))
      dt_8 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new8.rds"))
      dt_9 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new9.rds"))
      dt_10 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new10.rds"))
      dt_11 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new11.rds"))
      dt_12 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new12.rds"))
      #dt_13 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new13.rds"))
      dt_14 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new14.rds"))
      dt_15 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new15.rds"))
      dt_16 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new16.rds"))
      dt_17 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new17.rds"))
      dt_18 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new18.rds"))
      dt_19 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new19.rds"))
      dt_20 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new20.rds"))
      dt_21 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new21.rds"))
      dt_22 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new22.rds"))
      dt_23 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new23.rds"))
      dt_24 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new24.rds"))
      dt_25 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new25.rds"))

      dt_26 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new01.rds"))
      dt_27 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new02.rds"))
      dt_28 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new03.rds"))
      dt_29 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new04.rds"))
      dt_30 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new05.rds"))
      dt_31 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new06.rds"))
      dt_32 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new07.rds"))
      dt_33 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new08.rds"))
      dt_34 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new09.rds"))
      dt_35 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new010.rds"))
      dt_36 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new011.rds"))
      dt_37 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new012.rds"))
      dt_38 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new013.rds"))
      dt_39 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new014.rds"))
      dt_40 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new015.rds"))
      dt_41 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new016.rds"))
      #dt_42 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new017.rds"))
      dt_43 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new018.rds"))
      dt_44 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new019.rds"))
      dt_45 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new020.rds"))
      dt_46 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new021.rds"))
      dt_47 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new022.rds"))
      dt_48 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new023.rds"))
      dt_49 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new024.rds"))
      dt_50 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new025.rds"))
      
      # dt_51 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new001.rds"))
      # dt_52 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new002.rds"))
      # dt_53 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new003.rds"))
      # dt_54 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new004.rds"))
      # dt_55 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new005.rds"))
      # dt_56 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new006.rds"))
      # dt_57 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new007.rds"))
      # dt_58 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new008.rds"))
      # dt_59 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new009.rds"))
      # dt_60 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0010.rds"))
      # dt_61 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0011.rds"))
      # dt_62 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0012.rds"))
      # dt_63 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0013.rds"))
      # dt_64 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0014.rds"))
      # dt_65 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0015.rds"))
      # dt_66 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0016.rds"))
      # dt_67 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0017.rds"))
      # dt_68 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0018.rds"))
      # dt_69 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0019.rds"))
      # dt_70 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0020.rds"))
      # dt_71 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0021.rds"))
      # dt_72 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0022.rds"))
      # dt_73 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0023.rds"))
      # dt_74 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0024.rds"))
      # dt_75 <- readRDS(paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/raw/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims25_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new0025.rds"))
      
      #dt <- rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_6, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_13, dt_14, dt_15, dt_16, dt_17, dt_18, dt_19, dt_20, dt_21, dt_22, dt_23, dt_24, dt_25, 
      #            dt_26, dt_27, dt_28, dt_29, dt_30, dt_31, dt_32, dt_33, dt_34, dt_35, dt_36, dt_37, dt_38, dt_39, dt_40, dt_41, dt_42, dt_43, dt_44, dt_45, dt_46, dt_47, dt_48, dt_49, dt_50)

      dt <- rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_14, dt_15, dt_16, dt_17, dt_18, dt_19, dt_20, dt_21, dt_22, dt_23, dt_24, dt_25, 
                  dt_26, dt_27, dt_28, dt_29, dt_30, dt_31, dt_32, dt_33, dt_34, dt_35, dt_36, dt_37, dt_38, dt_39, dt_40, dt_41, dt_43)
      
      #dt <- rbind(dt_1, dt_2, dt_3, dt_4, dt_5, dt_6, dt_7, dt_8, dt_9, dt_10, dt_11, dt_12, dt_13, dt_14, dt_15, dt_16, dt_17, dt_18, dt_19, dt_20, dt_21, dt_22, dt_23, dt_24, dt_25, 
      #            dt_26, dt_27, dt_28, dt_29, dt_30, dt_31, dt_32, dt_33, dt_34, dt_35, dt_36, dt_37, dt_38, dt_39, dt_40, dt_41, dt_42, dt_43, dt_44, dt_45, dt_46, dt_47, dt_48, dt_49, dt_50,
      #            dt_51, dt_52, dt_53, dt_54, dt_55, dt_56, dt_57, dt_58, dt_59, dt_60, dt_61, dt_62, dt_63, dt_64, dt_65, dt_66, dt_67, dt_68, dt_69, dt_70, dt_71, dt_72, dt_73, dt_74, dt_75)
      

      
      n.sims <- nrow(dt)
      
      # Save the out file for the simulation run
      #saveRDS(dt,paste0("~/Documents/UW/Projects/Variable_importance/Sim_results/",VIM_method,"/Shapley_VIM_sim_output_n",n,"_sigma",sigma,"_beta",beta,"_",alternative_type,"_nsims",n.sims,"_nboot5000_",nuisance_learner,"_10_",sim_scenario,"_updated_new.rds"))
      
    }
  }
}

