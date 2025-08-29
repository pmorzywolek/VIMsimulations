
library(ggplot2)
library(gridExtra)
library(patchwork)
library(grid)

n.sims <- 1000
n.boot <- 5000

# Simulation scenario ("regular" or "reduced" or "HD10")
sim_scenario <- "HD10"

VIM_methods <- c("Shapley", "LOO", "KOI")
beta_levels <- c(0, 1, 5)  # 0 = null, 1 = smooth alt, 5 = rough alt
sigma_levels <- c(0, 0.4, 0.8)
sample_sizes <- c(250, 500, 1000, 2000)
alternative_types <- c("smooth", "rough")

# Initialize empty data frame with correct column types
data_plot <- data.frame(
  VIM_method = character(0),
  sample_size = numeric(0),
  beta = numeric(0),
  simulation_setting = character(0),
  sigma = numeric(0),
  prob_reject = numeric(0),
  upper = numeric(0),
  lower = numeric(0),
  stringsAsFactors = FALSE
)

for (VIM_method in VIM_methods) {
  for (n in sample_sizes) {
    for (beta in beta_levels) {
      for (alternative_type in alternative_types) {
          for (sigma in sigma_levels) {
          
          # Only include beta != 0 for rough alternative
          if (alternative_type == "smooth" || (alternative_type == "rough" && beta != 0)) {
            
            # Load data depending on method
            if (VIM_method == "Shapley") {
              dt0 <- readRDS(paste0(
                "~/Documents/UW/Projects/Variable_importance/Sim_results/Shapley/Shapley_VIM_sim_output_n",
                n, "_sigma", sigma, "_beta", beta, "_", alternative_type,
                "_nsims", n.sims, "_nboot", n.boot, "_ranger_10_", sim_scenario, "_updated.rds" # (updated for reduced)
              ))
            } else if (VIM_method == "LOO") {
              dt0 <- readRDS(paste0(
                "~/Documents/UW/Projects/Variable_importance/Sim_results/LOCO/VIM_sim_output_n",
                n, "_sigma", sigma, "_beta", beta, "_", alternative_type,
                "_nsims", n.sims, "_nboot", n.boot, "_ranger_10_", sim_scenario, "_updated.rds"
              ))
            } else if (VIM_method == "KOI") {
              dt0 <- readRDS(paste0(
                "~/Documents/UW/Projects/Variable_importance/Sim_results/LOCO/VIM_sim_output_n",
                n, "_sigma", sigma, "_beta", beta, "_", alternative_type,
                "_nsims", n.sims, "_nboot", n.boot, "_ranger_1_", sim_scenario, "_updated.rds"
              ))
            }
            
            # Define simulation setting label
            if (alternative_type == "rough") {
              simulation_setting <- "Rough alternatives"
            } else if (alternative_type == "smooth" && beta != 0) {
              simulation_setting <- "Smooth alternatives"
            } else if (alternative_type == "smooth" && beta == 0) {
              simulation_setting <- "Null"
            }
            
            # Calculate CI and test rejection probability
            CI_low <- dt0$one_step_RKHSnorm_squared - dt0$zeta_hat / n
            CI_up <- dt0$one_step_RKHSnorm_squared + dt0$zeta_hat / n
            
            test.outcome <- as.numeric(dt0$one_step_RKHSnorm_squared > dt0$zeta_hat / n)
            prob_reject <- sum(test.outcome) / n.sims
            
            st.error <- sqrt((0.05 * 0.95) / n.sims)
            upper <- prob_reject + 1.96 * st.error
            lower <- prob_reject - 1.96 * st.error
            
            # Create a data frame row with proper names and types
            data_plot0 <- data.frame(
              VIM_method = VIM_method,
              sample_size = n,
              beta = beta,
              simulation_setting = simulation_setting,
              sigma = sigma,
              prob_reject = prob_reject,
              upper = upper,
              lower = lower,
              stringsAsFactors = FALSE
            )
            
            # Append new row to data_plot
            data_plot <- rbind(data_plot, data_plot0)
          }
        }
      }
    }
  }
}


# Convert columns to factors
data_plot$simulation_setting <- factor(
  data_plot$simulation_setting,
  levels = c("Null", "Smooth alternatives", "Rough alternatives")
)
data_plot$VIM_method <- factor(data_plot$VIM_method, levels = c("LOO", "KOI", "Shapley", "Shapley approx."))

# ---------------------------------------------
# Manual color mapping
# ---------------------------------------------
# Label combination string: "β=1, σ=0.4"
data_plot$group_label <- paste0(data_plot$beta, ", ", data_plot$sigma)

# Define fixed color palette (you can expand this as needed)
manual_colors <- c(
  "0, 0"   = "#E69F00",  
  "0, 0.4" = "#56B4E9", 
  "0, 0.8" = "#009E73", 
  "1, 0"   = "#F0E442",  
  "1, 0.4" = "#0072B2",  
  "1, 0.8" = "#D55E00", 
  "5, 0"   = "#CC79A7",  
  "5, 0.4" = "#999999",  
  "5, 0.8" = "#000000"   
)

cbPalette <- c(
  "#E69F00", "#56B4E9", "#009E73",
  "#F0E442", "#0072B2", "#D55E00",
  "#CC79A7", "#999999", "#000000"
)

# Ensure group_label is a factor with correct levels
data_plot$group_label <- factor(data_plot$group_label, levels = names(manual_colors))

# ---------------------------------------------
# Plotting function
# ---------------------------------------------

# Single plot for all data
p_all <- ggplot(data_plot, aes(x = sample_size, y = prob_reject, color = group_label, group = group_label)) +
  geom_point() +
  geom_line() +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "black") +
  ggh4x::facet_grid2(VIM_method ~ simulation_setting, scales = "free_y", independent = "y") +
  labs(
    x = "Sample Size",
    y = "Probability of Rejection",
    color = expression(paste(beta, ", ", sigma))
  ) +
  scale_color_manual(values = manual_colors, drop = FALSE) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "lightgray", color = "gray"),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16)
  ) 

print(p_all)



# Make sure simulation_setting and VIM_method are factors
data_plot$simulation_setting <- factor(data_plot$simulation_setting, levels = c("(a) Null", "(b) Smooth alternatives", "(c) Rough alternatives"))
data_plot$VIM_method <- factor(data_plot$VIM_method, levels = c("LOO", "KOI", "Shapley"))
#data_plot$group_label <- paste0("β=", data_plot$beta, ", σ=", data_plot$sigma)
data_plot$group_label <- paste0(data_plot$beta, ", ", data_plot$sigma)


# Define color-blind friendly palette (enough colors for sigma–beta combos)
cbPalette <- c(
  "#E69F00", "#56B4E9", "#009E73",
  "#F0E442", "#0072B2", "#D55E00",
  "#CC79A7", "#999999", "#000000"
)

# In the make_plot function, add scale_color_manual(values = cbPalette)
make_plot <- function(sim_setting, ylim_range = NULL) {
  df <- subset(data_plot, simulation_setting == sim_setting)
  p <- ggplot(df, aes(x = sample_size, y = prob_reject, color = group_label, group = group_label)) +
    geom_point() +
    geom_line() +
    #geom_errorbar(aes(ymin = lower, ymax = upper), width = 50) +
    geom_hline(yintercept = 0.05, linetype = "dashed", color = "black") +
    facet_wrap(~VIM_method, ncol = 1) +
    labs(
      title = sim_setting,
      x = "Sample Size",
      y = "Probability of Rejection",
      color = expression(paste(beta, ", ", sigma))
    ) +
    scale_color_manual(values = cbPalette) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      strip.background = element_rect(fill = "lightgray", color = "gray")
      #strip.text = element_blank(),         # Remove facet titles
      #strip.background = element_blank() 
      )
  
  if (!is.null(ylim_range)) {
    p <- p + ylim(ylim_range)
  }
  return(p)
}

# Generate plots
p_null   <- make_plot("(a) Null", ylim_range = c(0, 0.05))
p_smooth <- make_plot("(b) Smooth alternatives")
p_rough  <- make_plot("(c) Rough alternatives")

# Combine into a 3x3 layout (by column)
final_plot <- p_null | p_smooth | p_rough
final_plot


# # Combine and set a single x and y axis label
# final_plot <- (p_null | p_smooth | p_rough) & 
#   theme(
#     axis.title.y = element_blank(),
#     axis.title.x = element_blank()
#   ) &
#   plot_annotation(
#     title = NULL,
#     caption = NULL,
#     theme = theme(
#       plot.margin = margin(10, 10, 10, 10),
#       axis.title.y.left = element_text(size = 14, margin = margin(r = 10)),
#       axis.title.x.bottom = element_text(size = 14, margin = margin(t = 10))
#     )
#   )
# final_plot
# 
# # Remove x-axis label from individual plots
# final_plot_clean <- final_plot & 
#   theme(axis.title.x = element_blank())
# 
# # Add global x-axis label via patchwork
# final_plot_annotated <- final_plot_clean + 
#   plot_annotation(
#     theme = theme(
#       plot.margin = margin(20, 10, 10, 10)
#     )
#   ) & 
#   theme(
#     legend.position = "bottom"
#   )
# 
# # Draw the plot
# print(final_plot_annotated)
# 
# # Now manually add the x-axis label above the legend
# grid.text("Sample Size", y = unit(0.12, "npc"), gp = gpar(fontsize = 14))  # adjust y to position above legend
# grid.text("Probability of Rejection", x = unit(0.02, "npc"), rot = 90, gp = gpar(fontsize = 14))
