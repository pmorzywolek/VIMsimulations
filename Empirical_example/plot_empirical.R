# Plot saved global importance and confidence-band slices. No models are refitted.
# Edit the settings below, then click Source in RStudio.

# Settings -------------------------------------------------------------------
script_dir <- "."                     # Empirical_example folder.
run_name <- "demo"                    # Output subfolder used in run_empirical.R.
results_file <- file.path(script_dir, "results", run_name, "final_results.rds")
plots_dir <- file.path(dirname(results_file), "plots")
text_size <- 18
figure_width <- 975/72                # Dimensions are in inches, as in ggsave().
importance_height <- 375/72
bands_height <- 1170/72

# 1. Load packages and saved numerical outputs --------------------------------
if (!file.exists(file.path(script_dir, "..", "functions.R")))
  stop("Set script_dir to the Empirical_example folder.", call.=FALSE)
source(file.path(script_dir, "..", "functions.R"))
.vim_install_packages("ggplot2")
library(ggplot2)
if (!file.exists(results_file)) stop("No results found. Check script_dir and run_name.", call.=FALSE)
results <- readRDS(results_file)
importance <- results$norm_results
bands <- results$bands
variables <- results$variable_labels
colors <- c(KOI="#E69F00", LOO="#56B4E9", Shapley="#009E73")
importance$method <- factor(importance$method, levels=names(colors))
bands$method <- factor(bands$method, levels=names(colors))
dir.create(plots_dir, recursive=TRUE, showWarnings=FALSE)

# 2. Global importance: saved RKHS norms and confidence intervals --------------
# Offset the three measures vertically within each baseline covariate.
importance$position <- match(importance$variable, rev(variables)) +
  c(KOI=-0.20, LOO=0, Shapley=0.20)[as.character(importance$method)]
importance_plot <- ggplot(importance, aes(colour=method, y=position)) +
  geom_segment(aes(x=lower, xend=upper, yend=position), linewidth=0.5) +
  geom_point(aes(x=estimate), size=3) +
  scale_y_continuous(breaks=seq_along(variables), labels=rev(variables),
                     limits=c(0.5, length(variables)+0.5)) +
  scale_colour_manual(values=colors) +
  labs(x="Variable importance", y="Variable", colour="VIM") +
  theme_bw(base_size=text_size) +
  theme(panel.grid.minor.y=element_blank(), legend.position="right",
        legend.title=element_text(size=text_size), legend.text=element_text(size=text_size-2))

# 3. Confidence bands: one row per covariate, three measure columns ------------
# Continuous covariates use ribbons; categorical levels use vertical intervals.
# These are saved slices of the embedded function at a common reference profile.
x_labels <- c("Age (years)", "Baseline BA.1 NAb (log10)", "BMI", "Country",
              "Baseline S-IgG (Omicron; log10)", "Sex")
band_rows <- lapply(seq_along(variables), function(i) {
  data <- bands[bands$variable == variables[i], ]
  categorical <- unique(data$coordinate_type) == "categorical"
  if (categorical) {
    levels <- results$settings$categorical_levels[[unique(data$covariate)]]
    data$x <- factor(data$coordinate, levels=levels)
  } else data$x <- as.numeric(data$coordinate)

  p <- ggplot(data, aes(x, estimate, colour=method, fill=method)) +
    geom_hline(yintercept=0, linetype="dashed", linewidth=0.5)
  if (categorical) {
    p <- p + geom_errorbar(aes(ymin=lower, ymax=upper), width=0.15, linewidth=0.5) + geom_point(size=1.5)
  } else {
    p <- p + geom_ribbon(aes(ymin=lower, ymax=upper), colour=NA, alpha=0.20) +
      geom_line(linewidth=0.5) + scale_x_continuous(n.breaks=4, expand=expansion(mult=0.1))
  }
  p <- p + facet_grid(variable ~ method) + scale_colour_manual(values=colors) +
    scale_fill_manual(values=colors) + labs(x=x_labels[i], y=NULL) +
    theme_bw(base_size=text_size) +
    theme(legend.position="none", strip.background=element_rect(fill="lightgray", colour="gray"),
          strip.text=element_text(colour="black"), strip.text.y=element_text(angle=-90),
          panel.spacing=grid::unit(0.4, "cm"))
  if (i > 1) p <- p + theme(strip.text.x=element_blank(), strip.background.x=element_blank())
  if (categorical) p <- p + theme(axis.text.x=element_text(angle=45, hjust=1, size=text_size-6))
  p
})

# Align the plotting regions and arrange the six rows with a shared y-label.
# This layout uses grid, which is included with R; no layout package is needed.
panels <- lapply(band_rows, ggplotGrob)
shared_widths <- do.call(grid::unit.pmax, lapply(panels, function(p) p$widths))
for (i in seq_along(panels)) {
  panels[[i]]$widths <- shared_widths
  panels[[i]]$name <- paste0("band_row_", i)
  panels[[i]]$vp <- grid::viewport(layout.pos.row=i, layout.pos.col=2)
}
y_label <- grid::textGrob("RKHS-embedded local variable importance", rot=90,
  gp=grid::gpar(fontsize=text_size),
  vp=grid::viewport(layout.pos.row=c(1, length(variables)), layout.pos.col=1))
confidence_plot <- grid::grobTree(y_label, do.call(grid::grobTree, panels),
  vp=grid::viewport(layout=grid::grid.layout(length(variables), 2,
                                          widths=grid::unit(c(0.035, 1), "null"))))

# 4. Save both figures as PDF and PNG -----------------------------------------
for (format in c("pdf", "png")) {
  ggsave(file.path(plots_dir, paste0("importance.", format)), importance_plot,
         width=figure_width, height=importance_height, dpi=200, bg="white")
  ggsave(file.path(plots_dir, paste0("confidence_bands_three_columns.", format)), confidence_plot,
         width=figure_width, height=bands_height, dpi=200, bg="white")
}
if (interactive()) {
  print(importance_plot)
  grid::grid.newpage()
  grid::grid.draw(confidence_plot)
}
message("Saved global importance and confidence-band figures in ", normalizePath(plots_dir, winslash="/"))
