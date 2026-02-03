# ==============================================================================
# Title:        Reproduce Simulation Figures (Fig 1 & Fig 2)
#
# Description:  This script reproduces the main simulation results presented in
#               the manuscript using the summarized dataset.
#
#               - Figure 1: Gamma Similarity Analysis (Direction 1 / C2).
#                 Compares convergence behavior across high-dimensional settings
#                 q = 200 (Panel a) and q = 500 (Panel b).
#
#               - Figure 2: Estimation & Inference Performance.
#                 Aggregates metrics (Beta Estimate, MSE, CP, CI Width) for:
#                 * Row 1: Beta_10 in Direction 1 (C2)
#                 * Row 2: Beta_25 in Direction 2 (C3)
#
# Data Source:  "Simulation_Summary.rds"
#               This dataset contains pre-aggregated results from the raw
#               simulation experiments.
#
# Note:         The repository also includes the full source code for the HCAP
#               method. Users wishing to replicate the raw simulations from
#               scratch can use the provided functions with the parameters
#               specified in the manuscript. For convenience and speed, this
#               script relies on the pre-processed summary data.
# ==============================================================================

# Load necessary libraries
library(dplyr)
library(ggplot2)
library(latex2exp)
library(patchwork)
library(magick)

# ==============================================================================
# 1. Setup & Data Loading
# ==============================================================================

# Input data path
data_path <- "./processed_data/Simulation_Summary.rds"
if (!file.exists(data_path)) stop("Data file not found. Please check './processed_data/'.")

# Output directory for figures
output_dir <- "./figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Load Data
final_df <- readRDS(data_path)
cat("Data loaded successfully. Total rows:", nrow(final_df), "\n")


# ==============================================================================
# 2. Figure 1: Gamma Similarity (Convergence)
# ==============================================================================

# Extract unique Gamma values
get_gamma_data <- function(df, target_q, target_d) {
  df %>%
    filter(q == target_q, direction == target_d) %>%
    distinct(n, T, q, replicate, direction, .keep_all = TRUE) %>%
    filter(gamma_similarity > 0.5) 
}

# Plotting function for Gamma
plot_gamma_panel <- function(df, title_label, remove_ylab = FALSE) {
  if(nrow(df) == 0) return(ggplot() + theme_void())
  
  plot_df <- df %>%
    group_by(n, T) %>%
    summarise(gsim = median(gamma_similarity, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      sample = as.factor(n), 
      type = factor(paste0("T=", T), levels = c("T=50","T=100","T=200","T=500","T=1000"))
    )
  
  p <- ggplot(plot_df, aes(x=sample, y=gsim, group=type, color=type, shape=type, linetype=type)) +
    geom_line() + geom_point(size=2) +
    scale_color_manual(values = c("T=50"="#1B9E77", "T=100"="#EDB85D", "T=200"="#6595A3", "T=500"="#E7713B", "T=1000"="#B85798")) +
    scale_shape_manual(values = c("T=50"=3, "T=100"=16, "T=200"=17, "T=500"=15, "T=1000"=18)) +
    scale_linetype_manual(values = c("T=50"="dotted", "T=100"="solid", "T=200"="longdash", "T=500"="twodash", "T=1000"="dotdash")) +
    theme_bw() + 
    theme(legend.position="bottom", legend.title=element_blank(), 
          plot.title=element_text(face='bold'), panel.grid=element_blank()) +
    geom_hline(yintercept=1, colour="grey", linetype="dotdash") +
    ylab(TeX("$|\\langle \\hat{\\gamma}, \\gamma \\rangle|$")) + xlab("N") + ggtitle(title_label)
  
  if(remove_ylab) p <- p + theme(axis.title.y = element_blank())
  return(p)
}

# Generate and Combine Plots
p1 <- plot_gamma_panel(get_gamma_data(final_df, 200, 1), "(a) q=200")
p2 <- plot_gamma_panel(get_gamma_data(final_df, 500, 1), "(b) q=500", remove_ylab=TRUE)

fig1 <- (p1 | p2) + plot_layout(guides="collect") & theme(legend.position="bottom")
print(fig1)

# Save
save_path_f1 <- file.path(output_dir, "Gamma_Similarity_C2_Comparison.png")
ggsave(save_path_f1, fig1, width = 8, height = 4, dpi = 600)
cat("Figure 1 saved to:", save_path_f1, "\n")


# ==============================================================================
# 3. Figure 2: Beta Estimation Performance
# ==============================================================================

# Define plotting styles globally
my_colors <- c("T=50"="#1B9E77", "T=100"="#EDB85D", "T=200"="#6595A3", "T=500"="#E7713B", "T=1000"="#B85798")
my_shapes <- c("T=50"=3, "T=100"=16, "T=200"=17, "T=500"=15, "T=1000"=18)
my_linetypes <- c("T=50"="dotted", "T=100"="solid", "T=200"="longdash", "T=500"="twodash", "T=1000"="dotdash")

# Generic plotting function to avoid repetition
plot_single_metric <- function(df, y_col, y_label, hline_val=NULL) {
  p <- ggplot(df, aes(x = sample, y = .data[[y_col]], group = type, color = type, shape = type, linetype = type)) +
    geom_line(size = 1.8) + geom_point(size = 4, stroke = 1.3) +
    scale_color_manual(values = my_colors) + 
    scale_shape_manual(values = my_shapes) + 
    scale_linetype_manual(values = my_linetypes) +
    theme_bw() +
    theme(legend.position = "bottom", legend.title = element_blank(),
          plot.title = element_text(face = 'bold', size = 25), 
          axis.title = element_text(size = 20, face = 'bold'), 
          axis.text = element_text(size = 20, face = 'bold'),
          panel.grid = element_blank()) +
    ylab(TeX(y_label)) + xlab("N")
  
  if(!is.null(hline_val)) {
    p <- p + geom_hline(yintercept = hline_val, colour = "black", linetype = "dotdash")
  }
  return(p)
}

target_q_for_plot <- 500 

for (dire in c(1, 2)) {
  
  # Select target dimensions based on direction
  target_dim_seq <- if (dire == 1) c(10, 20, 30, 40) else c(15, 25, 35, 40)
  
  for (target_dim in target_dim_seq) {
    
    # Filter Data
    filtered_df <- subset(final_df, 
                          q == target_q_for_plot & 
                            gamma_similarity > 0.5 & 
                            direction == dire & 
                            dim == target_dim & 
                            abs(true_beta - beta_value) < 10)
    
    if (nrow(filtered_df) == 0) next
    
    curr_true_beta <- unique(filtered_df$true_beta)[1]
    filtered_df$mse <- (filtered_df$beta_value - filtered_df$true_beta)^2
    
    # Aggregate Data
    plot_df <- filtered_df %>%
      group_by(n, T) %>%
      summarise(
        beta = mean(beta_value, na.rm = TRUE),
        cp = mean(coverage, na.rm = TRUE),
        mse = mean(mse, na.rm = TRUE),
        width = 2 * mean(se, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        sample = as.factor(n),
        type = factor(paste0("T=", T), levels = c("T=50", "T=100", "T=200", "T=500", "T=1000"))
      )
    
    # Generate and Save 4 Plots
    # 1. Beta
    p_beta <- plot_single_metric(plot_df, "beta", paste0("$\\hat{\\beta}_{", target_dim, "}$"), curr_true_beta)
    ggsave(file.path(output_dir, paste0("cov_", dire, "_", target_dim, "_beta_estimation_plot.png")), p_beta, width = 8, height = 7, dpi = 300)
    
    # 2. CP
    p_cp <- plot_single_metric(plot_df, "cp", paste0("CP($\\hat{\\beta}_{", target_dim, "}$)"), 0.95)
    ggsave(file.path(output_dir, paste0("cov_", dire, "_", target_dim, "_coverage_probability_plot.png")), p_cp, width = 8, height = 7, dpi = 300)
    
    # 3. MSE
    p_mse <- plot_single_metric(plot_df, "mse", paste0("MSE($\\hat{\\beta}_{", target_dim, "}$)"), 0)
    ggsave(file.path(output_dir, paste0("cov_", dire, "_", target_dim, "_mse_plot.png")), p_mse, width = 8, height = 7, dpi = 300)
    
    # 4. Width
    p_width <- plot_single_metric(plot_df, "width", paste0("Width of CI($\\hat{\\beta}_{", target_dim, "}$)"), 0)
    ggsave(file.path(output_dir, paste0("cov_", dire, "_", target_dim, "_ci_width_plot.png")), p_width, width = 8, height = 7, dpi = 300)
    
    cat("Saved plots for Direction:", dire, " Dim:", target_dim, "\n")
  }
}

# ==============================================================================
# 4. Image Stitching
# ==============================================================================

img_filenames <- c(
  "cov_1_10_beta_estimation_plot.png",
  "cov_1_10_mse_plot.png",
  "cov_1_10_coverage_probability_plot.png",
  "cov_1_10_ci_width_plot.png",
  "cov_2_25_beta_estimation_plot.png",
  "cov_2_25_mse_plot.png",
  "cov_2_25_coverage_probability_plot.png",
  "cov_2_25_ci_width_plot.png"
)

# Only proceed if all files exist
if (all(file.exists(file.path(output_dir, img_filenames)))) {
  
  labels <- letters[1:8]
  images <- list()
  
  for (i in seq_along(img_filenames)) {
    path <- file.path(output_dir, img_filenames[i])
    img <- image_read(path)
    img <- image_scale(img, "70%")
    img <- image_annotate(img, paste0("(", labels[i], ")"), 
                          size = 60, weight = 700, gravity = "northwest", color = "black")
    img <- image_border(img, "white", "10x10")
    images[[i]] <- img
  }
  
  # Grid Layout
  row1 <- image_append(c(images[[1]], images[[2]], images[[3]], images[[4]]))
  row2 <- image_append(c(images[[5]], images[[6]], images[[7]], images[[8]]))
  final_image <- image_append(c(row1, row2), stack = TRUE)
  
  save_path_f2 <- file.path(output_dir, "combined_beta10_beta25_q_500.png")
  image_write(final_image, path = save_path_f2)
  cat("Combined Figure 2 saved successfully to:", save_path_f2, "\n")
  
} else {
  cat("Warning: Some individual plot files are missing. Stitching skipped.\n")
}