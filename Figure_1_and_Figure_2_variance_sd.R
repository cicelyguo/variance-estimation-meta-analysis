# Section 4.1 and 4.2: Figure 1 (variance) and Figure 2 (SD).
#
# What this script does
#   It draws many normal samples, estimates the variance or SD from
#   the five-number summary, and compares the proposed estimators
#   with the linear estimators.
#
# Simulation settings used in the paper
#   Distribution: N(50, 17^2)
#   Sample sizes: 5, 9, 21, 61, 101, 201, 301, 401, 501, 601
#     Each of these n equals 4Q + 1, so the sample quartiles are
#     single order statistics.
#   Replications: K = 100,000 for each n
#   Random seed: 10
#
# Two accuracy measures
#   ARE = average of (estimate - sample value) / sample value
#     This asks: if we only have the five-number summary, how close
#     is the reconstructed variance or SD to the usual sample
#     variance or sample SD?
#   Relative MSE = MSE(proposed) / MSE(linear)
#     Both MSEs are measured against the true variance 17^2 or the
#     true SD 17. A value below 1 means the proposed estimator has
#     smaller mean squared error.
#
# Figure layout
#   Top row: ARE of the linear and proposed estimators
#   Bottom row: relative MSE of the proposed estimator
#   Columns: S1 median and range, S2 median and IQR, S3 all three
#
# Output
#   Figure_1_variance_estimation.pdf / .eps
#   Figure_2_sd_estimation.pdf / .eps
#   Four CSV files with the plotted numbers
#
# How to run, from this directory:
#   Rscript Figure_1_and_Figure_2_variance_sd.R
#
# Run time: 25 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   Change nrep, ns, the normal mean and sd, or the seed at the top.
#   To try another distribution, replace rnorm() and the true sigma.

# Find this script's folder and work there, so the CSV and figure
# files are written next to the code even if R was started elsewhere.
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)
source("estimators.R")
source("save_figure.R")

library(ggplot2)    # drawing
library(dplyr)      # filter()
library(tidyr)      # pivot_longer()
library(gridExtra)  # arrange the six panels
library(grid)       # legend grob

nrep <- 1e5
ns <- c(5, 9, 21, 61, 101, 201, 301, 401, 501, 601)
nn <- length(ns)
set.seed(10)

# data_mat has n rows and nrep columns. Each column is one sample.
# The samples are sorted column by column, then the five-number
# summary is read off as order statistics. s is the usual sample SD.
five_from_matrix <- function(data_mat) {
  n <- nrow(data_mat)
  nrep_now <- ncol(data_mat)
  # Sort each column separately. order(col, data) keeps samples apart.
  sorted <- matrix(data_mat[order(col(data_mat), data_mat)], nrow = n, ncol = nrep_now)
  Q <- (n - 1) / 4
  list(
    a = sorted[1, ],            # minimum
    q1 = sorted[Q + 1, ],       # first quartile
    m = sorted[2 * Q + 1, ],    # median
    q3 = sorted[3 * Q + 1, ],   # third quartile
    b = sorted[n, ],            # maximum
    s = apply(data_mat, 2, sd)  # sample SD of each column
  )
}

# For one sample size, compute MSE and ARE of seven estimators:
#   sample, linear S1/S2/S3, proposed S1/S2/S3.
# Variance estimators are compared with the sample variance s^2.
# SD estimators are compared with the sample SD s.
# The proposed SD estimator is the square root of the proposed variance.
summarise_one <- function(n, five, sigma) {
  a <- five$a
  q1 <- five$q1
  m <- five$m
  q3 <- five$q3
  b <- five$b
  s <- five$s

  # Linear SD estimators, then proposed variance estimators.
  s1_linear <- sd_linear_s1(a, b, n)
  s2_linear <- sd_linear_s2(q1, q3, n)
  s3_linear <- sd_linear_s3(a, q1, q3, b, n)
  v1 <- var_proposed_s1(a, m, b, n)
  v2 <- var_proposed_s2(q1, m, q3, n)
  v3 <- var_proposed_s3(a, q1, m, q3, b, n)

  # First entry is the usual sample variance or sample SD.
  estimates_var <- list(s^2, s1_linear^2, s2_linear^2, s3_linear^2, v1, v2, v3)
  estimates_sd <- list(s, s1_linear, s2_linear, s3_linear, sqrt(v1), sqrt(v2), sqrt(v3))
  list(
    # MSE uses the true variance 17^2 or the true SD 17.
    MSE_var = sapply(estimates_var, function(x) mean((x - sigma^2)^2)),
    MSE_sd = sapply(estimates_sd, function(x) mean((x - sigma)^2)),
    # ARE uses the sample variance or sample SD of that same sample.
    ARE_var = sapply(estimates_var, function(x) mean((x - s^2) / s^2)),
    ARE_sd = sapply(estimates_sd, function(x) mean((x - s) / s))
  )
}

# Main simulation loop. One row of each matrix is one sample size.
# Columns follow method_names_are below.
MSE_var <- MSE_sd <- ARE_var <- ARE_sd <- matrix(NA, nn, 7)
sigma <- 17
for (j in seq_len(nn)) {
  n <- ns[j]
  cat("n = ", n, "\n", sep = "")
  # Draw nrep samples of size n from N(50, 17^2).
  data_mat <- matrix(rnorm(n * nrep, mean = 50, sd = sigma), nrow = n)
  one <- summarise_one(n, five_from_matrix(data_mat), sigma)
  MSE_var[j, ] <- one$MSE_var
  MSE_sd[j, ] <- one$MSE_sd
  ARE_var[j, ] <- one$ARE_var
  ARE_sd[j, ] <- one$ARE_sd
}

method_names_are <- c(
  "sample", "S1_linear", "S2_linear", "S3_linear",
  "S1_proposed", "S2_proposed", "S3_proposed"
)
method_names_mse <- c(
  "S1_linear", "S2_linear", "S3_linear",
  "S1_proposed", "S2_proposed", "S3_proposed"
)

# Turn the simulation matrices into data frames. Relative MSE uses
# columns 5:7 (proposed) divided by columns 2:4 (linear).
ARE_var_df <- as.data.frame(cbind(ns, ARE_var))
ARE_sd_df <- as.data.frame(cbind(ns, ARE_sd))
names(ARE_var_df) <- names(ARE_sd_df) <- c("n", method_names_are)

rel_mse_var <- as.data.frame(cbind(ns, MSE_var[, 5:7] / MSE_var[, 2:4]))
rel_mse_sd <- as.data.frame(cbind(ns, MSE_sd[, 5:7] / MSE_sd[, 2:4]))
names(rel_mse_var) <- names(rel_mse_sd) <- c("n", "S1_proposed", "S2_proposed", "S3_proposed")

# ggplot wants one row per point, so the method columns are stacked.
prepare_long_data <- function(data) {
  pivot_longer(data, cols = -n, names_to = "Method", values_to = "Value")
}

# Plot style used in the paper:
#   Proposed: blue solid line, filled circles
#   Linear:   green dashed line, filled triangles
label_names <- c(
  "S1_proposed" = "Proposed",
  "S1_linear" = "Linear",
  "S2_proposed" = "Proposed",
  "S2_linear" = "Linear",
  "S3_proposed" = "Proposed",
  "S3_linear" = "Linear"
)
method_colors <- c(
  "sample" = "hotpink",
  "S1_linear" = "seagreen3",
  "S1_proposed" = "dodgerblue",
  "S2_linear" = "seagreen3",
  "S2_proposed" = "dodgerblue",
  "S3_linear" = "seagreen3",
  "S3_proposed" = "dodgerblue"
)
method_shapes <- c(
  "S1_linear" = 17,     # filled triangle
  "S1_proposed" = 16,   # filled circle
  "S2_linear" = 17,
  "S2_proposed" = 16,
  "S3_linear" = 17,
  "S3_proposed" = 16
)
method_linetypes <- c(
  "S1_linear" = "dashed",
  "S1_proposed" = "solid",
  "S2_linear" = "dashed",
  "S2_proposed" = "solid",
  "S3_linear" = "dashed",
  "S3_proposed" = "solid"
)

scenario_title <- function(scenario) {
  titles <- c(
    S1 = "Median and range",
    S2 = "Median and IQR",
    S3 = "Median, range and IQR"
  )
  titles[[scenario]]
}

# One ARE panel. scenario is "S1", "S2" or "S3".
# Only the middle panel asks for a legend; the combined figure then
# takes that legend and places it under the six panels.
create_main_plot <- function(data, scenario, ytitle = "", show_legend = FALSE) {
  # Keep only the two methods that belong to this scenario.
  filtered_data <- data %>% filter(grepl(paste0("^", scenario, "_"), Method))
  # Draw Proposed first, then Linear, so the legend order is stable.
  filtered_data$Method <- factor(
    filtered_data$Method,
    levels = c(paste0(scenario, "_proposed"), paste0(scenario, "_linear"))
  )
  ggplot(
    filtered_data,
    aes(x = n, y = Value, color = Method, shape = Method, linetype = Method)
  ) +
    geom_point(size = 1.2) +
    geom_line(linewidth = 0.5) +
    labs(title = scenario_title(scenario), x = expression(italic(n)), y = ytitle) +
    scale_color_manual(name = "Method", labels = label_names, values = method_colors) +
    scale_shape_manual(name = "Method", labels = label_names, values = method_shapes) +
    scale_linetype_manual(name = "Method", labels = label_names, values = method_linetypes) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 10),
      legend.position = ifelse(show_legend, "bottom", "none"),
      legend.text = element_text(size = 8),
      axis.title = element_text(colour = "black", size = 9),
      axis.text = element_text(colour = "black"),
      plot.margin = margin(4, 4, 4, 4)
    )
}

# One relative-MSE panel. The dashed horizontal line at 1 is the
# point where the proposed and linear estimators have the same MSE.
create_ratio_plot <- function(plot_data, scenario, metric) {
  create_main_plot(plot_data, scenario, metric) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    # Force the paper style again, in case the ARE scales would otherwise apply.
    geom_line(color = "dodgerblue", linewidth = 0.5, linetype = "solid") +
    geom_point(color = "dodgerblue", size = 1.2, shape = 16) +
    labs(title = " ", x = expression(italic(n)), y = metric)
}

# Pull the legend grob out of a ggplot so it can sit under the grid.
extract_legend <- function(p) {
  grob <- ggplotGrob(p)
  grob$grobs[[which(sapply(grob$grobs, function(x) x$name) == "guide-box")]]
}

# Build the 2-by-3 figure used for both variance and SD.
make_two_row_figure <- function(are_df, ratio_df, y_are, y_ratio) {
  plot_are <- prepare_long_data(are_df)
  plot_ratio <- prepare_long_data(ratio_df)
  # Top row: ARE. The dashed line at 0 is the unbiased reference.
  p1 <- create_main_plot(plot_are, "S1", y_are) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black")
  p2 <- create_main_plot(plot_are, "S2", " ", TRUE) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black")
  p3 <- create_main_plot(plot_are, "S3", " ") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black")
  # Bottom row: relative MSE.
  r1 <- create_ratio_plot(plot_ratio, "S1", y_ratio)
  r2 <- create_ratio_plot(plot_ratio, "S2", " ")
  r3 <- create_ratio_plot(plot_ratio, "S3", " ")
  grid.arrange(
    arrangeGrob(
      p1 + theme(legend.position = "none"),
      p2 + theme(legend.position = "none"),
      p3 + theme(legend.position = "none"),
      r1 + theme(legend.position = "none"),
      r2 + theme(legend.position = "none"),
      r3 + theme(legend.position = "none"),
      nrow = 2
    ),
    extract_legend(p2),
    nrow = 2,
    heights = c(10, 1)
  )
}

figure_var <- make_two_row_figure(ARE_var_df, rel_mse_var, "ARE", "Relative MSE")
figure_sd <- make_two_row_figure(ARE_sd_df, rel_mse_sd, "ARE", "Relative MSE")

save_figure_both(figure_var, "Figure_1_variance_estimation", width = 6, height = 3.9)
save_figure_both(figure_sd, "Figure_2_sd_estimation", width = 6, height = 3.9)

write.csv(ARE_var_df, "Figure_1_are_variance.csv", row.names = FALSE)
write.csv(rel_mse_var, "Figure_1_relative_mse.csv", row.names = FALSE)
write.csv(ARE_sd_df, "Figure_2_are_sd.csv", row.names = FALSE)
write.csv(rel_mse_sd, "Figure_2_relative_mse.csv", row.names = FALSE)
cat("wrote variance and SD figures\n")
print(rel_mse_var, digits = 3)
