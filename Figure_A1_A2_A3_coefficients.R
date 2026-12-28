# Appendix B: Figures B1, B2 and B3, coefficient approximations.
#
# What the figures show
#   Green points: Monte Carlo coefficients for n up to 601
#   Red curves:   the approximation formulas used in the estimators
#     theta1 ≈ 0.9/n^1.5 + 0.0754 ln(ln n) - 0.015
#     theta2 ≈ 0.66/n^0.25 - 0.33
#     beta1  ≈ 0.48 n / (n - 1)
#     beta2  ≈ 0.6/n + 0.135
#     w3     ≈ 1 / (1 + 0.07 n^0.6)
#   If the red curve follows the green points, the closed-form
#   approximation is accurate enough for practice.
#
# Figure B1: theta1 and theta2, median and range
# Figure B2: beta1 and beta2, median and IQR
# Figure B3: w3, median, range and IQR
#
# Input
#   Table_B1_coefficients_appendix.csv
# Output
#   Figure_B1_theta, Figure_B2_beta, Figure_B3_w3, each as PDF and EPS
#
# How to run, from this directory:
#   Rscript Figure_B1_B2_B3_coefficients.R
#
# Run time: 1 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   To plot a new approximation, change the *_approx() functions in
#   estimators.R. This figure script will pick up the new curves.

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

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

coef_path <- "Table_B1_coefficients_appendix.csv"
if (!file.exists(coef_path)) {
  stop("Table_B1_coefficients_appendix.csv is missing. Run Table_B1_combine_coefficients.R first.")
}

coef <- read.csv(coef_path)
# The figures only go up to n = 601. Table B1 also has 801 and 1001.
points <- coef[coef$n <= 601, c("n", "theta1", "theta2", "beta1", "beta2", "w3")]

# Stack the five coefficient columns so each point is one row.
data_long <- points %>%
  pivot_longer(cols = -n, names_to = "variable", values_to = "value")

# A dense grid of n values so the red approximation looks smooth.
curve_data <- data.frame(n = seq(5, 601, length.out = 200)) %>%
  mutate(
    theta1 = theta1_approx(n),
    theta2 = theta2_approx(n),
    beta1 = beta1_approx(n),
    beta2 = beta2_approx(n),
    w3 = w3_approx(n)
  ) %>%
  pivot_longer(cols = -n, names_to = "variable", values_to = "curve_value")

# Mathematical labels used as panel titles.
variable_labels <- list(
  theta1 = expression(theta[1]),
  theta2 = expression(theta[2]),
  beta1 = expression(beta[1]),
  beta2 = expression(beta[2]),
  w3 = expression(italic(w)[3])
)

# Draw one coefficient. The legend is hidden because the caption
# already says that green points are Monte Carlo values and red
# lines are the approximations.
plot_variable <- function(var) {
  ggplot() +
    geom_line(
      data = curve_data %>% filter(variable == var),
      aes(x = n, y = curve_value, color = "Fitted curve"),
      linewidth = 1
    ) +
    geom_point(
      data = data_long %>% filter(variable == var),
      aes(x = n, y = value, color = "True coefficient values"),
      size = 1.9
    ) +
    labs(
      title = variable_labels[[var]],
      x = expression(italic(n)),
      y = "Coefficient values"
    ) +
    scale_color_manual(values = c("#FF4040", "springgreen3")) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.position = "none"
    )
}

# | places two panels side by side.
figure_theta <- plot_variable("theta1") | plot_variable("theta2")
figure_beta <- plot_variable("beta1") | plot_variable("beta2")
figure_w3 <- plot_variable("w3")

save_figure_both(figure_theta, "Figure_B1_theta", width = 6, height = 3)
save_figure_both(figure_beta, "Figure_B2_beta", width = 6, height = 3)
save_figure_both(figure_w3, "Figure_B3_w3", width = 3, height = 3)
cat("wrote coefficient figures\n")
