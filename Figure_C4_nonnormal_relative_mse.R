# Appendix C: Figure C4, relative MSE under mild departures from normality.
#
# What this script does
#   The proposed estimators were derived under normality. This figure
#   checks whether they still have smaller MSE than the linear
#   estimators when the data are only roughly normal.
#   The script first simulates the data, then draws the figure.
#   Only the first row shows the scenario titles. Rows 2 and 3 hide them.
#
# Distributions
#   log-normal(location = 4, scale = 0.2)
#   chi-square(15)
#   t(20)
# Sample sizes: 5, 10, 25, 50, 75, 100
# Replications: 100,000 for each n
# Seed: set.seed(71) is reset before each distribution
#
# Relative MSE = MSE(proposed variance) / MSE(linear variance)
# Both MSEs use the true variance of that distribution.
# A value below 1 means the proposed estimator is more efficient.
#
# Unlike Figure 1, these sample sizes are not all of the form 4Q+1,
# so the five-number summary uses R's default sample quantile.
#
# Output
#   Figure_C4_nonnormal_relative_mse.pdf / .eps
#   Three CSV files with the plotted relative MSE values
#
# How to run, from this directory:
#   Rscript Figure_C4_nonnormal_relative_mse.R
#
# Run time: 1.7 min on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   Add another draw_mat function and another true sigma, then call
#   simulate_distribution() in the same way.

# Find this script's folder and work there, so the CSV and figure
# files are written next to the code even if R was started elsewhere.
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_dir <- if (length(file_arg)) {
  # normalizePath() turns the script path into an absolute path.
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)
# Load the shared estimator formulas and the figure-saving helper.
source("estimators.R")
source("save_figure.R")

library(ggplot2)   # drawing the panels
library(patchwork) # placing panels side by side with |
library(ggpubr)    # stacking the three rows with labels

nrep <- 1e5                         # 100,000 replications at each n
ns <- c(5, 10, 25, 50, 75, 100)     # sample sizes used in Figure C4

# Each column of data_mat is one sample. Return the five-number summary.
five_from_matrix <- function(data_mat) {
  apply_five <- function(x) {
    # One sample x is turned into c(a, q1, m, q3, b).
    c(min(x), quantile(x, 0.25, names = FALSE), median(x),
      quantile(x, 0.75, names = FALSE), max(x))
  }
  # apply(..., 2, ...) means: apply the function to each column.
  five <- apply(data_mat, 2, apply_five)
  # Row 1 of five is the minima of all samples, row 2 the first quartiles, and so on.
  list(a = five[1, ], q1 = five[2, ], m = five[3, ], q3 = five[4, ], b = five[5, ])
}

# draw_mat(n, nrep) returns an n-by-nrep matrix. sigma is the true SD.
simulate_distribution <- function(draw_mat, sigma) {
  # One row per sample size. The three columns will hold relative MSE.
  ratio <- data.frame(n = ns, S1_proposed = NA, S2_proposed = NA, S3_proposed = NA)
  for (j in seq_along(ns)) {
    n <- ns[j]
    cat("  n = ", n, "\n", sep = "")
    # Draw nrep samples of size n from the chosen distribution.
    data_mat <- draw_mat(n, nrep)
    five <- five_from_matrix(data_mat)
    # Columns 1:3 are the squared linear SD estimators.
    # Columns 4:6 are the proposed variance estimators.
    estimates <- cbind(
      sd_linear_s1(five$a, five$b, n)^2,
      sd_linear_s2(five$q1, five$q3, n)^2,
      sd_linear_s3(five$a, five$q1, five$q3, five$b, n)^2,
      var_proposed_s1(five$a, five$m, five$b, n),
      var_proposed_s2(five$q1, five$m, five$q3, n),
      var_proposed_s3(five$a, five$q1, five$m, five$q3, five$b, n)
    )
    # MSE of each column: average of (estimate - true variance)^2.
    mse <- apply(estimates, 2, function(x) mean((x - sigma^2)^2))
    # Relative MSE = proposed MSE / linear MSE, separately for S1, S2, S3.
    ratio[j, 2:4] <- mse[4:6] / mse[1:3]
  }
  ratio
}

# One panel: blue solid line with filled circles, dashed line at 1.
# show_title is TRUE only on the first row of Figure C4.
plot_ratio <- function(data, scenario, ytitle = "", show_title = TRUE) {
  titles <- c(S1 = "Median and range", S2 = "Median and IQR",
              S3 = "Median, range and IQR")
  # ggplot wants a data frame with columns n and Value.
  long <- data.frame(n = data$n, Value = data[[paste0(scenario, "_proposed")]])
  ggplot(long, aes(x = n, y = Value)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +  # MSE ratio = 1
    geom_line(color = "dodgerblue", linewidth = 0.5) +                  # solid blue line
    geom_point(color = "dodgerblue", size = 1.2, shape = 16) +          # filled circles
    labs(title = if (show_title) titles[[scenario]] else NULL,
         x = expression(italic(n)), y = ytitle) +
    scale_x_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 100)) +
    theme_bw() +
    theme(
      # Hide the title completely on rows 2 and 3.
      plot.title = if (show_title) element_text(hjust = 0.5, size = 10) else element_blank(),
      axis.title = element_text(colour = "black", size = 8),
      axis.text = element_text(colour = "black"),
      # Extra top margin so the row label does not overlap the panel.
      plot.margin = margin(if (show_title) 12 else 14, 2, 2, 2)
    )
}

# One row of Figure C4: S1, S2 and S3 side by side.
row_figure <- function(ratio, show_ylab = TRUE, show_title = TRUE) {
  ylab <- if (show_ylab) "Relative MSE" else " "
  plot_ratio(ratio, "S1", ylab, show_title) |
    plot_ratio(ratio, "S2", " ", show_title) |
    plot_ratio(ratio, "S3", " ", show_title)
}

# 1. Generate the relative MSE values.
# Reset the seed before each distribution so the three simulations
# are independent and reproducible.
set.seed(71)
cat("log-normal\n")
# SD of log-normal(meanlog = 4, sdlog = 0.2).
ln_sigma <- sqrt(exp(2 * 4 + 0.2^2) * (exp(0.2^2) - 1))
ratio_ln <- simulate_distribution(
  # matrix(..., nrow = n) stores one sample in each column.
  function(n, nrep) matrix(rlnorm(n * nrep, 4, 0.2), nrow = n), ln_sigma
)

set.seed(71)
cat("chi-square\n")
# SD of chi-square(15) is sqrt(2 * 15).
ratio_chisq <- simulate_distribution(
  function(n, nrep) matrix(rchisq(n * nrep, 15), nrow = n), sqrt(2 * 15)
)

set.seed(71)
cat("t\n")
# SD of t(20) is sqrt(20 / (20 - 2)).
ratio_t <- simulate_distribution(
  function(n, nrep) matrix(rt(n * nrep, df = 20), nrow = n), sqrt(20 / (20 - 2))
)

# Save the plotted numbers so they can be checked without reading the figure.
write.csv(ratio_ln, "Figure_C4_relative_mse_lognormal.csv", row.names = FALSE)
write.csv(ratio_chisq, "Figure_C4_relative_mse_chisquare.csv", row.names = FALSE)
write.csv(ratio_t, "Figure_C4_relative_mse_t.csv", row.names = FALSE)

# 2. Draw the figure: titles on the first row only.
# The row labels are placed at the left of each row. Leading spaces in
# the labels of rows 2 and 3 line all three up with the first one,
# because the three rows have y-axis tick labels of different width.
figure_nonnormal <- ggarrange(
  row_figure(ratio_ln, show_title = TRUE),
  row_figure(ratio_chisq, show_title = FALSE),
  row_figure(ratio_t, show_title = FALSE),
  labels = c("Log-normal(4, 0.2)", "  Chi-square(15)", "        t(20)"),
  label.x = 0, label.y = 1.01, font.label = list(size = 10), ncol = 1
)
save_figure_both(figure_nonnormal, "Figure_C4_nonnormal_relative_mse", width = 6, height = 6)

print(ratio_ln, digits = 3)
print(ratio_chisq, digits = 3)
print(ratio_t, digits = 3)
