# Section 5, step 3 of 3: Figure 3, forest plots of mean age difference.
#
# What this script does
#   For the three retained cohorts it estimates the mean age of men
#   minus the mean age of women, then draws two forest plots:
#     one using the linear SD estimator,
#     one using the proposed variance estimator.
#   It also prints the pooled MD, CI, Q, tau^2, I^2 and study weights
#   that are quoted in the paper.
#
# Reconstruction
#   Group means: Luo et al. (2018), median and IQR
#   Group SDs:   Wan et al. (2014) linear estimator, or
#                square root of the proposed S2 variance estimator
# Meta-analysis
#   metacont() with mean difference, REML for tau^2, 95% Wald CIs
# The captions (a) and (b) are added in LaTeX, not inside the figure.
#
# After the two reconstructed analyses, the script repeats the
# meta-analysis with the true sample means and SDs from the raw
# records. That full-sample analysis is a reference.
#
# Input / output
#   reads  Table_2_UCI_Heart_Disease_kept.csv and heart_disease.zip
#   writes Figure_3_UCI_Heart_Disease_forest_linear.pdf / .eps
#          Figure_3_UCI_Heart_Disease_forest_proposed.pdf / .eps
#
# How to run, from this directory:
#   Rscript Figure_3_UCI_Heart_Disease_forest.R
#
# Run time: 2 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   If you already have n, mean and SD for two groups, you can call
#   metacont() and forest() in the same way. The reconstruction
#   lines are only needed when the raw data are hidden.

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

library(meta)

# Package version note
#   Checked with meta 8.0-1 under R 4.2.3. This analysis uses the mean
#   difference, so no small-sample SMD correction is involved and the meta
#   version cannot change the numbers. Any recent meta version reproduces
#   Figure 3 and the pooled MD, CI, Q, tau^2 and I^2 quoted in the paper.

dat <- read.csv("Table_2_UCI_Heart_Disease_kept.csv")
# Reconstruct the group mean and the two candidate SDs.
dat$mean <- mean_luo_s2(dat$q1, dat$m, dat$q3, dat$n)
dat$sd_linear <- sd_linear_s2(dat$q1, dat$q3, dat$n)
dat$sd_proposed <- sqrt(var_proposed_s2(dat$q1, dat$m, dat$q3, dat$n))
dat$var_linear <- dat$sd_linear^2
dat$var_proposed <- dat$sd_proposed^2

# Split men and women so metacont() can treat them as two groups.
men <- dat[dat$sex == "Men", ]
women <- dat[dat$sex == "Women", ]

# Fit one meta-analysis and save its forest plot.
# sd_men and sd_women are the reconstructed SDs for the chosen method.
draw <- function(sd_men, sd_women, stem) {
  fit <- metacont(
    n.e = men$n, mean.e = men$mean, sd.e = sd_men,
    n.c = women$n, mean.c = women$mean, sd.c = sd_women,
    studlab = men$site, common = FALSE, random = TRUE,
    method.tau = "REML",
    label.e = "Men", label.c = "Women"
  )
  save_base_figure_both(stem, width = 10, height = 2.25, function() {
    forest(
      fit,
      digits.mean = 1, digits.sd = 1, digits.TE = 2, digits.pval.Q = 2,
      xlim = c(-11, 10), at = c(-10, -5, 0, 5, 10),
      smlab = "MD",
      rightcols = c("effect", "ci"), rightlabs = c("MD", "95%-CI")
    )
  })
  fit
}

# Print the numbers quoted in Section 5.
# fit$I2 is the Q-based I^2 shown on the forest plot.
print_fit <- function(fit, label) {
  cat("\n", label, "\n", sep = "")
  cat(sprintf("MD = %.2f, 95%% CI [%.2f, %.2f]\n",
              fit$TE.random, fit$lower.random, fit$upper.random))
  cat(sprintf("Q = %.2f (p = %.2f), tau^2 = %.4f, I^2 = %.1f%%\n",
              fit$Q, fit$pval.Q, fit$tau^2, 100 * fit$I2))
  # Convert the raw random-effects weights into percentages.
  weights <- 100 * fit$w.random / sum(fit$w.random)
  names(weights) <- fit$studlab
  cat("Random-effects weights (%):\n")
  print(round(weights, 1))
}

cat("Reconstructed variances for women in Long Beach VA:\n")
va_women <- women[women$site == "Long Beach VA", ]
cat(sprintf("  linear %.2f, proposed %.2f\n",
            va_women$var_linear, va_women$var_proposed))

linear_fit <- draw(men$sd_linear, women$sd_linear, "Figure_3_UCI_Heart_Disease_forest_linear")
proposed_fit <- draw(men$sd_proposed, women$sd_proposed, "Figure_3_UCI_Heart_Disease_forest_proposed")
print_fit(linear_fit, "Linear estimator")
print_fit(proposed_fit, "Proposed variance estimator")

# Full-sample reference analysis from the individual records.
file_in_zip <- c(
  "processed.cleveland.data",
  "processed.hungarian.data",
  "processed.switzerland.data",
  "processed.va.data"
)
site_name <- c("Cleveland", "Hungary", "Switzerland", "Long Beach VA")
raw_groups <- list()
for (i in 1:4) {
  raw <- read.csv(
    unz("heart_disease.zip", file_in_zip[i]),
    header = FALSE,
    na.strings = "?"
  )
  for (s in c(0, 1)) {
    z <- raw[raw[, 2] == s, 1]
    z <- z[!is.na(z)]
    raw_groups[[paste(site_name[i], ifelse(s == 1, "Men", "Women"))]] <- z
  }
}

# Meta-analysis that uses the true sample mean and SD of age.
full_sample_fit <- function(sites) {
  mean_e <- sd_e <- n_e <- mean_c <- sd_c <- n_c <- numeric(length(sites))
  for (i in seq_along(sites)) {
    men_i <- raw_groups[[paste(sites[i], "Men")]]
    women_i <- raw_groups[[paste(sites[i], "Women")]]
    n_e[i] <- length(men_i)
    n_c[i] <- length(women_i)
    mean_e[i] <- mean(men_i)
    mean_c[i] <- mean(women_i)
    sd_e[i] <- sd(men_i)
    sd_c[i] <- sd(women_i)
  }
  metacont(
    n.e = n_e, mean.e = mean_e, sd.e = sd_e,
    n.c = n_c, mean.c = mean_c, sd.c = sd_c,
    studlab = sites, common = FALSE, random = TRUE, method.tau = "REML"
  )
}

kept_sites <- unique(men$site)
print_fit(full_sample_fit(kept_sites), "Full-sample analysis, three retained cohorts")
print_fit(full_sample_fit(site_name), "Full-sample analysis, all four cohorts")
cat(sprintf(
  "Sample variance of age for women in Long Beach VA: %.2f\n",
  var(raw_groups[["Long Beach VA Women"]])
))
