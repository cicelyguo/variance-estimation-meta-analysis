# Appendix D.3: COVID-19 patient age, Figure D6 and Table D5.
#
# What this script does
#   The data set dat.age in metamedian has 51 studies comparing the
#   age of survivors and non-survivors.
#     22 studies report the sample mean and SD
#     29 studies report the median and IQR
#   For the 29 median studies, the Balakrishnan et al. (2023) test is
#   applied at the 0.025 level in each arm. A study is removed if
#   either arm fails. The remaining 22 median studies are combined
#   with the 22 mean studies, giving 44 studies.
#
# Reconstruction for a median study
#   Mean: Luo et al. (2018), median and IQR
#   SD:   Wan linear estimator, or square root of the proposed S2
#         variance estimator
# Meta-analysis
#   metacont() with Hedges' g and REML
#
# Table D5 compares
#   benchmark using only the 22 mean studies
#   proposed and linear normality-based analyses on 44 studies
#   Box-Cox, quantile estimation and MLN on all 51 studies
# Figure D6 is the forest plot of the proposed analysis.
# Studies in the forest plot are ordered by
#   -abs(TE_proposed / TE_linear)
# so that the studies where the two methods differ most appear first.
#
# Box-Cox and MLN use Monte Carlo. set.seed(1) is reset before each
# arm so that the pooled SMDs match the paper.
#
# Output
#   printed Table D5 numbers
#   Figure_D6_covid_forest.pdf / .eps
#
# How to run, from this directory:
#   Rscript Figure_D6_covid_forest.R
#
# Run time: 2 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   The same fill_normality() idea works for any two-group data set
#   in which some studies report mean and SD and others report
#   median and IQR.
#   The folder already contains dat.age.csv, a snapshot of the
#   metamedian data. The script reads that file when it is present.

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
library(estmeansd)

# Package version note
#   Checked with meta 8.0-1 under R 4.2.3. This analysis uses Hedges' g,
#   so in principle the exact.smd setting could matter. In these data it does
#   not: the 44 included studies are large enough that the exact and
#   approximate SMD formulae give 1.0047 [0.8752; 1.1343] either way, which
#   matches the published 1.005 [0.875; 1.134] to four decimals. Any recent
#   meta version reproduces Table D5.

if (file.exists("dat.age.csv")) {
  dat <- read.csv("dat.age.csv", stringsAsFactors = FALSE)
} else {
  library(metamedian)
  dat <- dat.age
}
# A missing mean marks a study that reported the median and IQR.
has_median <- is.na(dat$mean.g1)
cat("Studies with mean and SD: ", sum(!has_median), "\n", sep = "")
cat("Studies with median and IQR: ", sum(has_median), "\n", sep = "")

# Mean-and-SD studies automatically pass. Median studies must pass
# the skewness test in both arms.
pass_arm <- function(q1, m, q3, n) {
  ifelse(is.na(q1), TRUE, pass_balakrishnan_s2(q1, m, q3, n, alpha = 0.025))
}
dat$pass <- !has_median | (
  pass_arm(dat$q1.g1, dat$med.g1, dat$q3.g1, dat$n.g1) &
    pass_arm(dat$q1.g2, dat$med.g2, dat$q3.g2, dat$n.g2)
)
cat("Median studies rejected by the skewness test: ",
    sum(has_median & !dat$pass), "\n", sep = "")
cat("Median studies retained: ", sum(has_median & dat$pass), "\n", sep = "")

# Fill missing means and SDs with a normality-based reconstruction.
# sd_fun is either the linear SD estimator or the proposed SD estimator.
fill_normality <- function(data, sd_fun) {
  for (i in seq_len(nrow(data))) {
    if (is.na(data$mean.g1[i])) {
      data$mean.g1[i] <- mean_luo_s2(data$q1.g1[i], data$med.g1[i], data$q3.g1[i], data$n.g1[i])
      data$sd.g1[i] <- sd_fun(data$q1.g1[i], data$med.g1[i], data$q3.g1[i], data$n.g1[i])
    }
    if (is.na(data$mean.g2[i])) {
      data$mean.g2[i] <- mean_luo_s2(data$q1.g2[i], data$med.g2[i], data$q3.g2[i], data$n.g2[i])
      data$sd.g2[i] <- sd_fun(data$q1.g2[i], data$med.g2[i], data$q3.g2[i], data$n.g2[i])
    }
  }
  data
}

# Wrap the two S2 estimators so fill_normality() can call them in the same way.
sd_linear <- function(q1, m, q3, n) sd_linear_s2(q1, q3, n)
sd_proposed <- function(q1, m, q3, n) sqrt(var_proposed_s2(q1, m, q3, n))

fit_smd <- function(data) {
  metacont(
    n.g1, mean.g1, sd.g1, n.g2, mean.g2, sd.g2,
    data = data, studlab = author, sm = "SMD",
    common = FALSE, random = TRUE, method.tau = "REML"
  )
}

print_fit <- function(fit, label) {
  cat(sprintf("%s: %.3f [%.3f; %.3f]\n",
              label, fit$TE.random, fit$lower.random, fit$upper.random))
}

dat44 <- dat[dat$pass, ]
fit_linear <- fit_smd(fill_normality(dat44, sd_linear))
fit_proposed <- fit_smd(fill_normality(dat44, sd_proposed))
fit_benchmark <- fit_smd(dat[!has_median, ])
fit_median_linear <- fit_smd(fill_normality(dat[has_median & dat$pass, ], sd_linear))
fit_median_proposed <- fit_smd(fill_normality(dat[has_median & dat$pass, ], sd_proposed))

cat("\nNormality-based analyses\n")
print_fit(fit_benchmark, "Benchmark, mean-only studies")
print_fit(fit_proposed, "Proposed variance estimator, 44 studies")
print_fit(fit_linear, "Linear SD estimator, 44 studies")
print_fit(fit_median_proposed, "Proposed variance estimator, 22 median studies")
print_fit(fit_median_linear, "Linear SD estimator, 22 median studies")

# Fill missing means and SDs with a method that does not assume
# normality: quantile estimation, Box-Cox, or MLN.
fill_distribution <- function(data, fun) {
  for (i in seq_len(nrow(data))) {
    if (is.na(data$mean.g1[i])) {
      set.seed(1)
      fit <- fun(q1.val = data$q1.g1[i], med.val = data$med.g1[i],
                 q3.val = data$q3.g1[i], n = data$n.g1[i])
      data$mean.g1[i] <- unname(fit$est.mean)
      data$sd.g1[i] <- unname(fit$est.sd)
    }
    if (is.na(data$mean.g2[i])) {
      set.seed(1)
      fit <- fun(q1.val = data$q1.g2[i], med.val = data$med.g2[i],
                 q3.val = data$q3.g2[i], n = data$n.g2[i])
      data$mean.g2[i] <- unname(fit$est.mean)
      data$sd.g2[i] <- unname(fit$est.sd)
    }
  }
  data
}

fit_qe <- fit_smd(fill_distribution(dat, qe.mean.sd))
fit_bc <- fit_smd(fill_distribution(dat, bc.mean.sd))
fit_mln <- fit_smd(fill_distribution(dat, mln.mean.sd))
cat("\nMethods for skewed data, all 51 studies\n")
print_fit(fit_qe, "Quantile estimation")
print_fit(fit_bc, "Box-Cox")
print_fit(fit_mln, "MLN")

save_base_figure_both("Figure_D6_covid_forest", width = 11, height = 11, function() {
  forest(fit_proposed,
         digits.se = 1, digits.mean = 1, digits.sd = 1, digits = 3, digits.TE = 1,
         main = "Quadratic Estimators",
         sortvar = -abs(fit_proposed$TE / fit_linear$TE),
         smlab = "SMD")
})
cat("wrote COVID-19 forest plot\n")
