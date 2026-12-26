# Shared formulas used by almost every script in this folder.
#
# Paper: Guo, Shi and Xu,
# "Improved variance estimation for studies reporting medians in meta-analysis".
#
# Why this file exists
#   The paper estimates a sample variance from a five-number summary,
#   instead of from the raw data. Many later scripts need the same
#   formulas, so they are collected here. Other scripts load this file
#   with source("estimators.R").
#
# Five-number summary, in the paper's notation
#   a  = minimum
#   q1 = first quartile
#   m  = median
#   q3 = third quartile
#   b  = maximum
#   n  = sample size
#
# Three reporting scenarios
#   S1: the study reports the median and the range     (a, m, b)
#   S2: the study reports the median and the IQR       (q1, m, q3)
#   S3: the study reports the median, range and IQR    (a, q1, m, q3, b)
#
# Two families of estimators
#   Linear SD estimators: Wan et al. (2014) and Shi et al. (2020).
#     They estimate the standard deviation and ignore the median.
#     Squaring them gives a variance estimate.
#   Proposed variance estimators: equations (S2_1), (S2_2) and (S2_3).
#     They estimate the variance directly and do use the median.
#
# Mean estimator used when a meta-analysis needs a sample mean:
#   Luo et al. (2018).
#
# How to reuse this file
#   Copy the functions you need. To try a new coefficient formula,
#   change only the *_approx() functions. The estimator functions
#   will then use the new coefficients automatically.
#
# All functions are vectorized: a, q1, m, q3, b and n may be vectors
# of the same length, one entry per sample or per study.

# Return the five-number summary of one numeric vector x.
# The order is always c(a, q1, m, q3, b).
five_number <- function(x) {
  # min() and max() are the sample minimum and maximum.
  # quantile(..., 0.25) is the first quartile.
  # median() is the sample median.
  # quantile(..., 0.75) is the third quartile.
  # names = FALSE drops the "25%" label, so the result is a plain number.
  # as.numeric() makes sure the five values are stored as numbers.
  as.numeric(c(
    min(x),
    quantile(x, 0.25, names = FALSE),
    median(x),
    quantile(x, 0.75, names = FALSE),
    max(x)
  ))
}

# Blom approximations used by Wan et al. (2014).
# xi_wan(n) approximates E(Z_(n) - Z_(1)), the expected range of a
# standard normal sample of size n.
# eta_wan(n) approximates the expected interquartile range.
# Dividing the sample range or IQR by these constants gives an SD estimate.
xi_wan <- function(n) {
  # qnorm() is the inverse of the standard normal CDF, written Phi^{-1} in the paper.
  # The constants 0.375 and 0.25 are Blom's approximation.
  2 * qnorm((n - 0.375) / (n + 0.25))
}

eta_wan <- function(n) {
  # Same idea as xi_wan(), but for the interquartile range.
  2 * qnorm((0.75 * n - 0.125) / (n + 0.25))
}

# Approximate coefficients from Appendix B of the paper.
# The Monte Carlo "true" values are in Table_B1_coefficients_appendix.csv.
# These closed-form curves are what the applied estimators actually use,
# so a new sample size does not require a new simulation.
#
# theta1 and theta2 belong to the S1 variance estimator.
# beta1 and beta2 belong to the S2 variance estimator.
# w3 is the weight on S1 when S1 and S2 are combined into S3.
theta1_approx <- function(n) {
  # Paper formula: 0.9 / n^1.5 + 0.0754 * ln(ln n) - 0.015
  # In R, log() is the natural logarithm, the same as ln in the paper.
  -0.015 + 0.9 / n^1.5 + 0.0754 * log(log(n))
}

theta2_approx <- function(n) {
  # Paper formula: 0.66 / n^0.25 - 0.33
  -0.33 + 0.66 / n^0.25
}

beta1_approx <- function(n) {
  # Paper formula: 0.48 n / (n - 1)
  0.48 * n / (n - 1)
}

beta2_approx <- function(n) {
  # Paper formula: 0.6 / n + 0.135
  0.135 + 0.6 / n
}

w3_approx <- function(n) {
  # Paper formula: 1 / (1 + 0.07 n^0.6)
  # This is the weight put on S1. The weight on S2 is then 1 - w3.
  1 / (1 + 0.07 * n^0.6)
}

# Luo et al. (2018) estimators of the sample mean.
# Each one is a weighted average of the median and the midpoint of
# the reported interval. The weight depends on n.
mean_luo_s1 <- function(a, m, b, n) {
  # w1 is the weight on the midpoint of the range, (a + b) / 2.
  w1 <- 4 / (4 + n^0.75)
  # The remaining weight, 1 - w1, is put on the median.
  w1 * (a + b) / 2 + (1 - w1) * m
}

mean_luo_s2 <- function(q1, m, q3, n) {
  # w2 is the weight on the midpoint of the IQR, (q1 + q3) / 2.
  w2 <- 0.7 + 0.39 / n
  w2 * (q1 + q3) / 2 + (1 - w2) * m
}

mean_luo_s3 <- function(a, q1, m, q3, b, n) {
  # S3 uses both midpoints: the range midpoint and the IQR midpoint.
  w31 <- 2.2 / (2.2 + n^0.75)
  w32 <- 0.7 - 0.72 / n^0.55
  # The leftover weight, 1 - w31 - w32, is put on the median.
  w31 * (a + b) / 2 + w32 * (q1 + q3) / 2 + (1 - w31 - w32) * m
}

# Linear SD estimators.
# S1: range / expected normal range.
# S2: IQR / expected normal IQR.
# S3: weighted average of S1 and S2, with the same weight w3 as the
#     proposed variance estimator.
sd_linear_s1 <- function(a, b, n) {
  # Sample range divided by the Blom approximation of the expected range.
  (b - a) / xi_wan(n)
}

sd_linear_s2 <- function(q1, q3, n) {
  # Sample IQR divided by the Blom approximation of the expected IQR.
  (q3 - q1) / eta_wan(n)
}

sd_linear_s3 <- function(a, q1, q3, b, n) {
  w <- w3_approx(n)
  # Weighted average: w on the range estimator, 1 - w on the IQR estimator.
  w * sd_linear_s1(a, b, n) + (1 - w) * sd_linear_s2(q1, q3, n)
}

# Proposed variance estimators.
# S1 uses the squared range and the two squared distances from the
# median to the minimum and the maximum.
# S2 uses the squared IQR and the two squared distances from the
# median to the two quartiles.
# S3 is the weighted average of S1 and S2.
var_proposed_s1 <- function(a, m, b, n) {
  # theta1 multiplies the squared range.
  # theta2 multiplies the two squared distances from the median.
  theta1_approx(n) * (b - a)^2 +
    theta2_approx(n) * ((m - a)^2 + (b - m)^2)
}

var_proposed_s2 <- function(q1, m, q3, n) {
  # beta1 multiplies the squared IQR.
  # beta2 multiplies the two squared distances from the median to the quartiles.
  beta1_approx(n) * (q3 - q1)^2 +
    beta2_approx(n) * ((m - q1)^2 + (q3 - m)^2)
}

var_proposed_s3 <- function(a, q1, m, q3, b, n) {
  w <- w3_approx(n)
  # Same combination rule as the linear S3 estimator, but for variances.
  w * var_proposed_s1(a, m, b, n) + (1 - w) * var_proposed_s2(q1, m, q3, n)
}

# Shi et al. (2023) skewness tests at the 0.05 level.
# Each test returns TRUE if the sample is not rejected as skewed.
# T1 and T2 are 0 when the summary is symmetric about the median.
# A large absolute value is evidence of skewness.
pass_shi_s1 <- function(a, m, b, n) {
  # T1 compares the two sides of the range. If m is in the middle, T1 is 0.
  t1 <- (a + b - 2 * m) / (b - a)
  # Critical value from Shi et al. (2023) for the 0.05 test.
  crit <- 1 / log(n + 9) + 2.5 / (n + 1)
  # TRUE means "do not reject symmetry".
  abs(t1) <= crit
}

pass_shi_s2 <- function(q1, m, q3, n) {
  # T2 compares the two sides of the IQR.
  t2 <- (q1 + q3 - 2 * m) / (q3 - q1)
  crit <- 2.65 / sqrt(n) - 6 / n^2
  abs(t2) <= crit
}

pass_shi_s3 <- function(a, q1, m, q3, b, n) {
  t1 <- (a + b - 2 * m) / (b - a)
  t2 <- (q1 + q3 - 2 * m) / (q3 - q1)
  # T3 combines the two skewness measures. pmax() takes the larger value
  # in each sample or study.
  t3 <- pmax(2.65 * log(0.6 * n) / sqrt(n) * abs(t1), abs(t2))
  crit <- 3 / sqrt(n) - 40 / n^3
  t3 <= crit
}

# Balakrishnan et al. (2023) S2 skewness test.
# The COVID-19 example uses alpha = 0.025 in each arm, so that a
# study is tested at the 0.05 level after looking at both arms.
pass_balakrishnan_s2 <- function(q1, m, q3, n, alpha = 0.025) {
  t2 <- (q1 + q3 - 2 * m) / (q3 - q1)
  # Critical value that depends on both n and the chosen alpha.
  crit <- ((0.73 * alpha + 0.02)^(2 / 3) * n)^(-1 / 2)
  abs(t2) <= crit
}
