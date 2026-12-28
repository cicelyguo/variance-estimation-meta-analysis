# Appendix D.2: PHQ-9 scores, Table D4.
#
# What this script does
#   PHQ-9 is a depression score. The data set dat.phq9_raw in the
#   metamedian package has 58 studies, each with a five-number
#   summary and the true sample mean and SD.
#   For each reporting scenario the script
#     1. applies the Shi et al. (2023) skewness test at the 0.05 level,
#     2. keeps the studies that pass,
#     3. computes the ARE of the linear and proposed variance estimates.
#
# ARE here is the average relative error
#   ARE = mean( (estimate - sample variance) / sample variance )
# The paper reports these ARE values to three decimals in Table D4.
#
# Only group 1 of each study is used, matching the paper.
#
# Output
#   printed table
#   Table_D4_phq9_are.csv
#
# How to run, from this directory:
#   Rscript Table_D4_phq9.R
#
# Run time: under 1 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   Replace the six vectors n, a, q1, m, q3, b and the sample
#   variances. The skewness tests and ARE calculation stay the same.
#   The folder already contains dat.phq9_raw.csv, a snapshot of the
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

if (file.exists("dat.phq9_raw.csv")) {
  dat <- read.csv("dat.phq9_raw.csv", stringsAsFactors = FALSE)
} else {
  library(metamedian)
  dat <- dat.phq9_raw
}
# Group 1 of each study. The paper uses only this group.
n <- dat$n.g1
a <- dat$min.g1
q1 <- dat$q1.g1
m <- dat$med.g1
q3 <- dat$q3.g1
b <- dat$max.g1
sample_var <- dat$sd.g1^2

# TRUE for studies that pass the skewness test in that scenario.
pass_s1 <- pass_shi_s1(a, m, b, n)
pass_s2 <- pass_shi_s2(q1, m, q3, n)
pass_s3 <- pass_shi_s3(a, q1, m, q3, b, n)
cat("Studies passing the Shi skewness test:\n")
cat("  median and range: ", sum(pass_s1), "\n", sep = "")
cat("  median and IQR: ", sum(pass_s2), "\n", sep = "")
cat("  median, range and IQR: ", sum(pass_s3), "\n", sep = "")

# Average relative error of a variance estimate.
are <- function(estimate, truth) {
  mean((estimate - truth) / truth)
}

tab <- data.frame(
  scenario = c("Median and range", "Median and IQR", "Median, range and IQR"),
  n_pass = c(sum(pass_s1), sum(pass_s2), sum(pass_s3)),
  ARE_linear = c(
    # Square the linear SD estimator to get a variance estimate.
    are(sd_linear_s1(a, b, n)[pass_s1]^2, sample_var[pass_s1]),
    are(sd_linear_s2(q1, q3, n)[pass_s2]^2, sample_var[pass_s2]),
    are(sd_linear_s3(a, q1, q3, b, n)[pass_s3]^2, sample_var[pass_s3])
  ),
  ARE_proposed = c(
    are(var_proposed_s1(a, m, b, n)[pass_s1], sample_var[pass_s1]),
    are(var_proposed_s2(q1, m, q3, n)[pass_s2], sample_var[pass_s2]),
    are(var_proposed_s3(a, q1, m, q3, b, n)[pass_s3], sample_var[pass_s3])
  )
)
print(tab, digits = 3, row.names = FALSE)

write.csv(tab, "Table_D4_phq9_are.csv", row.names = FALSE)
cat("wrote Table_D4_phq9_are.csv\n")
