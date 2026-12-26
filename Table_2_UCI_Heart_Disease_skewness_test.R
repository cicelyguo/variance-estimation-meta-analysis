# Section 5, step 2 of 3: Shi et al. (2023) skewness test.
#
# Why this step is needed
#   The later meta-analysis uses normality-based estimators. The
#   flow chart of Shi et al. (2023) first removes cohorts whose
#   five-number summary looks skewed.
#
# The age analysis uses the median and IQR, so the test is the S2 test
#   T2 = (q1 + q3 - 2 m) / (q3 - q1)
#   critical value = 2.65 / sqrt(n) - 6 / n^2
# A group fails when abs(T2) is larger than the critical value.
# T2 is printed here so the decision can be checked by hand.
# The actual pass/fail flag comes from pass_shi_s2() in estimators.R,
# which uses the same rule.
#
# If either sex in a cohort fails, the whole cohort is removed.
# In these data only the men in Hungary fail, so Hungary is removed.
#
# Input / output
#   reads  Table_2_UCI_Heart_Disease_quartiles.csv
#   writes Table_2_UCI_Heart_Disease_kept.csv
#
# How to run, from this directory:
#   Rscript Table_2_UCI_Heart_Disease_skewness_test.R
#
# Run time: under 1 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
# Then run Figure_3_UCI_Heart_Disease_forest.R.

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)
source("estimators.R")

dat <- read.csv("Table_2_UCI_Heart_Disease_quartiles.csv")
# Compute T2 and the critical value so they can be inspected.
dat$T2 <- (dat$q1 + dat$q3 - 2 * dat$m) / (dat$q3 - dat$q1)
dat$critical <- 2.65 / sqrt(dat$n) - 6 / dat$n^2
# TRUE means the group is not rejected as skewed.
dat$pass <- pass_shi_s2(dat$q1, dat$m, dat$q3, dat$n)

print(dat)

# unique() keeps each failed cohort name only once.
failed_site <- unique(dat$site[dat$pass == FALSE])
cat("Cohorts removed:\n")
print(failed_site)

# Drop every row whose cohort failed, including the sex that passed.
kept <- dat[!(dat$site %in% failed_site), ]
write.csv(kept, "Table_2_UCI_Heart_Disease_kept.csv", row.names = FALSE)
print(kept)
