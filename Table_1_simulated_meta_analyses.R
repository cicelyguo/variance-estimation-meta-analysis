# Section 4.3: simulated meta-analyses of 20 studies, Table 1.
#
# What this script does
#   It imitates a meta-analysis in which some studies report only a
#   five-number summary. Those studies have to reconstruct the mean
#   and SD before the pooled effect can be computed. The script
#   compares reconstruction by the linear SD estimators with
#   reconstruction by the proposed variance estimators.
#
# Design in the paper
#   20 studies in each meta-analysis
#   Study-specific SMDs: theta_i ~ N(theta, tau^2), with theta = 2 and tau = 0.5
#   Control group mean 0; treatment group mean theta_i * sigma_i
#   Study SDs sigma_i are 1, 2, 3, 4, 5, each used by 4 studies
#   Group size n = 10, 50 or 100, the same in every study
#   Percentage of studies that need reconstruction: 0, 10, 20, 50, 100
#     0% means every study reports its observed sample mean and SD.
#     That column is a reference, not a reconstruction method.
#   2,000 successful replicates. If REML fails to converge, that
#   replicate is thrown away and a new data set is drawn.
#
# For a reconstructed study
#   The mean is the Luo et al. (2018) estimator for that scenario.
#   The SD is either the linear SD estimator, or the square root of
#   the proposed variance estimator.
#   Meta-analysis uses metacont() with Hedges' g and REML.
#
# Output
#   Table_1_simulated_meta_analyses.csv
#   Temporary files partial_n10.csv, partial_n50.csv, partial_n100.csv
#   so a stopped run can reuse a finished sample size.
#
# How to run, from this directory:
#   Rscript Table_1_simulated_meta_analyses.R
#
# Run time: 17 min on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
# This run is long. To reprint Table 1 from the saved CSV:
#   Rscript Table_1_print.R
#
# How to reuse
#   Change nrep, n_studies, theta, tau, percents or n_values.
#   Keep set.seed(10 + n_group) inside run_n() if you want the paper's numbers.

nrep <- 2000
n_studies <- 20

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)
source("estimators.R")

library(meta)      # metacont()
library(parallel)  # mclapply()

# Package version note
#   The paper's Table 1 was produced with meta 8.0-1 under R 4.2.3.
#   meta 8 sets exact.smd = TRUE by default, which uses the exact Hedges' g
#   formulae. Older meta versions use the approximate formulae, as would
#   exact.smd = FALSE. On one replicate the two differ by about 0.05% of the
#   pooled SMD, which is far smaller than the variation between random seeds.
#   To reproduce the published numbers exactly, use meta 8.0-1 and keep
#   set.seed(10 + n_group) below. A newer meta gives the same substantive
#   conclusions.

# Seven variance estimates for one group, in this order:
#   1 sample variance
#   2 linear S1,  3 proposed S1
#   4 linear S2,  5 proposed S2
#   6 linear S3,  7 proposed S3
# The linear values are squared because later code takes square roots
# to recover the SD that metacont() needs.
variance_estimates <- function(data) {
  five <- five_number(data)
  a <- five[1]
  q1 <- five[2]
  m <- five[3]
  q3 <- five[4]
  b <- five[5]
  n <- length(data)
  c(
    var(data),
    sd_linear_s1(a, b, n)^2,
    var_proposed_s1(a, m, b, n),
    sd_linear_s2(q1, q3, n)^2,
    var_proposed_s2(q1, m, q3, n),
    sd_linear_s3(a, q1, q3, b, n)^2,
    var_proposed_s3(a, q1, m, q3, b, n)
  )
}

# Seven mean estimates, in the same column order as variance_estimates().
# The linear and proposed methods share the same Luo mean; only the
# SD differs. Column 1 is the ordinary sample mean.
mean_estimates <- function(data) {
  five <- five_number(data)
  a <- five[1]
  q1 <- five[2]
  m <- five[3]
  q3 <- five[4]
  b <- five[5]
  n <- length(data)
  mean_s1 <- mean_luo_s1(a, m, b, n)
  mean_s2 <- mean_luo_s2(q1, m, q3, n)
  mean_s3 <- mean_luo_s3(a, q1, m, q3, b, n)
  # Repeat each Luo mean twice: once for linear, once for proposed.
  c(mean(data), mean_s1, mean_s1, mean_s2, mean_s2, mean_s3, mean_s3)
}

theta <- 2
tau <- 0.5
percents <- c(0, 10, 20, 50, 100)
scenarios <- 1:3
# Column numbers of the linear and proposed estimators inside the
# seven-column matrices above.
linear_col <- c(2, 4, 6)
proposed_col <- c(3, 5, 7)

# Fit one random-effects meta-analysis and return the bias of the
# pooled SMD and whether the 95% CI covers the true theta.
# NA means the fit failed; that analysis is not counted.
one_meta <- function(n_group, mean_e, mean_c, sd_e, sd_c) {
  # Reject impossible inputs before calling metacont().
  if (any(!is.finite(c(mean_e, mean_c, sd_e, sd_c))) || any(sd_e <= 0) || any(sd_c <= 0)) {
    return(c(bias = NA_real_, covered = NA_real_))
  }
  fit <- tryCatch(
    metacont(
      n.e = rep(n_group, n_studies),
      mean.e = mean_e,
      sd.e = sd_e,
      n.c = rep(n_group, n_studies),
      mean.c = mean_c,
      sd.c = sd_c,
      studlab = paste0("study", seq_len(n_studies)),
      common = FALSE,          # no common-effect model
      random = TRUE,           # random-effects model
      method.tau = "REML",
      sm = "SMD"               # Hedges' g by default in meta
    ),
    error = function(e) NULL
  )
  if (is.null(fit) || !is.finite(fit$TE.random)) {
    return(c(bias = NA_real_, covered = NA_real_))
  }
  c(
    bias = unname(fit$TE.random) - theta,
    # 1 if the 95% CI covers theta, otherwise 0.
    covered = as.numeric(theta <= fit$upper.random & theta >= fit$lower.random)
  )
}

# Run all replicates for one group size.
# Arrays are indexed by
#   percentage (5) x scenario (3) x method (2: linear then proposed).
run_n <- function(n_group) {
  # Seed base 10 reproduces the published Table 1.
  set.seed(10 + n_group)
  # Four studies share each of the SDs 1, 2, 3, 4, 5.
  sigma_i <- rep(c(1, 2, 3, 4, 5), each = n_studies / 5)
  # Number of studies that must be reconstructed, rounded to an integer.
  n_nonreport <- floor(percents / 100 * n_studies + 0.5)
  bias_sum <- array(0, dim = c(5, 3, 2))
  sq_sum <- bias_sum
  cover_sum <- bias_sum
  n_ok <- array(0L, dim = c(5, 3, 2))
  done <- 0L
  started <- Sys.time()

  while (done < nrep) {
    # Draw the 20 study-specific true SMDs.
    theta_i <- rnorm(n_studies, theta, tau)
    mean_e <- matrix(NA_real_, n_studies, 7)
    mean_c <- matrix(NA_real_, n_studies, 7)
    var_e <- matrix(NA_real_, n_studies, 7)
    var_c <- matrix(NA_real_, n_studies, 7)
    for (k in seq_len(n_studies)) {
      # Control mean 0; treatment mean theta_i * sigma_i.
      control <- rnorm(n_group, mean = 0, sd = sigma_i[k])
      treated <- rnorm(n_group, mean = theta_i[k] * sigma_i[k], sd = sigma_i[k])
      mean_c[k, ] <- mean_estimates(control)
      mean_e[k, ] <- mean_estimates(treated)
      var_c[k, ] <- variance_estimates(control)
      var_e[k, ] <- variance_estimates(treated)
    }
    # First fit the reference analysis that uses the true sample
    # means and SDs. If that fit fails, the whole replicate is redrawn.
    full <- one_meta(
      n_group, mean_e[, 1], mean_c[, 1], sqrt(var_e[, 1]), sqrt(var_c[, 1])
    )
    if (!is.finite(full["bias"])) next
    done <- done + 1L

    for (i_p in seq_along(percents)) {
      # Choose which studies must be reconstructed in this replicate.
      if (n_nonreport[i_p] == 0) {
        nonreport_id <- integer(0)
      } else if (n_nonreport[i_p] >= n_studies) {
        nonreport_id <- seq_len(n_studies)
      } else {
        nonreport_id <- sample(n_studies, n_nonreport[i_p])
      }
      report_id <- setdiff(seq_len(n_studies), nonreport_id)
      for (s in scenarios) {
        method_col <- c(linear_col[s], proposed_col[s])
        for (method_i in 1:2) {
          if (percents[i_p] == 0) {
            out <- full
          } else {
            use <- method_col[method_i]
            mean_e_use <- mean_e[, use]
            mean_c_use <- mean_c[, use]
            sd_e_use <- sqrt(var_e[, use])
            sd_c_use <- sqrt(var_c[, use])
            # Studies that still report the mean and SD keep the
            # ordinary sample values.
            if (length(report_id) > 0) {
              mean_e_use[report_id] <- mean_e[report_id, 1]
              mean_c_use[report_id] <- mean_c[report_id, 1]
              sd_e_use[report_id] <- sqrt(var_e[report_id, 1])
              sd_c_use[report_id] <- sqrt(var_c[report_id, 1])
            }
            out <- one_meta(n_group, mean_e_use, mean_c_use, sd_e_use, sd_c_use)
          }
          if (is.finite(out["bias"])) {
            bias_sum[i_p, s, method_i] <- bias_sum[i_p, s, method_i] + out["bias"]
            sq_sum[i_p, s, method_i] <- sq_sum[i_p, s, method_i] + out["bias"]^2
            cover_sum[i_p, s, method_i] <- cover_sum[i_p, s, method_i] + out["covered"]
            n_ok[i_p, s, method_i] <- n_ok[i_p, s, method_i] + 1L
          }
        }
      }
    }
    if (done %% 200 == 0) {
      cat("n =", n_group, "done", done, "in",
          round(difftime(Sys.time(), started, units = "mins"), 2), "min\n")
    }
  }

  # Average bias, MSE = average of bias^2, and coverage.
  rows <- list()
  for (i_p in seq_along(percents)) {
    for (s in scenarios) {
      rows[[length(rows) + 1]] <- data.frame(
        n = n_group,
        n_studies = n_studies,
        nonreport_percent = percents[i_p],
        scenario = s,
        linear_bias = bias_sum[i_p, s, 1] / n_ok[i_p, s, 1],
        proposed_bias = bias_sum[i_p, s, 2] / n_ok[i_p, s, 2],
        linear_MSE = sq_sum[i_p, s, 1] / n_ok[i_p, s, 1],
        proposed_MSE = sq_sum[i_p, s, 2] / n_ok[i_p, s, 2],
        linear_coverage = cover_sum[i_p, s, 1] / n_ok[i_p, s, 1],
        proposed_coverage = cover_sum[i_p, s, 2] / n_ok[i_p, s, 2],
        linear_n_ok = n_ok[i_p, s, 1],
        proposed_n_ok = n_ok[i_p, s, 2],
        nrep = nrep
      )
    }
  }
  do.call(rbind, rows)
}

n_values <- c(10, 50, 100)

# The three sample sizes are independent, so they can run in parallel.
# If a partial file already holds a finished result for that n, reuse it.
pieces <- mclapply(n_values, function(n_group) {
  part_file <- paste0("partial_n", n_group, ".csv")
  if (file.exists(part_file)) {
    old <- read.csv(part_file)
    # 15 rows = 5 percentages x 3 scenarios.
    if (nrow(old) == 15 && all(old$nrep == nrep)) {
      cat("reuse n =", n_group, "\n")
      return(old)
    }
  }
  part <- run_n(n_group)
  write.csv(part, part_file, row.names = FALSE)
  part
}, mc.cores = 3, mc.preschedule = FALSE)

result <- do.call(rbind, pieces)
write.csv(result, "Table_1_simulated_meta_analyses.csv", row.names = FALSE)
cat("wrote", nrow(result), "rows\n")
