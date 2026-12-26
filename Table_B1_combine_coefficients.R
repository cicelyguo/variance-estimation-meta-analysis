# Appendix B: combine the independent Monte Carlo runs.
#
# Table_B1_monte_carlo.R writes one file for each sample size
# and each seed. This script stacks those files and writes two tables:
#
#   Table_B1_coefficients_all_seeds.csv
#     One row for every finished (n, seed). With 12 sample sizes and
#     100 seeds this is 1200 rows.
#
#   Table_B1_coefficients_appendix.csv
#     The sums stored in the seed files are added, and theta1, theta2,
#     beta1, beta2 and w3 are computed once from the combined moments.
#     Adding the sums is the same as one simulation of length 1e10.
#     This is the table used for Table B1 and Figures B1-B3.
#
# Table_B1_coefficients.R and Figure_B1_B2_B3_coefficients.R read
# Table_B1_coefficients_appendix.csv directly.
#
# How to run, from this directory, after the seed files are complete:
#   Rscript Table_B1_combine_coefficients.R
#
# Run time: 1 s, after the seed files exist on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# Progress of the separate runs is recorded in results/simulation_log.txt.

files <- list.files("results", pattern = "^n[0-9]+_seed[0-9]+\\.csv$", full.names = TRUE)
if (!length(files)) stop("results/ has no n*_seed*.csv yet")

# Skip files that cannot be read or that have no nrep, which usually
# means the run was interrupted while writing.
rows <- list()
n_waiting <- 0
for (f in files) {
  one <- tryCatch(read.csv(f), error = function(e) NULL)
  if (is.null(one) || is.na(one$nrep[1])) {
    n_waiting <- n_waiting + 1
  } else {
    rows[[length(rows) + 1]] <- one
  }
}
if (n_waiting > 0) cat(n_waiting, "files are unfinished and are not used\n")
if (!length(rows)) stop("no finished files yet")
raw <- do.call(rbind, rows)

coef_cols <- c("theta1", "theta2", "beta1", "beta2", "w3")
appendix <- list()

for (n in sort(unique(raw$n))) {
  one <- raw[raw$n == n, ]
  if (nrow(one) < 100) {
    cat("n = ", n, " has only ", nrow(one), " finished seeds\n", sep = "")
  }

  # Rebuild the pooled sums, then repeat the same coefficient
  # calculation used in Table_B1_monte_carlo.R.
  nrep <- sum(one$nrep)
  total_sum <- colSums(one[, paste0("sum", 1:6)])
  prod_values <- colSums(one[, paste0("prod", 1:21)])

  # Put the 21 upper-triangle products back into a 6-by-6 matrix.
  total_prod <- matrix(0, 6, 6)
  total_prod[upper.tri(total_prod, diag = TRUE)] <- prod_values
  total_prod[lower.tri(total_prod)] <- t(total_prod)[lower.tri(total_prod)]

  c_all <- total_sum / nrep
  Cov_all <- (total_prod - nrep * tcrossprod(c_all)) / (nrep - 1)
  swap <- c(1, 3, 2, 4, 6, 5)
  c_all <- (c_all + c_all[swap]) / 2
  Cov_all <- (Cov_all + Cov_all[swap, swap]) / 2

  c1 <- c_all[1:3]
  Cov1 <- Cov_all[1:3, 1:3]
  xi1 <- c1[1]
  xi2 <- c1[2]
  Omega1 <- solve(Cov1)
  theta_S1 <- as.numeric(solve(t(c1) %*% Omega1 %*% c1) %*% t(c1) %*% Omega1)
  w11 <- theta_S1[1] * xi1
  theta1 <- theta_S1[1]
  theta2 <- (1 - w11) / (2 * xi2)

  c2 <- c_all[4:6]
  Cov2 <- Cov_all[4:6, 4:6]
  eta1 <- c2[1]
  eta2 <- c2[2]
  Omega2 <- solve(Cov2)
  theta_S2 <- as.numeric(solve(t(c2) %*% Omega2 %*% c2) %*% t(c2) %*% Omega2)
  w12 <- theta_S2[1] * eta1
  beta1 <- theta_S2[1]
  beta2 <- (1 - w12) / (2 * eta2)

  coef_s1 <- c(theta1, theta2, theta2, 0, 0, 0)
  coef_s2 <- c(0, 0, 0, beta1, beta2, beta2)
  var_s1 <- as.numeric(t(coef_s1) %*% Cov_all %*% coef_s1)
  var_s2 <- as.numeric(t(coef_s2) %*% Cov_all %*% coef_s2)
  cov_s12 <- as.numeric(t(coef_s1) %*% Cov_all %*% coef_s2)
  w3 <- (var_s2 - cov_s12) / (var_s1 + var_s2 - 2 * cov_s12)

  appendix[[length(appendix) + 1]] <- data.frame(
    n = n, n_seeds = nrow(one), nrep = nrep,
    theta1 = theta1, theta2 = theta2,
    beta1 = beta1, beta2 = beta2, w3 = w3
  )
}

all_seeds <- raw[order(raw$n, raw$seed), ]
rownames(all_seeds) <- NULL
appendix <- do.call(rbind, appendix)
rownames(appendix) <- NULL

write.csv(all_seeds, "Table_B1_coefficients_all_seeds.csv", row.names = FALSE)
write.csv(appendix, "Table_B1_coefficients_appendix.csv", row.names = FALSE)

cat("wrote Table_B1_coefficients_all_seeds.csv with ", nrow(all_seeds), " rows\n", sep = "")
cat("\nwrote Table_B1_coefficients_appendix.csv\n")
cat("Use Table_B1_coefficients_appendix.csv for the appendix table.\n")
print(appendix[, c("n", coef_cols)], digits = 6)
