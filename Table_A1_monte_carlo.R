# Appendix B: Monte Carlo values of the coefficients
# theta1, theta2, beta1, beta2 and w3.
#
# Why a simulation is needed
#   The optimal coefficients depend on means and covariances of
#   squared distances among the five-number summary of a standard
#   normal sample. Those moments have no simple closed form, so they
#   are estimated by drawing many normal samples.
#
# What is stored
#   Each sample size is run as 100 independent replicates of size 1e8.
#   Together that is 1e10 samples at one n.
#   One run writes one file, for example results/n0005_seed01.csv.
#   The file holds that run's coefficients and the sums needed to
#   pool the 100 runs later. The raw samples are not saved.
#   Table_B1_combine_coefficients.R adds the sums and recomputes the
#   coefficients from the pooled moments. That pooled table is the
#   one printed as Table B1.
#
# How to run, from this directory:
#   Rscript Table_B1_monte_carlo.R
#
# Run time: more than one week on a single Apple M2 laptop with 8 cores and
#   8 GB memory, running R 4.2.3 and meta 8.0-1. The full run is 12 sample
#   sizes times 100 seeds of 1e8 replicates, that is 1e10 replicates per
#   sample size. The shipped summary CSV files avoid this cost, so the later
#   table and figure scripts can be run without repeating the Monte Carlo.
#
# Several computers may share the results folder.
#   They share results/simulation_log.txt.
#   A run writes START before the replicates and END after the file
#   is saved. Any (n, seed) already named in the log is skipped.
#   If a run stops between START and END, delete that START line
#   to repeat it.
#   One processor is left free. Only one batch is kept in memory
#   on each processor.
#
# How to reuse
#   Change ns, seeds or nrep. Keep n = 4Q + 1 if you want the
#   quartiles to be single order statistics, as in the paper.

# Sample sizes in Table B1. Each satisfies n = 4Q + 1.
ns <- c(5, 9, 21, 61, 101, 201, 301, 401, 501, 601, 801, 1001)
# Independent runs. The companion script pools them within each n.
seeds <- 1:100
# Replicates in one run.
nrep <- 1e8

# Samples drawn together and then discarded, once their contribution
# to the sums has been recorded.
batch_size <- 2e4
nz <- nrep / batch_size
if (nz != round(nz)) stop("nrep must be a multiple of batch_size")

n_cores <- parallel::detectCores()
if (is.na(n_cores) || n_cores < 1) n_cores <- 1
n_cores <- max(1, n_cores - 1)

dir.create("results", showWarnings = FALSE)
log_file <- "results/simulation_log.txt"
if (!file.exists(log_file)) cat("", file = log_file)

# Five-number summary of one sample. For n = 4Q + 1 the quartiles
# returned here are the order statistics q1, m and q3 in the paper.
gen_five <- function(x) {
  y <- c(
    min(x),
    quantile(x, 0.25),
    median(x),
    quantile(x, 0.75),
    max(x)
  )
  return(as.numeric(y))
}

for (n in ns) {
  for (seed in seeds) {
    filename <- sprintf("results/n%04d_seed%02d.csv", n, seed)
    # Trailing space so that seed 1 is not confused with seed 10.
    label <- sprintf("n=%d seed=%d ", n, seed)

    # Read and update the shared log without two computers doing so
    # at once. The lock is a directory. If a computer stops while
    # holding it, the next computer removes it after two minutes.
    lock <- "results/simulation_log.lock"
    repeat {
      if (dir.create(lock, showWarnings = FALSE)) break
      age <- difftime(Sys.time(), file.info(lock)$mtime, units = "secs")
      if (!is.na(age) && age > 120) unlink(lock, recursive = TRUE)
      Sys.sleep(1)
    }
    log_lines <- readLines(log_file, warn = FALSE)
    already <- any(grepl(label, log_lines, fixed = TRUE))
    if (!already) {
      cat(sprintf("START %s%s\n", label, format(Sys.time())),
          file = log_file, append = TRUE)
    }
    unlink(lock, recursive = TRUE)
    if (already) {
      cat("skip ", filename, ", already in ", log_file, "\n", sep = "")
      next
    }
    cat("started ", filename, "  ", format(Sys.time()), "\n", sep = "")

    # total_sum stores the six column sums of the squared distances.
    # total_prod stores the sums of all pairwise products.
    total_sum <- numeric(6)
    total_prod <- matrix(0, 6, 6)
    done_batches <- 0

    for (start_z in seq(1, nz, by = n_cores)) {
      zs <- start_z:min(nz, start_z + n_cores - 1)
      pieces <- parallel::mclapply(zs, function(z) {
        # A different seed for every (n, seed, batch), so batches do not repeat.
        set.seed(seed * 1000003 + n * 10007 + z)
        data_z <- matrix(rnorm(n * batch_size), nrow = n)
        five_z <- t(apply(data_z, 2, gen_five))

        a <- five_z[, 1]
        q1 <- five_z[, 2]
        m <- five_z[, 3]
        q3 <- five_z[, 4]
        b <- five_z[, 5]

        # Six squared distances. The first three belong to S1,
        # the last three belong to S2.
        Z <- cbind(
          (b - a)^2, (a - m)^2, (b - m)^2,
          (q3 - q1)^2, (m - q1)^2, (q3 - m)^2
        )
        # Column sums, and the sum of all pairwise products.
        # These are enough to recover means and covariances later.
        list(sum = colSums(Z), prod = crossprod(Z))
      }, mc.cores = length(zs))

      for (p in pieces) {
        total_sum <- total_sum + p$sum
        total_prod <- total_prod + p$prod
      }
      done_batches <- done_batches + length(zs)
      cat("  n = ", n, " seed = ", seed, "  ", done_batches, "/", nz, "\n", sep = "")
    }

    # Sample mean and covariance of the six squared distances.
    c_all <- total_sum / nrep
    Cov_all <- (total_prod - nrep * tcrossprod(c_all)) / (nrep - 1)

    # Under a symmetric distribution, (a-m)^2 and (b-m)^2 have the
    # same moments, as do (m-q1)^2 and (q3-m)^2. Replace each pair
    # by its average so the estimated moments respect that symmetry.
    swap <- c(1, 3, 2, 4, 6, 5)
    c_all <- (c_all + c_all[swap]) / 2
    Cov_all <- (Cov_all + Cov_all[swap, swap]) / 2

    # Range estimator.
    # xi1 = E[(b-a)^2] and xi2 = E[(a-m)^2].
    # theta1 is the coefficient on (b-a)^2. The two equal sides share
    # the remaining weight, so theta2 = (1 - theta1 * xi1) / (2 * xi2).
    c1 <- c_all[1:3]
    Cov1 <- Cov_all[1:3, 1:3]
    xi1 <- c1[1]
    xi2 <- c1[2]
    Omega1 <- solve(Cov1)
    # BLUE coefficients for the three S1 squared distances.
    theta_S1 <- as.numeric(solve(t(c1) %*% Omega1 %*% c1) %*% t(c1) %*% Omega1)
    w11 <- theta_S1[1] * xi1
    theta1 <- theta_S1[1]
    theta2 <- (1 - w11) / (2 * xi2)

    # Interquartile-range estimator, with the same construction.
    # beta1 is the coefficient on (q3-q1)^2.
    c2 <- c_all[4:6]
    Cov2 <- Cov_all[4:6, 4:6]
    eta1 <- c2[1]
    eta2 <- c2[2]
    Omega2 <- solve(Cov2)
    theta_S2 <- as.numeric(solve(t(c2) %*% Omega2 %*% c2) %*% t(c2) %*% Omega2)
    w12 <- theta_S2[1] * eta1
    beta1 <- theta_S2[1]
    beta2 <- (1 - w12) / (2 * eta2)

    # Weight on the range estimator in S3^2 = w3*S1^2 + (1-w3)*S2^2.
    # This is the weight that minimizes the variance of S3^2.
    coef_s1 <- c(theta1, theta2, theta2, 0, 0, 0)
    coef_s2 <- c(0, 0, 0, beta1, beta2, beta2)
    var_s1 <- as.numeric(t(coef_s1) %*% Cov_all %*% coef_s1)
    var_s2 <- as.numeric(t(coef_s2) %*% Cov_all %*% coef_s2)
    cov_s12 <- as.numeric(t(coef_s1) %*% Cov_all %*% coef_s2)
    w3 <- (var_s2 - cov_s12) / (var_s1 + var_s2 - 2 * cov_s12)

    out <- data.frame(
      n = n, seed = seed, nrep = nrep,
      theta1 = theta1, theta2 = theta2,
      beta1 = beta1, beta2 = beta2, w3 = w3
    )
    # Sums needed to pool this run with the other seeds.
    # prod1 to prod21 are the upper triangle of the summed products,
    # including the diagonal.
    for (k in 1:6) out[[paste0("sum", k)]] <- total_sum[k]
    prod_values <- total_prod[upper.tri(total_prod, diag = TRUE)]
    for (k in 1:21) out[[paste0("prod", k)]] <- prod_values[k]

    # Write to a temporary file first, then rename, so a crash cannot
    # leave a half-written CSV that looks finished.
    temporary <- paste0(filename, ".tmp")
    write.csv(out, temporary, row.names = FALSE)
    file.rename(temporary, filename)

    repeat {
      if (dir.create(lock, showWarnings = FALSE)) break
      age <- difftime(Sys.time(), file.info(lock)$mtime, units = "secs")
      if (!is.na(age) && age > 120) unlink(lock, recursive = TRUE)
      Sys.sleep(1)
    }
    cat(sprintf("END   %s%s\n", label, format(Sys.time())),
        file = log_file, append = TRUE)
    unlink(lock, recursive = TRUE)
    cat("wrote ", filename, "  ", format(Sys.time()), "\n", sep = "")
  }
}
