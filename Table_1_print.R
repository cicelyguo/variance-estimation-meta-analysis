# Print Table 1 from the saved simulated meta-analysis CSV.
#
# This script does not rerun the simulation. It only reads
# Table_1_simulated_meta_analyses.csv and prints the bias, MSE
# and coverage numbers in the same layout as the paper:
#   for each n and each reporting scenario,
#     the 0% reference value,
#     then Linear and Proposed at 10%, 20%, 50% and 100%.
#
# How to run, from this directory:
#   Rscript Table_1_print.R
#
# Run time: under 1 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   If you change the simulation settings, keep the same CSV column
#   names and this printer will still work.

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)

if (!file.exists("Table_1_simulated_meta_analyses.csv")) {
  stop("Table_1_simulated_meta_analyses.csv is missing. Run Table_1_simulated_meta_analyses.R first.")
}

tab <- read.csv("Table_1_simulated_meta_analyses.csv")
# In the CSV, scenario is coded 1, 2, 3. Replace those codes by names.
scenario_lab <- c(
  "Median and range",
  "Median and IQR",
  "Median, range and IQR"
)
tab$scenario <- scenario_lab[tab$scenario]

# Print every number with four decimal places, as in Table 1.
fmt <- function(x) sprintf("%.4f", x)

# Print one block of Table 1, for example the bias block.
# linear_col and proposed_col are column names in the CSV.
print_block <- function(linear_col, proposed_col, title) {
  cat("\n", title, "\n", sep = "")
  for (n_group in c(10, 50, 100)) {
    for (s in scenario_lab) {
      # Keep the five percentage rows for this n and scenario.
      rows <- tab[tab$n == n_group & tab$scenario == s, ]
      rows <- rows[order(rows$nonreport_percent), ]
      ref <- rows[rows$nonreport_percent == 0, ]
      # The 0% column has only one reference value.
      cat(sprintf("%3d  %-24s  0%% %s", n_group, s, fmt(ref[[linear_col]])))
      for (p in c(10, 20, 50, 100)) {
        one <- rows[rows$nonreport_percent == p, ]
        cat(sprintf("   %d%% L %s P %s", p, fmt(one[[linear_col]]), fmt(one[[proposed_col]])))
      }
      cat("\n")
    }
  }
}

print_block("linear_bias", "proposed_bias", "Bias of the pooled SMD")
print_block("linear_MSE", "proposed_MSE", "MSE of the pooled SMD")
print_block("linear_coverage", "proposed_coverage", "Coverage probability of the 95% CI")
