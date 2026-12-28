# Appendix B: print Table B1, the Monte Carlo coefficient values.
#
# This script does not rerun the simulation. It reads
# Table_B1_coefficients_appendix.csv, keeps the five coefficients
# used in the paper, and rounds them to four decimal places.
#
# Input
#   Table_B1_coefficients_appendix.csv
# Output
#   printed table
#   Table_B1_coefficients.csv
#
# How to run, from this directory:
#   Rscript Table_B1_coefficients.R
#
# Run time: 1 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)

coef_path <- "Table_B1_coefficients_appendix.csv"
if (!file.exists(coef_path)) {
  stop("Table_B1_coefficients_appendix.csv is missing. Run Table_B1_combine_coefficients.R first.")
}

coef <- read.csv(coef_path)
# Keep only the columns printed in Table B1, rounded to four decimals.
tab <- data.frame(
  n = coef$n,
  theta1 = round(coef$theta1, 4),
  theta2 = round(coef$theta2, 4),
  beta1 = round(coef$beta1, 4),
  beta2 = round(coef$beta2, 4),
  w3 = round(coef$w3, 4)
)
print(tab, row.names = FALSE)

write.csv(tab, "Table_B1_coefficients.csv", row.names = FALSE)
cat("wrote Table_B1_coefficients.csv\n")
