# Appendix D.1: human height, Figure D5 and Tables D2 and D3.
#
# What this script does
#   It uses the Heinz et al. height data, 507 physically active adults.
#   Heights are in centimetres. For men and for women it
#     1. prints the Shapiro-Wilk p-value,
#     2. prints the five-number summary (Table D2),
#     3. computes the sample variance and the linear and proposed
#        variance estimates in the three reporting scenarios (Table D3),
#     4. draws histograms of the two height distributions (Figure D5).
#   The pooled row of Table D3 assumes equal population variances and
#   uses the usual pooled-variance formula.
#
# Data
#   The OpenIntro file bdims.RData is downloaded if it is missing.
#   sex == 1 is male, sex == 0 is female. Height is the column hgt.
#
# Output
#   printed Tables D2 and D3
#   Table_D3_height_variance.csv
#   Figure_D5_height_histograms.pdf / .eps
#
# How to run, from this directory:
#   Rscript Figure_D5_and_Table_D3_height.R
#
# Run time: under 1 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
#
# How to reuse
#   Replace male and female by any two numeric vectors. The rest of
#   the script only needs those raw observations.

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

library(ggplot2)

if (!file.exists("bdims.RData")) {
  download.file("http://www.openintro.org/stat/data/bdims.RData", destfile = "bdims.RData")
}
loaded <- load("bdims.RData")
# Some copies of the file store the data under a different object name.
if (!exists("bdims")) {
  bdims <- get(loaded[1])
}

male <- bdims$hgt[bdims$sex == 1]
female <- bdims$hgt[bdims$sex == 0]

cat("Male n =", length(male), " Shapiro-Wilk p =", shapiro.test(male)$p.value, "\n")
cat("Female n =", length(female), " Shapiro-Wilk p =", shapiro.test(female)$p.value, "\n")
cat("Male five-number summary:\n")
print(five_number(male))
cat("Female five-number summary:\n")
print(five_number(female))

# One row of Table D3: sample variance, then linear and proposed
# variances in S1, S2 and S3. Linear values are squared SDs.
variance_row <- function(data) {
  five <- five_number(data)
  a <- five[1]
  q1 <- five[2]
  m <- five[3]
  q3 <- five[4]
  b <- five[5]
  n <- length(data)
  c(
    sample = var(data),
    S1_linear = sd_linear_s1(a, b, n)^2,
    S1_proposed = var_proposed_s1(a, m, b, n),
    S2_linear = sd_linear_s2(q1, q3, n)^2,
    S2_proposed = var_proposed_s2(q1, m, q3, n),
    S3_linear = sd_linear_s3(a, q1, q3, b, n)^2,
    S3_proposed = var_proposed_s3(a, q1, m, q3, b, n)
  )
}

v_male <- variance_row(male)
v_female <- variance_row(female)
n_male <- length(male)
n_female <- length(female)
# Usual pooled variance: weighted by n - 1 in each group.
v_pooled <- ((n_male - 1) * v_male + (n_female - 1) * v_female) / (n_male + n_female - 2)
tab <- round(rbind(Male = v_male, Female = v_female, Pooled = v_pooled), 2)
print(tab)

write.csv(tab, "Table_D3_height_variance.csv")

height_data <- data.frame(
  height = c(male, female),
  sex = factor(c(rep("Male", length(male)), rep("Female", length(female))),
               levels = c("Male", "Female"))
)
figure_height <- ggplot(height_data, aes(x = height, fill = sex)) +
  # after_stat(density) puts the histogram on the density scale.
  geom_histogram(aes(y = after_stat(density)), bins = 11,
                 color = "gray30", linewidth = 0.1) +
  facet_wrap(~ sex, ncol = 2) +
  labs(x = "Height (cm)", y = "Density") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))

save_figure_both(figure_height, "Figure_D5_height_histograms", width = 6, height = 3)
cat("wrote height figure and table\n")
