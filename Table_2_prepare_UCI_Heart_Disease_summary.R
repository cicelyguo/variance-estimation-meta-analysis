# Section 5, step 1 of 3: prepare Table 2, the age summary.
#
# What this script does
#   It reads the UCI Heart Disease data and, for men and women in
#   each of the four cohorts, saves
#     n, first quartile, median, third quartile
#   of age. Those four numbers are exactly the input of the median-
#   and-IQR analysis in the paper.
#
# Cohorts
#   Cleveland, Hungary, Switzerland, Long Beach VA
#
# Output
#   heart_disease.zip              downloaded only if missing
#   Table_2_UCI_Heart_Disease_quartiles.csv      one row per cohort and sex
#
# How to run, from this directory:
#   Rscript Table_2_prepare_UCI_Heart_Disease_summary.R
#
# Run time: under 1 s on an Apple M2 laptop, 8 cores, 8 GB memory, R 4.2.3, meta 8.0-1.
# Then run Table_2_UCI_Heart_Disease_skewness_test.R.
#
# How to reuse
#   Replace the zip file, the column numbers, and the cohort names
#   if you have another data set with individual records.
#   Column 1 is age and column 2 is sex in the UCI processed files.
#   Sex code 1 is men and sex code 0 is women. Missing values are "?".

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- cmd_args[grep("^--file=", cmd_args)]
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
setwd(script_dir)

url <- "https://archive.ics.uci.edu/static/public/45/heart+disease.zip"
if (!file.exists("heart_disease.zip")) {
  # mode = "wb" writes a binary file, which a zip archive needs.
  download.file(url, "heart_disease.zip", mode = "wb")
}

# File names inside the zip, and the cohort names used in Table 2.
file_in_zip <- c(
  "processed.cleveland.data",
  "processed.hungarian.data",
  "processed.switzerland.data",
  "processed.va.data"
)
site_name <- c("Cleveland", "Hungary", "Switzerland", "Long Beach VA")

result <- NULL
for (i in 1:4) {
  # unz() reads one file from the zip without unpacking the whole archive.
  raw <- read.csv(
    unz("heart_disease.zip", file_in_zip[i]),
    header = FALSE,
    na.strings = "?"
  )
  age <- raw[, 1]
  sex_code <- raw[, 2]

  # s = 0 is women, s = 1 is men.
  for (s in c(0, 1)) {
    z <- age[sex_code == s]
    z <- z[!is.na(z)]
    one_group <- data.frame(
      site = site_name[i],
      sex = ifelse(s == 1, "Men", "Women"),
      n = length(z),
      q1 = as.numeric(quantile(z, 0.25, names = FALSE)),
      m = median(z),
      q3 = as.numeric(quantile(z, 0.75, names = FALSE))
    )
    result <- rbind(result, one_group)
  }
}

write.csv(result, "Table_2_UCI_Heart_Disease_quartiles.csv", row.names = FALSE)
print(result)
