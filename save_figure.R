# Save each figure twice: a PDF for looking at, and an EPS for LaTeX.
#
# Why two files
#   PDF is convenient on screen. The paper is compiled from EPS files,
#   so every figure script writes both, with the same stem.
#   Example: stem = "Figure_1_variance_estimation" writes
#     Figure_1_variance_estimation.pdf
#     Figure_1_variance_estimation.eps
#
# File names follow the printed paper numbers:
#   Figure_1_..., Figure_B1_..., Figure_C4_..., Figure_D5_..., Figure_D6_....
#
# How to reuse
#   After you have a ggplot object, call
#     save_figure_both(my_plot, "my_figure_name", width = 6, height = 4)
#   For a base-R plot such as meta::forest(), pass a function that
#   draws the plot:
#     save_base_figure_both("my_figure_name", 10, 3, function() forest(fit))
#
# width and height are in inches.

# ggplot figures.
save_figure_both <- function(plot, stem, width, height) {
  # Build the two file names from the stem.
  pdf_file <- paste0(stem, ".pdf")
  eps_file <- paste0(stem, ".eps")
  # ggsave() writes the ggplot object to a file.
  ggplot2::ggsave(pdf_file, plot, width = width, height = height)
  # device = "eps" asks ggsave() to write Encapsulated PostScript.
  ggplot2::ggsave(eps_file, plot, width = width, height = height, device = "eps")
  cat("wrote ", pdf_file, " and ", eps_file, "\n", sep = "")
}

# Base-R figures. draw_fun() must draw the figure on the current device.
# The same drawing function is called once for PDF and once for EPS.
save_base_figure_both <- function(stem, width, height, draw_fun) {
  pdf_file <- paste0(stem, ".pdf")
  eps_file <- paste0(stem, ".eps")
  # Open a PDF device, draw the figure, then close the device.
  pdf(pdf_file, width = width, height = height)
  draw_fun()
  dev.off()
  # postscript() with these settings writes a one-page EPS file.
  postscript(
    eps_file, width = width, height = height,
    horizontal = FALSE, onefile = FALSE, paper = "special"
  )
  draw_fun()
  dev.off()
  cat("wrote ", pdf_file, " and ", eps_file, "\n", sep = "")
}
