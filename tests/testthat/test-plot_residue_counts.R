################################################################################
# Testing plot_residue_counts
################################################################################

test_that("plot_residue_counts errors on missing, empty or invalid inputs", {
  residue_data <- create_residue_data()

  expect_error(plot_residue_counts(), "Residue_data dataframe is missing")
  expect_error(plot_residue_counts(data.frame()), "Empty data frame provided as an input \\(residue_data\\)")
  expect_error(plot_residue_counts(residue_data, frequency = "yes"), "Non-boolean value provided for option frequency")
  expect_error(plot_residue_counts(residue_data, grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
})


test_that("plot_residue_counts returns ggplot for every grouping, by_read and frequency", {
  skip_if_not_installed("ggplot2")
  residue_data <- create_residue_data()

  for (grouping in list(NA, "group")) {
    for (by_read in c(TRUE, FALSE)) {
      for (freq in c(TRUE, FALSE)) {
        p <- suppress_logs(plot_residue_counts(residue_data, grouping_factor = grouping,
                                               by_read = by_read, frequency = freq))
        expect_s3_class(p, "gg")
        expect_no_error(render_plot(p))
      }
    }
  }
})


# Note: grouped frequency plots currently require all three residues (C, G, U)
# to be present in the input (total = C + G + U); not tested here.
