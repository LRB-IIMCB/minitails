################################################################################
# Testing plot_nonA_abundance
################################################################################

test_that("plot_nonA_abundance errors on missing, empty or invalid inputs", {
  expect_error(plot_nonA_abundance(), "Residue_data is missing")
  expect_error(plot_nonA_abundance(data.frame()), "Empty data frame provided as an input \\(residue_data\\)")
  expect_error(plot_nonA_abundance(create_residue_data(), grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
})


test_that("plot_nonA_abundance returns ggplot with and without grouping", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("tidyr")
  residue_data <- create_residue_data()

  p_simple <- plot_nonA_abundance(residue_data)
  expect_s3_class(p_simple, "gg")
  expect_no_error(render_plot(p_simple))

  p_grouped <- plot_nonA_abundance(residue_data, grouping_factor = "group")
  expect_s3_class(p_grouped, "gg")
  expect_no_error(render_plot(p_grouped))
})


test_that("plot_nonA_abundance handles missing abundance categories", {
  # only single-residue reads -> 'two' and 'more' columns are absent after pivoting
  residue_data <- create_residue_data()
  residue_data <- residue_data[!duplicated(residue_data$readname), ]
  p <- plot_nonA_abundance(residue_data, grouping_factor = "group")

  expect_s3_class(p, "gg")
  expect_no_error(render_plot(p))
})
