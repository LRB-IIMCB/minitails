################################################################################
# Testing plot_tail_distribution
################################################################################

test_that("plot_tail_distribution errors on missing or invalid inputs", {
  class_data <- create_class_data()

  expect_error(plot_tail_distribution(), "minitails data are missing")
  expect_error(plot_tail_distribution(class_data, variable_to_plot = 1), "Variable_to_plot must be a string")
  expect_error(plot_tail_distribution(class_data, grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
  expect_error(suppress_logs(plot_tail_distribution(class_data, max_length = "300")),
               "Please provide numeric value for max_length")
  expect_error(suppress_logs(plot_tail_distribution(class_data, grouping_factor = "group", value_to_show = "max")),
               "Wrong value_to_show specified")
})


test_that("plot_tail_distribution returns ggplot without grouping", {
  skip_if_not_installed("ggplot2")
  class_data <- create_class_data()

  for (ndens in c(TRUE, FALSE)) {
    p <- suppress_logs(plot_tail_distribution(class_data, ndensity = ndens))
    expect_s3_class(p, "gg")
    expect_no_error(suppress_logs(render_plot(p)))
  }

  p_pos <- suppress_logs(plot_tail_distribution(create_residue_data(), variable_to_plot = "est_nonA_pos"))
  expect_s3_class(p_pos, "gg")
})


test_that("plot_tail_distribution grouped returns ggplot for every value_to_show", {
  class_data <- create_class_data()

  for (value in list(NA, "median", "mean", "mode")) {
    p <- suppress_logs(plot_tail_distribution(class_data, grouping_factor = "group", max_length = 200,
                                              value_to_show = value, title = TRUE))
    expect_s3_class(p, "gg")
    expect_no_error(suppress_logs(render_plot(p)))
  }
})


# Note: value_to_show without grouping_factor currently fails inside
# rlang::sym(NA); not tested here.
