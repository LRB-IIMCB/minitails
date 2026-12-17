################################################################################
# Testing plot_class_counts
################################################################################

test_that("plot_class_counts errors on missing, empty or invalid inputs", {
  class_data <- create_class_data()

  expect_error(plot_class_counts(), "Class_data is missing")
  expect_error(plot_class_counts(data.frame()), "Empty data frame provided as an input \\(class_data\\)")
  expect_error(plot_class_counts(class_data, frequency = "yes"), "Non-boolean value provided for option frequency")
  expect_error(plot_class_counts(class_data, type = 1), "Non-character argument is not alowed for `type`")
  expect_error(plot_class_counts(class_data, type = "X"), "Wrong type of plot defined")
})


test_that("plot_class_counts returns ggplot for every type, grouping and frequency", {
  skip_if_not_installed("ggplot2")
  class_data <- create_class_data()

  for (plot_type in c("R", "N", "A")) {
    for (grouping in list(NA, "group")) {
      for (freq in c(TRUE, FALSE)) {
        p <- suppress_logs(plot_class_counts(class_data, grouping_factor = grouping,
                                             frequency = freq, type = plot_type))
        expect_s3_class(p, "gg")
        expect_no_error(render_plot(p))
      }
    }
  }
})


test_that("plot_class_counts type='R' handles UNM and BAC comments (dorado output)", {
  class_data <- create_class_data()
  class_data$comments[c(6, 12)] <- c("UNM", "BAC")
  p <- suppress_logs(plot_class_counts(class_data, grouping_factor = "group", type = "R"))

  expect_s3_class(p, "gg")
  expect_no_error(render_plot(p))
})
