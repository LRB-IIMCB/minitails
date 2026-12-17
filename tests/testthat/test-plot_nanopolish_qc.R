################################################################################
# Testing plot_nanopolish_qc
################################################################################

test_that("plot_nanopolish_qc errors on missing, empty or invalid inputs", {
  processing_info <- nanopolish_qc(create_class_data())

  expect_error(plot_nanopolish_qc(), "Nanopolish processing info is missing")
  expect_error(plot_nanopolish_qc(data.frame()), "Empty data frame provided as an input \\(processing_info\\)")
  expect_error(plot_nanopolish_qc(data.frame(n = 1)), "qc_tag column is missing")
  expect_error(plot_nanopolish_qc(data.frame(qc_tag = "PASS")), "n column is missing")
  expect_error(plot_nanopolish_qc(processing_info, frequency = "yes"), "Non-boolean value")
})


test_that("plot_nanopolish_qc returns ggplot with and without grouping", {
  skip_if_not_installed("ggplot2")
  class_data <- create_class_data()

  p_simple <- plot_nanopolish_qc(nanopolish_qc(class_data))
  expect_s3_class(p_simple, "gg")
  expect_no_error(render_plot(p_simple))

  for (freq in c(TRUE, FALSE)) {
    p_grouped <- plot_nanopolish_qc(nanopolish_qc(class_data, grouping_factor = "group"),
                                    frequency = freq)
    expect_s3_class(p_grouped, "gg")
    expect_no_error(render_plot(p_grouped))
  }
})
