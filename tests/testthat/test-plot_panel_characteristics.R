################################################################################
# Testing plot_panel_characteristics
################################################################################

# Helpers: single-group subsets (the function requires one group only)
create_wt_class_data <- function() {
  class_data <- create_class_data()
  return(class_data[class_data$group == "WT_1", ])
}

create_wt_residue_data <- function() {
  residue_data <- create_residue_data()
  return(residue_data[residue_data$group == "WT_1", ])
}


test_that("plot_panel_characteristics errors on invalid inputs", {
  class_data <- create_wt_class_data()
  residue_data <- create_wt_residue_data()

  expect_error(plot_panel_characteristics(data.frame(), input_class_data = class_data),
               "Empty data frame provided as an input \\(input_residue_data\\)")
  expect_error(plot_panel_characteristics(residue_data, input_class_data = class_data, max_length = "300"),
               "Please provide numeric value for max_length")
  expect_error(plot_panel_characteristics(residue_data, input_class_data = class_data, type = 1),
               "Type must be a string")
  expect_error(plot_panel_characteristics(residue_data),
               "At least one dataframe should be provided")
  expect_error(plot_panel_characteristics(residue_data, input_class_data = class_data,
                                          input_merged_nonA_tables_data = class_data),
               "Only one dataframe should be provided")
})


test_that("plot_panel_characteristics rejects multi-group inputs", {
  expect_error(plot_panel_characteristics(create_residue_data(), input_class_data = create_wt_class_data()),
               "Multiple groups detected in input_residue_data")
  expect_error(plot_panel_characteristics(create_wt_residue_data(), input_class_data = create_class_data()),
               "Multiple groups detected in input_class_data")
  expect_error(plot_panel_characteristics(create_wt_residue_data(),
                                          input_merged_nonA_tables_data = create_class_data()),
               "Multiple groups detected in input_merged_nonA_tables_data")
})


test_that("plot_panel_characteristics errors on unknown type", {
  skip_if_not_installed("ggdist")
  skip_if_not_installed("patchwork")
  expect_error(suppress_logs(plot_panel_characteristics(create_wt_residue_data(),
                                                        input_class_data = create_wt_class_data(),
                                                        type = "unknown")),
               "Unknown type of data defined")
})


test_that("plot_panel_characteristics returns patchwork from class data", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggdist")
  skip_if_not_installed("patchwork")

  for (direction in c(TRUE, FALSE)) {
    for (panel_type in c("default", "moderna")) {
      p <- suppress_logs(plot_panel_characteristics(
        create_wt_residue_data(),
        input_class_data = create_wt_class_data(),
        type = panel_type,
        direction_5_prime = direction
      ))
      expect_s3_class(p, "patchwork")
      expect_no_error(suppress_logs(render_plot(p)))
    }
  }
})


test_that("plot_panel_characteristics returns patchwork from merged tables", {
  skip_if_not_installed("ggdist")
  skip_if_not_installed("patchwork")
  merged <- suppress_logs(merge_nonA_tables(create_wt_class_data(), create_wt_residue_data(),
                                            pass_only = FALSE))
  p <- suppress_logs(plot_panel_characteristics(create_wt_residue_data(),
                                                input_merged_nonA_tables_data = merged))

  expect_s3_class(p, "patchwork")
  expect_no_error(suppress_logs(render_plot(p)))
})
