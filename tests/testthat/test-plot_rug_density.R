################################################################################
# Testing plot_rug_density
################################################################################

test_that("plot_rug_density errors on wrong base", {
  expect_error(plot_rug_density(create_residue_data(), base = "A", max_length = 150),
               "Wrong base. Base must be either C, G or U")
})


test_that("plot_rug_density returns a plot for every base", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("cowplot")
  residue_data <- create_residue_data()

  for (base in c("C", "G", "U")) {
    p <- suppress_logs(plot_rug_density(residue_data, base = base, max_length = 150))
    expect_s3_class(p, "gg")
    expect_no_error(suppress_logs(render_plot(p)))
  }
})
