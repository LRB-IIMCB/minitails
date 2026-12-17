################################################################################
# Testing plot_nonA_metaplot
################################################################################

test_that("plot_nonA_metaplot errors on missing, empty or invalid inputs", {
  residue_data <- create_residue_data()

  expect_error(plot_nonA_metaplot(), "Residue_data is missing")
  expect_error(plot_nonA_metaplot(data.frame()), "Empty data frame provided as an input \\(residue_data\\)")
  expect_error(plot_nonA_metaplot(residue_data[, c("readname", "prediction")]),
               "Required columns missing: est_nonA_pos, polya_length")
  expect_error(plot_nonA_metaplot(residue_data, grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
  expect_error(plot_nonA_metaplot(residue_data, position = c("relative", "3prime")),
               "Position must be a single character string")
  expect_error(plot_nonA_metaplot(residue_data, base = 1), "Base must be a single character string")
  expect_error(plot_nonA_metaplot(residue_data, facet = NA), "Facet must be logical")
  expect_error(plot_nonA_metaplot(residue_data, base = "A"), "Wrong base. Base must be either C, G, U or all")
  expect_error(plot_nonA_metaplot(residue_data, position = "middle"), "Wrong position provided")
})


test_that("plot_nonA_metaplot errors when no residues of requested base are present", {
  residue_data <- create_residue_data()
  residue_data <- residue_data[residue_data$prediction != "G", ]
  expect_error(plot_nonA_metaplot(residue_data, base = "G"), "No G residues found")
})


test_that("plot_nonA_metaplot warns about and drops out-of-tail residues", {
  residue_data <- create_residue_data()
  residue_data$est_nonA_pos[1] <- 500
  expect_warning(plot_nonA_metaplot(residue_data), "1 residue\\(s\\) with missing or out-of-tail position")

  residue_data$est_nonA_pos <- 500
  expect_error(suppressWarnings(plot_nonA_metaplot(residue_data)), "No residues with valid position left")
})


test_that("plot_nonA_metaplot returns ggplot for every position, base and facet", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("tidyr")
  residue_data <- create_residue_data()

  for (position in c("relative", "3prime", "5prime")) {
    for (grouping in list(NA, "group")) {
      for (facet in c(TRUE, FALSE)) {
        p <- plot_nonA_metaplot(residue_data, grouping_factor = grouping,
                                position = position, facet = facet)
        expect_s3_class(p, "gg")
        expect_no_error(render_plot(p))
      }
    }
  }

  p_base <- plot_nonA_metaplot(residue_data, base = "U")
  expect_s3_class(p_base, "gg")
})


test_that("plot_nonA_metaplot relative bins sum to 1 per residue type", {
  residue_data <- create_residue_data()
  p <- plot_nonA_metaplot(residue_data, position = "relative")
  sums <- tapply(p$data$fraction, p$data$prediction, sum)

  expect_equal(as.numeric(sums), rep(1, length(sums)))
  expect_equal(length(unique(p$data$bin_index)), 20)
})
