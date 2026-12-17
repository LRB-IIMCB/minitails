################################################################################
# Testing count_residues
################################################################################

test_that("count_residues errors on empty input", {
  expect_error(count_residues(data.frame()), "Empty data frame provided as an input \\(residue_data\\)")
})


test_that("count_residues errors on nonexistent grouping_factor", {
  expect_error(count_residues(create_residue_data(), grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
})


test_that("count_residues counts residues without grouping", {
  skip_if_not_installed("dplyr")
  result <- count_residues(create_residue_data())

  expect_true(all(c("prediction", "n") %in% colnames(result)))
  expect_equal(result$n[result$prediction == "C"], 4)
  expect_equal(result$n[result$prediction == "G"], 2)
  expect_equal(result$n[result$prediction == "U"], 6)
  expect_equal(levels(result$prediction)[nlevels(result$prediction)], "U")
})


test_that("count_residues counts residues per group", {
  result <- count_residues(create_residue_data(), grouping_factor = "group")

  expect_true(all(c("group", "prediction", "n") %in% colnames(result)))
  expect_equal(nrow(result), 6)
  expect_equal(result$n[result$group == "WT_1" & result$prediction == "U"], 3)
})
