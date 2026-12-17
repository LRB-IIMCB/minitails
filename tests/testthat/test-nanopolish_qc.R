################################################################################
# Testing nanopolish_qc
################################################################################

test_that("nanopolish_qc errors on empty input", {
  expect_error(nanopolish_qc(data.frame()), "Empty data frame provided as an input \\(class_data\\)")
})


test_that("nanopolish_qc errors on nonexistent grouping_factor", {
  expect_error(nanopolish_qc(create_class_data(), grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
})


test_that("nanopolish_qc counts qc tags with PASS as the last level", {
  skip_if_not_installed("forcats")
  result <- nanopolish_qc(create_class_data())

  expect_true(all(c("qc_tag", "n") %in% colnames(result)))
  expect_equal(result$n[result$qc_tag == "PASS"], 10)
  expect_equal(result$n[result$qc_tag == "SUFFCLIP"], 2)
  expect_equal(levels(result$qc_tag)[nlevels(result$qc_tag)], "PASS")
})


test_that("nanopolish_qc returns per-group counts", {
  result <- nanopolish_qc(create_class_data(), grouping_factor = "group")

  expect_true(all(c("group", "qc_tag", "n") %in% colnames(result)))
  expect_equal(nrow(result), 4)
  expect_equal(result$n[result$group == "WT_1" & result$qc_tag == "PASS"], 5)
})
