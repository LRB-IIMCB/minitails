################################################################################
# Testing count_nonA_abundance
################################################################################

test_that("count_nonA_abundance errors on empty input", {
  expect_error(count_nonA_abundance(data.frame()), "Empty data frame provided as an input \\(residue_data\\)")
})


test_that("count_nonA_abundance errors on nonexistent grouping_factor", {
  expect_error(count_nonA_abundance(create_residue_data(), grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
})


test_that("count_nonA_abundance classifies reads by number of residues", {
  skip_if_not_installed("dplyr")
  # fixture: read 1 has 1 residue, read 2 has 2, read 3 has 3 (per group)
  result <- count_nonA_abundance(create_residue_data())

  expect_true(all(c("instances", "count") %in% colnames(result)))
  expect_equal(result$count[result$instances == "single"], 2)
  expect_equal(result$count[result$instances == "two"], 2)
  expect_equal(result$count[result$instances == "more"], 2)
})


test_that("count_nonA_abundance returns per-group counts", {
  result <- count_nonA_abundance(create_residue_data(), grouping_factor = "group")

  expect_true(all(c("group", "instances", "count") %in% colnames(result)))
  expect_equal(nrow(result), 6)
  expect_true(all(result$count == 1))
})
