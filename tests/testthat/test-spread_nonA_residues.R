################################################################################
# Testing spread_nonA_residues
################################################################################

test_that("spread_nonA_residues errors on missing or empty input", {
  expect_error(spread_nonA_residues(), "non-A residue data is missing")
  expect_error(spread_nonA_residues(data.frame()), "Empty data frame provided as an input \\(residue_data\\)")
})


test_that("spread_nonA_residues errors on missing required columns", {
  residue_data <- create_residue_data()
  residue_data$group <- NULL
  expect_error(spread_nonA_residues(residue_data), "Required columns missing from residue_data: group")
})


test_that("spread_nonA_residues returns one row per read with residue counts", {
  skip_if_not_installed("tidyr")
  result <- spread_nonA_residues(create_residue_data())

  expected_cols <- c("readname", "group", "prediction_C", "prediction_G",
                     "prediction_U", "nonA_residues")
  expect_true(all(expected_cols %in% colnames(result)))
  expect_false("est_nonA_pos" %in% colnames(result))
  expect_equal(nrow(result), 6)

  read_3 <- result[result$readname == "read_wt_3", ]
  expect_equal(read_3$prediction_C, 1)
  expect_equal(read_3$prediction_U, 2)
  expect_equal(read_3$prediction_G, 0)
})


test_that("spread_nonA_residues builds cigar-like string ordered by position", {
  residue_data <- create_residue_data()
  # shuffle rows; result must not depend on input order
  residue_data <- residue_data[rev(seq_len(nrow(residue_data))), ]
  result <- spread_nonA_residues(residue_data)

  expect_equal(result$nonA_residues[result$readname == "read_wt_3"], "C10:U40:U70")
  expect_equal(result$nonA_residues[result$readname == "read_ko_2"], "G20:U50")
})
