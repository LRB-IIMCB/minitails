################################################################################
# Testing correct_class_data
################################################################################

# Helper: residue_data_edited as returned by correct_residue_data
create_residue_data_edited <- function() {
  residue_data_edited <- suppress_logs(correct_residue_data(
    create_class_data(), create_residue_data(),
    transcript_column = "ensembl_transcript_id_short"
  ))
  return(residue_data_edited)
}


test_that("correct_class_data errors on missing or empty inputs", {
  residue_data_edited <- create_residue_data_edited()
  class_data <- create_class_data()

  expect_error(correct_class_data(class_data = class_data), "residue_data_edited argument is missing")
  expect_error(correct_class_data(residue_data_edited = residue_data_edited), "class_data argument is missing")
  expect_error(correct_class_data(data.frame(), class_data), "\\(residue_data_edited\\)")
  expect_error(correct_class_data(residue_data_edited, data.frame()), "\\(class_data\\)")
})


test_that("correct_class_data errors when residue_data_edited lacks qc columns", {
  class_data <- create_class_data()
  for (col in c("mode_pos", "seg_err_quart", "qc_pos")) {
    broken <- create_residue_data_edited()
    broken[[col]] <- NULL
    expect_error(correct_class_data(broken, class_data), paste0(col, " column is missing"))
  }
})


test_that("correct_class_data adds corr_class and corr_comments", {
  skip_if_not_installed("dplyr")
  result <- suppress_logs(correct_class_data(create_residue_data_edited(), create_class_data()))

  expect_true(all(c("corr_class", "corr_comments") %in% colnames(result)))
  expect_false(any(c("n_resid", "no_qc_pos_N") %in% colnames(result)))
  expect_equal(nrow(result), 12)
  # all residues pass qc in the fixture -> classes unchanged
  expect_equal(result$corr_class, result$class)
  expect_equal(result$corr_comments, result$comments)
})


test_that("correct_class_data reclassifies reads whose residues all failed qc", {
  residue_data_edited <- create_residue_data_edited()
  # read_wt_1 has a single residue; mark it ambiguous
  residue_data_edited$qc_pos[residue_data_edited$readname == "read_wt_1"] <- "N"
  # read_wt_3 has three residues; mark one ambiguous (still decorated)
  residue_data_edited$qc_pos[residue_data_edited$readname == "read_wt_3"][1] <- "N"

  result <- suppress_logs(correct_class_data(residue_data_edited, create_class_data()))

  expect_equal(result$corr_class[result$readname == "read_wt_1"], "blank")
  expect_equal(result$corr_comments[result$readname == "read_wt_1"], "MPU")
  expect_equal(result$corr_class[result$readname == "read_wt_3"], "decorated")
  expect_equal(result$corr_comments[result$readname == "read_wt_3"], "YAY")
})
