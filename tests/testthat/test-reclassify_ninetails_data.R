################################################################################
# Testing reclassify_ninetails_data
################################################################################

test_that("reclassify_ninetails_data errors on missing or empty inputs", {
  class_data <- create_class_data()
  residue_data <- create_residue_data()

  expect_error(reclassify_ninetails_data(class_data = class_data, transcript_column = "contig"),
               "residue_data argument is missing")
  expect_error(reclassify_ninetails_data(residue_data = residue_data, transcript_column = "contig"),
               "class_data argument is missing")
  expect_error(reclassify_ninetails_data(residue_data, class_data),
               "transcript_column argument is missing")
  expect_error(reclassify_ninetails_data(residue_data, data.frame(), transcript_column = "contig"),
               "\\(class_data\\)")
  expect_error(reclassify_ninetails_data(data.frame(), class_data, transcript_column = "contig"),
               "\\(residue_data\\)")
})


test_that("reclassify_ninetails_data returns list of corrected data frames", {
  skip_if_not_installed("dplyr")
  result <- suppress_logs(reclassify_ninetails_data(
    residue_data = create_residue_data(),
    class_data = create_class_data(),
    grouping_factor = "group",
    transcript_column = "ensembl_transcript_id_short"
  ))

  expect_type(result, "list")
  expect_equal(names(result), c("class_data", "residue_data"))
  expect_true(is.data.frame(result$class_data))
  expect_true(is.data.frame(result$residue_data))
  expect_false(inherits(result$class_data, "tbl_df"))

  # corrected labels replace the originals
  expect_true(all(c("class", "comments") %in% colnames(result$class_data)))
  expect_false(any(c("corr_class", "corr_comments") %in% colnames(result$class_data)))

  # helper columns are dropped from residue data
  helper_cols <- c("mode_pos", "seg_err_quart", "qc_pos", "pos_err_quart",
                   "count_nonA", "mode_len", "count")
  expect_false(any(helper_cols %in% colnames(result$residue_data)))
  expect_equal(nrow(result$class_data), 12)
})
