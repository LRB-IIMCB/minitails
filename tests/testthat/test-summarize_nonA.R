################################################################################
# Testing summarize_nonA
################################################################################

test_that("summarize_nonA errors on missing, empty or invalid inputs", {
  merged <- suppress_logs(merge_nonA_tables(create_class_data(), create_residue_data(),
                                            pass_only = FALSE))

  expect_error(summarize_nonA(), "merged_nonA_tables output is missing")
  expect_error(summarize_nonA(data.frame()), "Empty data frame")
  expect_error(summarize_nonA(merged, summary_factors = 1), "Non-character argument")
  expect_error(summarize_nonA(merged, summary_factors = "sample_name"), "Non-existent column name")
})


test_that("summarize_nonA summarises counts and hits per transcript and group", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("stringr")
  merged <- suppress_logs(merge_nonA_tables(create_class_data(), create_residue_data(),
                                            pass_only = FALSE))
  result <- summarize_nonA(merged, summary_factors = "group")

  expected_cols <- c("ensembl_transcript_id_short", "group", "polya_median", "polya_mean",
                     "counts_total", "counts_blank", "counts_nonA", "hits_nonA",
                     "counts_C", "hits_C", "counts_G", "hits_G", "counts_U", "hits_U")
  expect_true(all(expected_cols %in% colnames(result)))
  expect_equal(nrow(result), 4)

  # Actb (ENSMUST00000000001) in WT_1: reads 1 (C), 3 (C, U, U), 5 (blank)
  actb_wt <- result[result$ensembl_transcript_id_short == "ENSMUST00000000001" &
                      result$group == "WT_1", ]
  expect_equal(actb_wt$counts_total, 3)
  expect_equal(actb_wt$counts_blank, 1)
  expect_equal(actb_wt$counts_nonA, 2)
  expect_equal(actb_wt$hits_nonA, 4)
  expect_equal(actb_wt$hits_U, 2)
  expect_equal(actb_wt$polya_median, 70)
})


test_that("summarize_nonA respects transcript_id_column=NULL", {
  merged <- suppress_logs(merge_nonA_tables(create_class_data(), create_residue_data(),
                                            pass_only = FALSE))
  result <- summarize_nonA(merged, summary_factors = "group", transcript_id_column = NULL)

  expect_equal(nrow(result), 2)
  expect_equal(sum(result$counts_total), 10)
})
