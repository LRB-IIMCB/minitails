################################################################################
# Testing read_residue_multiple
################################################################################

test_that("read_residue_multiple errors on missing or invalid samples_table", {
  expect_error(read_residue_multiple(), "samples_table argument is missing")
  expect_error(read_residue_multiple(data.frame()), "Empty data frame provided as an input \\(samples_table\\)")
  expect_error(read_residue_multiple(data.frame(sample_name = "WT_1")),
               "should contain at least residue_path and sample_name")
  expect_error(read_residue_multiple(data.frame(residue_path = "a.tsv")),
               "should contain at least residue_path and sample_name")
})


test_that("read_residue_multiple loads and binds multiple samples", {
  skip_if_not_installed("purrr")
  skip_if_not_installed("tidyr")
  residue_data <- create_residue_data()
  wt_path <- write_temp_tsv(residue_data[residue_data$group == "WT_1", ], "residues_wt")
  ko_path <- write_temp_tsv(residue_data[residue_data$group == "KO_1", ], "residues_ko")
  on.exit(unlink(c(wt_path, ko_path)), add = TRUE)

  samples_table <- data.frame(
    residue_path = c(wt_path, ko_path),
    sample_name = c("WT_1", "KO_1"),
    stringsAsFactors = FALSE
  )
  result <- suppress_logs(read_residue_multiple(samples_table))

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 12)
  expect_true(all(c("sample_name", "prediction", "est_nonA_pos") %in% colnames(result)))
  expect_false("residue_path" %in% colnames(result))
  expect_equal(sum(result$sample_name == "WT_1"), 6)
})
