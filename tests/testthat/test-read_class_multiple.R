################################################################################
# Testing read_class_multiple
################################################################################

test_that("read_class_multiple errors on missing or invalid samples_table", {
  expect_error(read_class_multiple(), "Samples table argument is missing")
  expect_error(read_class_multiple(data.frame()), "Empty data frame provided as an input \\(samples_table\\)")
  expect_error(read_class_multiple(data.frame(sample_name = "WT_1")),
               "should contain at least class_path and sample_name")
  expect_error(read_class_multiple(data.frame(class_path = "a.tsv")),
               "should contain at least class_path and sample_name")
})


test_that("read_class_multiple loads and binds multiple samples", {
  skip_if_not_installed("purrr")
  skip_if_not_installed("tidyr")
  class_data <- create_class_data()
  wt_path <- write_temp_tsv(class_data[class_data$group == "WT_1", ], "read_classes_wt")
  ko_path <- write_temp_tsv(class_data[class_data$group == "KO_1", ], "read_classes_ko")
  on.exit(unlink(c(wt_path, ko_path)), add = TRUE)

  samples_table <- data.frame(
    class_path = c(wt_path, ko_path),
    sample_name = c("WT_1", "KO_1"),
    condition = c("WT", "KO"),
    stringsAsFactors = FALSE
  )
  result <- suppress_logs(read_class_multiple(samples_table))

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 12)
  expect_true(all(c("sample_name", "condition", "readname", "class") %in% colnames(result)))
  expect_false("class_path" %in% colnames(result))
  expect_true(is.factor(result$sample_name))
  expect_equal(sum(result$sample_name == "KO_1"), 6)
})
