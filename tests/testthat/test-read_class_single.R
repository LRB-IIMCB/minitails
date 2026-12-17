################################################################################
# Testing read_class_single
################################################################################

test_that("read_class_single errors on missing, empty or nonexistent path", {
  expect_error(read_class_single(), "argument class_path\\) is missing")
  expect_error(read_class_single(""), "is missing or invalid")
  expect_error(read_class_single("/nonexistent/read_classes.tsv"), "is empty or does not exist")

  empty_file <- tempfile(fileext = ".tsv")
  file.create(empty_file)
  on.exit(unlink(empty_file), add = TRUE)
  expect_error(read_class_single(empty_file), "is empty or does not exist")
})


test_that("read_class_single loads file and parses gencode contig", {
  skip_if_not_installed("vroom")
  class_path <- write_temp_tsv(create_class_data(), "read_classes")
  on.exit(unlink(class_path), add = TRUE)

  result <- suppress_logs(read_class_single(class_path))

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 12)
  expect_true(all(c("transcript", "ensembl_transcript_id_full",
                    "ensembl_transcript_id_short") %in% colnames(result)))
  expect_equal(result$transcript[1], "Actb")
  expect_equal(result$ensembl_transcript_id_full[1], "ENSMUST00000000001.1")
  expect_equal(result$ensembl_transcript_id_short[1], "ENSMUST00000000001")
})


test_that("read_class_single sets sample_name as factor", {
  class_path <- write_temp_tsv(create_class_data(), "read_classes_sample")
  on.exit(unlink(class_path), add = TRUE)

  result <- suppress_logs(read_class_single(class_path, sample_name = "WT_1"))

  expect_true(is.factor(result$sample_name))
  expect_true(all(result$sample_name == "WT_1"))
})


test_that("read_class_single renames legacy class labels", {
  legacy <- create_class_data()
  legacy$class[legacy$class == "decorated"] <- "modified"
  legacy$class[legacy$class == "blank"] <- "unmodified"
  class_path <- write_temp_tsv(legacy, "read_classes_legacy")
  on.exit(unlink(class_path), add = TRUE)

  result <- suppress_logs(read_class_single(class_path))

  expect_false(any(c("modified", "unmodified") %in% result$class))
  expect_equal(sum(result$class == "decorated"), 6)
  expect_equal(sum(result$class == "blank"), 4)
})
