################################################################################
# Testing merge_nonA_tables
################################################################################

test_that("merge_nonA_tables errors on missing or empty inputs", {
  class_data <- create_class_data()
  residue_data <- create_residue_data()

  expect_error(merge_nonA_tables(residue_data = residue_data), "class data is missing")
  expect_error(merge_nonA_tables(class_data = class_data), "non-A residue data is missing")
  expect_error(merge_nonA_tables(data.frame(), residue_data), "\\(class_data\\)")
  expect_error(merge_nonA_tables(class_data, data.frame()), "\\(residue_data\\)")
  expect_error(merge_nonA_tables(class_data, residue_data, pass_only = "yes"),
               "TRUE/FALSE values for pass_only")
})


test_that("merge_nonA_tables errors on missing or unexpected qc_tag", {
  class_data <- create_class_data()
  residue_data <- create_residue_data()

  class_no_tag <- class_data
  class_no_tag$qc_tag <- NULL
  expect_error(merge_nonA_tables(class_no_tag, residue_data), "Column 'qc_tag' is missing")

  class_bad_tag <- class_data
  class_bad_tag$qc_tag <- as.factor(class_bad_tag$qc_tag)
  expect_error(merge_nonA_tables(class_bad_tag, residue_data), "Unexpected qc_tag type")
})


test_that("merge_nonA_tables pass_only=TRUE keeps PASS reads and drops unclassified", {
  skip_if_not_installed("dplyr")
  result <- suppress_logs(merge_nonA_tables(create_class_data(), create_residue_data()))

  # 4 classified PASS reads per group
  expect_equal(nrow(result), 8)
  expect_false("unclassified" %in% result$class)
  expect_true(all(result$qc_tag == "PASS"))
  expect_true(all(c("prediction_C", "prediction_G", "prediction_U", "nonA_residues") %in% colnames(result)))
})


test_that("merge_nonA_tables pass_only=FALSE also keeps SUFFCLIP and fills zeros", {
  result <- suppress_logs(merge_nonA_tables(create_class_data(), create_residue_data(),
                                            pass_only = FALSE))

  expect_equal(nrow(result), 10)
  blank_reads <- result[result$class == "blank", ]
  expect_true(all(blank_reads$prediction_C == 0))
  expect_true(all(is.na(blank_reads$nonA_residues)))
})


test_that("merge_nonA_tables filters numeric (Dorado MAPQ) qc_tag by > 0", {
  class_data <- create_class_data()
  class_data$qc_tag <- rep(c(60, 60, 60, 0, 60, 60), 2)
  residue_data <- create_residue_data()
  residue_data$qc_tag <- 60
  result <- suppress_logs(merge_nonA_tables(class_data, residue_data))

  expect_equal(nrow(result), 8)
  expect_true(all(result$qc_tag > 0))
})


test_that("merge_nonA_tables warns when no reads pass filtering", {
  class_data <- create_class_data()
  class_data$qc_tag <- "NOREGION"
  expect_warning(suppressMessages(merge_nonA_tables(class_data, create_residue_data())),
                 "No reads passed quality filtering")
})
