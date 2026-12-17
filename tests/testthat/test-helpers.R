################################################################################
# Testing internal helpers
################################################################################

# assert_condition
################################################################################

test_that("assert_condition returns invisible TRUE when condition holds", {
  expect_invisible(assert_condition(TRUE, "never shown"))
  expect_true(assert_condition(1 == 1, "never shown"))
})


test_that("assert_condition errors with provided message on FALSE, NA or non-scalar", {
  expect_error(assert_condition(FALSE, "custom failure message"), "custom failure message")
  expect_error(assert_condition(NA, "na is not true"), "na is not true")
  expect_error(assert_condition(c(TRUE, TRUE), "vector is not true"), "vector is not true")
  expect_error(assert_condition(FALSE), "Assertion failed")
})


# is_string
################################################################################

test_that("is_string returns TRUE for a single non-empty string", {
  expect_true(is_string("WT_1"))
  expect_true(is_string("ab", min.chars = 2))
})


test_that("is_string returns FALSE for invalid inputs", {
  expect_false(is_string(""))
  expect_false(is_string(NA_character_))
  expect_false(is_string(c("a", "b")))
  expect_false(is_string(1))
  expect_false(is_string("a", min.chars = 2))
  expect_false(is_string(NULL))
})


test_that("is_string respects null.ok", {
  expect_true(is_string(NULL, null.ok = TRUE))
})


# assert_file_exists
################################################################################

test_that("assert_file_exists passes for existing file", {
  existing_file <- tempfile()
  writeLines("test", existing_file)
  on.exit(unlink(existing_file), add = TRUE)

  expect_invisible(assert_file_exists(existing_file))
})


test_that("assert_file_exists errors on nonexistent file", {
  expect_error(assert_file_exists("/nonexistent/file.tsv"), "File does not exist")
  expect_error(assert_file_exists("/nonexistent/file.tsv", "class_path"),
               "class_path file does not exist")
})


# assert_dir_exists
################################################################################

test_that("assert_dir_exists passes for existing directory", {
  expect_invisible(assert_dir_exists(tempdir()))
})


test_that("assert_dir_exists errors on nonexistent directory", {
  expect_error(assert_dir_exists("/nonexistent/dir"), "Directory does not exist")
  expect_error(assert_dir_exists("/nonexistent/dir", "save_dir"),
               "save_dir directory does not exist")
})


# no_na
################################################################################

test_that("no_na detects NA values", {
  expect_true(no_na(c(1, 2, 3)))
  expect_false(no_na(c(1, NA, 3)))
  expect_true(no_na(character(0)))
})


# get_mode
################################################################################

test_that("get_mode errors on non-numeric input or unknown method", {
  expect_error(get_mode(c("a", "b")), "must be numeric")
  expect_error(get_mode(c(1, 2, 3), method = "median"), "Wrong mode provided")
})


test_that("get_mode returns most frequent value(s) with method='value'", {
  expect_equal(get_mode(c(rep(2, 5), rep(3, 4), rep(1, 4), rep(8, 2)), method = "value"), 2)
  # multimodal input returns all modes
  expect_equal(get_mode(c(rep(2, 5), rep(8, 5), 1), method = "value"), c(2, 8))
})


test_that("get_mode returns a single density mode with method='density'", {
  set.seed(123) # for reproducibility
  x <- stats::rnorm(500, mean = 50, sd = 5)
  result <- get_mode(x, method = "density")

  expect_length(result, 1)
  expect_true(abs(result - 50) < 3)
})


test_that("get_mode handles NA values with na.rm", {
  expect_equal(get_mode(c(1, 1, 2, NA), method = "value", na.rm = TRUE), 1)
})


# correct_labels
################################################################################

test_that("correct_labels errors on non-data-frame input", {
  expect_error(correct_labels(c("modified", "unmodified")), "must be dataframe")
})


test_that("correct_labels renames legacy labels and keeps current ones", {
  df <- data.frame(
    readname = paste0("read_", 1:5),
    class = c("modified", "unmodified", "unclassified", "decorated", "blank"),
    stringsAsFactors = FALSE
  )
  result <- correct_labels(df)

  expect_equal(result$class, c("decorated", "blank", "unclassified", "decorated", "blank"))
  expect_equal(result$readname, df$readname)
})


test_that("correct_labels returns input unchanged when class column is absent", {
  df <- data.frame(readname = "read_1", stringsAsFactors = FALSE)
  expect_equal(correct_labels(df), df)
})
