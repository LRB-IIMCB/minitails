################################################################################
# Testing count_class
################################################################################

test_that("count_class errors on empty or non-data-frame input", {
  expect_error(count_class(data.frame()), "Empty data frame provided as an input \\(class_data\\)")
  expect_error(count_class("not_a_df"), "Empty data frame")
})


test_that("count_class errors on nonexistent grouping_factor", {
  class_data <- create_class_data()
  expect_error(count_class(class_data, grouping_factor = "sample_name"),
               "sample_name is not a column of input dataset")
  expect_error(count_class(class_data, grouping_factor = "sample_name", detailed = FALSE),
               "sample_name is not a column of input dataset")
})


test_that("count_class detailed=TRUE counts comments", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("forcats")
  result <- count_class(create_class_data())

  expect_true(all(c("comments", "n") %in% colnames(result)))
  expect_equal(result$n[result$comments == "YAY"], 6)
  expect_equal(result$n[result$comments == "MAU"], 4)
  expect_equal(result$n[result$comments == "IRL"], 2)
  # YAY relevelled to the last position
  expect_equal(levels(result$comments)[nlevels(result$comments)], "YAY")
})


test_that("count_class detailed=FALSE grouped counts classes per group", {
  skip_if_not_installed("dplyr")
  result <- count_class(create_class_data(), grouping_factor = "group", detailed = FALSE)

  expect_true(all(c("group", "class", "n") %in% colnames(result)))
  expect_equal(nrow(result), 6)
  expect_equal(result$n[result$group == "WT_1" & result$class == "decorated"], 3)
  expect_equal(result$n[result$group == "KO_1" & result$class == "blank"], 2)
  expect_equal(levels(result$class)[nlevels(result$class)], "decorated")
})


test_that("count_class detailed=TRUE grouped and detailed=FALSE ungrouped return counts", {
  result_grouped <- count_class(create_class_data(), grouping_factor = "group")
  result_simple <- count_class(create_class_data(), detailed = FALSE)

  expect_true(all(c("group", "comments", "n") %in% colnames(result_grouped)))
  expect_equal(sum(result_grouped$n), 12)
  expect_equal(sum(result_simple$n), 12)
})
