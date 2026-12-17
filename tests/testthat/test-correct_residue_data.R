################################################################################
# Testing correct_residue_data
################################################################################

test_that("correct_residue_data errors on missing or empty inputs", {
  class_data <- create_class_data()
  residue_data <- create_residue_data()

  expect_error(correct_residue_data(residue_data = residue_data, transcript_column = "contig"),
               "class_data argument is missing")
  expect_error(correct_residue_data(class_data = class_data, transcript_column = "contig"),
               "residue_data argument is missing")
  expect_error(correct_residue_data(class_data, residue_data),
               "transcript_column argument is missing")
  expect_error(correct_residue_data(data.frame(), residue_data, transcript_column = "contig"),
               "\\(class_data\\)")
  expect_error(correct_residue_data(class_data, data.frame(), transcript_column = "contig"),
               "\\(residue_data\\)")
})


test_that("correct_residue_data adds qc columns without grouping", {
  skip_if_not_installed("dplyr")
  result <- suppress_logs(correct_residue_data(
    create_class_data(), create_residue_data(),
    transcript_column = "ensembl_transcript_id_short"
  ))

  expected_cols <- c("mode_pos", "pos_err_quart", "count_nonA", "seg_err_quart",
                     "mode_len", "count", "qc_pos")
  expect_true(all(expected_cols %in% colnames(result)))
  expect_equal(nrow(result), nrow(create_residue_data()))
  expect_true(all(result$qc_pos %in% c("Y", "N")))
})


test_that("correct_residue_data handles grouping_factor and built-in whitelist", {
  # built-in whitelists are shipped in inst/extdata (no ninetails dependency)
  whitelist_path <- system.file("extdata", "whitelists", "whitelist.RData", package = "minitails")
  expect_true(file.exists(whitelist_path))

  result <- suppress_logs(correct_residue_data(
    create_class_data(), create_residue_data(),
    grouping_factor = "group",
    transcript_column = "ensembl_transcript_id_short",
    ref = "mmusculus"
  ))

  expect_true("qc_pos" %in% colnames(result))
  expect_equal(nrow(result), 12)
})


test_that("correct_residue_data marks residues dense near tail body as N unless whitelisted", {
  # 12 residues of one transcript, all close to the transcript body (est_nonA_pos ~ polya_length)
  # in reads with long tails: count_nonA > 10 and none of the "Y" rules apply
  n <- 12
  class_data <- data.frame(
    readname = paste0("read_", seq_len(n)),
    polya_length = 100,
    class = "decorated",
    comments = "YAY",
    transcript = "tx_1",
    stringsAsFactors = FALSE
  )
  residue_data <- data.frame(
    readname = paste0("read_", seq_len(n)),
    prediction = "C",
    est_nonA_pos = 2,
    polya_length = 100,
    transcript = "tx_1",
    stringsAsFactors = FALSE
  )

  result <- suppress_logs(correct_residue_data(class_data, residue_data, transcript_column = "transcript"))
  expect_true(all(result$qc_pos == "N"))

  # custom whitelist (character vector) rescues the transcript
  result_whitelisted <- suppress_logs(correct_residue_data(
    class_data, residue_data, transcript_column = "transcript", ref = c("tx_1")
  ))
  expect_true(all(result_whitelisted$qc_pos == "Y"))
})
