################################################################################
# Testing read_residue_single
################################################################################

test_that("read_residue_single errors on empty or nonexistent path", {
  expect_error(read_residue_single(""), "Input is either missing or an empty string")
  expect_error(read_residue_single("/nonexistent/nonadenosine_residues.tsv"),
               "Input is either missing or an empty file")
})


test_that("read_residue_single loads file and parses gencode contig", {
  skip_if_not_installed("vroom")
  residue_path <- write_temp_tsv(create_residue_data(), "nonadenosine_residues")
  on.exit(unlink(residue_path), add = TRUE)

  result <- suppress_logs(read_residue_single(residue_path))

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 12)
  expect_equal(result$transcript[2], "Gapdh")
  expect_equal(result$ensembl_transcript_id_short[2], "ENSMUST00000000002")
})


test_that("read_residue_single sets sample_name as factor", {
  residue_path <- write_temp_tsv(create_residue_data(), "nonadenosine_residues_sample")
  on.exit(unlink(residue_path), add = TRUE)

  result <- suppress_logs(read_residue_single(residue_path, sample_name = "KO_1"))

  expect_true(is.factor(result$sample_name))
  expect_true(all(result$sample_name == "KO_1"))
})
