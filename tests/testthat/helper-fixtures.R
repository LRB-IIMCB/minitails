################################################################################
# Shared test fixtures (sourced automatically by testthat)
################################################################################

#' Create a minimal valid class_data data frame (ninetails read classes)
#'
#' Two groups (WT_1, KO_1) of 6 reads each. Reads 1-3 of every group are
#' decorated (YAY), reads 4-5 are blank (MAU), read 6 is unclassified (IRL).
#' @keywords internal
create_class_data <- function() {
  groups <- rep(c("WT_1", "KO_1"), each = 6)
  read_ids <- paste0("read_", rep(c("wt", "ko"), each = 6), "_", rep(1:6, 2))
  return(data.frame(
    readname = read_ids,
    contig = rep(c(paste0("ENSMUST00000000001.1|ENSMUSG00000000001.4|",
                          "OTTMUSG01|OTTMUST01|Actb-201|Actb|1000|protein_coding|"),
                   paste0("ENSMUST00000000002.2|ENSMUSG00000000002.4|",
                          "OTTMUSG02|OTTMUST02|Gapdh-201|Gapdh|1200|protein_coding|")),
                 6),
    polya_length = rep(c(60, 80, 100, 45, 70, 8), 2),
    qc_tag = rep(c("PASS", "PASS", "PASS", "PASS", "SUFFCLIP", "PASS"), 2),
    class = rep(c("decorated", "decorated", "decorated",
                  "blank", "blank", "unclassified"), 2),
    comments = rep(c("YAY", "YAY", "YAY", "MAU", "MAU", "IRL"), 2),
    group = groups,
    ensembl_transcript_id_short = rep(c("ENSMUST00000000001",
                                        "ENSMUST00000000002"), 6),
    stringsAsFactors = FALSE
  ))
}


#' Create a minimal valid residue_data data frame (ninetails non-A residues)
#'
#' Residues for the decorated reads of create_class_data():
#' read 1 has one C, read 2 has G and U, read 3 has three residues (C, U, U).
#' @keywords internal
create_residue_data <- function() {
  one_group <- function(prefix, group) {
    return(data.frame(
      readname = paste0("read_", prefix, "_", c(1, 2, 2, 3, 3, 3)),
      contig = c(rep(paste0("ENSMUST00000000001.1|ENSMUSG00000000001.4|",
                            "OTTMUSG01|OTTMUST01|Actb-201|Actb|1000|protein_coding|"), 1),
                 rep(paste0("ENSMUST00000000002.2|ENSMUSG00000000002.4|",
                            "OTTMUSG02|OTTMUST02|Gapdh-201|Gapdh|1200|protein_coding|"), 2),
                 rep(paste0("ENSMUST00000000001.1|ENSMUSG00000000001.4|",
                            "OTTMUSG01|OTTMUST01|Actb-201|Actb|1000|protein_coding|"), 3)),
      prediction = c("C", "G", "U", "C", "U", "U"),
      est_nonA_pos = c(30, 20, 50, 10, 40, 70),
      polya_length = c(60, 80, 80, 100, 100, 100),
      qc_tag = "PASS",
      group = group,
      ensembl_transcript_id_short = c("ENSMUST00000000001",
                                      rep("ENSMUST00000000002", 2),
                                      rep("ENSMUST00000000001", 3)),
      stringsAsFactors = FALSE
    ))
  } # one_group
  return(rbind(one_group("wt", "WT_1"), one_group("ko", "KO_1")))
}


#' Write a data frame to a temporary tsv file and return its path
#' @keywords internal
write_temp_tsv <- function(df, name) {
  path <- file.path(tempdir(), paste0(name, "_", Sys.getpid(), ".tsv"))
  vroom::vroom_write(df, path, delim = "\t")
  return(path)
}


# Helper: Suppress verbose logging
suppress_logs <- function(expr) {
  suppressMessages(suppressWarnings(expr))
}


# Helper: build a ggplot without leaving Rplots.pdf behind
render_plot <- function(p) {
  grDevices::png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off(), add = TRUE)
  print(p)
  invisible(p)
}
