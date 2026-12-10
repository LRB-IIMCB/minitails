#' Reads ninetails/vulNon-A read_classes data frame from file.
#'
#' Imports a single \code{read_classes} output file produced by
#' \code{\link{check_tails_guppy}} (or other ninetails/vulNon-A pipelines) into R.
#' Optionally attaches a sample identifier and parses GENCODE-style contig
#' names into Ensembl transcript IDs.
#'
#' @details
#' After loading, the function applies
#' \code{\link{correct_labels}} to ensure backward compatibility with the
#' label changes introduced in v0.9 (decorated/blank/unclassified). If the
#' \code{contig} column contains GENCODE-formatted identifiers, three
#' additional columns are created: \code{transcript} (gene symbol),
#' \code{ensembl_transcript_id_full} (with version), and
#' \code{ensembl_transcript_id_short} (without version).
#'
#' @section Acknowledgements:
#' Function based on \code{read_polya_single} from the NanoTail package
#' by P. Krawczyk (smaegol):
#' \url{https://github.com/LRB-IIMCB/nanotail/}.
#'
#' @param class_path Character string. Path to the ninetails/vulNon-A
#'   \code{read_classes} output file (\code{.tsv}).
#'
#' @param sample_name Character string (optional, default \code{NA}). If
#'   specified, added as a factor column \code{sample_name}. Overwrites any
#'   existing \code{sample_name} column with a warning.
#'
#' @return A tibble containing read_classes predictions with the following
#'   additional columns (when GENCODE contigs are present):
#' \describe{
#'   \item{transcript}{Character. Gene symbol parsed from GENCODE contig.}
#'   \item{ensembl_transcript_id_full}{Character. Ensembl transcript ID
#'     with version number.}
#'   \item{ensembl_transcript_id_short}{Character. Ensembl transcript ID
#'     without version number.}
#' }
#'
#' @seealso \code{\link{read_class_multiple}} for batch loading,
#'   \code{\link{correct_labels}} for the backward-compatibility step,
#'   \code{\link{check_tails_guppy}} for the pipeline that produces the
#'   input file.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' class_path <- "/directory/with/ninetails/read_class_output.tsv"
#' class_data <- minitails::read_class_single(class_path)
#'
#' }
read_class_single <- function(class_path, sample_name = NA) {
  # assertions
  if (missing(class_path)) {
    stop(
      "The path to class predictions (argument class_path) is missing",
      call. = FALSE
    )
  }

  assert_condition(
    !is.na(class_path) && nchar(class_path) > 0,
    paste("File path ", class_path, " is missing or invalid", sep = "")
  )

  #missing empty file
  assert_condition(
    file.exists(class_path) && file.info(class_path)$size > 0,
    paste("File ", class_path, " is empty or does not exist", sep = "")
  )

  # load class data
  message(paste0("Loading data from ", class_path))
  class_data <- vroom::vroom(class_path, show_col_types = FALSE) %>%
    dplyr::as_tibble()

  # resolve backcompatibility issues (from v.0.9)
  class_data <- minitails::correct_labels(class_data)

  if (!is.na(sample_name)) {
    # set sample_name (if was set)
    if (!"sample_name" %in% colnames(class_data)) {
      warning(
        "The sample_name was provided in the input file. Overwriting with the provided one"
      )
    }
    class_data$sample_name = sample_name
    class_data$sample_name <- as.factor(class_data$sample_name)
  }

  ## correct annotation <- if gencode format: create new columns with ensembl IDs
  # else created columns could be easily dropped
  # this code chunk was originally written by Pawel Krawczyk (smaegol) & incorporated in NanoTail package
  transcript_names <- gsub(
    ".*?\\|.*?\\|.*?\\|.*?\\|.*?\\|(.*?)\\|.*",
    "\\1",
    class_data$contig
  )
  class_data$transcript <- transcript_names
  ensembl_transcript_ids <- gsub("^(.*?)\\|.*\\|.*", "\\1", class_data$contig)
  ensembl_transcript_ids_short <- gsub(
    "(.*)\\..*",
    "\\1",
    ensembl_transcript_ids
  ) # without version number
  class_data$ensembl_transcript_id_full <- ensembl_transcript_ids
  class_data$ensembl_transcript_id_short <- ensembl_transcript_ids_short

  return(class_data)
}
