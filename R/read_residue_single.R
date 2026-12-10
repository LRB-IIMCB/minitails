#' Reads ninetails nonadenosine_residues data from file.
#'
#' Imports a single \code{nonadenosine_residues} output file produced by
#' \code{\link{check_tails_guppy}} (or other ninetails pipelines) into R.
#' Optionally attaches a sample identifier and parses GENCODE-style contig
#' names into Ensembl transcript IDs.
#'
#' @details
#' If the \code{contig} column contains GENCODE-formatted identifiers,
#' three additional columns are created: \code{transcript},
#' \code{ensembl_transcript_id_full}, and
#' \code{ensembl_transcript_id_short} (see \code{\link{read_class_single}}
#' for the same logic applied to class data).
#'
#' @section Acknowledgements:
#' Function based on \code{read_polya_single} from the NanoTail package
#' by P. Krawczyk (smaegol):
#' \url{https://github.com/LRB-IIMCB/nanotail/}.
#'
#' @param residue_path Character string. Path to the ninetails
#'   \code{nonadenosine_residues} output file (\code{.tsv}).
#'
#' @param sample_name Character string (optional, default \code{NA}). If
#'   specified, added as a factor column \code{sample_name}. Overwrites any
#'   existing \code{sample_name} column with a warning.
#'
#' @return A tibble containing non-A residue predictions with the
#'   following additional columns (when GENCODE contigs are present):
#' \describe{
#'   \item{transcript}{Character. Gene symbol parsed from GENCODE contig.}
#'   \item{ensembl_transcript_id_full}{Character. Ensembl transcript ID
#'     with version number.}
#'   \item{ensembl_transcript_id_short}{Character. Ensembl transcript ID
#'     without version number.}
#' }
#'
#' @seealso \code{\link{read_residue_multiple}} for batch loading,
#'   \code{\link{read_class_single}} for the analogous class data loader,
#'   \code{\link{check_tails_guppy}} for the pipeline that produces the
#'   input file.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' residue_path <- "/directory/with/ninetails/nonadenosine_residues_output.tsv"
#' residue_data <- minitails::read_residue_single(residue_path)
#'
#' }
read_residue_single <- function(residue_path, sample_name = NA) {

  #assertions
  assert_condition(
    !is.na(residue_path) && nchar(residue_path) > 0,
    "Input is either missing or an empty string. Please provide a residue_path as a string"
  )

  assert_condition(
    file.exists(residue_path) && file.info(residue_path)$size > 0,
    paste0("Input is either missing or an empty file: ", residue_path)
  )

  # load the data
  message(paste0("Loading non-A residue data from ", residue_path))
  residue_data <- vroom::vroom(residue_path, show_col_types = FALSE) %>%
    dplyr::as_tibble()

  if (!is.na(sample_name)) {
    # set sample_name (if was set)
    if (!"sample_name" %in% colnames(residue_data)) {
      warning(
        "sample_name was provided in the input file. Overwriting with the provided one"
      )
    }
    residue_data$sample_name = sample_name
    residue_data$sample_name <- as.factor(residue_data$sample_name)
  }

  ## correct annotation <- if gencode format: create new columns with ensembl IDs
  # else created columns could be easily dropped
  # this code chunk was originally written by Pawel Krawczyk (smaegol) & incorporated in NanoTail package

  transcript_names <- gsub(
    ".*?\\|.*?\\|.*?\\|.*?\\|.*?\\|(.*?)\\|.*",
    "\\1",
    residue_data$contig
  )
  residue_data$transcript <- transcript_names
  ensembl_transcript_ids <- gsub("^(.*?)\\|.*\\|.*", "\\1", residue_data$contig)
  ensembl_transcript_ids_short <- gsub(
    "(.*)\\..*",
    "\\1",
    ensembl_transcript_ids
  ) # without version number
  residue_data$ensembl_transcript_id_full <- ensembl_transcript_ids
  residue_data$ensembl_transcript_id_short <- ensembl_transcript_ids_short

  return(residue_data)
}
