#' Reclassifies ambiguous non-A residues to mitigate potential errors
#' inherited from nanopolish segmentation.
#'
#' High-level wrapper that combines
#' \code{\link{correct_residue_data}} and
#' \code{\link{correct_class_data}} into a single call, producing
#' cleaned class and residue data frames ready for downstream analysis
#' and visualisation.
#'
#' @details
#' Nanopolish segmentation can misidentify nucleotides from A-rich
#' 3' UTR regions as part of the poly(A) tail. When tail boundaries are
#' recognised incorrectly, non-A positions accumulate near the 3' end of
#' the transcript, significantly affecting analysis results. This function
#' flags and removes those ambiguous positions and reclassifies affected
#' reads accordingly.
#'
#' The procedure:
#' \enumerate{
#'   \item \code{\link{correct_residue_data}} annotates each non-A
#'     position with a quality flag (\code{qc_pos}).
#'   \item \code{\link{correct_class_data}} reclassifies reads whose
#'     \emph{all} non-A positions are flagged as ambiguous.
#'   \item Ambiguous positions (\code{qc_pos == "N"}) are dropped from
#'     the residue table.
#'   \item Corrected columns (\code{corr_class}, \code{corr_comments})
#'     are renamed to \code{class} and \code{comments}.
#' }
#'
#' @section Caution:
#' Reads containing only ambiguous non-A positions are reclassified as
#' \code{"blank"} in the \code{class} column, and their \code{comments}
#' are changed from \code{"YAY"} to \code{"MPU"}.
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions from the ninetails pipeline.
#'
#' @param class_data Data frame or tibble containing read_classes
#'   predictions from the ninetails pipeline.
#'
#' @param grouping_factor Character string or \code{NULL} (default). A
#'   grouping variable (e.g. \code{"sample_name"}).
#'
#' @param transcript_column Character string. Name of the column
#'   containing transcript identifiers (e.g. \code{"contig"},
#'   \code{"ensembl_transcript_id_short"}).
#'
#' @param ref Character string, character vector, or \code{NULL}
#'   (default). Whitelist of transcripts with hybrid tails. Built-in
#'   options:
#' \describe{
#'   \item{\code{"athaliana"}}{\emph{Arabidopsis thaliana}}
#'   \item{\code{"hsapiens"}}{\emph{Homo sapiens}}
#'   \item{\code{"mmusculus"}}{\emph{Mus musculus}}
#'   \item{\code{"scerevisiae"}}{\emph{Saccharomyces cerevisiae}}
#'   \item{\code{"celegans"}}{\emph{Caenorhabditis elegans}}
#'   \item{\code{"tbrucei"}}{\emph{Trypanosoma brucei}}
#' }
#'   A custom character vector may also be provided. Must be consistent
#'   with the content of \code{transcript_column}. Using a whitelist is
#'   optional but allows retrieval of more true positive data.
#'
#' @return A named list with two data frames:
#' \describe{
#'   \item{class_data}{Data frame. Corrected read classifications with
#'     \code{class} and \code{comments} columns updated. Compatible with
#'     plotting functions.}
#'   \item{residue_data}{Data frame. Filtered non-A residue predictions
#'     with ambiguous positions removed. Intermediate QC columns are
#'     dropped.}
#' }
#'
#' @seealso \code{\link{correct_residue_data}} and
#'   \code{\link{correct_class_data}} for the underlying steps,
#'   \code{\link{check_tails_guppy}} and \code{\link{create_outputs}} for
#'   the pipeline that produces the input data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' rec_results <- ninetails::reclassify_ninetails_data(
#'   residue_data = results[[2]],
#'   class_data = results[[1]],
#'   transcript_column = "contig")
#'
#' }
#'
reclassify_ninetails_data <- function(residue_data,
                                      class_data,
                                      grouping_factor = NULL,
                                      transcript_column,
                                      ref = NULL) {

  # assertions
  if (missing(residue_data)) {
    stop(
      "The residue_data argument is missing. Please provide the valid residue_data (output of core ninetails pipeline).",
      call. = FALSE
    )
  }

  if (missing(class_data)) {
    stop(
      "The class_data argument is missing. Please provide the valid class_data (output of core ninetails pipeline).",
      call. = FALSE
    )
  }

  if (missing(transcript_column)) {
    stop(
      "The transcript_column argument is missing. Please provide the name of the column that stores the transcript IDs.",
      call. = FALSE
    )
  }

  if (!is.data.frame(class_data) || nrow(class_data) == 0) {
    stop(
      "Empty data frame provided as an input (class_data). Please provide valid input"
    )
  }

  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input"
    )
  }

  #prevent bugs
  class_data <- unique(class_data)
  residue_data <- unique(residue_data)

  # load whitelists
  path_to_builtin_whitelists <- system.file(
    "extdata",
    "whitelists",
    "whitelist.RData",
    package = "ninetails"
  )
  load(path_to_builtin_whitelists)

  # deal with ambiguous positions
  residue_data_edited <- ninetails::correct_residue_data(
    class_data = class_data,
    residue_data = residue_data,
    grouping_factor = grouping_factor,
    transcript_column = transcript_column,
    ref = ref
  )

  # deal with classification
  class_data <- ninetails::correct_class_data(
    residue_data_edited = residue_data_edited,
    class_data = class_data
  ) %>%
    dplyr::select(-c(class, comments)) %>%
    dplyr::rename(class = corr_class, comments = corr_comments)

  # filter residue data - drop ambiguous positions
  residue_data_edited <- residue_data_edited %>%
    dplyr::filter(qc_pos == "Y") %>%
    dplyr::select(
      -c(
        mode_pos,
        seg_err_quart,
        qc_pos,
        pos_err_quart,
        count_nonA,
        mode_len,
        count
      )
    )

  #reassure that tibbles are coerced to df
  class_data <- as.data.frame(class_data)
  residue_data_edited <- as.data.frame(residue_data_edited)

  # produce the output
  output <- list()
  output[["class_data"]] <- class_data
  output[["residue_data"]] <- residue_data_edited

  return(output)
}
