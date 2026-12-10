#' Corrects the classification of reads contained in the class_data table.
#'
#' Introduces two additional columns (\code{corr_class} and
#' \code{corr_comments}) to the \code{class_data} table, reclassifying
#' reads based on the positional quality flags computed by
#' \code{\link{correct_residue_data}}. Reads whose \emph{all} non-A
#' positions were flagged as ambiguous (\code{qc_pos == "N"}) are
#' downgraded from \code{"decorated"} to \code{"blank"}.
#'
#' @details
#' The reclassification logic: for each read, if every non-A residue
#' position has \code{qc_pos == "N"}, the read is reclassified as
#' \code{"blank"} with comment \code{"MPU"} (to maintain compatibility
#' with the tag system used in plotting functions). Reads with at least
#' one \code{qc_pos == "Y"} position retain their original class and
#' comment.
#'
#' @section Caution:
#' It is recommended to use \code{\link{reclassify_ninetails_data}}
#' for downstream analyses, as it wraps this function together with
#' \code{\link{correct_residue_data}} and performs the necessary column
#' renaming. If using this function directly, rename \code{corr_class}
#' and \code{corr_comments} to \code{class} and \code{comments} before
#' plotting.
#'
#' @param residue_data_edited Data frame or tibble. Corrected non-A
#'   residue predictions produced by \code{\link{correct_residue_data}}.
#'   Must contain columns \code{mode_pos}, \code{seg_err_quart}, and
#'   \code{qc_pos}.
#'
#' @param class_data Data frame or tibble containing read_classes
#'   predictions from the ninetails pipeline.
#'
#' @return A tibble identical to \code{class_data} with two additional
#'   columns:
#' \describe{
#'   \item{corr_class}{Character. Corrected classification: original
#'     \code{class} value, or \code{"blank"} for artefact-only reads.}
#'   \item{corr_comments}{Character. Corrected comment: original
#'     \code{comments} value, or \code{"MPU"} for reclassified reads.}
#' }
#'
#' @seealso \code{\link{correct_residue_data}} for the preceding step,
#'   \code{\link{reclassify_ninetails_data}} for the high-level wrapper,
#'   \code{\link{create_outputs}} for the pipeline that produces the
#'   input data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' class_data_corrected <- ninetails::correct_class_data(
#'   residue_data_edited = residue_data_edited,
#'   class_data = results[[1]])
#'
#' }
#'
correct_class_data <- function(residue_data_edited, class_data) {

  # assertions
  if (missing(residue_data_edited)) {
    stop(
      "The residue_data_edited argument is missing. Please provide the output of correct_residue_data function.",
      call. = FALSE
    )
  }

  if (missing(class_data)) {
    stop(
      "The class_data argument is missing. Please provide the valid class prediction dataframe.",
      call. = FALSE
    )
  }

  if (!is.data.frame(residue_data_edited) || nrow(residue_data_edited) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data_edited). Please provide valid input"
    )
  }

  if (!is.data.frame(class_data) || nrow(class_data) == 0) {
    stop(
      "Empty data frame provided as an input (class_data). Please provide valid input"
    )
  }

  basic_colnames = c("mode_pos", "seg_err_quart", "qc_pos")

  assert_condition(
    basic_colnames[1] %in% colnames(residue_data_edited),
    "mode_pos column is missing in the input residue_data_edited. Is that valid output of correct_residue_data()?"
  )
  assert_condition(
    basic_colnames[2] %in% colnames(residue_data_edited),
    "seg_err_quart column is missing in the input residue_data_edited. Is that valid output of correct_residue_data()?"
  )
  assert_condition(
    basic_colnames[3] %in% colnames(residue_data_edited),
    "qc_pos column is missing in the input residue_data_edited. Is that valid output of correct_residue_data()?"
  )

  #prevent bugs
  class_data <- unique(class_data)
  residue_data_edited <- unique(residue_data_edited)

  # prepare residue summary
  residue_data_summarized <- residue_data_edited %>%
    dplyr::group_by(readname) %>%
    dplyr::summarize(n_resid = dplyr::n(), no_qc_pos_N = sum(qc_pos == "N"))

  # deal with class data
  class_data <- class_data %>%
    dplyr::left_join(residue_data_summarized, by = "readname") %>%
    dplyr::mutate(
      corr_class = dplyr::case_when(
        n_resid == no_qc_pos_N ~ "blank",
        n_resid > no_qc_pos_N ~ "decorated",
        TRUE ~ class
      ),
      corr_comments = dplyr::case_when(
        class == corr_class ~ comments,
        TRUE ~ "MPU"
      )
    ) %>%
    dplyr::select(-c(n_resid, no_qc_pos_N))

  return(class_data)
}
