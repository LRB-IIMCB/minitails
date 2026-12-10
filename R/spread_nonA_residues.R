#' Reshapes nonadenosine_residues data frame to wide format.
#'
#' Pivots the \code{prediction} column of the
#' \code{nonadenosine_residues} data frame into three separate columns
#' (\code{prediction_C}, \code{prediction_G}, \code{prediction_U}), each
#' containing the count of respective non-A residues per read. An
#' additional \code{nonA_residues} column provides a CIGAR-like summary
#' string listing all non-A positions from 5' to 3', separated by
#' \code{":"}.
#'
#' @details
#' This function supports data from both the legacy Guppy/nanopolish
#' pipeline and the Dorado pipeline. The \code{qc_tag} column may be
#' either character (Guppy: \code{"PASS"}, \code{"SUFFCLIP"}, etc.) or
#' numeric (Dorado: MAPQ score). Both types are handled transparently
#' and preserved in the output.
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions produced by the ninetails pipeline (filename typically
#'   ends with \code{_nonadenosine_residues.tsv}). Required columns:
#'   \code{readname}, \code{group}, \code{prediction}, \code{est_nonA_pos}.
#'   The \code{qc_tag} column may be character (Guppy/nanopolish) or
#'   numeric (Dorado MAPQ).
#'
#' @return A tibble in wide format with one row per read. In addition to
#'   the original columns (minus \code{est_nonA_pos} and
#'   \code{prediction}), the following are added:
#' \describe{
#'   \item{prediction_C}{Integer. Number of C residues detected in the
#'     read.}
#'   \item{prediction_G}{Integer. Number of G residues detected in the
#'     read.}
#'   \item{prediction_U}{Integer. Number of U residues detected in the
#'     read.}
#'   \item{nonA_residues}{Character. CIGAR-like string summarising all
#'     non-A positions (e.g. \code{"C12:G25:U40"}).}
#' }
#'
#' @seealso \code{\link{merge_nonA_tables}} which calls this function
#'   internally,
#'   \code{\link{read_residue_single}} for loading residue data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' spread_table <- ninetails::spread_nonA_residues(
#'   residue_data = residue_data)
#'
#' }
spread_nonA_residues <- function(residue_data) {


  # Assertions
  if (missing(residue_data)) {
    stop(
      "A dataframe with non-A residue data is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }

  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input"
    )
  }

  # Validate required columns
  required_cols <- c("readname", "group", "prediction", "est_nonA_pos")
  missing_cols <- setdiff(required_cols, colnames(residue_data))
  if (length(missing_cols) > 0) {
    stop(
      paste0("Required columns missing from residue_data: ",
             paste(missing_cols, collapse = ", ")),
      call. = FALSE
    )
  }

  # Create column for non-A residue summary (cigar-like string)
  cigar <- residue_data %>%
    dplyr::group_by(group, readname) %>%
    dplyr::arrange(est_nonA_pos, .by_group = TRUE) %>%
    dplyr::summarise(
      nonA_residues = paste0(prediction, est_nonA_pos, collapse = ':'),
      .groups = 'drop'
    )

  # Create contingency table with C, G, U counts per read
  contingency <- residue_data %>%
    dplyr::select(-est_nonA_pos) %>%
    tidyr::pivot_wider(
      names_from = prediction,
      names_sort = TRUE,
      names_prefix = 'prediction_',
      values_from = prediction,
      values_fn = length,
      values_fill = 0
    )

  # Merge both tables
  spread_table <- contingency %>%
    dplyr::left_join(cigar, by = c("readname", "group"))

  return(spread_table)
}
