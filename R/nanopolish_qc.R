#' Aggregates nanopolish polya quality control information.
#'
#' Returns read counts for each \code{qc_tag} category (e.g.
#' \code{"PASS"}, \code{"SUFFCLIP"}, \code{"NOREGION"}, etc.), optionally
#' stratified by a user-defined grouping variable.
#'
#' @details
#' \strong{Caution:} do not use the output of
#' \code{\link{merge_nonA_tables}} as input, because that table is already
#' filtered for quality. Use the raw \code{class_data} output from the
#' ninetails pipeline instead.
#'
#' @section Acknowledgements:
#' This is the ninetails implementation of the
#' \code{get_nanopolish_processing_info} function originally written by
#' P. Krawczyk (smaegol) and incorporated in the NanoTail package:
#' \url{https://github.com/LRB-IIMCB/nanotail/blob/master/R/polya_stats.R}.
#' Variable names were adjusted to match the ninetails naming convention.
#'
#' @param class_data Data frame or tibble containing the raw
#'   \code{class_data} output from the ninetails pipeline (not the merged
#'   output).
#'
#' @param grouping_factor Character string (default \code{NA}). Variable
#'   used for grouping (e.g. \code{"sample_name"}).
#'
#' @return A tibble with columns for the grouping variable (if provided),
#'   \code{qc_tag}, and \code{n} (the count).
#'
#' @seealso \code{\link{read_class_single}} for loading class data,
#'   \code{\link{count_class}} for counting read classification labels.
#'
#' @export
#'
nanopolish_qc <- function(class_data, grouping_factor = NA) {

  #assertions
  if (!is.data.frame(class_data) || nrow(class_data) == 0) {
    stop(
      "Empty data frame provided as an input (class_data). Please provide valid input"
    )
  }

  if (!is.na(grouping_factor)) {
    assert_condition(
      grouping_factor %in% colnames(class_data),
      paste0(grouping_factor, " is not a column of input dataset")
    )
    processing_info <- class_data %>%
      dplyr::mutate(
        qc_tag = forcats::fct_relevel(qc_tag, "PASS", after = Inf)
      ) %>%
      dplyr::group_by(!!rlang::sym(grouping_factor), qc_tag) %>%
      dplyr::count()
  } else {
    processing_info <- class_data %>%
      dplyr::mutate(
        qc_tag = forcats::fct_relevel(qc_tag, "PASS", after = Inf)
      ) %>%
      dplyr::group_by(qc_tag) %>%
      dplyr::count()
  }

  return(processing_info)
}
