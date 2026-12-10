#' Counts read classes found in a read_classes data frame produced by the
#' ninetails pipeline.
#'
#' Tabulates the prediction information contained in the \code{read_classes}
#' data frame. Counts can be computed at two levels of granularity
#' (detailed or crude) and optionally stratified by a grouping variable.
#'
#' @details
#' When \code{detailed = TRUE}, counts are based on the \code{comments}
#' column, which carries fine-grained labels such as \code{"YAY"} (tail
#' with non-A residues detected). When \code{detailed = FALSE}, counts
#' are based on the \code{class} column with three broad categories:
#' \code{"decorated"}, \code{"blank"}, and \code{"unclassified"}.
#'
#' @param class_data Data frame or tibble containing read_classes
#'   predictions produced by the ninetails pipeline.
#'
#' @param grouping_factor Character string (default \code{NA}). Name of a
#'   column in \code{class_data} to use as a grouping variable
#'   (e.g. \code{"sample_name"}).
#'
#' @param detailed Logical \code{[TRUE]}. If \code{TRUE}, counts are
#'   provided based on the \code{comments} column (fine-grained). If
#'   \code{FALSE}, counts are provided based on the \code{class} column
#'   (crude: decorated / blank / unclassified only).
#'
#' @return A tibble with columns for the grouping variable (if provided),
#'   the classification label (\code{comments} or \code{class}), and
#'   \code{n} (the count).
#'
#' @seealso \code{\link{read_class_single}} and
#'   \code{\link{read_class_multiple}} for loading class data,
#'   \code{\link{count_residues}} for the analogous residue-level counts,
#'   \code{\link{merge_nonA_tables}} for combining class and residue
#'   data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' class_counted <- minitails::count_class(
#'   class_data = out[[1]],
#'   grouping_factor = NA,
#'   detailed = TRUE)
#'
#' }
count_class <- function(class_data, grouping_factor = NA, detailed = TRUE) {

  #assertions
  if (!is.data.frame(class_data) || nrow(class_data) == 0) {
    stop(
      "Empty data frame provided as an input (class_data). Please provide valid input"
    )
  }

  if (detailed == TRUE) {
    if (!is.na(grouping_factor)) {
      assert_condition(
        grouping_factor %in% colnames(class_data),
        paste0(grouping_factor, " is not a column of input dataset")
      )
      class_counts <- class_data %>%
        dplyr::mutate(
          comments = forcats::fct_relevel(comments, "YAY", after = Inf)
        ) %>%
        dplyr::group_by(!!rlang::sym(grouping_factor), comments) %>%
        dplyr::count()
    } else {
      class_counts <- class_data %>%
        dplyr::mutate(
          comments = forcats::fct_relevel(comments, "YAY", after = Inf)
        ) %>%
        dplyr::group_by(comments) %>%
        dplyr::count()
    }
  } else {
    if (!is.na(grouping_factor)) {
      assert_condition(
        grouping_factor %in% colnames(class_data),
        paste0(grouping_factor, " is not a column of input dataset")
      )
      class_counts <- class_data %>%
        dplyr::mutate(
          class = forcats::fct_relevel(class, "decorated", after = Inf)
        ) %>%
        dplyr::group_by(!!rlang::sym(grouping_factor), class) %>%
        dplyr::count()
    } else {
      class_counts <- class_data %>%
        dplyr::mutate(
          class = forcats::fct_relevel(class, "decorated", after = Inf)
        ) %>%
        dplyr::group_by(class) %>%
        dplyr::count()
    }
  }

  return(class_counts)
}
