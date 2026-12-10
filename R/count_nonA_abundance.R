#' Counts reads by number of non-A occurrence instances.
#'
#' Categorises reads into three abundance bins based on how many
#' separate non-A residue occurrences (instances) were detected per
#' read: \code{"single"} (1), \code{"two"} (2), or \code{"more"} (>= 3).
#' Returns the count of reads in each bin, optionally stratified by a
#' grouping variable.
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions from the ninetails pipeline.
#'
#' @param grouping_factor Character string (default \code{NA}). Name of a
#'   column to use as a grouping variable (e.g. \code{"sample_name"}).
#'
#' @return A tibble with columns for the grouping variable (if provided),
#'   \code{instances} (one of \code{"single"}, \code{"two"},
#'   \code{"more"}), and \code{count} (the number of reads in each bin).
#'
#' @seealso \code{\link{count_residues}} for counting total residue hits,
#'   \code{\link{count_class}} for counting read-level classes,
#'   \code{\link{read_residue_single}} for loading residue data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' nonA_abundance <- ninetails::count_nonA_abundance(
#'   residue_data = residue_data,
#'   grouping_factor = "sample_name")
#'
#' }
count_nonA_abundance <- function(residue_data, grouping_factor = NA) {

  # assertions
  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input"
    )
  }

  if (!is.na(grouping_factor)) {
    assert_condition(
      grouping_factor %in% colnames(residue_data),
      paste0(grouping_factor, " is not a column of input dataset")
    )

    nonA_counts <- residue_data %>%
      dplyr::select(!!rlang::sym(grouping_factor), readname) %>%
      dplyr::group_by(!!rlang::sym(grouping_factor), readname) %>%
      dplyr::summarise(
        instances = ifelse(
          dplyr::n() == 1,
          "single",
          ifelse(dplyr::n() == 2, "two", "more")
        ),
        .groups = "drop"
      ) %>%
      dplyr::group_by(!!rlang::sym(grouping_factor), instances) %>%
      dplyr::summarise(count = dplyr::n(), .groups = "drop")
  } else {
    nonA_counts <- residue_data %>%
      dplyr::select(readname) %>%
      dplyr::group_by(readname) %>%
      dplyr::summarise(
        instances = ifelse(
          dplyr::n() == 1,
          "single",
          ifelse(dplyr::n() == 2, "two", "more")
        ),
        .groups = "drop"
      ) %>%
      dplyr::group_by(instances) %>%
      dplyr::summarise(count = dplyr::n(), .groups = "drop")
  }

  return(nonA_counts)
}
