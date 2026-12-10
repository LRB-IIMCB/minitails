#' Counts non-A residues found in a nonadenosine_residues data frame
#' produced by the ninetails pipeline.
#'
#' Tabulates the \code{prediction} column of the
#' \code{nonadenosine_residues} data frame, counting occurrences of each
#' non-A nucleotide type (C, G, U). Counts represent total hits across
#' all reads, \emph{not} per-read summaries (a single read may contribute
#' multiple hits).
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions produced by the ninetails pipeline.
#'
#' @param grouping_factor Character string (default \code{NA}). Name of a
#'   column in \code{residue_data} to use as a grouping variable
#'   (e.g. \code{"sample_name"}).
#'
#' @return A tibble with columns for the grouping variable (if provided),
#'   \code{prediction} (nucleotide type), and \code{n} (the count).
#'
#' @seealso \code{\link{count_class}} for counting read-level classes,
#'   \code{\link{read_residue_single}} and
#'   \code{\link{read_residue_multiple}} for loading residue data,
#'   \code{\link{summarize_nonA}} for transcript-level summaries.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' residue_counted <- ninetails::count_residues(
#'   residue_data = out[[2]],
#'   grouping_factor = NA)
#'
#' }
#'
count_residues <- function(residue_data, grouping_factor = NA) {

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

    residue_counts <- residue_data %>%
      dplyr::mutate(
        prediction = forcats::fct_relevel(prediction, "U", after = Inf)
      ) %>%
      dplyr::group_by(!!rlang::sym(grouping_factor), prediction) %>%
      dplyr::count()
  } else {
    residue_counts <- residue_data %>%
      dplyr::mutate(
        prediction = forcats::fct_relevel(prediction, "U", after = Inf)
      ) %>%
      dplyr::group_by(prediction) %>%
      dplyr::count()
  }

  return(residue_counts)
}

