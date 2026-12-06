#' Plot abundances of reads with given amount of non-A residues per read
#'
#' This function plots frequencies of reads containing one, two or more separate
#' instances (occurrences) of non-As reported by ninetails/vulNon-A. The frequency
#' is computed with respect to the total amount of decorated reads in the
#' analyzed dataset.
#'
#' @param residue_data A dataframe or tibble containig non-A residue predictions
#' made by ninetails/vulNon-A pipeline
#'
#' @param grouping_factor character string. A grouping variable (e.g. "sample_name")
#'
#' @return ggplot2 object
#' @export
#'
#' @examples
#' \dontrun{
#' plt <- minitails::plot_nonA_abundance(residue_data = residue_data,
#'                                       grouping_factor = "sample_name")
#' plt
#' }
plot_nonA_abundance <- function(residue_data, grouping_factor = NA) {
  #assertions
  if (missing(residue_data)) {
    stop(
      "Residue_data is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }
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
  }
  if (is.na(grouping_factor)) {
    # no grouping: constant column so that the grouped code below applies
    residue_data$sample <- "all reads"
    grouping_factor <- "sample"
  }
  nonA_counts <- minitails::count_nonA_abundance(
    residue_data = residue_data,
    grouping_factor = grouping_factor
  )
  nonA_counts <- nonA_counts %>%
    tidyr::pivot_wider(names_from = instances, values_from = count)

  # Ensure all expected columns exist after pivot
  # (a column is missing when no reads have that count of non-A residues;
  #  e.g. small datasets may lack reads with 2 or 3+ modifications)
  for (col in c("single", "two", "more")) {
    if (!col %in% names(nonA_counts)) nonA_counts[[col]] <- 0L
  }

  nonA_counts <- nonA_counts %>%
    dplyr::mutate(dplyr::across(c(single, two, more), ~ tidyr::replace_na(., 0))) %>%
    dplyr::mutate(total = single + two + more) %>%
    dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
    dplyr::mutate(
      psingle = single / total,
      ptwo = two / total,
      pmore = more / total
    ) %>%
    dplyr::select(!!rlang::sym(grouping_factor), psingle, ptwo, pmore) %>%
    dplyr::rename(single = psingle, two = ptwo, more = pmore) %>%
    dplyr::ungroup() %>%
    tidyr::pivot_longer(
      cols = c(single, two, more),
      names_to = "instances",
      values_to = "value"
    ) %>%
    dplyr::distinct()
  nonA_counts$instances <- factor(
    nonA_counts$instances,
    levels = c("single", "two", "more")
  )
  tp <- ggplot2::ggplot(
    nonA_counts,
    ggplot2::aes(x = !!rlang::sym(grouping_factor), y = value, fill = instances)
  ) +
    ggplot2::geom_bar(stat = "identity", position = "dodge") +
    ggplot2::labs(y = "frequency", fill = "Non-A occurr/read", title = "Amount of reads with 1, 2, or \u22653 Non-As") +
    ggplot2::scale_fill_manual(
      values = c("single" = "#91b7db", "two" = "#0978e3", "more" = "#0f304f")
    ) +
    ggplot2::theme_bw()

  return(tp)
}
