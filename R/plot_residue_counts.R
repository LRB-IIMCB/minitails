#' Plot counts of nonadenosine residues found in ninetails/vulNon-A output data
#'
#' This function may report the non-A occurrences in two flavours: by read
#' or by residue. To illustrate this, let's have a look at the following example:
#'
#' read_1:
#' contains 3xU residues
#'
#' read_2:
#' contains 2xC residue, 1xG residue, 1xU residue
#'
#' function launched in by read mode (by_read==TRUE):
#' read_1 - taken into account once, because it non-As of the same (single) type
#' read_2 - taken into account thrice, because it has non-As of three types
#'
#' function launched in by residue mode (by_read==FALSE):
#' read_1 - taken into account thrice, because it has 3 non-A residues reported
#' read_2 - taken into account fourfold, because it has 4 nonAs reported
#'
#' The user can switch between those modes depending on the desired informations
#' to be reported.
#'
#' @param residue_data A dataframe or tibble containig non-A residue predictions
#' made by ninetails/vulNon-A pipeline
#'
#' @param grouping_factor grouping variable (e.g. "sample_name")
#'
#' @param by_read logical [TRUE/FALSE]. If TRUE, the count/frequency data
#' per reads with given residues will be plotted (i.e. how many reads contain
#' given residue. If FALSE, the number of residues will be plotted).
#' Set to FALSE by default.
#'
#' @param frequency logical [TRUE/FALSE]. If TRUE, the frequency will be plotted.
#' If FALSE, raw counts will be shown. This parameter is set to TRUE by default.
#'
#' @return a ggplot2 object
#' @export
#'
#' @examples
#'\dontrun{
#' minitails::plot_residue_counts(residue_data=nonadenosine_residues_dataframe,
#'                                grouping_factor="sample_name",
#'                                frequency=TRUE)
#' }
plot_residue_counts <- function(residue_data,
                                grouping_factor = NA,
                                by_read = FALSE,
                                frequency = TRUE) {

  #assertions
  if (missing(residue_data)) {
    stop(
      "Residue_data dataframe is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }

  #else: make sure that it is an object with rows
  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input"
    )
  }

  if (by_read == TRUE) {
    residue_data2 <- residue_data[
      !duplicated(residue_data[c("readname", "prediction")]),
    ]
    residue_counts <- minitails::count_residues(
      residue_data = residue_data2,
      grouping_factor = grouping_factor
    )
    title_suffix <- "reported by read"
  } else {
    residue_counts <- minitails::count_residues(
      residue_data = residue_data,
      grouping_factor = grouping_factor
    )
    title_suffix <- "reported by residue"
  }

  basic_colnames = c("prediction", "n")
  assert_condition(
    basic_colnames[1] %in% colnames(residue_counts),
    "prediction column is missing in the input. Invalid output of count_residues()."
  )
  assert_condition(
    basic_colnames[2] %in% colnames(residue_counts),
    "n column is missing in the input. Invalid output of count_residues()."
  )

  assert_condition(
    is.logical(by_read),
    "Non-boolean value provided for option by_read"
  )
  assert_condition(
    is.logical(frequency),
    "Non-boolean value provided for option frequency"
  )

  # if there were multiple samples compared
  if (ncol(residue_counts) > 2) {
    grouping_colname = setdiff(colnames(residue_counts), basic_colnames)

    if (frequency) {
      residue_counts <- residue_counts %>%
        tidyr::pivot_wider(names_from = prediction, values_from = n, values_fill = 0) %>%
        dplyr::mutate(
          total = C + G + U,
          pC = C / total,
          pG = G / total,
          pU = U / total
        ) %>%
        dplyr::select(!!rlang::sym(grouping_colname), pC, pG, pU) %>%
        dplyr::rename(C = pC, G = pG, U = pU) %>%
        tidyr::gather(key = prediction, value = n, C:G:U)

      #unify factor levels
      residue_counts$prediction <- factor(
        residue_counts$prediction,
        levels = c("C", "G", "U")
      )

      residue_plot <- ggplot2::ggplot(
        residue_counts,
        ggplot2::aes(
          x = !!rlang::sym(grouping_colname),
          fill = prediction,
          y = n
        )
      ) +
        ggplot2::ylab("frequency") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Residue:",
          title = paste0("Non-A residue frequency ", title_suffix)
        ) +
        ggplot2::geom_bar(stat = "identity", position = "dodge")
    } else {
      residue_plot <- ggplot2::ggplot(
        residue_counts,
        ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = prediction, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity", position = "dodge") +
        ggplot2::ylab("count") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Residue:",
          title = paste0("Non-A residue counts ", title_suffix)
        )
    }

  } else {
    residue_plot <- ggplot2::ggplot(
      residue_counts,
      ggplot2::aes(x = prediction, y = n)
    ) +
      ggplot2::geom_bar(stat = "identity") +
      ggplot2::labs(
        x = "\nsample",
        y = "count\n",
        fill = "Residue:",
        title = paste0("Non-A residue counts ", title_suffix)
      )
  }

  #color scheme
  residue_plot <- residue_plot +
    ggplot2::scale_fill_manual(values = c("#3a424f", "#50a675", "#b0bdd4"))

  return(residue_plot)
}
