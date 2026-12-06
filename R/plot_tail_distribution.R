#' Plots poly(A) tail length (or estimated non-A position) distribution
#' in analyzed sample(s).
#'
#' This function plots distributions of either poly(A) tail lengths or estimated
#' non-A residues' positions across the dataset using the user-predefned grouping
#' variable (e.g. samples, conditions etc.). The grouping variable must be a
#' column within the input dataset passed to the function.
#'
#' User can specify this in samples_table if the ninetails/vulNon-A pipeline output is
#' intended to be loaded into R session by \code{\link{read_residue_multiple}}
#' and \code{\link{read_class_multiple}} functions or added manually by
#' other means.
#'
#' The function takes as an input merged ninetails' output dataset, which can be
#' produced with the \code{\link{merge_nonA_tables}} function.
#'
#' The function allows to mark measures of central tendency, either mean, median
#' or mode (as vertical dashed line). One of these values may be shown on the plot
#' with additional caption in lower right corner. This is an optional feature.
#'
#' Mean and median are computed using base R functions.
#'
#' The mode value (if specified by value_to_show argument) is computed using
#' the \code{\link{get_mode}} function. This is a custom helper function written
#' based on this thread: https://stackoverflow.com/questions/2547402/how-to-find-the-statistical-mode
#'
#'
#' This returns the density mode for
#' normalized data to avoid unexpected results (messed-up plots) which may occur
#' if the distribution is bi- or multimodal.
#'
#' This is the ninetails' implementation of plot_polya_distribution()
#' from Nanotail backage by P. Krawczyk (smaegol) written under
#' author's permission.
#'
#' The original code is available here:
#' https://github.com/smaegol/nanotail/blob/master/R/polya_plots.R
#'
#' The function was simplified & adjusted to ninetails'/vulNon-A naming convention
#' to avoid confusion & overwriting, if both packages are loaded in the same
#' R session.
#'
#' @param input_data the ninetails/vulNon-A pipeline output data preprocessed with the
#' \code{\link{merge_nonA_tables}} function or residue_data or other suitable data
#'
#' @param variable_to_plot [character] string, the variable to be plotted defined
#' by the user. By default (if not provided by the user) the polya_length would
#' be plotted. Note that this variable has to be the column of input_data.
#'
#' @param grouping_factor [character] string, the grouping variable defined
#' by the user. Note that this variable has to be the column of input_data.
#'
#' @param max_length [numeric] maximum length of plotted tail data
#'
#' @param value_to_show [character] string; one of the measures of central
#' tendency: either the "mode", the "median" or the "mean" value, which user
#' wants to be displayed on the plot. By default, none is specified.
#'
#' @param ndensity logical [TRUE/FALSE]. If TRUE, the normalized density would
#' be shown. If false - the data would not be normalized. It is set to "TRUE"
#' by default.
#'
#' @param title logical [TRUE/FALSE]. If TRUE, the title + subtitles would be
#' displayed. If not - the title & subtitle would not be visible.
#'
#' @return a ggplot object
#'
#' @export
#'
#' @examples
#'\dontrun{
#'
#' plt <- minitails::plot_tail_distribution(input_data = merged_nonA_tables,
#'                                          variable_to_plot = "polya_length",
#'                                          grouping_factor = "group",
#'                                          max_length = 200,
#'                                          value_to_show = "median",
#'                                          ndensity=T,
#'                                          title=F)
#'
#'
#'}
plot_tail_distribution <- function(input_data,
                                   variable_to_plot = "polya_length",
                                   grouping_factor = NA,
                                   max_length = NA,
                                   value_to_show = NA,
                                   ndensity = T,
                                   title = F) {

  # Assertions
  if (missing(input_data)) {
    stop(
      "minitails data are missing. Please provide a valid input_data argument",
      call. = FALSE
    )
  }

  assert_condition(
    is.character(variable_to_plot),
    paste0(
      "Variable_to_plot must be a string. Please provide a valid argument."
    )
  )

  if (variable_to_plot == "polya_length") {
    x_caption <- ggplot2::xlab("poly(A) length")
    plot_title <- "Poly(A) length distribution"
  } else if (variable_to_plot == "est_nonA_pos") {
    x_caption <- ggplot2::xlab("estimated non-A position")
    plot_title <- "Non-A residues distribution"
  } else {
    x_caption <- ggplot2::xlab(variable_to_plot)
    plot_title <- paste0(variable_to_plot, "distribution")
  }

  if (!is.na(grouping_factor)) {
    assert_condition(
      grouping_factor %in% colnames(input_data),
      paste0(grouping_factor, " is not a column of input dataset")
    )

    plot_tails <- ggplot2::ggplot(
      input_data,
      ggplot2::aes(
        x = !!rlang::sym(variable_to_plot),
        color = !!rlang::sym(grouping_factor)
      )
    ) +
      x_caption
  } else {
    plot_tails <- ggplot2::ggplot(
      input_data,
      ggplot2::aes(x = !!rlang::sym(variable_to_plot))
    ) +
      x_caption
  }

  if (!is.na(max_length)) {
    assert_condition(
      is.numeric(max_length),
      "Please provide numeric value for max_length"
    )
    plot_tails <- plot_tails +
      ggplot2::scale_x_continuous(limits = c(0, max_length))
  }

  if (ndensity) {
    plot_tails <- plot_tails +
      ggplot2::geom_line(
        stat = "density",
        size = 1,
        ggplot2::aes(y = ..ndensity..)
      ) +
      ggplot2::ylab("normalized density")
  } else {
    plot_tails <- plot_tails +
      ggplot2::geom_line(
        stat = "density",
        size = 1,
        ggplot2::aes(y = ..density..)
      ) +
      ggplot2::ylab("density")
  }

  if (!is.na(value_to_show)) {
    if (value_to_show == "median") {
      center_value = "median_value"
      center_values <- input_data %>%
        dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
        dplyr::summarize(
          median_value = stats::median(polya_length, na.rm = TRUE)
        )
    } else if (value_to_show == "mean") {
      center_value = "mean_value"
      center_values <- input_data %>%
        dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
        dplyr::summarize(mean_value = mean(polya_length, na.rm = TRUE))
    } else if (value_to_show == "mode") {
      center_value = "mode_value"
      center_values <- input_data %>%
        dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
        dplyr::summarize(
          mode_value = get_mode(polya_length, na.rm = TRUE, method = "density")
        )
    } else {
      stop(
        "Wrong value_to_show specified (should be 'median', 'mode', 'mean' or none (NA)"
      )
    }

    plot_tails <- plot_tails +
      ggplot2::geom_vline(
        data = center_values,
        ggplot2::aes(
          xintercept = !!rlang::sym(center_value),
          color = !!rlang::sym(grouping_factor)
        ),
        linetype = "longdash",
        show.legend = FALSE
      )
  } else {
    plot_tails <- plot_tails
  }

  plot_tails <- plot_tails +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_bw()

  if (title) {
    plot_tails <- plot_tails +
      ggplot2::labs(
        title = plot_title,
        caption = paste0("Dashed lines - ", value_to_show, " values\n")
      )
  }

  return(plot_tails)
}
