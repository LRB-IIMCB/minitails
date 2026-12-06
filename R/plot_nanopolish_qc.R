#' Plots qc data (qc_tag) inherited from nanopolish polya function.
#'
#' Provides insight into the proportion of each quality tag category per sample
#' or experiment condition defined by the user.
#'
#' This is the minitails' implementation of the
#' \code{\link[nanotail:plot_nanopolish_qc]{name}} function originally written
#' by P. Krawczyk (smeagol) and incorporated within the NanoTail package.
#'
#' For original source code, see:
#' https://github.com/LRB-IIMCB/nanotail/blob/master/R/polya_plots.R
#'
#' The variable names were adjusted according to the naming convention within
#' ninetails/vulNon-A to avoid confusion.
#'
#' Many thanks to the author of original source code for help and advice.
#'
#' @param processing_info the output of nanopolish_qc function
#'
#' @param frequency logical [TRUE/FALSE].
#'
#' @return a ggplot object
#' @export
#'
#'
plot_nanopolish_qc <- function(processing_info, frequency = TRUE) {

  #assertions
  if (missing(processing_info)) {
    stop(
      "Nanopolish processing info is missing. Please provide a valid processing_info argument",
      call. = FALSE
    )
  }

  if (!is.data.frame(processing_info) || nrow(processing_info) == 0) {
    stop(
      "Empty data frame provided as an input (processing_info). Please provide valid input"
    )
  }

  basic_colnames = c("qc_tag", "n")
  assert_condition(
    basic_colnames[1] %in% colnames(processing_info),
    "qc_tag column is missing in the input. Is that valid output of nanopolish_qc()?"
  )
  assert_condition(
    basic_colnames[2] %in% colnames(processing_info),
    "n column is missing in the input. Is that valid output of nanopolish_qc()?"
  )
  assert_condition(
    is.logical(frequency),
    "Non-boolean value provided for option frequency"
  )

  # if there were multiple samples compared
  if (ncol(processing_info) > 2) {
    grouping_colname = setdiff(colnames(processing_info), basic_colnames)
    nanopolish_qc_plot <- ggplot2::ggplot(
      processing_info,
      ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = qc_tag, y = n)
    )
    if (frequency) {
      nanopolish_qc_plot <- nanopolish_qc_plot +
        ggplot2::geom_bar(stat = "identity", position = "fill") +
        ggplot2::labs(
          x = "\nsample",
          y = "frequency\n",
          fill = "Nanopolish QC tag:"
        ) +
        ggplot2::ggtitle("Read frequency plot")
    } else {
      nanopolish_qc_plot <- nanopolish_qc_plot +
        ggplot2::geom_bar(stat = "identity", position = "stack") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Nanopolish QC tag:"
        ) +
        ggplot2::ggtitle("Read count plot")
    }
    nanopolish_qc_plot <- nanopolish_qc_plot +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, vjust = 0.7)
      )
  } else {
    nanopolish_qc_plot <- ggplot2::ggplot(
      processing_info,
      ggplot2::aes(x = qc_tag, y = n)
    ) +
      ggplot2::geom_bar(stat = "identity")
  }

  #define color values & theme
  nanopolish_qc_plot <- nanopolish_qc_plot +
    ggplot2::theme_bw() +
    ggplot2::scale_fill_manual(
      values = c("#D7191C", "#FDAE61", "#FFFFBF", "#ABD9E9", "#2C7BB6")
    )

  return(nanopolish_qc_plot)
}
