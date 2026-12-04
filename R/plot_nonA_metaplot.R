#' Metaplot of non-A residue positions along the poly(A) tail
#'
#' Plots aggregated positions of non-A residues within poly(A) tails.
#' In other words, pooled over all reads. Positions are binned and for each
#' residue (and grouping variable, if provided), the fraction of its occurrences
#' within each bin is represented as a line. The fractions of a given residue
#' sum to 1, so the plot shows the positional distribution of non-As, not how
#' frequent they actually are.
#'
#' Position of each residue is inferred from \code{est_nonA_pos}
#' (distance from the 3' end of the tail, in nucleotides) and
#' \code{polya_length}. Rows with missing values, a non-positive tail
#' length, a position outside of the tail or a prediction other than C, G
#' or U are dropped with a warning.
#'
#' Position reporting modes:
#' \describe{
#'   \item{\code{"relative"}}{Each tail is scaled to the 0-1 range
#'     (0 = 5' end, 1 = 3' end) and split into 20 equal bins, so tails of
#'     different lengths can be overlaid. A residue lying exactly on a bin
#'     edge is counted half in each of the two neighbouring bins.}
#'   \item{\code{"3prime"}}{Distance from the 3' end of the tail in
#'     nucleotides, binned every 5 nt.}
#'   \item{\code{"5prime"}}{Distance from the 5' end of the tail
#'     (transcript body) in nucleotides, binned every 5 nt.}
#' }
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions from the ninetails pipeline. Must contain the columns
#'   \code{prediction}, \code{est_nonA_pos} and \code{polya_length}.
#'
#' @param grouping_factor Character string (default \code{NA}). Name of a
#'   column to use as a grouping variable (e.g. \code{"sample_name"}).
#'   Each group is drawn in a separate facet.
#'
#' @param base Character string (default \code{"all"}). Residue to plot;
#'   one of \code{"C"}, \code{"G"}, \code{"U"} or \code{"all"}.
#'
#' @param facet Logical (default \code{FALSE}). If \code{TRUE}, each
#'   residue is drawn in a separate panel. Combined with
#'   \code{grouping_factor} it gives a grid with groups in rows and
#'   residues in columns.
#'
#' @param position Character string (default \code{"relative"}). Defines
#'   the x axis; one of \code{"relative"}, \code{"3prime"} or
#'   \code{"5prime"}. See the Position Modes section.
#'
#' @return A ggplot2 object.
#'
#' @seealso \code{\link{plot_rug_density}} for per-residue scatterplots,
#'   \code{\link{plot_panel_characteristics}} for the summary panel,
#'   \code{\link{read_residue_single}} for loading residue data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' plt <- ninetails::plot_nonA_metaplot(
#'   residue_data = residue_data,
#'   grouping_factor = "sample_name",
#'   position = "relative")
#' print(plt)
#'
#' }
plot_nonA_metaplot <- function(residue_data,
                               grouping_factor = NA,
                               position = "relative",
                               base = "all",
                               facet = FALSE) {

  #assertions
  if (missing(residue_data)) {
    stop(
      "Residue_data is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }
  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input",
      call. = FALSE
    )
  }
  required_cols <- c("prediction", "est_nonA_pos", "polya_length")
  missing_cols <- setdiff(required_cols, names(residue_data))
  if (length(missing_cols) > 0) {
    stop(
      sprintf("Required columns missing: %s", paste(missing_cols, collapse = ", ")),
      call. = FALSE
    )
  }
  if (!is.na(grouping_factor)) {
    assert_condition(
      grouping_factor %in% colnames(residue_data),
      paste0(grouping_factor, " is not a column of input dataset")
    )
  }
  assert_condition(
    is.character(position) && length(position) == 1,
    "Position must be a single character string. Please provide a valid argument."
  )
  assert_condition(
    is.character(base) && length(base) == 1,
    "Base must be a single character string. Please provide a valid argument."
  )
  assert_condition(
    is.logical(facet) && length(facet) == 1 && !is.na(facet),
    "Facet must be logical [TRUE/FALSE]. Please provide a valid argument."
  )

  # restrict to the requested residue before any position filtering
  if (base == "C" || base == "G" || base == "U") {
    residue_data <- residue_data[!is.na(residue_data$prediction) &
                                   residue_data$prediction == base, ]
    if (nrow(residue_data) == 0) {
      stop(
        sprintf("No %s residues found (residue_data). Please provide valid input", base),
        call. = FALSE
      )
    }
  } else if (base != "all") {
    stop(
      "Wrong base. Base must be either C, G, U or all",
      call. = FALSE
    )
  }

  # drop residues which cannot be placed within the tail
  valid_rows <- !is.na(residue_data$prediction) &
    residue_data$prediction %in% c("C", "G", "U") &
    !is.na(residue_data$est_nonA_pos) &
    !is.na(residue_data$polya_length) &
    residue_data$polya_length > 0 &
    residue_data$est_nonA_pos >= 0 &
    residue_data$est_nonA_pos <= residue_data$polya_length
  if (!all(valid_rows)) {
    warning(
      sprintf(
        "%d residue(s) with missing or out-of-tail position or prediction other than C, G, U were dropped",
        sum(!valid_rows)
      ),
      call. = FALSE
    )
  }
  plot_data <- residue_data[valid_rows, ]
  if (nrow(plot_data) == 0) {
    stop(
      "No residues with valid position left (residue_data). Please provide valid input",
      call. = FALSE
    )
  }

  # est_nonA_pos is counted from the 3' end of the tail
  pos_from_5prime <- plot_data$polya_length - plot_data$est_nonA_pos

  # bin the positions; multiplication/integer division keep bin edges exact
  if (position == "relative") {
    bin_width <- .05
    # position equal to 1 (the very 3' end) belongs to the last bin
    scaled_pos <- pos_from_5prime * 20 / plot_data$polya_length
    plot_data$bin_index <- pmin(floor(scaled_pos), 19)
    # a residue lying exactly on a bin edge counts half in each neighbouring
    # bin; otherwise the upper bin gains in every tail of even length
    on_edge <- scaled_pos == floor(scaled_pos) & scaled_pos > 0 & scaled_pos < 20
    plot_data$weight <- ifelse(on_edge, .5, 1)
    lower_half <- plot_data[on_edge, ]
    lower_half$bin_index <- lower_half$bin_index - 1
    plot_data <- rbind(plot_data, lower_half)
    max_bin <- 19
    x_label <- "\nrelative position within poly(A) tail (0 = 5' end, 1 = 3' end)"
    binning_note <- "Each tail was divided into 20 equal bins"
  } else if (position == "3prime") {
    bin_width <- 5
    plot_data$bin_index <- plot_data$est_nonA_pos %/% 5
    plot_data$weight <- 1
    max_bin <- max(plot_data$bin_index)
    x_label <- "\ndistance from 3' end of poly(A) tail [nt]"
    binning_note <- "Positions were binned every 5 nucleotides"
  } else if (position == "5prime") {
    bin_width <- 5
    plot_data$bin_index <- pos_from_5prime %/% 5
    plot_data$weight <- 1
    max_bin <- max(plot_data$bin_index)
    x_label <- "\ndistance from 5' end of poly(A) tail [nt]"
    binning_note <- "Positions were binned every 5 nucleotides"
  } else {
    stop(
      "Wrong position provided. Please provide either 'relative', '3prime' or '5prime'",
      call. = FALSE
    )
  }

  # one grouping definition serves both grouped and ungrouped input
  if (is.na(grouping_factor)) {
    group_cols <- "prediction"
  } else {
    group_cols <- c(grouping_factor, "prediction")
  }

  # empty bins are filled with 0 so the lines do not interpolate across them
  plot_data <- plot_data %>%
    dplyr::group_by(!!!rlang::syms(group_cols), bin_index) %>%
    dplyr::summarise(count = sum(weight), .groups = 'drop') %>%
    tidyr::complete(
      tidyr::nesting(!!!rlang::syms(group_cols)),
      bin_index = seq(0, max_bin),
      fill = list(count = 0)
    ) %>%
    dplyr::group_by(!!!rlang::syms(group_cols)) %>%
    dplyr::mutate(fraction = count / sum(count)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(tail_pos = (bin_index + .5) * bin_width)

  # palette restricted to present residues so absent ones never shift colors
  full_palette <- c("C" = "#3a424f", "G" = "#50a675","U" = "#b0bdd4")

  present_residues <- intersect(names(full_palette), unique(plot_data$prediction))
  plot_data$prediction <- factor(plot_data$prediction, levels = present_residues)

  metaplot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = tail_pos, y = fraction, color = prediction)
  )
  g.line <- ggplot2::geom_line(linewidth = 1)
  colorscale <- ggplot2::scale_color_manual(values = full_palette[present_residues])
  g.labs <- ggplot2::labs(
    x = x_label,
    y = "fraction of non-A residues\n",
    color = "Residue:",
    title = "Distribution of non-A residues along poly(A) tails",
    subtitle = binning_note
  )

  metaplot <- metaplot + g.line + colorscale + g.labs +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    )

  if (facet && !is.na(grouping_factor)) {
    # groups in rows, residues in columns
    metaplot <- metaplot +
      ggplot2::facet_grid(
        rows = ggplot2::vars(!!rlang::sym(grouping_factor)),
        cols = ggplot2::vars(prediction)
      )
  } else if (facet) {
    metaplot <- metaplot +
      ggplot2::facet_wrap(~prediction, ncol = 1)
  } else if (!is.na(grouping_factor)) {
    metaplot <- metaplot +
      ggplot2::facet_wrap(ggplot2::vars(!!rlang::sym(grouping_factor)), ncol = 1)
  }

  return(metaplot)
}

