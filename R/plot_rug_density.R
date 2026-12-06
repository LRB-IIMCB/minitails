#' Scatterplot of nonA residue positions within poly(A) tail
#'
#' This function allows to produce the scatterplot of raw non-A
#' residue predictions (y-axis) along the user-defined tail span
#' (x-axis). The resulting plot also contains the rugs and ridges
#' along the axes, which are a visual aid designed to better
#' show the distributions of given residue.
#'
#' @param residue_data A dataframe or tibble containig non-A residue predictions
#' made by ninetails/vulNon-A pipeline.
#'
#' @param base character. One of the following "C"/"G","U". This parameter
#' defines which nonadenosine is to be plotted. It is obligatory to prevent
#' the overplotting.
#'
#' @param max_length numeric (1). This parameter controls maximum length
#' of the poly(A) tail to be taken into consideration for plotting.
#'
#' @return a ggplot2 object
#' @export
#'
#' @examples
#' \dontrun{
#' minitails::plot_rug_density(residue_data=residue_data, base="C", max_length=100)
#' }
#'
plot_rug_density <- function(residue_data,
                             base,
                             max_length) {
  #assertions
  if (base == "C") {
    colorscale <- ggplot2::scale_fill_manual(values = c("#3a424f"))
    colorfill <- ggplot2::scale_color_manual(values = c("#3a424f"))
  } else if (base == "G") {
    colorscale <- ggplot2::scale_fill_manual(values = c("#50a675"))
    colorfill <- ggplot2::scale_color_manual(values = c("#50a675"))
  } else if (base == "U") {
    colorscale <- ggplot2::scale_fill_manual(values = c("#b0bdd4"))
    colorfill <- ggplot2::scale_color_manual(values = c("#b0bdd4"))
  } else {
    stop("Wrong base. Base must be either C, G or U")
  }

  data <- residue_data %>% dplyr::filter(prediction == base)

  #main plot
  pmain <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = polya_length,
      y = polya_length - est_nonA_pos,
      color = prediction
    )
  ) +
    ggplot2::geom_point(show.legend = FALSE) +
    ggplot2::geom_rug(
      sides = "tr",
      alpha = 0.2,
      size = 1.5,
      col = "#3a424f",
      show.legend = FALSE
    ) +
    ggplot2::scale_y_continuous(expand = c(0.1, 0.1)) +
    ggplot2::scale_x_continuous(expand = c(0.1, 0.1)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.line.x = ggplot2::element_line(size = 0.45, color = "#3a424f"),
      axis.line.y = ggplot2::element_line(size = 0.45, color = "#3a424f")
    ) +
    ggplot2::xlim(0, max_length) +
    ggplot2::ylim(0, max_length) +
    colorscale +
    colorfill +
    ggplot2::labs(
      x = "poly(A) length [nt]",
      y = "estimated non-A positions [nt]"
    )

  # Marginal densities along x axis
  xdens <- cowplot::axis_canvas(pmain, axis = "x") +
    ggplot2::geom_density(
      data = data,
      ggplot2::aes(x = polya_length, fill = prediction),
      alpha = 0.5,
      size = 0.2,
      show.legend = FALSE
    ) +
    colorscale +
    colorfill
  # Marginal densities along y axis
  # Need to set coord_flip = TRUE, if you plan to use coord_flip()
  ydens <- cowplot::axis_canvas(pmain, axis = "y", coord_flip = TRUE) +
    ggplot2::geom_density(
      data = data,
      ggplot2::aes(x = polya_length - est_nonA_pos, fill = prediction),
      alpha = 0.5,
      size = 0.2,
      show.legend = FALSE
    ) +
    ggplot2::coord_flip() +
    colorscale +
    colorfill

  p1 <- cowplot::insert_xaxis_grob(
    pmain,
    xdens,
    grid::unit(.2, "null"),
    position = "top"
  )
  p2 <- cowplot::insert_yaxis_grob(
    p1,
    ydens,
    grid::unit(.2, "null"),
    position = "right"
  )
  p3 <- cowplot::ggdraw(p2)

  return(p3)
}
