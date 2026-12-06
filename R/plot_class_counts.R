#' Plotting read classes data per category assigned to the analyzed reads.
#'
#' This function requires as input the dataframe with read_classes provided by
#' ninetails/vulNon-A pipeline. Function works in 3 flavours, by plotting either:
#' \itemize{
#'  \item detailed classification (based on column "comments")
#'  \item crude classification (based on column "class")
#'  \item reads decorated with non-As exclusively
#' }
#'
#' Function  based on the Nanotail equivalent: https://github.com/LRB-IIMCB/nanotail
#' Many thanks to smeagol (Pawel Krawczyk) for advice & support!
#'
#' @param class_data A dataframe or tibble containing read_classes predictions
#' made by ninetails/vulNon-A pipeline
#'
#' @param grouping_factor character string. A grouping variable (e.g. "sample_name")
#'
#' @param frequency logical [TRUE/FALSE]. If TRUE, the frequency will be plotted.
#' If FALSE, raw counts will be shown. This parameter is set to TRUE by default.
#'
#' @param type character string ["R"/"N"/"A"]. This variable controls the level
#' of detail of the resulting plot:
#' \itemize{
#' \item "R" - detailed classification (based on column "comments")
#' \item "N" - crude classification (based on column "class")
#' \item "A" - reads decorated with non-As exclusively
#' }
#' By default, the "R" option is set.
#'
#' @return ggplot object with read class prediction
#' @export
#'
#' @examples
#'\dontrun{
#'
#' minitails::plot_class_counts(class_data=read_classes_dataframe,
#'                              grouping_factor="sample_name",
#'                              frequency=TRUE,
#'                              type="R")
#' }
#'
#'
plot_class_counts <- function(class_data,
                              grouping_factor = NA,
                              frequency = TRUE,
                              type = "R") {

  #assertions
  if (missing(class_data)) {
    stop(
      "Class_data is missing. Please provide a valid class_data argument",
      call. = FALSE
    )
  }

  #else: make sure that it is an object with rows
  if (!is.data.frame(class_data) || nrow(class_data) == 0) {
    stop(
      "Empty data frame provided as an input (class_data). Please provide valid input"
    )
  }

  assert_condition(
    is.logical(frequency),
    "Non-boolean value provided for option frequency"
  )
  assert_condition(
    is.character(type),
    "Non-character argument is not alowed for `type`. Please provide valid type (choose from: 'R', 'N', 'A')"
  )

  if (type == "R") {
    class_counts <- minitails::count_class(
      class_data = class_data,
      grouping_factor = grouping_factor,
      detailed = TRUE
    )

    basic_colnames = c("comments", "n")
    assert_condition(
      basic_colnames[1] %in% colnames(class_counts),
      "comments column is missing in the input. Invalid output of count_class()."
    )
    assert_condition(
      basic_colnames[2] %in% colnames(class_counts),
      "n column is missing in the input. Invalid output of count_class()."
    )

    # Detect pipeline type: BAC (dorado DRS) and QCF (guppy) are mutually exclusive
    # UNM appears when unfiltered BAM is used (pipeline-agnostic)
    has_bac <- "BAC" %in% class_counts$comments
    has_unm <- "UNM" %in% class_counts$comments

    if (has_unm && has_bac) {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("UNM", "NIN", "IRL", "BAC", "MPU", "MAU", "YAY")
      )
    } else if (has_unm && !has_bac) {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("UNM", "NIN", "IRL", "QCF", "MPU", "MAU", "YAY")
      )
    } else if (!has_unm && has_bac) {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("NIN", "IRL", "BAC", "MPU", "MAU", "YAY")
      )
    } else {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("NIN", "IRL", "QCF", "MPU", "MAU", "YAY")
      )
    }

    if (ncol(class_counts) > 2) {
      grouping_colname = setdiff(colnames(class_counts), basic_colnames)

      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = comments, y = n)
      ) +
        ggplot2::ylab("count") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
      if (frequency) {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "fill") +
          ggplot2::ylab("frequency")
      } else {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("count")
      }
      class_plot <- class_plot +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
    } else {
      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = comments, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Class:",
          title = "Assigned read classes"
        )
    }

    # Base palette shared across all branches
    base_values <- c(
      "YAY" = "#ff6600",
      "MAU" = "#00aad4",
      "MPU" = "#cccccc",
      "IRL" = "#4d4d4d",
      "NIN" = "#1a1a1a",
      "UNM" = "#8b5e8b"
    )
    base_labels <- c(
      "YAY" = "move transition present, nonA residue detected",
      "MAU" = "move transition absent, nonA residue undetected",
      "MPU" = "move transition present, nonA residue undetected",
      "IRL" = "insufficient tail length (<10nt)",
      "NIN" = "not included in the analysis (pass only = T)",
      "UNM" = "unmapped read"
    )

    if (has_bac) {
      palette_values <- c(base_values, "BAC" = "#808080")
      palette_labels <- c(base_labels, "BAC" = "bad poly(A) coordinates")
    } else {
      palette_values <- c(base_values, "QCF" = "#808080")
      palette_labels <- c(base_labels, "QCF" = "nanopolish qc failed")
    }

    class_plot <- class_plot +
      ggplot2::scale_fill_manual(
        values = palette_values,
        labels = palette_labels
      )

  } else if (type == "N") {
    class_counts <- minitails::count_class(
      class_data = class_data,
      grouping_factor = grouping_factor,
      detailed = FALSE
    )

    basic_colnames = c("class", "n")
    assert_condition(
      basic_colnames[1] %in% colnames(class_counts),
      "class column is missing in the input. Invalid output of count_class()."
    )
    assert_condition(
      basic_colnames[2] %in% colnames(class_counts),
      "n column is missing in the input. Invalid output of count_class()."
    )

    # [bug fix] Build factor levels and palette from classes actually present
    # in the data, preserving canonical stack order. This prevents color
    # misassignment when one or more categories are absent from the dataset.
    full_palette <- c(
      "decorated"    = "#ff6600",
      "blank"        = "#00aad4",
      "unclassified" = "#808080"
    )
    canonical_order <- c("unclassified", "blank", "decorated")
    present_classes <- unique(as.character(class_counts$class))
    active_levels <- intersect(canonical_order, present_classes)
    active_palette <- full_palette[active_levels]

    # [bug fix] ungroup() before mutate() to prevent dplyr's grouped_df $<-
    # method from re-asserting the old factor levels baked into the group
    # structure by fct_relevel() inside count_class(). as.character() breaks
    # any inherited factor encoding before the canonical factor is constructed.
    class_counts <- class_counts %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        class = factor(as.character(class), levels = active_levels)
      )

    if (ncol(class_counts) > 2) {
      grouping_colname = setdiff(colnames(class_counts), basic_colnames)

      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = class, y = n)
      ) +
        ggplot2::ylab("count") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
      if (frequency) {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "fill") +
          ggplot2::ylab("frequency")
      } else {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("count")
      }
      class_plot <- class_plot +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
    } else {
      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = class, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Class:",
          title = "Assigned read classes"
        )
    }

    class_plot <- class_plot +
      ggplot2::scale_fill_manual(values = active_palette)

  } else if (type == "A") {
    class_counts <- minitails::count_class(
      class_data = class_data,
      grouping_factor = grouping_factor,
      detailed = FALSE
    )

    basic_colnames = c("class", "n")
    assert_condition(
      basic_colnames[1] %in% colnames(class_counts),
      "class column is missing in the input. Invalid output of count_class()."
    )
    assert_condition(
      basic_colnames[2] %in% colnames(class_counts),
      "n column is missing in the input. Invalid output of count_class()."
    )

    class_counts$class <- factor(
      class_counts$class,
      levels = c("unclassified", "blank", "decorated")
    )

    if (ncol(class_counts) > 2) {
      grouping_colname = setdiff(colnames(class_counts), basic_colnames)

      if (frequency) {
        class_counts <- class_counts %>%
          dplyr::left_join(
            class_counts %>%
              dplyr::group_by(!!rlang::sym(grouping_colname)) %>%
              dplyr::summarize(total = sum(n))
          ) %>%
          dplyr::ungroup() %>%
          dplyr::filter(class == "decorated") %>%
          dplyr::mutate(prop = n / total)

        class_plot <- ggplot2::ggplot(
          class_counts,
          ggplot2::aes(
            x = !!rlang::sym(grouping_colname),
            fill = class,
            y = prop
          )
        ) +
          ggplot2::ylab("count") +
          ggplot2::theme_bw() +
          ggplot2::labs(
            x = "\nsample",
            fill = "Class:",
            title = "Reads with non-As in poly(A)"
          ) +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("frequency")
      } else {
        class_plot <- ggplot2::ggplot(
          class_counts %>% dplyr::filter(class == "decorated"),
          ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = class, y = n)
        ) +
          ggplot2::ylab("count") +
          ggplot2::theme_bw() +
          ggplot2::labs(
            x = "\nsample",
            fill = "Class:",
            title = "Reads with non-As in poly(A)"
          ) +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("count")
      }
    } else {
      class_plot <- ggplot2::ggplot(
        class_counts %>% dplyr::filter(class == "decorated"),
        ggplot2::aes(x = class, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Class:",
          title = "Reads with non-As in poly(A)"
        )
    }

    class_plot <- class_plot +
      ggplot2::scale_fill_manual(values = c("decorated" = "#ff6600"))
  } else {
    stop(
      "Wrong type of plot defined. Please provide a valid type (choose from: 'R', 'N', 'A')",
      call. = FALSE
    )
  }

  return(class_plot)
}
