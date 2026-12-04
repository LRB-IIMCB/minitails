#' Plot panel characteristics of ninetails output
#'
#' Generates a five-panel summary visualization describing read categories,
#' poly(A) tail properties, and non-A residue distributions derived from
#' the ninetails pipeline output. Those panel charts provide the most comprehensive
#' characterization of a given pool of reads (representing particular transcript
#' or set of transcripts, respectively).
#'
#' The function assembles panels A-E into a patchwork layout:
#' \itemize{
#'   \item \strong{A} - Read categories (blank, non-A containing, total)
#'   \item \strong{B} - Counts of reads containing C, G, or U residues
#'   \item \strong{C} - Distribution of poly(A) tail lengths
#'   \item \strong{D} - Normalized distribution of non-A positions
#'   \item \strong{E} - Raw distribution of non-A positions
#' }
#'
#' @section Internal column filtering:
#'
#' This function internally subsets input data to a predefined set of columns.
#' Any additional columns present in the input data frames are silently dropped.
#' Therefore, all columns listed below must be present in the supplied inputs.
#'
#' @section Required columns:
#'
#' \subsection{input_residue_data}{
#'
#' Must contain at least the following columns:
#'
#' \describe{
#'   \item{readname}{Character. Unique read identifier.}
#'   \item{prediction}{Character or factor. Predicted non-A residue
#'   (e.g., "C", "G", "U").}
#'   \item{est_nonA_pos}{Numeric. Estimated position of the non-A residue
#'   within the poly(A) tail.}
#'   \item{polya_length}{Numeric. Estimated poly(A) tail length.}
#' }
#'
#' These columns are used for:
#' \itemize{
#'   \item binning positions and tail lengths (Panels D and E),
#'   \item computing normalized residue frequencies,
#'   \item generating residue-level counts and labels.
#' }
#'
#' }
#'
#' \subsection{input_class_data (if supplied)}{
#'
#' Must contain at least:
#'
#' \describe{
#'   \item{readname}{Character. Required for merging with residue data.}
#'   \item{group}{Character or factor. Experimental group identifier.}
#' }
#'
#' This input is internally merged with \code{input_residue_data} using
#' \code{\link{merge_nonA_tables}}.
#'
#' }
#'
#' \subsection{input_merged_nonA_tables_data (if supplied)}{
#'
#' Must be the output of \code{\link{merge_nonA_tables}} and contain at least
#' the following columns (used for tail distribution, summarization and plotting):
#'
#' \describe{
#'   \item{sample}{Character. Sample identifier.}
#'   \item{group}{Character or factor. Experimental group identifier.}
#'   \item{readname}{Character. Unique read identifier.}
#'   \item{prediction}{Character or factor. Non-A residue prediction.}
#'   \item{est_nonA_pos}{Numeric. Estimated non-A position.}
#'   \item{polya_length}{Numeric. Poly(A) tail length.}
#'   \item{class}{Character. Read classification label.}
#'   \item{comments}{Character. Additional classification comments.}
#'   \item{transcript}{Character. Transcript name.}
#'   \item{ensembl_transcript_id_full}{Character. Full Ensembl transcript ID.}
#'   \item{ensembl_transcript_id_short}{Character. Short Ensembl transcript ID.}
#'   \item{prediction_C}{Numeric or logical. Indicator/count of C residues.}
#'   \item{prediction_G}{Numeric or logical. Indicator/count of G residues.}
#'   \item{prediction_U}{Numeric or logical. Indicator/count of U residues.}
#'   \item{nonA_residues}{Character. Encoded non-A residue information;
#'   \code{NA} indicates blank tail.}
#' }
#'
#' These columns are required because they are internally retained for:
#' \itemize{
#'   \item classification summaries (Panels A and B),
#'   \item tail length distributions (Panel C),
#'   \item grouping and normalization logic,
#'   \item detection of blank vs non-A containing reads.
#' }
#'
#' }
#'
#' @section Single-group requirement:
#'
#' The input data must represent exactly one experimental group.
#' If multiple unique values are detected in the \code{group} column,
#' the function stops with an error.
#'
#' Multiple samples within a single group are allowed.
#'
#' @param input_residue_data Data frame containing non-A residue predictions.
#'
#' @param input_class_data Optional data frame containing read classification
#' output from ninetails. Mutually exclusive with
#' \code{input_merged_nonA_tables_data}.
#'
#' @param input_merged_nonA_tables_data Optional data frame returned by
#' \code{\link{merge_nonA_tables}}. Mutually exclusive with
#' \code{input_class_data}.
#'
#' @param type Character string. Either \code{"default"} or \code{"moderna"}.
#' The \code{"moderna"} option marks the default UCUAG pentamer position (100 nt).
#'
#' @param max_length Numeric. Maximum poly(A) tail length displayed
#' in distribution panels.
#'
#' @param direction_5_prime Logical. If \code{TRUE} (default), non-A positions
#' are reported from the 5' end of the poly(A) tail. If \code{FALSE},
#' positions are recalculated relative to the 3' end.
#'
#' @return A patchwork-assembled \code{ggplot} object containing panels A-E.
#'
#' @seealso
#' \code{\link{merge_nonA_tables}},
#' \code{\link{summarize_nonA}},
#' \code{\link{plot_tail_distribution}}
#'
#' @examples
#' \dontrun{
#' residue_data_wt <- residue_data[residue_data$group == "WT", ]
#'
#' plot_panel_characteristics(
#'   input_residue_data = residue_data_wt,
#'   input_class_data = class_data_wt,
#'   type = "default",
#'   max_length = 100
#' )
#' }
#'
#' @export

plot_panel_characteristics <- function(input_residue_data,
                                       input_class_data = NULL,
                                       input_merged_nonA_tables_data = NULL,
                                       type = "default",
                                       max_length = 300,
                                       direction_5_prime = TRUE) {

  # ASSERTIONS
  ##############################################################################

  if (!is.na(max_length)) {
    assert_condition(
      is.numeric(max_length),
      "Please provide numeric value for max_length"
    )
  }

  if (!is.data.frame(input_residue_data) || nrow(input_residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (input_residue_data). Please provide valid input"
    )
  }

  assert_condition(
    is.character(type),
    "Type must be a string (either 'default' or 'moderna'). Please provide a valid argument."
  )

  if (is.null(input_class_data) && is.null(input_merged_nonA_tables_data)) {
    stop(
      "At least one dataframe should be provided - either input_class_data or input_merged_nonA_tables_data"
    )
  }
  if (!is.null(input_class_data) && !is.null(input_merged_nonA_tables_data)) {
    stop(
      "Only one dataframe should be provided - either input_class_data or input_merged_nonA_tables_data"
    )
  }

  # Validate single group requirement
  if ("group" %in% colnames(input_residue_data)) {
    n_groups_residue <- length(unique(input_residue_data$group))
    if (n_groups_residue > 1) {
      stop(
        paste0(
          "Multiple groups detected in input_residue_data (found: ",
          n_groups_residue, " groups). ",
          "This function is designed for single-group visualization. ",
          "Please filter your data to a single group before calling this function. ",
          "Example: input_residue_data[input_residue_data$group == 'your_group', ]"
        ),
        call. = FALSE
      )
    }
  }

  if (!is.null(input_class_data) && "group" %in% colnames(input_class_data)) {
    n_groups_class <- length(unique(input_class_data$group))
    if (n_groups_class > 1) {
      stop(
        paste0(
          "Multiple groups detected in input_class_data (found: ",
          n_groups_class, " groups). ",
          "This function is designed for single-group visualization. ",
          "Please filter your data to a single group before calling this function. ",
          "Example: input_class_data[input_class_data$group == 'your_group', ]"
        ),
        call. = FALSE
      )
    }
  }

  if (!is.null(input_merged_nonA_tables_data) && "group" %in% colnames(input_merged_nonA_tables_data)) {
    n_groups_merged <- length(unique(input_merged_nonA_tables_data$group))
    if (n_groups_merged > 1) {
      stop(
        paste0(
          "Multiple groups detected in input_merged_nonA_tables_data (found: ",
          n_groups_merged, " groups). ",
          "This function is designed for single-group visualization. ",
          "Please filter your data to a single group before calling this function. ",
          "Example: input_merged_nonA_tables_data[input_merged_nonA_tables_data$group == 'your_group', ]"
        ),
        call. = FALSE
      )
    }
  }

  # PROCESSING INPUTS
  ##############################################################################

  if (!is.null(input_class_data)) {
    input_merged_nonA_tables_data <- ninetails::merge_nonA_tables(
      residue_data = input_residue_data,
      class_data = input_class_data,
      pass_only = F
    )
  }
  if (!is.null(input_merged_nonA_tables_data)) {
    input_merged_nonA_tables_data <- input_merged_nonA_tables_data
  }

  ## TAIL DISTRIBUTION DATA

  colnames_to_save <- c(
    "sample",
    "group",
    "readname",
    "prediction",
    "est_nonA_pos",
    "polya_length",
    "class",
    "comments",
    "transcript",
    "ensembl_transcript_id_full",
    "ensembl_transcript_id_short",
    "prediction_C",
    "prediction_G",
    "prediction_U",
    "nonA_residues"
  )

  tail_distribution_data <- input_merged_nonA_tables_data %>%
    dplyr::select(
      -dplyr::one_of(setdiff(
        names(input_merged_nonA_tables_data),
        colnames_to_save
      ))
    )

  tail_distribution_data <- dplyr::bind_rows(
    tail_distribution_data %>%
      dplyr::filter(is.na(nonA_residues)) %>%
      dplyr::mutate(type = "blank"),
    tail_distribution_data %>%
      dplyr::filter(!is.na(nonA_residues)) %>%
      dplyr::mutate(type = "nonA"),
    tail_distribution_data %>% dplyr::mutate(type = "total")
  )

  # factor level order! hotfix
  tail_distribution_data$type <- factor(
    tail_distribution_data$type,
    levels = c("nonA", "total", "blank"),
    ordered = TRUE
  )

  ## RESIDUE DATA
  #clean the table from unneeded cols
  colnames_to_save <- c(
    "readname",
    "prediction",
    "est_nonA_pos",
    "polya_length"
  )
  input_residue_data <- input_residue_data %>%
    dplyr::select(
      -dplyr::one_of(setdiff(names(input_residue_data), colnames_to_save))
    ) %>%
    dplyr::group_by(prediction) %>%
    dplyr::add_count() %>%
    dplyr::ungroup() %>%
    dplyr::mutate(label = paste0("(n=", n, ")"))

  if (direction_5_prime == TRUE) {
    # getting rid of decimals
    input_residue_data$round_pos <- round(input_residue_data$est_nonA_pos)
    input_residue_data$round_length <- round(input_residue_data$polya_length)

    # bin columns
    upper_limit <- 5 * ceiling(max(input_residue_data$round_pos) / 5)
    input_residue_data$binned_positions <- cut(
      input_residue_data$round_pos,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )
    upper_limit <- 5 * ceiling(max(input_residue_data$round_length) / 5)
    input_residue_data$binned_lengths <- cut(
      input_residue_data$round_length,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )

    #convert intervals into numeric cols with upper value
    input_residue_data$binned_lengths <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- as.numeric(
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_positions <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- as.numeric(
      input_residue_data$binned_positions
    )

    #adding columns for cumulative counts per positions
    input_residue_data <- input_residue_data %>%
      dplyr::mutate(
        counts_of_reads_equal_or_longer_than_est_position = sapply(
          binned_positions,
          function(x) sum(x <= binned_lengths)
        )
      ) %>%
      dplyr::group_by(binned_positions) %>%
      dplyr::mutate(
        counts_of_reads_with_nonA_in_given_position = dplyr::n()
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        ygreki = counts_of_reads_with_nonA_in_given_position /
          counts_of_reads_equal_or_longer_than_est_position
      )

    group_count <- length(unique(input_residue_data$binned_lengths))

    subtitle_info <- "Non-A positions reported from 5' end"
  } else if (direction_5_prime == FALSE) {
    # replace est_nonA_pos
    input_residue_data <- input_residue_data %>%
      dplyr::mutate(est_nonA_pos_2 = polya_length - est_nonA_pos) %>%
      dplyr::select(-est_nonA_pos) %>%
      dplyr::rename(est_nonA_pos = est_nonA_pos_2)

    # getting rid of decimals
    input_residue_data$round_pos <- round(input_residue_data$est_nonA_pos)
    input_residue_data$round_length <- round(input_residue_data$polya_length)

    # bin columns
    upper_limit <- 5 * ceiling(max(input_residue_data$round_pos) / 5)
    input_residue_data$binned_positions <- cut(
      input_residue_data$round_pos,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )
    upper_limit <- 5 * ceiling(max(input_residue_data$round_length) / 5)
    input_residue_data$binned_lengths <- cut(
      input_residue_data$round_length,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )

    #convert intervals into numeric cols with upper value
    input_residue_data$binned_lengths <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- as.numeric(
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_positions <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- as.numeric(
      input_residue_data$binned_positions
    )

    #adding columns for cumulative counts per positions
    input_residue_data <- input_residue_data %>%
      dplyr::mutate(
        counts_of_reads_equal_or_longer_than_est_position = sapply(
          binned_positions,
          function(x) sum(x <= binned_lengths)
        )
      ) %>%
      dplyr::group_by(binned_positions) %>%
      dplyr::mutate(
        counts_of_reads_with_nonA_in_given_position = dplyr::n()
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        ygreki = counts_of_reads_with_nonA_in_given_position /
          counts_of_reads_equal_or_longer_than_est_position
      )

    group_count <- length(unique(input_residue_data$binned_lengths))

    subtitle_info <- "Non-A positions reported from 3' end"
  } else {
    stop(
      "Unknown argument defined. Please provide correct parameter",
      .call = FALSE
    )
  }

  #drop unnecessary columns
  input_residue_data$round_pos <- NULL
  input_residue_data$round_length <- NULL

  ## READ COUNTS FOR METRIC PLOT
  summarized_nonA <- ninetails::summarize_nonA(
    input_merged_nonA_tables_data,
    summary_factors = c("group"),
    transcript_id_column = NULL
  )

  ### split for 2 separate dframes (count, hits)
  summarized_nonA <- lapply(
    split.default(
      summarized_nonA[-(1:3)],
      sub("_.*", "", names(summarized_nonA)[-(1:3)])
    ),
    function(x) cbind(summarized_nonA[1:3], x)
  )
  ###extract only counts
  summarized_nonA <- summarized_nonA[[1]]
  summarized_nonA <- summarized_nonA %>%
    dplyr::select(-polya_median, -polya_mean) %>%
    dplyr::mutate_if(is.numeric, ~ round(., 3)) %>%
    tidyr::pivot_longer(
      cols = dplyr::any_of(c(
        "counts_total",
        "counts_blank",
        "counts_nonA",
        "counts_C",
        "counts_G",
        "counts_U"
      )),
      names_to = "source",
      values_to = "counts"
    )
  summarized_nonA <- summarized_nonA %>%
    dplyr::mutate(
      cat = dplyr::if_else(
        source %in% c("counts_total", "counts_blank", "counts_nonA"),
        "main",
        "mods"
      )
    )

  ### divide into 2 separate subplots for general categories & c,g,u preds
  main_metrics <- summarized_nonA %>%
    dplyr::filter(cat == "main") %>%
    dplyr::mutate(label = paste0("(n=", counts, ")"))
  main_metrics$source <- factor(
    main_metrics$source,
    levels = c("counts_nonA", "counts_blank", "counts_total")
  )

  cgu_metrics <- summarized_nonA %>%
    dplyr::filter(cat == "mods") %>%
    dplyr::mutate(label = paste0("(n=", counts, ")"))
  present_cgu <- intersect(
    c("counts_C", "counts_G", "counts_U"),
    unique(cgu_metrics$source)
  )
  cgu_metrics$source <- factor(cgu_metrics$source, levels = present_cgu)

  full_cgu_palette <- c(counts_C = "#3a424f", counts_G = "#50a675", counts_U = "#b0bdd4")
  full_cgu_labels <- c(counts_C = "reads with C", counts_G = "reads with G", counts_U = "reads with U")
  active_cgu_palette <- full_cgu_palette[present_cgu]
  active_cgu_labels <- full_cgu_labels[present_cgu]

  # PLOTTING
  ##############################################################################

  # general read classification plots
  ## general read categories:
  general_read_categories <- ggplot2::ggplot(
    data = main_metrics,
    ggplot2::aes(x = source, y = counts, fill = source)
  ) +
    ggplot2::geom_bar(stat = "identity") +
    ggplot2::scale_fill_manual(
      values = c("#ff6600", "#00aad4", "#174e73"),
      labels = c("with non-As", "blank", "total"),
      guide = ggplot2::guide_legend(reverse = TRUE)
    ) +
    ggplot2::scale_x_discrete(
      breaks = main_metrics$source,
      labels = main_metrics$label
    ) +
    ggplot2::coord_flip() +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    ) +
    ggplot2::labs(title = "Read categories", tag = "A")

  ## residue freq per read:
  residue_counts <- ggplot2::ggplot(
    data = cgu_metrics,
    ggplot2::aes(x = forcats::fct_rev(source), y = counts, fill = source)
  ) +
    ggplot2::geom_bar(stat = "identity") +
    ggplot2::scale_fill_manual(
      values = active_cgu_palette,
      labels = active_cgu_labels
    ) +
    ggplot2::theme_bw() +
    ggplot2::scale_x_discrete(
      breaks = cgu_metrics$source,
      labels = cgu_metrics$label
    ) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    ) +
    ggplot2::labs(title = "Non-A residues", tag = "B") +
    ggplot2::coord_flip()

  # distribution plot:
  distrib_plot <- ninetails::plot_tail_distribution(
    input_data = tail_distribution_data,
    variable_to_plot = "polya_length",
    max_length = max_length,
    ndensity = F,
    title = F,
    grouping_factor = "type"
  ) +
    ggplot2::scale_color_manual(
      values = c("#ff6600", "#174e73", "#00aad4"),
      labels = c("with non-As", "total", "blank")
    ) +
    ggplot2::labs(
      title = "Distribution of lengths of poly(A) tails",
      color = "read type",
      tag = "C"
    ) +
    ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    )

  # NORMALIZED PLOT
  binned_length_pos <- ggplot2::ggplot(
    input_residue_data,
    ggplot2::aes(
      y = ygreki / group_count,
      x = binned_lengths,
      fill = prediction
    )
  ) +
    ggplot2::geom_col(stat = "identity", position = "stack") +
    ggplot2::facet_wrap(~prediction, ncol = 1) +
    ggplot2::scale_fill_manual(values = c("#3a424f", "#50a675", "#b0bdd4")) +
    ggplot2::scale_x_continuous(limits = c(0, max_length)) +
    ggplot2::labs(
      title = "Distribution of non-A residues in poly(A) tails (normalized)",
      subtitle = paste0(
        "Positions were binned every 5 nucleotides (",
        subtitle_info,
        ")"
      ),
      y = "normalized non-A frequency",
      x = "poly(A) length",
      tag = "D",
      fill = "non-A residue"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    ) +
    ggplot2::scale_y_continuous()

  rel_density_plot <- ggplot2::ggplot(
    data = input_residue_data,
    ggplot2::aes(
      x = forcats::fct_rev(prediction),
      y = est_nonA_pos,
      fill = prediction
    )
  )

  # relative density plot (fisheye + rug):
  rel_density_plot <- rel_density_plot +
    ggdist::stat_halfeye(
      adjust = .5,
      width = .6,
      .width = 0,
      justification = -.1,
      point_colour = NA
    ) +
    # Rug-like point layer using base ggplot2 (replaces gghalves::geom_half_point
    # which has compatibility issues with ggplot2 >= 3.4.0)
    ggplot2::geom_point(
      shape = 124,
      size = 6,
      alpha = .3,
      color = "#1d2e3b",
      position = ggplot2::position_nudge(x = -0.15),
      show.legend = FALSE
    ) +
    ggplot2::theme_bw() +
    ggplot2::coord_flip(xlim = c(1.2, NA), clip = "off") +
    ggplot2::scale_fill_manual(values = c("#3a424f", "#50a675", "#b0bdd4")) +
    ggplot2::scale_y_continuous(limits = c(0, max_length)) +
    ggplot2::scale_x_discrete(
      breaks = input_residue_data$prediction,
      labels = input_residue_data$label
    ) +
    ggplot2::labs(
      title = "Distribution of non-A residues in poly(A) tails (raw positions)",
      subtitle = paste0(subtitle_info),
      y = "estimated position in poly(A) tail",
      x = "residue",
      tag = "E",
      fill = "non-A residue"
    ) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    )

  # ADD OPTIONS TO PLOTS
  ##############################################################################

  if (type == "default") {
    #distribution plot
    distrib_plot <- distrib_plot
  } else if (type == "moderna") {
    #distribution plot
    distrib_plot <- distrib_plot +
      ggplot2::geom_vline(
        xintercept = 100,
        color = "red",
        size = 5,
        alpha = 0.2
      ) +
      ggplot2::labs(caption = "default Moderna pentamer position marked in red")

    rel_density_plot <- rel_density_plot +
      ggplot2::geom_hline(
        yintercept = 100,
        color = "red",
        size = 5,
        alpha = 0.2
      ) +
      ggplot2::labs(caption = "default Moderna pentamer position marked in red")
  } else {
    stop(
      "Unknown type of data defined. Please provide correct parameter",
      .call = FALSE
    )
  }

  # FINAL ASSEMBLY OF PLOT PANELS
  ##############################################################################

  # layout for patchwork
  design = "
  AB
  CC
  DD
  EE
  "

  #in ggplot2 >= 4.0.0, + is now S7-based, and patchwork no longer hijacks it
  # the same way unless explicitly attached
  final <- patchwork::wrap_plots(
    general_read_categories,
    residue_counts,
    distrib_plot,
    binned_length_pos,
    rel_density_plot,
    design = design,
    heights = c(2, 4, 7, 7)
  )


  return(final)
}
