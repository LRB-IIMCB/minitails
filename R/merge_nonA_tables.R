#' Merges ninetails tabular outputs (read classes and nonadenosine residue
#' data) to produce one concise table.
#'
#' Combines the \code{read_classes} and \code{nonadenosine_residues} data
#' frames into a single wide-format tibble with one row per read. The
#' \code{prediction} column from the residue data is spread into three
#' columns (\code{prediction_C}, \code{prediction_G}, \code{prediction_U})
#' via \code{\link{spread_nonA_residues}}, and a CIGAR-like
#' \code{nonA_residues} summary column is appended.
#'
#' @details
#' Unclassified reads are excluded before merging. The quality-tag filter
#' behaviour depends on the pipeline that produced the input data:
#'
#' \strong{Guppy/nanopolish pipeline} (character \code{qc_tag}):
#' The \code{pass_only} parameter controls filtering. When \code{TRUE},
#' only reads tagged as \code{"PASS"} are retained. When \code{FALSE},
#' reads tagged as \code{"PASS"} or \code{"SUFFCLIP"} are retained.
#'
#' \strong{Dorado pipeline} (numeric \code{qc_tag}):
#' The \code{qc_tag} column contains MAPQ scores. Filtering is based on
#' mapping quality: only reads with \code{qc_tag > 0} are retained. The
#' \code{pass_only} parameter is ignored for numeric \code{qc_tag}.
#'
#' After the full join, any \code{NA} values in numeric columns are
#' replaced with 0.
#'
#' @section Pipeline Compatibility:
#' This function automatically detects whether data originates from the
#' legacy Guppy/nanopolish pipeline (character \code{qc_tag}) or the
#' Dorado pipeline (numeric \code{qc_tag}) and applies appropriate
#' filtering logic. Both \code{class_data} and \code{residue_data} must
#' originate from the same pipeline to ensure consistent \code{qc_tag}
#' types during the merge operation.
#'
#' @param class_data Data frame or tibble containing read_classes
#'   predictions produced by the ninetails pipeline. The \code{qc_tag}
#'   column may be character (Guppy/nanopolish: \code{"PASS"},
#'   \code{"SUFFCLIP"}, etc.) or numeric (Dorado: MAPQ score).
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions produced by the ninetails pipeline. The \code{qc_tag}
#'   column type must match that of \code{class_data}.
#'
#' @param pass_only Logical \code{[TRUE]}. Applies only when
#'   \code{qc_tag} is character (Guppy/nanopolish pipeline). If
#'   \code{TRUE}, only reads tagged as \code{"PASS"} are included. If
#'   \code{FALSE}, reads tagged as \code{"PASS"} or \code{"SUFFCLIP"}
#'   are included. \strong{Ignored when \code{qc_tag} is numeric}
#'   (Dorado pipeline), in which case MAPQ > 0 filtering is applied
#'   instead.
#'
#' @return A tibble with summarised information from both ninetails
#'   outputs: all columns from \code{class_data} plus
#'   \code{prediction_C}, \code{prediction_G}, \code{prediction_U}, and
#'   \code{nonA_residues}.
#'
#' @seealso \code{\link{spread_nonA_residues}} for the reshaping step,
#'   \code{\link{summarize_nonA}} for transcript-level summaries from the
#'   merged table,
#'   \code{\link{calculate_fisher}} for statistical testing on the merged
#'   table,
#'   \code{\link{read_class_single}} and \code{\link{read_residue_single}}
#'   for loading the input data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' # Guppy/nanopolish data (character qc_tag)
#' merged_tables <- ninetails::merge_nonA_tables(
#'   class_data = class_data,
#'   residue_data = residue_data,
#'   pass_only = TRUE)
#'
#' # Dorado data (numeric qc_tag) - pass_only is ignored
#' merged_tables <- ninetails::merge_nonA_tables(
#'   class_data = dorado_class_data,
#'   residue_data = dorado_residue_data,
#'   pass_only = TRUE)
#'
#' }
merge_nonA_tables <- function(class_data,
                              residue_data,
                              pass_only = TRUE) {

  # Assertions
  if (missing(class_data)) {
    stop(
      "A dataframe with class data is missing. Please provide a valid class_data argument",
      call. = FALSE
    )
  }
  if (missing(residue_data)) {
    stop(
      "A dataframe with non-A residue data is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }

  if (!is.data.frame(class_data) || nrow(class_data) == 0) {
    stop(
      "Empty data frame provided as an input (class_data). Please provide valid input"
    )
  }

  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input"
    )
  }

  assert_condition(
    is.logical(pass_only),
    "Please provide TRUE/FALSE values for pass_only parameter"
  )

  # Validate qc_tag column exists
  if (!"qc_tag" %in% colnames(class_data)) {
    stop(
      "Column 'qc_tag' is missing from class_data. Please provide valid ninetails output.",
      call. = FALSE
    )
  }

  # Drop all unclassified reads

  class_data <- class_data[!(class_data$class == "unclassified"), ]

  # Filter class_data according to qc_tag type

  # Character qc_tag: Guppy/nanopolish pipeline ("PASS", "SUFFCLIP", etc.)
  # Numeric qc_tag: Dorado pipeline (MAPQ score)
  if (is.character(class_data$qc_tag)) {
    # Guppy/nanopolish pipeline: filter by qc_tag category
    if (pass_only == TRUE) {
      class2 <- class_data[class_data$qc_tag == "PASS", ]
    } else {
      class2 <- class_data[class_data$qc_tag %in% c("PASS", "SUFFCLIP"), ]
    }
  } else if (is.numeric(class_data$qc_tag)) {
    # Dorado pipeline: filter by MAPQ > 0
    # pass_only parameter is ignored for numeric qc_tag
    class2 <- class_data[class_data$qc_tag > 0, ]
  } else {
    stop(
      paste0("Unexpected qc_tag type: ", class(class_data$qc_tag),
             ". Expected character (Guppy/nanopolish) or numeric (Dorado)."),
      call. = FALSE
    )
  }

  # Check if filtering resulted in empty data frame
  if (nrow(class2) == 0) {
    warning(
      "No reads passed quality filtering. Returning empty merged table.",
      call. = FALSE
    )
  }

  # Spread residue_data
  spread_table <- ninetails::spread_nonA_residues(residue_data)

  # Merge the data (spreaded residue + classes)
  # Join on all common columns
  merged_tables <- class2 %>% dplyr::full_join(spread_table)

  # Replace NA with 0 in numeric columns
  # tidyselect::where() issue solved as in

  # https://stackoverflow.com/questions/62459736/how-do-i-use-tidyselect-where-in-a-custom-package
  merged_nonA_tables <- merged_tables %>%
    dplyr::mutate(dplyr::across(
      tidyselect::vars_select_helpers$where(is.numeric),
      ~ ifelse(is.na(.), 0, .)
    ))

  return(merged_nonA_tables)
}
