#' Produces summary table of non-A occurrences within an analyzed dataset.
#'
#' Creates a per-transcript summary table with read counts, non-A residue
#' counts and hits, and poly(A) tail length statistics, grouped by
#' user-defined factors (e.g. sample, condition).
#'
#' @details
#' The distinction between \strong{counts} and \strong{hits}:
#' \itemize{
#'   \item \strong{counts} - number of reads containing at least one
#'     occurrence of a given non-A residue type.
#'   \item \strong{hits} - total number of occurrences of a given non-A
#'     residue type across all reads (a single read may contribute
#'     multiple hits).
#' }
#'
#' @param merged_nonA_tables Data frame or tibble. Output of
#'   \code{\link{merge_nonA_tables}}.
#'
#' @param summary_factors Character string or vector of strings. Column
#'   name(s) used for grouping (default: \code{"group"}).
#'
#' @param transcript_id_column Character string. Column containing the
#'   transcript identifier (default:
#'   \code{"ensembl_transcript_id_short"}, as added during data
#'   pre-processing; can be changed by the user).
#'
#' @return A tibble with one row per transcript per group, containing:
#' \describe{
#'   \item{polya_median}{Numeric. Median poly(A) tail length for the
#'     transcript.}
#'   \item{polya_mean}{Numeric. Mean poly(A) tail length for the
#'     transcript.}
#'   \item{counts_total}{Integer. Total number of reads mapped to the
#'     transcript.}
#'   \item{counts_blank}{Integer. Number of reads with no non-A
#'     residues.}
#'   \item{counts_nonA / hits_nonA}{Integer. Reads with any non-A /
#'     total non-A hits.}
#'   \item{counts_C / hits_C}{Integer. Reads with C / total C hits.}
#'   \item{counts_G / hits_G}{Integer. Reads with G / total G hits.}
#'   \item{counts_U / hits_U}{Integer. Reads with U / total U hits.}
#' }
#'
#' @seealso \code{\link{merge_nonA_tables}} for preparing the input,
#'   \code{\link{calculate_fisher}} for statistical testing on merged
#'   data,
#'   \code{\link{annotate_with_biomart}} for adding gene-level
#'   annotation.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' summarized <- ninetails::summarize_nonA(
#'   merged_nonA_tables = merged_nonA_tables,
#'   summary_factors = "group",
#'   transcript_id_column = "ensembl_transcript_id_short")
#'
#' }
summarize_nonA <- function(merged_nonA_tables,
                           summary_factors = c("group"),
                           transcript_id_column = c("ensembl_transcript_id_short")) {

  #Assertions
  if (missing(merged_nonA_tables)) {
    stop(
      "Ninetails' merged_nonA_tables output is missing. Please provide a valid merged_nonA_tables argument",
      call. = FALSE
    )
  }

  if (!is.data.frame(merged_nonA_tables) || nrow(merged_nonA_tables) == 0) {
    stop(
      "Empty data frame provided as an input (merged_nonA_tables). Please provide valid input"
    )
  }

  assert_condition(
    is.character(summary_factors),
    "Non-character argument is not alowed for `summary_factors`. Please provide either string or vector of strings"
  )
  assert_condition(
    all(summary_factors %in% colnames(merged_nonA_tables)),
    "Non-existent column name provided as the argument (summary_factors)"
  )

  # this function is slow; TODO: rethink the syntax
  # this syntax is slightly faster than without creating new variable according to microbenchmark
  nonA_data_summarized <- merged_nonA_tables %>%
    # drop all previous grouping vars
    dplyr::ungroup() %>%
    # count all nonA reads
    dplyr::mutate(
      sum_nonA = rowSums(dplyr::across(dplyr::starts_with('prediction_')))
    ) %>%
    # group by provided vars
    dplyr::group_by(
      !!!rlang::syms(c(transcript_id_column, summary_factors))
    ) %>%
    #provide summaries
    dplyr::summarise(
      polya_median = stats::median(polya_length), #add median polya length
      polya_mean = mean(polya_length), # add mean polya length
      counts_total = dplyr::n(), # add transcript count
      #summarize counts (number of reads with given non-A residues)
      #and hits (occurences of given residues)
      dplyr::across(
        c(sum_nonA, dplyr::starts_with("prediction_")),
        list(counts = ~ sum(.x != 0), hits = ~ sum(.x))
      ),
      .groups = 'drop'
    ) %>%
    # rename columns according to desired convention
    dplyr::rename_with(
      ~ stringr::str_replace(.x, '^\\w+_(\\w+)_(\\w+)', '\\2_\\1'),
      4:dplyr::last_col()
    )

  # add counts of blank reads - it has to be assigned to new var, because otherwise throws an error
  zeromod_summarized <- merged_nonA_tables %>%
    dplyr::ungroup() %>%
    dplyr::group_by(
      !!!rlang::syms(c(transcript_id_column, summary_factors))
    ) %>%
    dplyr::summarise(
      counts_blank = sum(dplyr::if_all(
        tidyselect::starts_with('prediction_'),
        ~ .x == 0
      )),
      .groups = 'drop'
    )

  nonA_data_summarized <- nonA_data_summarized %>%
    # add counts of blank reads - this syntax is because otherwise it throws an error
    # also: avoiding assigning new variable to temporary table
    dplyr::left_join(
      zeromod_summarized,
      by = c(transcript_id_column, summary_factors)
    ) %>%
    # move blank reads count near total counts - for table clarity
    dplyr::relocate(counts_blank, .after = counts_total)

  return(nonA_data_summarized)
}
