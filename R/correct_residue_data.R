#' Marks uncertain positions of non-A residues in ninetails output data.
#'
#' Annotates each non-A residue position with a quality flag
#' (\code{qc_pos}) indicating whether the position is likely genuine
#' (\code{"Y"}) or a potential nanopolish segmentation artefact
#' (\code{"N"}). The assessment is based on quantile thresholds of
#' poly(A) tail length, modal non-A position per transcript, and
#' optional species-specific whitelists of transcripts with A-rich
#' 3' UTRs.
#'
#' @details
#' Nanopolish segmentation can misidentify nucleotides from A-rich
#' 3' UTR regions as part of the poly(A) tail. For such transcripts, a
#' peak of non-A positions accumulates near the transcript body. This
#' function flags those positions as ambiguous using a combination of:
#' \itemize{
#'   \item The modal position of non-A residues per transcript.
#'   \item The 0.05 quantile of poly(A) tail lengths per transcript
#'     (segmentation error boundary).
#'   \item The 0.05 quantile of non-A positions per transcript and
#'     prediction type.
#'   \item Species-specific whitelists of transcripts with hybrid tails
#'     (3' UTRs with > 80\% A in the last 20 positions).
#' }
#'
#' @param class_data Data frame or tibble containing read_classes
#'   predictions from the ninetails pipeline.
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions from the ninetails pipeline.
#'
#' @param grouping_factor Character string or \code{NULL} (default). A
#'   grouping variable (e.g. \code{"sample_name"}, \code{"group"}).
#'
#' @param transcript_column Character string. Name of the column
#'   containing transcript identifiers (e.g.
#'   \code{"ensembl_transcript_id_short"}).
#'
#' @param ref Character string, character vector, or \code{NULL}
#'   (default). Whitelist of transcripts with hybrid tails. Built-in
#'   options:
#' \describe{
#'   \item{\code{"athaliana"}}{\emph{Arabidopsis thaliana}}
#'   \item{\code{"hsapiens"}}{\emph{Homo sapiens}}
#'   \item{\code{"mmusculus"}}{\emph{Mus musculus}}
#'   \item{\code{"scerevisiae"}}{\emph{Saccharomyces cerevisiae}}
#'   \item{\code{"celegans"}}{\emph{Caenorhabditis elegans}}
#'   \item{\code{"tbrucei"}}{\emph{Trypanosoma brucei}}
#' }
#'   A custom character vector of transcript IDs may also be provided.
#'   Must be consistent with the content of \code{transcript_column}.
#'
#' @return A tibble based on \code{residue_data} with the following
#'   additional columns:
#' \describe{
#'   \item{mode_pos}{Integer. Most frequent non-A position reported for
#'     the transcript.}
#'   \item{mode_len}{Integer. Most frequent tail length reported for the
#'     transcript.}
#'   \item{seg_err_quart}{Numeric. 0.05 quantile of tail length for the
#'     transcript.}
#'   \item{qc_pos}{Character. Quality flag: \code{"Y"} for likely
#'     genuine, \code{"N"} for ambiguous.}
#'   \item{pos_err_quart}{Numeric. 0.05 quantile of non-A position for
#'     the transcript and prediction type.}
#'   \item{count_nonA}{Integer. Number of non-A-containing reads for
#'     the transcript.}
#'   \item{count}{Integer. Total number of reads for the transcript.}
#' }
#'
#' @seealso \code{\link{correct_class_data}} for the companion function
#'   that reclassifies reads based on this output,
#'   \code{\link{reclassify_ninetails_data}} for the high-level wrapper,
#'   \code{\link{check_tails_guppy}} and \code{\link{create_outputs}} for
#'   the pipeline that produces the input data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' residue_data_edited <- ninetails::correct_residue_data(
#'   class_data = results[[1]],
#'   residue_data = results[[2]],
#'   transcript_column = "contig")
#'
#' }
#'
correct_residue_data <- function(class_data,
                                 residue_data,
                                 grouping_factor = NULL,
                                 transcript_column,
                                 ref = NULL) {

  # assertions
  if (missing(class_data)) {
    stop(
      "The class_data argument is missing. Please provide the valid class prediction dataframe.",
      call. = FALSE
    )
  }

  if (missing(residue_data)) {
    stop(
      "The residue_data argument is missing. Please provide the valid residue prediction dataframe.",
      call. = FALSE
    )
  }

  if (missing(transcript_column)) {
    stop(
      "The transcript_column argument is missing. Please provide the name of the column that stores the transcript IDs.",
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

  #prevent bugs
  class_data <- unique(class_data)
  residue_data <- unique(residue_data)

  if (is.null(grouping_factor)) {
    # mark positions located in first quantile of length (i.e. in close proximity to the transcript body;
    # those are ambiguous as they can arise as the segmentation artifacts inherited from nanopolish)
    class_data_filtered <- class_data %>%
      dplyr::group_by(!!rlang::sym(transcript_column)) %>%
      dplyr::mutate(
        seg_err_quart = stats::quantile(polya_length, probs = 0.05),
        mode_len = which.max(tabulate(polya_length)),
        count = dplyr::n()
      ) %>%
      dplyr::ungroup()

    # mark most frequent position of nonA residue; the mode will be then used to filter out positions
    # which are most likely artifacts
    residue_data_filtered <- residue_data %>%
      dplyr::group_by(!!rlang::sym(transcript_column), prediction) %>%
      dplyr::mutate(
        mode_pos = which.max(tabulate(est_nonA_pos)),
        pos_err_quart = stats::quantile(est_nonA_pos, probs = 0.05),
        count_nonA = dplyr::n()
      ) %>%
      dplyr::ungroup()
  } else {
    # add new columns to class data
    class_data_filtered <- class_data %>%
      dplyr::group_by(
        !!rlang::sym(grouping_factor),
        !!rlang::sym(transcript_column)
      ) %>%
      dplyr::mutate(
        seg_err_quart = stats::quantile(polya_length, probs = 0.05),
        mode_len = which.max(tabulate(polya_length)),
        count = dplyr::n()
      ) %>%
      dplyr::ungroup()

    # add new columns to residue data
    residue_data_filtered <- residue_data %>%
      dplyr::group_by(
        !!rlang::sym(grouping_factor),
        !!rlang::sym(transcript_column),
        prediction
      ) %>%
      dplyr::mutate(
        mode_pos = which.max(tabulate(est_nonA_pos)),
        pos_err_quart = stats::quantile(est_nonA_pos, probs = 0.05),
        count_nonA = dplyr::n()
      ) %>%
      dplyr::ungroup()
  }

  # load whitelists
  path_to_builtin_whitelists <- system.file(
    "extdata",
    "whitelists",
    "whitelist.RData",
    package = "ninetails"
  )
  load(path_to_builtin_whitelists)

  #whitelists
  if (identical(ref, "mmusculus")) {
    whitelist <- mouse_whitelist
  } else if (identical(ref, "hsapiens")) {
    whitelist <- human_whitelist
  } else if (identical(ref, "scerevisiae")) {
    whitelist <- saccer_whitelist
  } else if (identical(ref, "celegans")) {
    whitelist <- celegans_whitelist
  } else if (identical(ref, "athaliana")) {
    whitelist <- arabidopsis_whitelist
  } else if (identical(ref, "tbrucei")) {
    whitelist <- trypa_whitelist
  } else {
    whitelist <- ref
  }

  # merge the filtered data
  residue_data_edited <- residue_data_filtered %>%
    dplyr::left_join(class_data_filtered)
  # mark ambiguous positions
  residue_data_edited <- residue_data_edited %>%
    dplyr::mutate(
      qc_pos = dplyr::case_when(
        !!rlang::sym(transcript_column) %in% whitelist ~ "Y",
        count_nonA > 10 &
          (est_nonA_pos > mode_pos & mode_pos < pos_err_quart) ~ "Y",
        count_nonA > 10 &
          (est_nonA_pos > mode_pos & mode_pos > pos_err_quart) &
          est_nonA_pos - pos_err_quart > 4 ~ "Y",
        count_nonA > 10 & mode_pos > seg_err_quart ~ "Y",
        count_nonA > 10 &
          est_nonA_pos > pos_err_quart &
          est_nonA_pos > seg_err_quart ~ "Y",
        count_nonA < 10 & est_nonA_pos > seg_err_quart ~ "Y",
        count_nonA > 10 &
          polya_length < 50 &
          (est_nonA_pos / polya_length) * 100 < mode_len &
          est_nonA_pos > pos_err_quart &
          pos_err_quart > 10 ~ "Y",
        count < 10 & count_nonA < 10 ~ "Y",
        count_nonA < 10 ~ "Y",
        TRUE ~ "N"
      )
    )

  return(residue_data_edited)
}
