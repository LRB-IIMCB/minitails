
#' Reads multiple ninetails/vulNon-A read_classes outputs at once.
#'
#' Batch-loads any number of \code{read_classes} prediction files with a
#' single invocation, attaching sample-level metadata from the provided
#' \code{samples_table}. Each file is loaded via
#' \code{\link{read_class_single}} and the results are combined into a
#' single long-format tibble.
#'
#' @section Acknowledgements:
#' Function based on \code{read_polya_multiple} from the NanoTail package
#' by P. Krawczyk (smaegol):
#' \url{https://github.com/LRB-IIMCB/nanotail/}.
#'
#' @param samples_table Data frame or tibble containing sample metadata and
#'   file paths. Must have at least two columns:
#' \describe{
#'   \item{class_path}{Character. Path to the \code{read_classes}
#'     prediction file for each sample.}
#'   \item{sample_name}{Character/factor. Unique sample identifier.}
#' }
#'   Additional metadata columns (e.g. \code{group}, \code{condition})
#'   are preserved and propagated to the output.
#'
#' @param ... Additional parameters passed to
#'   \code{\link{read_class_single}} (currently accepts
#'   \code{sample_name}).
#'
#' @return A tibble containing read_classes data for all specified
#'   samples, with metadata from \code{samples_table} stored as
#'   additional columns.
#'
#' @seealso \code{\link{read_class_single}} for the per-file loader,
#'   \code{\link{read_residue_multiple}} for the analogous residue data
#'   loader,
#'   \code{\link{merge_nonA_tables}} for combining class and residue
#'   outputs.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' samples_table <- data.frame(
#'   class_path = c(path_1, path_2, path_3, path_4),
#'   sample_name = c("wt_1", "mut_1", "wt_2", "mut_2"),
#'   group = c("wt", "mut", "wt", "mut"))
#'
#' classes_data <- minitails::read_class_multiple(samples_table)
#'
#' }
read_class_multiple <- function(samples_table, ...) {

  if (missing(samples_table)) {
    stop("Samples table argument is missing", call. = FALSE)
  }

  if (!is.data.frame(samples_table) || nrow(samples_table) == 0) {
    stop(
      "Empty data frame provided as an input (samples_table). Please provide samples_table describing data to load"
    )
  }

  assert_condition(
    "class_path" %in% colnames(samples_table),
    "The samples_table should contain at least class_path and sample_name columns"
  )
  assert_condition(
    "sample_name" %in% colnames(samples_table),
    "The samples_table should contain at least class_path and sample_name columns"
  )

  samples_data <- samples_table %>%
    tibble::as_tibble() %>%
    dplyr::mutate_if(is.character, as.factor) %>%
    dplyr::mutate(class_path = as.character(class_path)) %>%
    dplyr::group_by(sample_name) %>%
    dplyr::mutate(
      class_contents = purrr::map(class_path, function(x) {
        minitails::read_class_single(x)
      })
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(-class_path)

  class_data <- tidyr::unnest(samples_data, cols = c(class_contents))

  return(class_data)
}
