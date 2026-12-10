################################################################################
# ASSERTION HELPERS (base R replacements for checkmate/assertthat)
################################################################################
#' Assert condition is TRUE, stop with message if FALSE
#'
#' Base R replacement for assertthat::assert_that
#'
#' @param cond Logical condition to check
#' @param msg Error message if condition is FALSE
#'
#' @return Invisible TRUE if assertion passes
#' @keywords internal
#'
assert_condition <- function(cond, msg = "Assertion failed") {
  if (!isTRUE(cond)) {
    stop(msg, call. = FALSE)
  }
  invisible(TRUE)
}

#' Test if x is a single non-empty character string
#'
#' Base R replacement for checkmate::test_string
#'
#' @param x Object to test
#' @param min.chars Minimum number of characters (default 1)
#' @param null.ok Allow NULL? (default FALSE)
#'
#' @return TRUE if x is a valid string, FALSE otherwise
#' @keywords internal
#'
is_string <- function(x, min.chars = 1, null.ok = FALSE) {
  if (is.null(x)) {
    return(null.ok)
  }
  is.character(x) && length(x) == 1 && !is.na(x) && nchar(x) >= min.chars
}

#' Assert file exists with informative error
#'
#' Base R replacement for checkmate::assert_file_exists
#'
#' @param x File path to check
#' @param arg_name Optional argument name for clearer error message
#'
#' @return Invisible TRUE if file exists
#' @keywords internal
#'
assert_file_exists <- function(x, arg_name = NULL) {
  if (!file.exists(x)) {
    if (is.null(arg_name)) {
      stop("File does not exist: ", x, call. = FALSE)
    } else {
      stop(arg_name, " file does not exist: ", x, call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Assert directory exists with informative error
#'
#' @param x Directory path to check
#' @param arg_name Optional argument name for clearer error message
#'
#' @return Invisible TRUE if directory exists
#' @keywords internal
#'
assert_dir_exists <- function(x, arg_name = NULL) {
  if (!dir.exists(x)) {
    if (is.null(arg_name)) {
      stop("Directory does not exist: ", x, call. = FALSE)
    } else {
      stop(arg_name, " directory does not exist: ", x, call. = FALSE)
    }
  }
  invisible(TRUE)
}


#' Check for no NA values
#'
#' Base R replacement for assertthat::noNA
#'
#' @param x Vector to check
#'
#' @return TRUE if no NA values present, FALSE otherwise
#' @keywords internal
#'
no_na <- function(x) {
  !anyNA(x)
}
