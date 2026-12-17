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


################################################################################
# ADDITIONAL DATA PROCESSING HELPERS
################################################################################
#' Calculate the statistical mode of a numeric vector
#'
#' Computes the statistical mode (most frequent value) using one of two
#' methods. The \code{"density"} method (default) returns the mode from
#' the normalized kernel density estimate and always produces a single
#' value. The \code{"value"} method returns the actual most frequent
#' value(s) and may return multiple values for multimodal data.
#'
#' @section Acknowledgements:
#' Written based on the following Stack Overflow thread:
#' \url{https://stackoverflow.com/questions/2547402/how-to-find-the-statistical-mode}.
#' Special thanks to Chris and hugovdberg.
#'
#' @param x Numeric vector. Values to compute the mode for.
#'
#' @param method Character string. Which method to use for computing the
#'   statistical mode. Two options: \code{"density"} (default) for the
#'   kernel density estimate mode, or \code{"value"} for the actual most
#'   frequent value(s).
#'
#' @param na.rm Logical. Whether to remove \code{NA} values before
#'   computation. Default: \code{FALSE}.
#'
#' @return Numeric. The statistical mode of the input vector. Returns a
#'   single value when \code{method = "density"}, or one or more values
#'   when \code{method = "value"} (for multimodal data).
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#'
#' test1 <- c(rep(2, 5), rep(3, 4), rep(1, 4), rep(8, 2))
#' test2 <- c(rep(2, 5), rep(3, 4), rep(1, 4), rep(8, 5))
#'
#' result <- minitails:::get_mode(x = test1, method = "value")
#' print(result)
#'
#' }
#'
get_mode <- function(x, method = "density", na.rm = FALSE) {
  # assertions
  assert_condition(
    is.numeric(x),
    "Provided vector must be numeric. Please provide a valid argument."
  )

  x <- unlist(x)
  if (na.rm) {
    x <- x[!is.na(x)]
  }

  if (method %in% c("value", "density", "") | is.na(method)) {
    # Return actual mode (from the real values in dataset)
    if (method %in% c("density", "")) {
      # Return density mode for normalized data - only for numeric!)
      d <- stats::density(x)
      return(d$x[d$y == max(d$y)])
      #return(modeest::mlv(x,na.rm=TRUE,method="parzen", abc=T)) #in some cases this method produces "weird" output
    } else if (method %in% c("value")) {
      uniqx <- unique(x)
      n <- length(uniqx)
      freqx <- tabulate(match(x, uniqx))
      modex <- freqx == max(freqx)
      return(uniqx[which(modex)])
    }
  } else {
    stop(
      "Wrong mode provided. Please provide either 'density' or 'value'",
      call. = FALSE
    )
  }
}

#' Correct read class labels for backward compatibility
#'
#' Resolves naming convention changes between pre-release and current
#' versions of ninetails. Previously, read classes were labeled
#' \code{"modified"}, \code{"unmodified"}, and \code{"unclassified"}.
#' These have been changed to \code{"decorated"}, \code{"blank"}, and
#' \code{"unclassified"}, since the presence of non-A within a poly(A)
#' tail does not necessarily result from post-transcriptional modification;
#' it may be caused by semi-templated tails, polymerase slippage, or other
#' mechanisms.
#'
#' @param df Data frame. Ninetails read classification results
#'   (\code{class_data}) or the output of \code{\link{merge_nonA_tables}}.
#'   Must contain a \code{class} column.
#'
#' @return Data frame with corrected class labels in the \code{class} column.
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#'
#' class_data <- minitails:::correct_labels(class_data)
#'
#' }
#'
correct_labels <- function(df) {
  assert_condition(
    is.data.frame(df),
    "Provided input must be dataframe. Please provide a valid argument."
  )

  if ("class" %in% colnames(df)) {
    df$class <- ifelse(
      df$class == "modified",    "decorated",
      ifelse(
        df$class == "unmodified", "blank",
        df$class  # "blank", "decorated", "unclassified" pass through unchanged
      )
    )
  }

  return(df)
}

