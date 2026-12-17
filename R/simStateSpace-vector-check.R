#' Check a Numeric Vector
#'
#' The vector must be numeric and finite, with the length given.
#' A matrix with one column is a vector.
#'
#' @param x The argument.
#' @param name Character string. The name of the argument, for the message.
#' @param length Integer or `NULL`. The length; `NULL` for any.
#'
#' @return Returns `NULL` invisibly; stops at an invalid argument.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckVector(x = c(0, 0), name = "alpha", length = 2)
#'
#' @noRd
.CheckVector <- function(x,
                         name,
                         length = NULL) {
  if (!is.numeric(x = x) || length(x = x) == 0L) {
    stop("`", name, "` must be a numeric vector.", call. = FALSE)
  }
  if (!all(is.finite(x = x))) {
    stop("`", name, "` must contain only finite values.", call. = FALSE)
  }
  if (!is.null(x = length) && length(x = x) != length) {
    stop(
      "`",
      name,
      "` must be a numeric vector of length ",
      length,
      ".",
      call. = FALSE
    )
  }
  invisible(x = NULL)
}
