#' Check a Number
#'
#' One number, not missing; infinite values are allowed unless excluded by
#' `above`, `least`, or `finite`.
#'
#' @param x The argument.
#' @param name Character string. The name of the argument, for the message.
#' @param above Number. `x` must be greater than `above`.
#' @param least Number. `x` must be at least `least`.
#' @param finite Logical. If `TRUE`, `x` must be finite.
#'
#' @return Returns `NULL` invisibly; stops at an invalid argument.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckNumber(x = 0.98, name = "margin", above = 0)
#'
#' @noRd
.CheckNumber <- function(x,
                         name,
                         above = NULL,
                         least = NULL,
                         finite = FALSE) {
  if (!is.numeric(x = x) || length(x = x) != 1L || is.na(x = x)) {
    stop("`", name, "` must be a number.", call. = FALSE)
  }
  if (finite && !is.finite(x = x)) {
    stop("`", name, "` must be finite.", call. = FALSE)
  }
  if (!is.null(x = above) && x <= above) {
    stop("`", name, "` must be greater than ", above, ".", call. = FALSE)
  }
  if (!is.null(x = least) && x < least) {
    stop("`", name, "` must be at least ", least, ".", call. = FALSE)
  }
  invisible(x = NULL)
}
