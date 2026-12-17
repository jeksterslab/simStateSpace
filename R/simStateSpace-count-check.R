#' Check a Positive Integer
#'
#' The number of replications or iterations.
#'
#' @param x The argument.
#' @param name Character string. The name of the argument, for the message.
#'
#' @return Returns `NULL` invisibly; stops at an invalid argument.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckCount(x = 5, name = "n")
#'
#' @noRd
.CheckCount <- function(x,
                        name) {
  ok <- is.numeric(x = x) && length(x = x) == 1L && is.finite(x = x) &&
    x >= 1 && x == round(x = x)
  if (!ok) {
    stop("`", name, "` must be a positive integer.", call. = FALSE)
  }
  invisible(x = NULL)
}
