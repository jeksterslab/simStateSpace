#' Is a Value Missing?
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns `TRUE` unless `x` is one finite number.
#'
#' @param x Value to check.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.IsMissingValue <- function(x) {
  is.null(x = x) ||
    length(x = x) != 1L ||
    !is.numeric(x = x) ||
    !is.finite(x = x)
}
