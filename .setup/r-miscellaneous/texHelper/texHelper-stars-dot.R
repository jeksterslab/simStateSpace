#' Significance Stars
#'
#' One star below .05, two below .01, three below .001; for use inside math.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a character string, for example `"^{\\ast\\ast}"`, or `""`.
#'
#' @param p Numeric.
#'   Two-sided p value.
#' @param missing Character string.
#'   Returned when `p` is not one finite number.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.Stars <- function(p,
                   missing = "") {
  if (.IsMissingValue(x = p)) {
    missing
  } else {
    n <- sum(p < c(0.05, 0.01, 0.001))
    if (n == 0) {
      ""
    } else {
      paste0("^{", strrep(x = "\\ast", times = n), "}")
    }
  }
}
