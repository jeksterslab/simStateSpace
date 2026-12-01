#' Significance Stars Padded to Three
#'
#' Like `.Stars()`, padded with `\phantom{}` to the width of three stars,
#' so that the entries of a table column align; for use inside math.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a character string,
#'   for example `"^{\\ast\\ast\\phantom{\\ast}}"`.
#'
#' @param p Numeric.
#'   Two-sided p value.
#' @param missing Character string.
#'   Returned when `p` is not one finite number.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.StarsPad <- function(p,
                      missing = "") {
  if (.IsMissingValue(x = p)) {
    missing
  } else {
    n <- sum(p < c(0.05, 0.01, 0.001))
    if (n == 0) {
      "\\phantom{^{\\ast\\ast\\ast}}"
    } else {
      pad <- if (n < 3) {
        paste0("\\phantom{", strrep(x = "\\ast", times = 3 - n), "}")
      } else {
        ""
      }
      paste0("^{", strrep(x = "\\ast", times = n), pad, "}")
    }
  }
}
