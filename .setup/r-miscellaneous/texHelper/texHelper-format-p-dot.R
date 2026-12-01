#' Format a p Value With Its Relation
#'
#' For `$p \rinline{.FormatP(p = p)}$`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a character string, for example `"= .035"` or `"< .001"`.
#'
#' @param p Numeric.
#'   p value.
#' @param digits Integer.
#'   Decimal places.
#' @param missing Character string.
#'   Returned when `p` is not one finite number.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.FormatP <- function(p,
                     digits = 3,
                     missing = "NA") {
  if (.IsMissingValue(x = p)) {
    missing
  } else if (p < 10^(-digits)) {
    paste0("< ", .FormatNum(x = 10^(-digits), digits = digits))
  } else {
    paste0("= ", .FormatNum(x = p, digits = digits))
  }
}
