#' Format a Confidence Interval
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a character string, for example `"[-.066, -.002]"`.
#'
#' @param lower Numeric.
#'   Lower limit.
#' @param upper Numeric.
#'   Upper limit.
#' @param digits Integer.
#'   Decimal places.
#' @param nozero Logical.
#'   If `TRUE`, no leading zeroes before the decimal point.
#' @param missing Character string.
#'   Returned for a limit that is not one finite number.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.FormatCi <- function(lower,
                      upper,
                      digits = 2,
                      nozero = TRUE,
                      missing = "NA") {
  paste0(
    "[",
    .FormatNum(x = lower, digits = digits, nozero = nozero, missing = missing),
    ", ",
    .FormatNum(x = upper, digits = digits, nozero = nozero, missing = missing),
    "]"
  )
}
