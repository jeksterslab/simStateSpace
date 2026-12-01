#' Format Number
#'
#' Rounds and formats a number for the text,
#' for example in `\rinline{}`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a character vector of formatted numbers.
#'
#' @param x Numeric.
#' @param digits Integer.
#'   Decimal places.
#' @param nozero Logical.
#'   If `TRUE`, no leading zeroes before the decimal point.
#' @param big Character string.
#'   Thousands separator: `"none"` (`75404`), `"text"` (`75,404`),
#'   or `"math"` (`1{,}746.21`, for use inside math).
#' @param missing Character string.
#'   Returned for `NULL`, and for each element that is not finite.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.FormatNum <- function(x,
                       digits = 2,
                       nozero = TRUE,
                       big = c("none", "text", "math"),
                       missing = "NA") {
  big <- match.arg(arg = big)
  if (is.null(x = x) || length(x = x) == 0L) {
    missing
  } else {
    ok <- is.finite(x = x)
    y <- rep(x = missing, times = length(x = x))
    # adding zero turns a value that rounds to -0 into 0
    rounded <- round(x = x[ok], digits = digits) + 0
    y[ok] <- formatC(
      x = rounded,
      format = "f",
      digits = digits,
      big.mark = switch(
        EXPR = big,
        none = "",
        text = ",",
        math = "{,}"
      )
    )
    if (nozero) {
      y[ok] <- sub(
        pattern = "^(-?)0\\.",
        replacement = "\\1.",
        x = y[ok]
      )
    }
    y
  }
}
