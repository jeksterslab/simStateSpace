#' Write a Count in Words
#'
#' APA style writes whole numbers below 10 in words.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a character string, for example `"five"` or `"1,474"`.
#'
#' @param n Numeric.
#'   Count.
#' @param capital Logical.
#'   If `TRUE`, the first letter is upper case (start of a sentence).
#' @param missing Character string.
#'   Returned when `n` is not one finite number.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.NumberWords <- function(n,
                         capital = FALSE,
                         missing = "NA") {
  if (.IsMissingValue(x = n)) {
    missing
  } else {
    words <- c(
      "zero", "one", "two", "three", "four",
      "five", "six", "seven", "eight", "nine"
    )
    y <- if (n >= 0 && n <= 9 && n == round(x = n)) {
      words[n + 1]
    } else {
      format(x = n, big.mark = ",")
    }
    if (capital) {
      y <- paste0(
        toupper(x = substr(x = y, start = 1, stop = 1)),
        substring(text = y, first = 2)
      )
    }
    y
  }
}
