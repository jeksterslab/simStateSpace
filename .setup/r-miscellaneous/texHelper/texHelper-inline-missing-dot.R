#' Inline Values When the Results Are Absent
#'
#' A values chunk reads the results and calls
#' `.InlineMissing(values = values)`.
#' When the results are absent
#' (for example, held back from the public repository),
#' every `\rinline{}` prints `text`, so that the document still compiles
#' and the missing values are visible.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns the previous hooks invisibly when `values` is `NULL`
#'   (from `knitr::knit_hooks$set()`), `NULL` invisibly otherwise.
#'
#' @param values The results read by the values chunk; `NULL` when absent.
#' @param text Character string.
#'   Printed for every inline value when `values` is `NULL`.
#'
#' @family Format Functions
#' @keywords texHelper format internal
#' @noRd
.InlineMissing <- function(values,
                           text = "??") {
  if (is.null(x = values)) {
    invisible(
      x = knitr::knit_hooks$set(
        evaluate.inline = function(code, envir) {
          text
        }
      )
    )
  } else {
    invisible(x = NULL)
  }
}
