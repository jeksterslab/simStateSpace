#' Check that the Code Does Not Overwrite the Data
#'
#' The code that [SSM2Lavaan()], [SSM2OpenMx()], and [SSM2Dynr()] write
#' assigns objects (for example, `model` and `fit`)
#' and has functions with arguments.
#' A data frame with one of these names would be overwritten or hidden.
#'
#' @param code Character string. The code.
#' @param data Character string. The name of the data frame.
#'
#' @return Returns `code`; stops when the code uses the name `data`
#'   for another object.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckCodeData(code = "fit <- f(data = y)", data = "y")
#'
#' @noRd
.CheckCodeData <- function(code,
                           data) {
  Names <- function(expr) {
    out <- character(length = 0)
    if (is.call(x = expr)) {
      if (identical(x = expr[[1]], y = as.name(x = "<-"))) {
        out <- as.character(x = expr[[2]])
      }
      if (identical(x = expr[[1]], y = as.name(x = "function"))) {
        out <- names(x = expr[[2]])
      }
      parts <- as.list(x = expr)
      out <- c(
        out,
        unlist(x = lapply(X = parts[-1], FUN = Names))
      )
    }
    out
  }
  used <- unlist(
    x = lapply(
      X = as.list(x = parse(text = code, keep.source = FALSE)),
      FUN = Names
    )
  )
  if (data %in% used) {
    stop(
      "`data` cannot be \"",
      data,
      "\": the code uses this name for another object.",
      call. = FALSE
    )
  }
  code
}
