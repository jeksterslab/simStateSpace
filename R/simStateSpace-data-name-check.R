#' Check the Name of the Data in the Code
#'
#' @param data Character string.
#'
#' @return Returns `NULL` invisibly; stops when `data` is not a name.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckDataName(data = "data")
#'
#' @noRd
.CheckDataName <- function(data) {
  valid <- is.character(x = data) && length(x = data) == 1L
  valid <- valid && identical(x = make.names(names = data), y = data)
  stopifnot(
    "`data` must be the name of a data frame (a character string)." = valid
  )
  invisible(x = NULL)
}
