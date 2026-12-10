#' Names as Code
#'
#' @param x Character vector.
#'
#' @return Returns a character string, for example `c("y1", "y2")`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CodeNames(x = c("y1", "y2"))
#'
#' @noRd
.CodeNames <- function(x) {
  paste0("c(", paste0("\"", x, "\"", collapse = ", "), ")")
}
