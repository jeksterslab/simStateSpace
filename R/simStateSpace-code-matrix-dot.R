#' A Matrix as Code
#'
#' Writes a call to `matrix()` with one line per row.
#'
#' @param x Character matrix. The elements as code.
#' @param indent Integer. Spaces before the lines after the first.
#'
#' @return Returns a character string.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' cat(.CodeMatrix(x = matrix(c("1", "0", "0", "1"), nrow = 2)))
#'
#' @noRd
.CodeMatrix <- function(x,
                        indent = 2) {
  pad <- strrep(x = " ", times = indent)
  rows <- apply(
    X = x,
    MARGIN = 1,
    FUN = paste,
    collapse = ", "
  )
  paste0(
    "matrix(\n",
    pad,
    "  data = c(\n",
    paste0(pad, "    ", rows, collapse = ",\n"),
    "\n",
    pad,
    "  ),\n",
    pad,
    "  nrow = ",
    nrow(x = x),
    ",\n",
    pad,
    "  byrow = TRUE\n",
    pad,
    ")"
  )
}
