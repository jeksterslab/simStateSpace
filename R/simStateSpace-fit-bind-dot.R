#' Put Parameter Blocks in a Larger Matrix
#'
#' Places the blocks of `.FitPar()` in a matrix of fixed values.
#'
#' @param values Numeric matrix. Fixed values outside the blocks.
#' @param blocks List of lists with the elements
#'   `par` (result of `.FitPar()`), `row`, and `col`
#'   (the rows and columns of `values` that the block fills).
#'
#' @return Returns a list with the matrices `values` and `labels`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .FitBind(
#'   values = diag(3),
#'   blocks = list(
#'     list(par = .FitPar(diag(2), "beta"), row = 2:3, col = 2:3)
#'   )
#' )
#'
#' @noRd
.FitBind <- function(values,
                     blocks = list()) {
  values <- unname(obj = as.matrix(x = values))
  labels <- matrix(
    data = NA_character_,
    nrow = nrow(x = values),
    ncol = ncol(x = values)
  )
  for (i in blocks) {
    values[i$row, i$col] <- i$par$values
    labels[i$row, i$col] <- i$par$labels
  }
  list(
    values = values,
    labels = labels
  )
}
