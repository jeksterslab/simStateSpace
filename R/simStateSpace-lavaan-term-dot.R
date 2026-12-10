#' One Term of lavaan Syntax
#'
#' @param par Result of `.FitPar()`.
#' @param i,j Integers. The element.
#' @param rhs Character string. The variable on the right-hand side.
#' @param suffix Character string. Added to the label.
#'
#' @return Returns `label * rhs + start(value) * rhs` for a free element
#'   and `value * rhs` for a fixed one.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .LavaanTerm(
#'   par = .FitPar(values = diag(2), name = "beta"),
#'   i = 1,
#'   j = 1,
#'   rhs = "within_1_0"
#' )
#'
#' @noRd
.LavaanTerm <- function(par,
                        i,
                        j,
                        rhs,
                        suffix = "") {
  label <- par$labels[i, j]
  value <- .CodeNum(values = par$values[i, j], labels = label)
  if (is.na(x = label)) {
    paste0(value, " * ", rhs)
  } else {
    paste0(
      label,
      suffix,
      " * ",
      rhs,
      " + start(",
      value,
      ") * ",
      rhs
    )
  }
}
