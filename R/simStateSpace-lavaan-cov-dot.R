#' Covariance Matrix in lavaan Syntax
#'
#' Writes the variances, the free covariances,
#' and the fixed covariances that are not zero.
#' Covariances fixed at zero are not written:
#' `lavaan::lavaan()` adds none.
#'
#' @param par Result of `.FitPar()` with `cov = TRUE`.
#' @param vars Character vector. The variables.
#' @param suffix Character string. Added to the labels.
#'
#' @return Returns a character vector, one element per line.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .LavaanCov(
#'   par = .FitPar(values = diag(2), name = "psi", cov = TRUE),
#'   vars = c("within_1_1", "within_2_1")
#' )
#'
#' @noRd
.LavaanCov <- function(par,
                       vars,
                       suffix = "") {
  out <- character(length = 0)
  for (j in seq_along(along.with = vars)) {
    for (i in j:length(x = vars)) {
      if (
        i == j || !is.na(x = par$labels[i, j]) || par$values[i, j] != 0
      ) {
        out <- c(
          out,
          paste0(
            vars[i],
            " ~~ ",
            .LavaanTerm(
              par = par,
              i = i,
              j = j,
              rhs = vars[j],
              suffix = suffix
            )
          )
        )
      }
    }
  }
  out
}
