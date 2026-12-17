#' Check the Generating Covariance Matrix of `SSMPseudoTrue()`
#'
#' The discrepancy needs the log determinant of the covariance matrix,
#' so the matrix must be positive definite.
#' The check uses the correlation matrix,
#' so that it does not depend on the scales of the variables.
#'
#' @param cov Numeric matrix. The implied wide-format covariance matrix.
#' @param tol Numeric.
#'   The smallest eigenvalue of the correlation matrix must be above `tol`.
#'
#' @return Returns `NULL` invisibly;
#'   stops when `cov` is not positive definite.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckPseudoTrueTarget(cov = diag(2))
#'
#' @noRd
.CheckPseudoTrueTarget <- function(cov,
                                   tol = 1e-12) {
  ok <- all(is.finite(x = cov)) && all(diag(x = cov) > 0)
  if (ok) {
    values <- eigen(
      x = stats::cov2cor(V = cov),
      symmetric = TRUE,
      only.values = TRUE
    )$values
    ok <- min(values) > tol
  }
  if (!ok) {
    stop(
      paste0(
        "The covariance matrix of the observed variables implied by `x`",
        " is not positive definite, so the discrepancy is not defined."
      )
    )
  }
  invisible(x = NULL)
}
