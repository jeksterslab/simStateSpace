#' Simulate Diagonal Covariance Matrices
#' from the Multivariate Normal Distribution
#'
#' This function simulates random diagonal covariance matrices
#' from the multivariate normal distribution.
#' The function ensures that the generated covariance matrices
#' are positive definite
#' (a variance below `1e-8` is set to `1e-8`).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param sigma_diag Numeric vector.
#'   The diagonal elements (variances)
#'   of the covariance matrix
#'   (\eqn{\boldsymbol{\Sigma}}).
#' @param vcov_sigma_diag_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_sigma_diag))`)
#'   of the sampling variance-covariance matrix of
#'   the diagonal elements of \eqn{\boldsymbol{\Sigma}}.
#' @return Returns a list of random diagonal covariance matrices.
#'
#' @examples
#' n <- 10
#' sigma_diag <- c(1, 1, 1)
#' vcov_sigma_diag_l <- t(chol(0.001 * diag(3)))
#' SimCovDiagN(
#'   n = n,
#'   sigma_diag = sigma_diag,
#'   vcov_sigma_diag_l = vcov_sigma_diag_l
#' )
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimCovDiagN <- function(n,
                        sigma_diag,
                        vcov_sigma_diag_l) {
  .CheckCount(x = n, name = "n")
  .CheckVector(x = sigma_diag, name = "sigma_diag")
  p <- length(x = sigma_diag)
  .CheckMatrix(
    x = vcov_sigma_diag_l,
    name = "vcov_sigma_diag_l",
    nrow = p,
    ncol = p
  )
  .SimCovDiagN(
    n = n,
    sigma_diag = sigma_diag,
    vcov_sigma_diag_l = vcov_sigma_diag_l
  )
}
