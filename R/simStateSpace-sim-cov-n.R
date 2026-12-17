#' Simulate Covariance Matrices
#' from the Multivariate Normal Distribution
#'
#' This function simulates random covariance matrices
#' from the multivariate normal distribution.
#' The function ensures that the generated covariance matrices
#' are positive definite
#' (an eigenvalue below `1e-8` is set to `1e-8`).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param sigma Numeric matrix.
#'   The covariance matrix
#'   (\eqn{\boldsymbol{\Sigma}}).
#' @param vcov_sigma_vech_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_sigma_vech))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\operatorname{vech} \left( \boldsymbol{\Sigma} \right)}.
#' @return Returns a list of random covariance matrices.
#'
#' @examples
#' n <- 10
#' sigma <- matrix(
#'   data = c(
#'     1.0, 0.5, 0.3,
#'     0.5, 1.0, 0.4,
#'     0.3, 0.4, 1.0
#'   ),
#'   nrow = 3
#' )
#' vcov_sigma_vech_l <- t(
#'   chol(
#'     0.001 * diag(3 * (3 + 1) / 2)
#'   )
#' )
#' SimCovN(
#'   n = n,
#'   sigma = sigma,
#'   vcov_sigma_vech_l = vcov_sigma_vech_l
#' )
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimCovN <- function(n,
                    sigma,
                    vcov_sigma_vech_l) {
  .CheckCount(x = n, name = "n")
  .CheckMatrix(x = sigma, name = "sigma", square = TRUE)
  q <- nrow(x = sigma) * (nrow(x = sigma) + 1) / 2
  .CheckMatrix(
    x = vcov_sigma_vech_l,
    name = "vcov_sigma_vech_l",
    nrow = q,
    ncol = q
  )
  .SimCovN(
    n = n,
    sigma = sigma,
    vcov_sigma_vech_l = vcov_sigma_vech_l
  )
}
