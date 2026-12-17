#' Simulate Intercept Vectors
#' in a Discrete-Time Vector Autoregressive Model
#' from the Multivariate Normal Distribution
#'
#' This function simulates random intercept vectors
#' in a discrete-time vector autoregressive model
#' from the multivariate normal distribution.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param alpha Numeric vector.
#'   Intercept (\eqn{\boldsymbol{\alpha}}).
#' @param vcov_alpha_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_alpha))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\boldsymbol{\alpha}}.
#' @return Returns a list of random intercept vectors.
#'
#' @examples
#' n <- 10
#' alpha <- c(0, 0, 0)
#' vcov_alpha_l <- t(chol(0.001 * diag(3)))
#' SimAlphaN(n = n, alpha = alpha, vcov_alpha_l = vcov_alpha_l)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimAlphaN <- function(n, alpha, vcov_alpha_l) {
  .CheckCount(x = n, name = "n")
  .CheckVector(x = alpha, name = "alpha")
  .CheckMatrix(
    x = vcov_alpha_l,
    name = "vcov_alpha_l",
    nrow = length(x = alpha),
    ncol = length(x = alpha)
  )
  .SimMVN(
    n = n,
    mu = alpha,
    sigma_l = vcov_alpha_l
  )
}
