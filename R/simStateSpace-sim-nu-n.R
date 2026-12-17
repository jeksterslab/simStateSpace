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
#' @param nu Numeric vector.
#'   Intercept (\eqn{\boldsymbol{\nu}}).
#' @param vcov_nu_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_nu))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\boldsymbol{\nu}}.
#' @return Returns a list of random intercept vectors.
#'
#' @examples
#' n <- 10
#' nu <- c(0, 0, 0)
#' vcov_nu_l <- t(chol(0.001 * diag(3)))
#' SimNuN(n = n, nu = nu, vcov_nu_l = vcov_nu_l)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimNuN <- function(n, nu, vcov_nu_l) {
  .CheckCount(x = n, name = "n")
  .CheckVector(x = nu, name = "nu")
  .CheckMatrix(
    x = vcov_nu_l,
    name = "vcov_nu_l",
    nrow = length(x = nu),
    ncol = length(x = nu)
  )
  .SimMVN(
    n = n,
    mu = nu,
    sigma_l = vcov_nu_l
  )
}
