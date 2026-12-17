#' Simulate Intercept Vectors
#' in a Continuous-Time Vector Autoregressive Model
#' from the Multivariate Normal Distribution
#'
#' This function simulates random intercept vectors
#' in a continuous-time vector autoregressive model
#' from the multivariate normal distribution.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param iota Numeric vector.
#'   Intercept (\eqn{\boldsymbol{\iota}}).
#' @param vcov_iota_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_iota))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\boldsymbol{\iota}}.
#' @return Returns a list of random intercept vectors.
#'
#' @examples
#' n <- 10
#' iota <- c(0, 0, 0)
#' vcov_iota_l <- t(chol(0.001 * diag(3)))
#' SimIotaN(n = n, iota = iota, vcov_iota_l = vcov_iota_l)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimIotaN <- function(n, iota, vcov_iota_l) {
  .CheckCount(x = n, name = "n")
  .CheckVector(x = iota, name = "iota")
  .CheckMatrix(
    x = vcov_iota_l,
    name = "vcov_iota_l",
    nrow = length(x = iota),
    ncol = length(x = iota)
  )
  .SimMVN(
    n = n,
    mu = iota,
    sigma_l = vcov_iota_l
  )
}
