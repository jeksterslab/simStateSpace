#' Simulate Set Point Vectors
#' from the Multivariate Normal Distribution
#'
#' This function simulates random set point vectors
#' from the multivariate normal distribution.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param mu Numeric vector.
#'   Set point (\eqn{\boldsymbol{\mu}}).
#' @param vcov_mu_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_mu))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\boldsymbol{\mu}}.
#' @return Returns a list of random set point vectors.
#'
#' @examples
#' n <- 10
#' mu <- c(0, 0, 0)
#' vcov_mu_l <- t(chol(0.001 * diag(3)))
#' SimMuN(n = n, mu = mu, vcov_mu_l = vcov_mu_l)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimMuN <- function(n, mu, vcov_mu_l) {
  .CheckCount(x = n, name = "n")
  .CheckVector(x = mu, name = "mu")
  .CheckMatrix(
    x = vcov_mu_l,
    name = "vcov_mu_l",
    nrow = length(x = mu),
    ncol = length(x = mu)
  )
  .SimMVN(
    n = n,
    mu = mu,
    sigma_l = vcov_mu_l
  )
}
