#' Simulate Vectors
#' from the Multivariate Normal Distribution
#'
#' This function simulates random vectors
#' from the multivariate normal distribution.
#'
#' @details
#'   Each of the `n` vectors is generated as
#'   \deqn{
#'     \boldsymbol{x}_{r}
#'     =
#'     \boldsymbol{\mu}
#'     +
#'     \boldsymbol{L}
#'     \boldsymbol{z}_{r},
#'     \quad
#'     \mathrm{with}
#'     \quad
#'     \boldsymbol{z}_{r}
#'     \sim
#'     \mathcal{N}
#'     \left(
#'     \boldsymbol{0},
#'     \boldsymbol{I}
#'     \right)
#'   }
#'   for \eqn{r = 1, \dots, n},
#'   where \eqn{\boldsymbol{L}} is `sigma_l`,
#'   the lower triangular Cholesky factor of
#'   \eqn{\boldsymbol{\Sigma} = \boldsymbol{L} \boldsymbol{L}^{\prime}},
#'   so that
#'   \eqn{
#'     \boldsymbol{x}_{r}
#'     \sim
#'     \mathcal{N}
#'     \left(
#'     \boldsymbol{\mu},
#'     \boldsymbol{\Sigma}
#'     \right)
#'   }.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param mu Numeric vector.
#'   Mean vector (\eqn{\boldsymbol{\mu}}).
#' @param sigma_l Numeric matrix.
#'   Cholesky factorization (`t(chol(sigma))`)
#'   of the variance-covariance matrix
#'   \eqn{\boldsymbol{\Sigma}}.
#' @return Returns a list of random vectors.
#'
#' @examples
#' n <- 10
#' mu <- c(0, 0, 0)
#' sigma_l <- t(chol(0.001 * diag(3)))
#' SimMVN(n = n, mu = mu, sigma_l = sigma_l)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimMVN <- function(n, mu, sigma_l) {
  .CheckCount(x = n, name = "n")
  .CheckVector(x = mu, name = "mu")
  .CheckMatrix(
    x = sigma_l,
    name = "sigma_l",
    nrow = length(x = mu),
    ncol = length(x = mu)
  )
  .SimMVN(
    n = n,
    mu = mu,
    sigma_l = sigma_l
  )
}
