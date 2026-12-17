#' Simulate Transition Matrices
#' from the Multivariate Normal Distribution
#' and Project to Stability
#'
#' This function simulates random transition matrices
#' from the multivariate normal distribution
#' then projects each draw to the stability region
#' using [ProjectToStability()].
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param beta Numeric matrix.
#'   The transition matrix (\eqn{\boldsymbol{\beta}}).
#' @param vcov_beta_vec_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_beta_vec))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\operatorname{vec} \left( \boldsymbol{\beta} \right)}.
#' @param margin Double in \eqn{(0, 1)}.
#'   Target upper bound for the spectral radius
#'   (default = 0.98).
#' @param tol Small positive double added to the denominator
#'   in the scaling factor to avoid division by zero
#'   (default = 1e-12).
#' @return Returns a list of random transition matrices.
#'   The attribute `projected` is a logical vector of length `n`:
#'   `TRUE` where the projection changed the draw.
#'   See [RealizedMoments()].
#'
#' @examples
#' n <- 10
#' beta <- matrix(
#'   data = c(
#'     0.7, 0.5, -0.1,
#'     0.0, 0.6, 0.4,
#'     0, 0, 0.5
#'   ),
#'   nrow = 3
#' )
#' vcov_beta_vec_l <- t(chol(0.001 * diag(9)))
#' SimBetaN2(n = n, beta = beta, vcov_beta_vec_l = vcov_beta_vec_l)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimBetaN2 <- function(n,
                      beta,
                      vcov_beta_vec_l,
                      margin = 0.98,
                      tol = 1e-12) {
  .CheckCount(x = n, name = "n")
  .CheckMatrix(x = beta, name = "beta", square = TRUE)
  p <- nrow(x = beta)
  .CheckMatrix(
    x = vcov_beta_vec_l,
    name = "vcov_beta_vec_l",
    nrow = p * p,
    ncol = p * p
  )
  .CheckNumber(x = margin, name = "margin", above = 0, finite = TRUE)
  .CheckNumber(x = tol, name = "tol", least = 0, finite = TRUE)
  .SimBetaN2(
    n = n,
    beta = beta,
    vcov_beta_vec_l = vcov_beta_vec_l,
    margin = margin,
    tol = tol
  )
}
