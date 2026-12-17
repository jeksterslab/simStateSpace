#' Simulate Random Drift Matrices
#' from the Multivariate Normal Distribution
#' and Project to Hurwitz
#'
#' This function simulates random dirft matrices
#' from the multivariate normal distribution
#' then projects each draw to the Hurwitz-stable region
#' using [ProjectToHurwitz()].
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMLinSDEFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param phi Numeric matrix.
#'   The drift matrix (\eqn{\boldsymbol{\Phi}}).
#' @param vcov_phi_vec_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_phi_vec))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\operatorname{vec} \left( \boldsymbol{\Phi} \right)}.
#' @param margin Positive numeric.
#'   Target buffer so that the spectral abscissa
#'   is \eqn{\le -\text{margin}} (default `1e-3`).
#' @return Returns a list of random drift matrices.
#'   The attribute `projected` is a logical vector of length `n`:
#'   `TRUE` where the projection changed the draw.
#'   See [RealizedMoments()].
#'
#' @examples
#' n <- 10
#' phi <- matrix(
#'   data = c(
#'     -0.357, 0.771, -0.450,
#'     0.0, -0.511, 0.729,
#'     0, 0, -0.693
#'   ),
#'   nrow = 3
#' )
#' vcov_phi_vec_l <- t(chol(0.001 * diag(9)))
#' SimPhiN2(n = n, phi = phi, vcov_phi_vec_l = vcov_phi_vec_l)
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
SimPhiN2 <- function(n,
                     phi,
                     vcov_phi_vec_l,
                     margin = 1e-3) {
  .CheckCount(x = n, name = "n")
  .CheckMatrix(x = phi, name = "phi", square = TRUE)
  p <- nrow(x = phi)
  .CheckMatrix(
    x = vcov_phi_vec_l,
    name = "vcov_phi_vec_l",
    nrow = p * p,
    ncol = p * p
  )
  .CheckNumber(x = margin, name = "margin", finite = TRUE)
  .SimPhiN2(
    n = n,
    phi = phi,
    vcov_phi_vec_l = vcov_phi_vec_l,
    margin = margin
  )
}
