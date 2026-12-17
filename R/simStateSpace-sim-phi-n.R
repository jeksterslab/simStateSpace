#' Simulate Random Drift Matrices
#' from the Multivariate Normal Distribution
#'
#' This function simulates random drift matrices
#' from the multivariate normal distribution.
#' The function ensures that the generated drift matrices are stable
#' using [TestPhi()].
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
#' @param margin Numeric scalar specifying the stability threshold
#'   for the real part of the eigenvalues.
#'   The default `0.0` corresponds to the imaginary axis;
#'   values less than `0.0` enforce a stricter stability margin.
#' @param auto_ubound Numeric scalar specifying the upper bound
#'   for the diagonal elements of \eqn{\boldsymbol{\Phi}}.
#'   Default is `0.0`, requiring all diagonal values to be \eqn{\leq 0}.
#' @param phi_lbound Optional numeric matrix of same dim as `phi`.
#'   Use NA for no lower bound.
#' @param phi_ubound Optional numeric matrix of same dim as `phi`.
#'   Use NA for no upper bound.
#' @param bound Logical;
#'   if TRUE, resample until all elements respect bounds (NA bounds ignored).
#' @param max_iter Safety cap on resampling attempts per draw.
#' @return Returns a list of random drift matrices.
#'   The attribute `draws` is an integer vector of length `n`:
#'   the number of draws made for each accepted matrix
#'   (1 means accepted on the first draw).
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
#' SimPhiN(n = n, phi = phi, vcov_phi_vec_l = vcov_phi_vec_l)
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
SimPhiN <- function(n,
                    phi,
                    vcov_phi_vec_l,
                    margin = 0.0,
                    auto_ubound = 0.0,
                    phi_lbound = NULL,
                    phi_ubound = NULL,
                    bound = FALSE,
                    max_iter = 100000L) {
  .CheckCount(x = n, name = "n")
  .CheckMatrix(x = phi, name = "phi", square = TRUE)
  p <- nrow(x = phi)
  .CheckMatrix(
    x = vcov_phi_vec_l,
    name = "vcov_phi_vec_l",
    nrow = p * p,
    ncol = p * p
  )
  .CheckNumber(x = margin, name = "margin")
  .CheckNumber(x = auto_ubound, name = "auto_ubound")
  .CheckSimBound(
    lbound = phi_lbound,
    ubound = phi_ubound,
    name = "phi",
    p = p,
    bound = bound,
    max_iter = max_iter
  )
  .SimPhiN(
    n = n,
    phi = phi,
    vcov_phi_vec_l = vcov_phi_vec_l,
    margin = margin,
    auto_ubound = auto_ubound,
    phi_lbound = phi_lbound,
    phi_ubound = phi_ubound,
    bound = bound,
    max_iter = max_iter
  )
}
