#' Simulate Random Drift Matrices with a Covariate
#' from the Multivariate Normal Distribution
#'
#' This function simulates random drift matrices
#' from the multivariate normal distribution,
#' allowing the mean drift matrix to vary
#' as a linear function of a covariate
#' The function ensures that the generated drift matrices are stable
#' using [TestPhi()].
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMLinSDEFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param phi0 Numeric matrix.
#'   Baseline drift matrix (\eqn{\boldsymbol{\Phi}_0}).
#' @param vcov_phi_vec_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_phi_vec))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\operatorname{vec} \left( \boldsymbol{\Phi} \right)}.
#' @param phi1 Numeric matrix.
#'   Matrix of covariate effects mapping \eqn{\boldsymbol{x}} to
#'   \eqn{\operatorname{vec}(\boldsymbol{\Phi})}.
#' @param x List of numeric vectors.
#'   Covariate values.
#' @param margin Numeric scalar specifying the stability threshold
#'   for the real part of the eigenvalues.
#'   The default `0.0` corresponds to the imaginary axis;
#'   values less than `0.0` enforce a stricter stability margin.
#' @param auto_ubound Numeric scalar specifying the upper bound
#'   for the diagonal elements of \eqn{\boldsymbol{\Phi}}.
#'   Default is `0.0`, requiring all diagonal values to be \eqn{\leq 0}.
#' @param phi_lbound Optional numeric matrix of same dim as `phi0`.
#'   Use NA for no lower bound.
#' @param phi_ubound Optional numeric matrix of same dim as `phi0`.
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
#' n <- 5
#' phi0 <- matrix(
#'   data = c(
#'     -0.357, 0.771, -0.450,
#'     0.0, -0.511, 0.729,
#'     0, 0, -0.693
#'   ),
#'   nrow = 3
#' )
#' vcov_phi_vec_l <- t(chol(0.001 * diag(9)))
#' # One scalar covariate per replication -------------------------------------
#' phi1 <- matrix(data = 0, nrow = 9, ncol = 1)
#' phi1[1, 1] <- 0.10 # x shifts phi[1,1]
#' x <- list(c(0), c(1), c(-1), c(0.5), c(2))
#' SimPhiNCovariate(
#'   n = n,
#'   phi0 = phi0,
#'   vcov_phi_vec_l = vcov_phi_vec_l,
#'   phi1 = phi1,
#'   x = x
#' )
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
SimPhiNCovariate <- function(n,
                             phi0,
                             vcov_phi_vec_l,
                             phi1,
                             x,
                             margin = 0.0,
                             auto_ubound = 0.0,
                             phi_lbound = NULL,
                             phi_ubound = NULL,
                             bound = FALSE,
                             max_iter = 100000L) {
  .CheckCount(x = n, name = "n")
  .CheckMatrix(x = phi0, name = "phi0", square = TRUE)
  p <- nrow(x = phi0)
  .CheckMatrix(
    x = vcov_phi_vec_l,
    name = "vcov_phi_vec_l",
    nrow = p * p,
    ncol = p * p
  )
  .CheckSimCovariate(
    effect = phi1,
    name = "phi1",
    x = x,
    n = n,
    p = p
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
  .SimPhiNCovariate(
    n = n,
    phi0 = phi0,
    vcov_phi_vec_l = vcov_phi_vec_l,
    phi1 = phi1,
    x = x,
    margin = margin,
    auto_ubound = auto_ubound,
    phi_lbound = phi_lbound,
    phi_ubound = phi_ubound,
    bound = bound,
    max_iter = max_iter
  )
}
