#' Simulate Transition Matrices with a Covariate
#' from the Multivariate Normal Distribution
#'
#' This function simulates random transition matrices from a multivariate
#' normal distribution, allowing the mean transition matrix to vary as a
#' linear function of a covariate.
#' The function ensures that the generated transition matrices are stationary
#' using [TestStationarity()] with a rejection sampling approach.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param n Positive integer.
#'   Number of replications.
#' @param beta0 Numeric matrix.
#'   Baseline transition matrix \eqn{\boldsymbol{\beta}_0}
#'   corresponding to \eqn{\boldsymbol{x} = \boldsymbol{0}}.
#' @param vcov_beta_vec_l Numeric matrix.
#'   Cholesky factorization (`t(chol(vcov_beta_vec))`)
#'   of the sampling variance-covariance matrix of
#'   \eqn{\operatorname{vec} \left( \boldsymbol{\beta} \right)}.
#' @param beta1 Numeric matrix.
#'   Matrix of covariate effects mapping \eqn{\boldsymbol{x}} to
#'   \eqn{\operatorname{vec}(\boldsymbol{\beta})}.
#' @param x List of numeric vectors.
#'   Covariate values.
#' @param margin Numeric scalar specifying the stationarity threshold.
#'   Values less than 1 indicate stricter stationarity criteria.
#' @param beta_lbound Optional numeric matrix of same dim as `beta0`.
#'   Use NA for no lower bound.
#' @param beta_ubound Optional numeric matrix of same dim as `beta0`.
#'   Use NA for no upper bound.
#' @param bound Logical;
#'   if TRUE, resample until all elements respect bounds (NA bounds ignored).
#' @param max_iter Safety cap on resampling attempts per draw.
#' @return Returns a list of random transition matrices.
#'   The attribute `draws` is an integer vector of length `n`:
#'   the number of draws made for each accepted matrix
#'   (1 means accepted on the first draw).
#'   See [RealizedMoments()].
#'
#' @examples
#' n <- 5
#' beta0 <- matrix(
#'   data = c(
#'     0.7, 0.5, -0.1,
#'     0.0, 0.6, 0.4,
#'     0, 0, 0.5
#'   ),
#'   nrow = 3
#' )
#' vcov_beta_vec_l <- t(chol(0.001 * diag(9)))
#' # One scalar covariate per replication -------------------------------------
#' beta1 <- matrix(data = 0, nrow = 9, ncol = 1)
#' beta1[1, 1] <- 0.10 # x shifts beta[1,1]
#' x <- list(c(0), c(1), c(-1), c(0.5), c(2))
#'
#' SimBetaNCovariate(
#'   n = n,
#'   beta0 = beta0,
#'   vcov_beta_vec_l = vcov_beta_vec_l,
#'   beta1 = beta1,
#'   x = x
#' )
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SimBetaNCovariate <- function(n,
                              beta0,
                              vcov_beta_vec_l,
                              beta1,
                              x,
                              margin = 1.0,
                              beta_lbound = NULL,
                              beta_ubound = NULL,
                              bound = FALSE,
                              max_iter = 100000L) {
  .CheckCount(x = n, name = "n")
  .CheckMatrix(x = beta0, name = "beta0", square = TRUE)
  p <- nrow(x = beta0)
  .CheckMatrix(
    x = vcov_beta_vec_l,
    name = "vcov_beta_vec_l",
    nrow = p * p,
    ncol = p * p
  )
  .CheckSimCovariate(
    effect = beta1,
    name = "beta1",
    x = x,
    n = n,
    p = p
  )
  .CheckNumber(x = margin, name = "margin")
  .CheckSimBound(
    lbound = beta_lbound,
    ubound = beta_ubound,
    name = "beta",
    p = p,
    bound = bound,
    max_iter = max_iter
  )
  .SimBetaNCovariate(
    n = n,
    beta0 = beta0,
    vcov_beta_vec_l = vcov_beta_vec_l,
    beta1 = beta1,
    x = x,
    margin = margin,
    beta_lbound = beta_lbound,
    beta_ubound = beta_ubound,
    bound = bound,
    max_iter = max_iter
  )
}
