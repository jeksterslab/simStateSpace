#' Steady-State Covariance Matrix for the
#' Observed Variables in the
#' State Space Model
#'
#' Computes the steady-state covariance matrix for the observed
#' variables in the state space model.
#'
#' @details
#' The steady-state covariance matrix
#' for the observed variables
#' in the state space model
#' \eqn{\operatorname{Cov} \left( \boldsymbol{y} \right)}
#' is given by
#' \deqn{
#'   \operatorname{Cov} \left( \boldsymbol{y} \right)
#'   =
#'   \boldsymbol{\Lambda}
#'   \operatorname{Cov} \left( \boldsymbol{\eta} \right)
#'   \boldsymbol{\Lambda}^{\prime}
#'   +
#'   \boldsymbol{\Theta}
#' }
#' where
#' \eqn{\boldsymbol{\Lambda}}
#' is the matrix of factor loadings,
#' \eqn{\boldsymbol{\Theta}}
#' is the covariance matrix of
#' the measurement error,
#' and
#' \eqn{\operatorname{Cov} \left( \boldsymbol{\eta} \right)}
#' is the steady-state covariance matrix
#' for the latent variables.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @return Returns a numeric matrix.
#'
#' @param theta Numeric matrix.
#'   The covariance matrix of
#'   the measurement error
#'   (\eqn{\boldsymbol{\Theta}}).
#' @param cov_eta Numeric matrix.
#'   The steady-state covariance matrix
#'   for the latent variables
#'   in the state space model
#' @inheritParams SimSSMFixed
#'
#' @examples
#' beta <- matrix(
#'   data = c(
#'     0.7, 0.5, -0.1,
#'     0.0, 0.6, 0.4,
#'     0.0, 0.0, 0.5
#'   ),
#'   nrow = 3
#' )
#' psi <- 0.1 * diag(3)
#' lambda <- diag(3)
#' theta <- diag(3)
#' cov_eta <- SSMCovEta(
#'   beta = beta,
#'   psi = psi
#' )
#' SSMCovY(
#'   lambda = lambda,
#'   theta = theta,
#'   cov_eta = cov_eta
#' )
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SSMCovY <- function(lambda, theta, cov_eta) {
  .CheckMatrix(x = lambda, name = "lambda")
  .CheckMatrix(
    x = theta,
    name = "theta",
    nrow = nrow(x = lambda),
    ncol = nrow(x = lambda)
  )
  .CheckMatrix(
    x = cov_eta,
    name = "cov_eta",
    nrow = ncol(x = lambda),
    ncol = ncol(x = lambda)
  )
  .SSMCovY(
    lambda = lambda,
    theta = theta,
    cov_eta = cov_eta
  )
}
