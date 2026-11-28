#' Steady-State Covariance Matrix for the
#' Observed Variables in the
#' Linear Stochastic Differential Equation Model
#'
#' Computes the steady-state covariance matrix for the observed
#' variables in the linear stochastic differential equation
#' model.
#'
#' @details
#' The steady-state covariance matrix
#' for the observed variables
#' in the linear stochastic differential equation model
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
#' @inherit SimSSMLinSDEFixed references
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
#'   in the linear stochastic differential equation model
#' @inheritParams SimSSMFixed
#'
#' @examples
#' phi <- matrix(
#'   data = c(
#'     -0.357, 0.771, -0.450,
#'     0.0, -0.511, 0.729,
#'     0.0, 0.0, -0.693
#'   ),
#'   nrow = 3
#' )
#' sigma <- matrix(
#'   data = c(
#'     0.24455556, 0.02201587, -0.05004762,
#'     0.02201587, 0.07067800, 0.01539456,
#'     -0.05004762, 0.01539456, 0.07553061
#'   ),
#'   nrow = 3
#' )
#' lambda <- diag(3)
#' theta <- diag(3)
#' cov_eta <- LinSDECovEta(
#'   phi = phi,
#'   sigma = sigma
#' )
#' LinSDECovY(
#'   lambda = lambda,
#'   theta = theta,
#'   cov_eta = cov_eta
#' )
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
LinSDECovY <- function(lambda,
                       theta,
                       cov_eta) {
  tol <- sqrt(x = .Machine$double.eps)
  stopifnot(
    "`lambda` must be a matrix." = is.matrix(x = lambda),
    "`lambda` must be numeric." = is.numeric(x = lambda),
    "`lambda` must contain only finite values." = all(is.finite(x = lambda)),
    "`theta` must be a matrix." = is.matrix(x = theta),
    "`theta` must be numeric." = is.numeric(x = theta),
    "`theta` must contain only finite values." = all(is.finite(x = theta)),
    "`theta` must be a square matrix." = nrow(x = theta) == ncol(x = theta),
    "`theta` must be symmetric." = isTRUE(
      x = all.equal(
        target = theta,
        current = t(x = theta),
        tolerance = tol
      )
    ),
    "`cov_eta` must be a matrix." = is.matrix(x = cov_eta),
    "`cov_eta` must be numeric." = is.numeric(x = cov_eta),
    "`cov_eta` must contain only finite values." = all(is.finite(x = cov_eta)),
    "`cov_eta` must be a square matrix." =
      nrow(x = cov_eta) == ncol(x = cov_eta),
    "`cov_eta` must be symmetric." = isTRUE(
      x = all.equal(
        target = cov_eta,
        current = t(x = cov_eta),
        tolerance = tol
      )
    ),
    "`nrow(lambda)` and `nrow(theta)` must match." = identical(
      x = nrow(x = lambda),
      y = nrow(x = theta)
    ),
    "`ncol(lambda)` and `ncol(cov_eta)` must match." = identical(
      x = ncol(x = lambda),
      y = ncol(x = cov_eta)
    )
  )
  .LinSDECovY(
    lambda = lambda,
    theta = (theta + t(x = theta)) / 2,
    cov_eta = (cov_eta + t(x = cov_eta)) / 2
  )
}
