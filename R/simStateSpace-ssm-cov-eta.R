#' Steady-State Covariance Matrix for the
#' Latent Variables in the
#' State Space Model
#'
#' Computes the steady-state covariance matrix for the latent
#' variables in the state space model.
#'
#' @details
#' The steady-state covariance matrix
#' for the latent variables
#' in the state space model
#' \eqn{\operatorname{Cov} \left( \boldsymbol{\eta} \right)}
#' is given by
#' \deqn{
#'   \operatorname{vec}
#'   \left(
#'     \operatorname{Cov} \left( \boldsymbol{\eta} \right)
#'   \right)
#'   =
#'   \left(
#'     \boldsymbol{I} - \boldsymbol{\beta} \otimes \boldsymbol{\beta}
#'   \right)^{-1}
#'   \operatorname{vec} \left( \boldsymbol{\Psi} \right)
#' }
#' where
#' \eqn{\boldsymbol{\beta}}
#' is the transition matrix relating the values of the latent variables
#' at the previous to the current time point
#' and
#' \eqn{\boldsymbol{\Psi}}
#' is the covariance matrix
#' of volatility or randomness in the process.
#'
#' The steady state exists only when the system is stable:
#' all eigenvalues of \eqn{\boldsymbol{\beta}}
#' are less than 1 in absolute value.
#' The function stops when it is not.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @return Returns a numeric matrix.
#'
#' @param psi Numeric matrix.
#'   The covariance matrix
#'   of the process noise
#'   (\eqn{\boldsymbol{\Psi}}).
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
#' SSMCovEta(
#'   beta = beta,
#'   psi = psi
#' )
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SSMCovEta <- function(beta, psi) {
  .CheckMatrix(x = beta, name = "beta", square = TRUE)
  .CheckMatrix(
    x = psi,
    name = "psi",
    nrow = nrow(x = beta),
    ncol = nrow(x = beta)
  )
  .CheckStable(
    x = beta,
    name = "beta",
    continuous = FALSE
  )
  .SSMCovEta(
    beta = beta,
    psi = psi
  )
}
