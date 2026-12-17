#' Steady-State Mean Vector for the
#' Latent Variables in the
#' State Space Model
#'
#' Computes the steady-state mean vector for the latent
#' variables in the state space model.
#'
#' @details
#' The steady-state mean vector
#' for the latent variables
#' in the state space model
#' \eqn{\mathrm{Mean} \left( \boldsymbol{\eta} \right)}
#' is given by
#' \deqn{
#'   \mathrm{Mean} \left( \boldsymbol{\eta} \right)
#'   =
#'   \left(
#'     \boldsymbol{I} - \boldsymbol{\beta}
#'   \right)^{-1}
#'   \boldsymbol{\alpha}
#' }
#' where
#' \eqn{\boldsymbol{\beta}}
#' is the transition matrix relating the values of the latent variables
#' at the previous to the current time point,
#' \eqn{\boldsymbol{\alpha}}
#' is a vector of constant values for the dynamic model,
#' and
#' \eqn{\boldsymbol{I}}
#' is an identity matrix.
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
#' @return Returns a numeric vector.
#'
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
#' alpha <- rep(x = 1, times = 3)
#' SSMMeanEta(
#'   beta = beta,
#'   alpha = alpha
#' )
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
SSMMeanEta <- function(beta, alpha) {
  .CheckMatrix(x = beta, name = "beta", square = TRUE)
  .CheckVector(x = alpha, name = "alpha", length = nrow(x = beta))
  .CheckStable(
    x = beta,
    name = "beta",
    continuous = FALSE
  )
  .SSMMeanEta(
    beta = beta,
    alpha = alpha
  )
}
