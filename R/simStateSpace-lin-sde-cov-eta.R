#' Steady-State Covariance Matrix for the
#' Latent Variables in the
#' Linear Stochastic Differential Equation Model
#'
#' Computes the steady-state covariance matrix for the latent
#' variables in the linear stochastic differential equation
#' model.
#'
#' @details
#' The steady-state covariance matrix
#' for the latent variables
#' in the linear stochastic differential equation model
#' \eqn{\operatorname{Cov} \left( \boldsymbol{\eta} \right)}
#' is the solution
#' to the Sylvester equation,
#' i.e.
#' \deqn{
#'   \boldsymbol{A} \boldsymbol{X} +
#'   \boldsymbol{X} \boldsymbol{B} +
#'   \boldsymbol{C} = \boldsymbol{0} ,
#' } where \eqn{\boldsymbol{X}} is unknown,
#' \eqn{\boldsymbol{A} = \boldsymbol{\Phi}},
#' \eqn{\boldsymbol{B} = \boldsymbol{\Phi}^{\prime}}, and
#' \eqn{\boldsymbol{C} = \boldsymbol{\Sigma}}
#' where
#' \eqn{\boldsymbol{\Phi}}
#' is the drift matrix
#' and
#' \eqn{\boldsymbol{\Sigma}}
#' is the covariance matrix
#' of volatility or randomness in the process.
#'
#' The steady state exists only when the system is stable:
#' the real parts of all eigenvalues of \eqn{\boldsymbol{\Phi}}
#' are negative.
#' The function stops when it is not.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMLinSDEFixed references
#'
#' @return Returns a numeric matrix.
#'
#' @param sigma Numeric matrix.
#'   The covariance matrix of volatility
#'   or randomness in the process
#'   (\eqn{\boldsymbol{\Sigma}}).
#' @inheritParams LinSDE2SSM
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
#' LinSDECovEta(
#'   phi = phi,
#'   sigma = sigma
#' )
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
LinSDECovEta <- function(phi,
                         sigma) {
  stopifnot(
    "`phi` must be a matrix." = is.matrix(x = phi),
    "`phi` must be numeric." = is.numeric(x = phi),
    "`phi` must contain only finite values." = all(is.finite(x = phi)),
    "`phi` must be a square matrix." = nrow(x = phi) == ncol(x = phi),
    "`sigma` must be a matrix." = is.matrix(x = sigma),
    "`sigma` must be numeric." = is.numeric(x = sigma),
    "`sigma` must contain only finite values." = all(is.finite(x = sigma)),
    "`phi` and `sigma` must have the same dimensions." = identical(
      x = dim(x = phi),
      y = dim(x = sigma)
    ),
    "`sigma` must be symmetric." = isTRUE(
      x = all.equal(
        target = sigma,
        current = t(x = sigma),
        tolerance = sqrt(x = .Machine$double.eps)
      )
    )
  )
  .CheckStable(
    x = phi,
    name = "phi",
    continuous = TRUE
  )
  .LinSDECovEta(
    phi = phi,
    sigma = (sigma + t(x = sigma)) / 2
  )
}
