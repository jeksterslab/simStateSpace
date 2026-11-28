#' Steady-State Mean Vector for the
#' Observed Variables in the
#' Linear Stochastic Differential Equation Model
#'
#' Computes the steady-state mean vector for the observed
#' variables in the linear stochastic differential equation
#' model.
#'
#' @details
#' The steady-state mean vector
#' for the observed variables
#' in the linear stochastic differential equation model
#' \eqn{\mathrm{Mean} \left( \boldsymbol{y} \right)}
#' is given by
#' \deqn{
#'   \mathrm{Mean} \left( \boldsymbol{y} \right)
#'   =
#'   \boldsymbol{\nu}
#'   +
#'   \boldsymbol{\Lambda}
#'   \mathrm{Mean} \left( \boldsymbol{\eta} \right)
#' }
#' where
#' \eqn{\boldsymbol{\nu}}
#' is the vector of intercept values
#' for the measurement model,
#' \eqn{\boldsymbol{\Lambda}}
#' is the matrix of factor loadings,
#' and
#' \eqn{\mathrm{Mean} \left( \boldsymbol{\eta} \right)}
#' is the steady-state mean vector
#' for the latent variables.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMLinSDEFixed references
#'
#' @return Returns a numeric vector.
#'
#' @param mean_eta Numeric vector.
#'   Steady-state mean vector
#'   of the latent variables
#'   \eqn{\mathrm{Mean} \left( \boldsymbol{\eta} \right)}.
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
#' iota <- rep(x = 1, times = 3)
#' lambda <- diag(3)
#' nu <- rep(x = 1, times = 3)
#' mean_eta <- LinSDEMeanEta(
#'   phi = phi,
#'   iota = iota
#' )
#' LinSDEMeanY(
#'   nu = nu,
#'   lambda = lambda,
#'   mean_eta = mean_eta
#' )
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
LinSDEMeanY <- function(nu,
                        lambda,
                        mean_eta) {
  if (is.matrix(x = nu)) {
    dim(x = nu) <- NULL
  }
  if (is.matrix(x = mean_eta)) {
    dim(x = mean_eta) <- NULL
  }
  stopifnot(
    "`nu` must be a vector." = is.null(x = dim(x = nu)),
    "`nu` must be numeric." = is.numeric(x = nu),
    "`nu` must contain only finite values." = all(is.finite(x = nu)),
    "`lambda` must be a matrix." = is.matrix(x = lambda),
    "`lambda` must be numeric." = is.numeric(x = lambda),
    "`lambda` must contain only finite values." = all(is.finite(x = lambda)),
    "`mean_eta` must be a vector." = is.null(x = dim(x = mean_eta)),
    "`mean_eta` must be numeric." = is.numeric(x = mean_eta),
    "`mean_eta` must contain only finite values." = all(
      is.finite(x = mean_eta)
    ),
    "`nrow(lambda)` and `length(nu)` must match." = identical(
      x = nrow(x = lambda),
      y = length(x = nu)
    ),
    "`ncol(lambda)` and `length(mean_eta)` must match." = identical(
      x = ncol(x = lambda),
      y = length(x = mean_eta)
    )
  )
  .LinSDEMeanY(
    nu = nu,
    lambda = lambda,
    mean_eta = mean_eta
  )
}
