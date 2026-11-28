#' Intercept from
#' Steady-State Mean Vector for the
#' Observed Variables in the
#' Linear Stochastic Differential Equation Model
#'
#' Computes the intercept vector of the measurement model in
#' the linear stochastic differential equation model from the
#' steady-state mean vectors of the observed and latent
#' variables.
#'
#' @details
#' The intercept vector
#' for the observed variables
#' in the linear stochastic differential equation model
#' \eqn{\boldsymbol{\nu}}
#' is given by
#' \deqn{
#'   \boldsymbol{\nu}
#'   =
#'   \mathrm{Mean} \left( \boldsymbol{y} \right)
#'   -
#'   \boldsymbol{\Lambda}
#'   \mathrm{Mean} \left( \boldsymbol{\eta} \right)
#' }
#' where
#' \eqn{\boldsymbol{\Lambda}}
#' is the matrix of factor loadings,
#' \eqn{\mathrm{Mean} \left( \boldsymbol{y} \right)}
#' is the steady-state mean vector
#' for the observed variables,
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
#' @inheritParams SSMInterceptY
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
#' mean_y <- LinSDEMeanY(
#'   nu = nu,
#'   lambda = lambda,
#'   mean_eta = mean_eta
#' )
#' LinSDEInterceptY(
#'   mean_y = mean_y,
#'   mean_eta = mean_eta,
#'   lambda = lambda
#' )
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
LinSDEInterceptY <- function(mean_y,
                             mean_eta,
                             lambda) {
  if (is.matrix(x = mean_y)) {
    dim(x = mean_y) <- NULL
  }
  if (is.matrix(x = mean_eta)) {
    dim(x = mean_eta) <- NULL
  }
  stopifnot(
    "`mean_y` must be a vector." = is.null(x = dim(x = mean_y)),
    "`mean_y` must be numeric." = is.numeric(x = mean_y),
    "`mean_y` must contain only finite values." = all(is.finite(x = mean_y)),
    "`mean_eta` must be a vector." = is.null(x = dim(x = mean_eta)),
    "`mean_eta` must be numeric." = is.numeric(x = mean_eta),
    "`mean_eta` must contain only finite values." = all(
      is.finite(x = mean_eta)
    ),
    "`lambda` must be a matrix." = is.matrix(x = lambda),
    "`lambda` must be numeric." = is.numeric(x = lambda),
    "`lambda` must contain only finite values." = all(is.finite(x = lambda)),
    "`nrow(lambda)` and `length(mean_y)` must match." = identical(
      x = nrow(x = lambda),
      y = length(x = mean_y)
    ),
    "`ncol(lambda)` and `length(mean_eta)` must match." = identical(
      x = ncol(x = lambda),
      y = length(x = mean_eta)
    )
  )
  .SSMInterceptY(
    mean_y = mean_y,
    mean_eta = mean_eta,
    lambda = lambda
  )
}
