#' Steady-State Mean Vector for the
#' Latent Variables in the
#' Linear Stochastic Differential Equation Model
#'
#' Computes the steady-state mean vector for the latent
#' variables in the linear stochastic differential equation
#' model.
#'
#' @details
#' The steady-state mean vector
#' for the latent variables
#' in the linear stochastic differential equation model
#' \eqn{\mathrm{Mean} \left( \boldsymbol{\eta} \right)}
#' is given by
#' \deqn{
#'   \mathrm{Mean} \left( \boldsymbol{\eta} \right)
#'   =
#'   -\boldsymbol{\Phi}^{-1} \boldsymbol{\iota}
#' }
#' where
#' \eqn{\boldsymbol{\Phi}}
#' is the drift matrix,
#' and
#' \eqn{\boldsymbol{\iota}}
#' is an unobserved term that is constant over time.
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
#' @return Returns a numeric vector.
#'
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
#' iota <- rep(x = 1, times = 3)
#' LinSDEMeanEta(
#'   phi = phi,
#'   iota = iota
#' )
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
LinSDEMeanEta <- function(phi,
                          iota) {
  if (is.matrix(x = iota)) {
    dim(x = iota) <- NULL
  }
  stopifnot(
    "`phi` must be a matrix." = is.matrix(x = phi),
    "`phi` must be numeric." = is.numeric(x = phi),
    "`phi` must contain only finite values." = all(is.finite(x = phi)),
    "`phi` must be a square matrix." = nrow(x = phi) == ncol(x = phi),
    "`iota` must be a vector." = is.null(x = dim(x = iota)),
    "`iota` must be numeric." = is.numeric(x = iota),
    "`iota` must contain only finite values." = all(is.finite(x = iota)),
    "`nrow(phi)` and `length(iota)` must match." = identical(
      x = nrow(x = phi),
      y = length(x = iota)
    )
  )
  .CheckStable(
    x = phi,
    name = "phi",
    continuous = TRUE
  )
  .LinSDEMeanEta(
    phi = phi,
    iota = iota
  )
}
