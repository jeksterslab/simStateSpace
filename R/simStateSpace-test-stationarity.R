#' Test Stationarity
#'
#' Tests whether a matrix is stationary,
#' that is, whether the moduli of all its eigenvalues are less than one.
#'
#' @details
#'   The function returns `TRUE` when
#'   \deqn{
#'     \max_{j} \left| \lambda_{j} \right| < m
#'   }
#'   where \eqn{\lambda_{j}} are the eigenvalues of `x`
#'   and \eqn{m} is `margin`.
#'   For a transition matrix \eqn{\boldsymbol{\beta}},
#'   a stationary matrix gives a stationary discrete-time process.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @return Returns a logical scalar.
#'
#' @param x Numeric matrix.
#' @param margin Numeric scalar specifying the stationarity threshold.
#'   Values less than 1 indicate stricter stationarity criteria.
#'
#' @examples
#' x <- matrix(
#'   data = c(0.5, 0.3, 0.2, 0.4),
#'   nrow = 2
#' )
#' TestStationarity(x)
#'
#' x <- matrix(
#'   data = c(0.9, -0.5, 0.8, 0.7),
#'   nrow = 2
#' )
#' TestStationarity(x)
#'
#' @family Test Functions
#' @keywords simStateSpace test ssm
#' @export
TestStationarity <- function(x,
                             margin = 1.0) {
  .CheckMatrix(x = x, name = "x", square = TRUE)
  .CheckNumber(x = margin, name = "margin")
  .TestStationarity(
    x = x,
    margin = margin
  )
}
