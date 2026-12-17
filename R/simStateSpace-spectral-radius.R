#' Spectral Radius
#'
#' Computes the spectral radius of a square matrix,
#' defined as the maximum modulus (absolute value) of its eigenvalues.
#' The spectral radius is often used to assess the stability of systems
#' such as vector autoregressive (VAR) models:
#' a system is considered stationary
#' if the spectral radius of its transition matrix is strictly less than 1.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param x Numeric square matrix.
#'
#' @return Numeric value representing the spectral radius of `x`.
#'
#' @examples
#' # Matrix with eigenvalues less than 1 --------------------------------------
#' x <- matrix(
#'   data = c(
#'     0.5, 0.3,
#'     0.2, 0.4
#'   ),
#'   nrow = 2
#' )
#' SpectralRadius(x)
#'
#' # Matrix with eigenvalues greater than 1 -----------------------------------
#' y <- matrix(
#'   data = c(
#'     1.2, 0.3,
#'     0.4, 0.9
#'   ),
#'   nrow = 2
#' )
#' SpectralRadius(y)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace stability ssm
#' @export
SpectralRadius <- function(x) {
  .CheckMatrix(x = x, name = "x", square = TRUE)
  .SpectralRadius(
    x = x
  )
}
