#' Project Matrix to Hurwitz Stability
#'
#' Shifts a square matrix left on the real axis
#' so that its spectral abscissa (maximum real part of the eigenvalues)
#' is at most `-margin`.
#' This is useful for ensuring that continuous-time drift matrices
#' (e.g. in linear SDEs/state-space models) are Hurwitz-stable.
#' If the matrix already satisfies the margin,
#' it is returned unchanged.
#'
#' The projection is performed by subtracting a multiple of the identity:
#' \deqn{x^\star = x - (\alpha + \text{margin}) I,}
#' where \eqn{\alpha = \max \Re\{\lambda_i(x)\}} is the spectral abscissa.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMLinSDEFixed references
#'
#' @param x Numeric square matrix.
#' @param margin Positive numeric.
#'   Target buffer inside the Hurwitz region;
#'   the result satisfies
#'   \eqn{\max \Re\{\lambda_i(x^\star)\} \le -\text{margin}}
#'   (default `1e-3`).
#'
#' @return A numeric matrix of the same dimensions as `x`,
#'   shifted if necessary to satisfy the Hurwitz stability constraint.
#'
#' @examples
#' # Unstable (spectral abscissa >= 0) ----------------------------------------
#' x <- matrix(
#'   data = c(
#'     0.10, -0.40,
#'     0.50, 0.20
#'   ),
#'   nrow = 2
#' )
#' SpectralAbscissa(x = x) # >= 0
#' SpectralAbscissa(x = ProjectToHurwitz(x = x)) # <= -1e-3 (default margin)
#'
#' # Already Hurwitz-stable is returned unchanged up to numerics --------------
#' x <- matrix(
#'   data = c(
#'     -0.50, -0.20,
#'     1.00, -0.30
#'   ),
#'   nrow = 2
#' )
#' SpectralAbscissa(x = x) # < 0
#' identical(ProjectToHurwitz(x = x), x)
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace stability linsde
#' @export
ProjectToHurwitz <- function(x,
                             margin = 1e-3) {
  .CheckMatrix(x = x, name = "x", square = TRUE)
  .CheckNumber(x = margin, name = "margin", finite = TRUE)
  .ProjectToHurwitz(
    x = x,
    margin = margin
  )
}
