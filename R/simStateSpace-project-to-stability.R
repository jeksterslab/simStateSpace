#' Project Matrix to Stability
#'
#' Scales a square matrix
#' so that its spectral radius
#' is at most `margin`, which is less than 1.
#' This is useful for ensuring that transition matrices
#' in state space or vector autoregressive (VAR) models are stationary.
#' If the matrix is already within the margin,
#' it is returned unchanged.
#'
#' The projection is performed
#' by multiplying the matrix by a constant factor
#' \eqn{c = \frac{\text{margin}}{\rho + \text{tol}}},
#' where \eqn{\rho} is the spectral radius and `tol`
#' is a small positive number to prevent division by zero.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param x Numeric square matrix.
#' @param margin Double in \eqn{(0, 1)}.
#'   Target upper bound for the spectral
#'   radius (default = 0.98).
#' @param tol Small positive double
#'   added to the denominator in the scaling
#'   factor to avoid division by zero
#'   (default `1e-12`).
#'
#' @return A numeric matrix of the same dimensions as `x`,
#'   scaled if necessary to satisfy the stability constraint.
#'
#' @examples
#' # Matrix with eigenvalues greater than 1 -----------------------------------
#' x <- matrix(
#'   data = c(
#'     1.2, 0.3,
#'     0.4, 0.9
#'   ),
#'   nrow = 2
#' )
#' SpectralRadius(x = x) # > 1
#' SpectralRadius(x = ProjectToStability(x = x)) # < 1
#'
#' # Matrix already stable is returned unchanged ------------------------------
#' x <- matrix(
#'   data = c(
#'     0.5, 0.3,
#'     0.2, 0.4
#'   ),
#'   nrow = 2
#' )
#' identical(ProjectToStability(x = x), x)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace stability ssm
#' @export
ProjectToStability <- function(x,
                               margin = 0.98,
                               tol = 1e-12) {
  .CheckMatrix(x = x, name = "x", square = TRUE)
  .CheckNumber(x = margin, name = "margin", above = 0, finite = TRUE)
  .CheckNumber(x = tol, name = "tol", least = 0, finite = TRUE)
  .ProjectToStability(
    x = x,
    margin = margin,
    tol = tol
  )
}
