#' Matrix Exponential
#'
#' Computes the matrix exponential of a square numeric matrix using the
#' Armadillo linear algebra library.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMLinSDEFixed references
#'
#' @param x A square numeric matrix.
#'
#' @return
#' A numeric matrix containing the matrix exponential of `x`.
#'
#' @examples
#' a <- matrix(
#'   data = c(
#'     -0.40,  0.10,
#'     -0.05, -0.30
#'   ),
#'   nrow = 2,
#'   ncol = 2
#' )
#'
#' b <- ExpMat(x = a)
#' b
#'
#' a <- LogMat(x = b)
#' a
#'
#' @family Linear Stochastic Differential Equation Model Functions
#' @keywords simStateSpace linsde
#' @export
ExpMat <- function(x) {
  .CheckMatrix(x = x, name = "x", square = TRUE)
  .ExpMat(
    x = x
  )
}
