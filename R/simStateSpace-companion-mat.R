#' Create a Block Companion Matrix
#'
#' Creates a block companion matrix from a list of coefficient matrices.
#'
#' @details
#' Let `x` be a list of coefficient matrices
#' \eqn{
#'   \boldsymbol{\beta}_{1}, \boldsymbol{\beta}_{2}, \ldots,
#'   \boldsymbol{\beta}_{p}
#' },
#' where each \eqn{\boldsymbol{\beta}_{j}} is a \eqn{q \times q} matrix.
#' This function returns the \eqn{pq \times pq} block companion matrix
#' \deqn{
#'   \left(
#'   \begin{array}{ccccc}
#'     \boldsymbol{\beta}_{1} & \boldsymbol{\beta}_{2} & \cdots &
#'     \boldsymbol{\beta}_{p - 1} & \boldsymbol{\beta}_{p} \\
#'     \boldsymbol{I} & \boldsymbol{0} & \cdots &
#'     \boldsymbol{0} & \boldsymbol{0} \\
#'     \boldsymbol{0} & \boldsymbol{I} & \cdots &
#'     \boldsymbol{0} & \boldsymbol{0} \\
#'     \vdots & \vdots & \ddots & \vdots & \vdots \\
#'     \boldsymbol{0} & \boldsymbol{0} & \cdots &
#'     \boldsymbol{I} & \boldsymbol{0} \\
#'   \end{array}
#'   \right)
#' }
#' whose first block row holds the coefficient matrices
#' and whose block subdiagonal holds \eqn{q \times q} identity matrices,
#' so that a VAR(\eqn{p}) model can be written as a VAR(1) model
#' of the stacked state vector.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMVARFixed references
#'
#' @param x A list of numeric coefficient matrices.
#'
#' @return A block companion matrix.
#'
#' @examples
#' beta <- list(
#'   matrix(
#'     data = c(
#'       0.40, 0.10,
#'       0.20, 0.30
#'     ),
#'     nrow = 2,
#'     ncol = 2
#'   ),
#'   matrix(
#'     data = c(
#'       0.10, 0.00,
#'       0.05, 0.10
#'     ),
#'     nrow = 2,
#'     ncol = 2
#'   )
#' )
#'
#' CompanionMat(x = beta)
#'
#' @family Vector Autoregressive Model Functions
#' @keywords simStateSpace var
#' @export
CompanionMat <- function(x) {
  stopifnot(
    "`x` must be a list." = is.list(x = x),
    "`x` must not be a data frame." = !inherits(
      x = x,
      what = "data.frame"
    ),
    "`x` must have at least one element." = length(x = x) > 0L
  )

  is_matrix <- unlist(
    x = lapply(
      X = x,
      FUN = is.matrix
    ),
    use.names = FALSE
  )

  stopifnot(
    "Each element of `x` must be a matrix." = all(is_matrix)
  )

  is_numeric <- unlist(
    x = lapply(
      X = x,
      FUN = is.numeric
    ),
    use.names = FALSE
  )

  stopifnot(
    "Each element of `x` must be numeric." = all(is_numeric)
  )

  is_finite <- unlist(
    x = lapply(
      X = x,
      FUN = function(x_i) {
        all(is.finite(x = x_i))
      }
    ),
    use.names = FALSE
  )

  stopifnot(
    "Each element of `x` must contain only finite values." = all(is_finite)
  )

  is_square <- unlist(
    x = lapply(
      X = x,
      FUN = function(x_i) {
        nrow(x = x_i) == ncol(x = x_i)
      }
    ),
    use.names = FALSE
  )

  stopifnot(
    "Each element of `x` must be a square matrix." = all(is_square)
  )

  dim_x <- dim(x = x[[1]])

  stopifnot(
    "The matrices in `x` must have positive dimensions." = dim_x[1] > 0L
  )

  has_same_dim <- unlist(
    x = lapply(
      X = x,
      FUN = function(x_i) {
        identical(
          x = dim(x = x_i),
          y = dim_x
        )
      }
    ),
    use.names = FALSE
  )

  stopifnot(
    "All matrices in `x` must have the same dimensions." = all(has_same_dim)
  )

  x <- lapply(
    X = x,
    FUN = function(x_i) {
      storage.mode(x = x_i) <- "double"
      x_i
    }
  )

  .CompanionMat(x = x)
}
