.CheckModelPar <- function(x,
                           name,
                           dim,
                           lower = FALSE) {
  # Parameters of the model translators: `dim` is the length of a vector
  # or the dimensions of a matrix; `lower = TRUE` asks for a lower
  # triangular matrix with non-negative diagonal values.
  # Returns `x` as a vector or matrix.
  if (!is.numeric(x = x) || !all(is.finite(x = x))) {
    stop(
      paste0("`", name, "` must be numeric with only finite values.")
    )
  }
  if (length(x = dim) == 1L) {
    if (is.matrix(x = x) && min(dim(x = x)) == 1L) {
      x <- as.vector(x = x)
    }
    if (!is.null(x = dim(x = x)) || length(x = x) != dim) {
      stop(
        paste0("`", name, "` must be a vector of length ", dim, ".")
      )
    }
  } else {
    if (!is.matrix(x = x)) {
      x <- as.matrix(x = x)
    }
    if (!identical(x = dim(x = x), y = as.integer(x = dim))) {
      stop(
        paste0(
          "`",
          name,
          "` must be a ",
          dim[1],
          " by ",
          dim[2],
          " matrix."
        )
      )
    }
    if (lower) {
      tol <- sqrt(x = .Machine$double.eps)
      if (
        any(abs(x = x[upper.tri(x = x)]) > tol) ||
          any(diag(x = x) < -tol)
      ) {
        stop(
          paste0(
            "`",
            name,
            "` must be lower triangular",
            " with non-negative diagonal values."
          )
        )
      }
    }
  }
  x
}
