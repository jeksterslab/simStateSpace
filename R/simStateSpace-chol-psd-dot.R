.CholPSD <- function(x) {
  # Lower triangular factor of a positive semidefinite matrix:
  # `t(chol(x))` when `x` is positive definite; otherwise a Cholesky
  # factorization that sets a column to zero when its pivot is zero.
  # A pivot is zero relative to its own variance, so that small variances
  # next to large ones are kept; `floor` is rounding error. With a zero
  # pivot, the rest of the column must be zero too, or the matrix is
  # indefinite.
  x <- (x + t(x = x)) / 2
  out <- tryCatch(
    expr = t(x = chol(x = x)),
    error = function(e) {
      NULL
    }
  )
  if (is.null(x = out)) {
    p <- nrow(x = x)
    tol <- sqrt(x = .Machine$double.eps)
    scale <- max(abs(x = diag(x = x)))
    floor <- 10 * p * .Machine$double.eps * scale
    Stop <- function() {
      stop("The covariance matrix is not positive semidefinite.")
    }
    if (scale == 0 && any(x != 0)) {
      Stop()
    }
    out <- matrix(data = 0, nrow = p, ncol = p)
    for (j in seq_len(length.out = p)) {
      prev <- seq_len(length.out = j - 1)
      d <- x[j, j] - sum(out[j, prev]^2)
      if (d < -tol * scale) {
        Stop()
      }
      zero <- max(tol * x[j, j], floor)
      rows <- seq_len(length.out = p)[-seq_len(length.out = j)]
      rest <- x[rows, j] - out[rows, prev, drop = FALSE] %*% out[j, prev]
      if (d > zero) {
        out[j, j] <- sqrt(x = d)
        out[rows, j] <- rest / out[j, j]
      } else {
        # |covariance| <= sqrt(variance * variance)
        bound <- 2 * sqrt(x = zero * pmax(diag(x = x)[rows], floor))
        if (any(abs(x = rest) > bound)) {
          Stop()
        }
      }
    }
  }
  out
}
