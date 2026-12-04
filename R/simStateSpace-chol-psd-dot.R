.CholPSD <- function(x) {
  # Lower triangular factor of a positive semidefinite matrix:
  # `t(chol(x))` when `x` is positive definite; otherwise a Cholesky
  # factorization that sets a column to zero when its pivot is zero.
  x <- (x + t(x = x)) / 2
  out <- tryCatch(
    expr = t(x = chol(x = x)),
    error = function(e) {
      NULL
    }
  )
  if (is.null(x = out)) {
    p <- nrow(x = x)
    tol <- sqrt(x = .Machine$double.eps) * max(1, abs(x = diag(x = x)))
    out <- matrix(data = 0, nrow = p, ncol = p)
    for (j in seq_len(length.out = p)) {
      prev <- seq_len(length.out = j - 1)
      d <- x[j, j] - sum(out[j, prev]^2)
      if (d < -tol) {
        stop("The covariance matrix is not positive semidefinite.")
      }
      if (d > tol) {
        out[j, j] <- sqrt(x = d)
        if (j < p) {
          rows <- (j + 1):p
          out[rows, j] <- (
            x[rows, j] - out[rows, prev, drop = FALSE] %*% out[j, prev]
          ) / out[j, j]
        }
      }
    }
  }
  out
}
