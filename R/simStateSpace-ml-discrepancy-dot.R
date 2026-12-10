.MLDiscrepancy <- function(mean_s,
                           cov_s,
                           mean_m,
                           cov_m) {
  # Normal-theory ML discrepancy of the model moments (`mean_m`, `cov_m`)
  # from the target moments (`mean_s`, `cov_s`); `Inf` when `cov_m` is
  # not positive definite.
  chol_m <- tryCatch(
    expr = chol(x = cov_m),
    error = function(e) {
      NULL
    }
  )
  if (is.null(x = chol_m)) {
    Inf
  } else {
    inv_m <- chol2inv(x = chol_m)
    diff <- mean_s - mean_m
    2 * sum(log(x = diag(x = chol_m))) + sum(cov_s * inv_m) -
      as.numeric(
        x = determinant(x = cov_s, logarithm = TRUE)$modulus
      ) -
      nrow(x = cov_s) + as.numeric(x = t(x = diff) %*% inv_m %*% diff)
  }
}
