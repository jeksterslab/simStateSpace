.ThetaL <- function(theta_l,
                    k) {
  # Factor of the measurement error covariance: zero when `NULL`.
  if (is.null(x = theta_l)) {
    matrix(data = 0, nrow = k, ncol = k)
  } else {
    .CheckModelPar(
      x = theta_l,
      name = "theta_l",
      dim = c(k, k),
      lower = TRUE
    )
  }
}
