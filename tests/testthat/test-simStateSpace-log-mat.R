## ---- test-simStateSpace-log-mat
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "inverse of ExpMat"),
      code = {
        testthat::skip_on_cran()
        # complex eigenvalues -0.4 +/- 0.6i, inside the principal strip
        phi <- matrix(data = c(-0.4, -0.6, 0.6, -0.4), nrow = 2)
        testthat::expect_true(
          object = all(abs(x = LogMat(x = ExpMat(x = phi)) - phi) <= tol)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_error(
          object = LogMat(x = matrix(data = 1, nrow = 2, ncol = 3)),
          regexp = "`x` must be a square matrix."
        )
        testthat::expect_error(
          object = LogMat(x = matrix(data = c(1, 0, 0, Inf), nrow = 2)),
          regexp = "`x` must contain only finite values."
        )
        testthat::expect_error(
          object = LogMat(x = diag(x = 2), tol = Inf),
          regexp = "`tol` must be finite."
        )
        testthat::expect_error(
          object = LogMat(x = diag(x = 2), tol = 0),
          regexp = "`tol` must be positive."
        )
        # negative eigenvalue: no real logarithm
        testthat::expect_error(
          object = LogMat(x = diag(x = c(-1, 1))),
          regexp = "non-negligible imaginary component"
        )
        # nilpotent: Armadillo finds no logarithm
        testthat::expect_error(
          object = LogMat(
            x = matrix(
              data = c(0, 1, 0, 0),
              nrow = 2
            )
          ),
          regexp = "Armadillo failed to compute the matrix logarithm."
        )
        testthat::expect_error(
          object = ExpMat(x = matrix(data = 1, nrow = 2, ncol = 3)),
          regexp = "`x` must be a square matrix."
        )
      }
    )
  },
  text = "test-simStateSpace-log-mat",
  tol = 1e-12
)
