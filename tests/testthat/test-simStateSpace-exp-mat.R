## ---- test-simStateSpace-exp-mat
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "known values"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_equal(
          object = ExpMat(x = matrix(data = 0, nrow = 3, ncol = 3)),
          expected = diag(x = 3),
          tolerance = tol
        )
        testthat::expect_equal(
          object = ExpMat(x = diag(x = c(-1, 0.5))),
          expected = diag(x = exp(x = c(-1, 0.5))),
          tolerance = tol
        )
        # a nilpotent matrix N has exponential I plus N
        nil <- matrix(data = c(0, 0, 2, 0), nrow = 2)
        testthat::expect_equal(
          object = ExpMat(x = nil),
          expected = diag(x = 2) + nil,
          tolerance = tol
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "inverse of LogMat"),
      code = {
        testthat::skip_on_cran()
        phi <- matrix(
          data = c(-0.357, 0.771, -0.450, 0.0, -0.511, 0.729, 0, 0, -0.693),
          nrow = 3
        )
        testthat::expect_equal(
          object = LogMat(x = ExpMat(x = phi)),
          expected = phi,
          tolerance = 1e-8
        )
      }
    )
  },
  text = "test-simStateSpace-exp-mat",
  tol = 1e-10
)
