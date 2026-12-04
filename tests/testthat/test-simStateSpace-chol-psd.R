## ---- test-simStateSpace-chol-psd
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "positive definite and semidefinite"),
      code = {
        pd <- matrix(data = c(2, 0.5, 0.5, 1), nrow = 2)
        testthat::expect_equal(
          object = simStateSpace:::.CholPSD(x = pd),
          expected = t(x = chol(x = pd))
        )
        psd <- tcrossprod(x = c(1, 2, 0)) + diag(x = c(0, 0, 1))
        l <- simStateSpace:::.CholPSD(x = psd)
        testthat::expect_equal(object = tcrossprod(x = l), expected = psd)
        testthat::expect_true(object = all(l[upper.tri(x = l)] == 0))
        testthat::expect_error(
          object = simStateSpace:::.CholPSD(x = diag(x = c(1, -1))),
          regexp = "positive semidefinite"
        )
      }
    )
  },
  text = "test-simStateSpace-chol-psd"
)
