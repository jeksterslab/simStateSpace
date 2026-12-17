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
    testthat::test_that(
      desc = paste(text, "indefinite matrices and small variances"),
      code = {
        testthat::skip_on_cran()
        indefinite <- list(
          matrix(data = c(0, 1, 1, 1), nrow = 2),
          matrix(data = c(0, 1, 1, 0), nrow = 2),
          matrix(data = c(1, 1, 1, 1, 1, 0, 1, 0, 1), nrow = 3)
        )
        for (x in indefinite) {
          testthat::expect_error(
            object = simStateSpace:::.CholPSD(x = x),
            regexp = "positive semidefinite"
          )
        }
        for (d in list(c(1e-10, 0), c(1, 1e-10, 0), c(0, 0))) {
          testthat::expect_equal(
            object = simStateSpace:::.CholPSD(x = diag(x = d)),
            expected = diag(x = sqrt(x = d)),
            tolerance = 1e-12
          )
        }
        # rank one, at three scales
        for (scale in c(1e-8, 1, 1e8)) {
          x <- scale * tcrossprod(x = c(0.1, 0.7, -0.3))
          testthat::expect_equal(
            object = tcrossprod(x = simStateSpace:::.CholPSD(x = x)) / scale,
            expected = x / scale,
            tolerance = 1e-7
          )
        }
      }
    )
  },
  text = "test-simStateSpace-chol-psd"
)
