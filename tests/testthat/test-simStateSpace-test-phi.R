## ---- test-simStateSpace-test-phi
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "stable drift, nonpositive diagonal"),
      code = {
        testthat::skip_on_cran()
        phi <- matrix(
          data = c(
            -0.357, 0.771, -0.450,
            0.0, -0.511, 0.729,
            0, 0, -0.693
          ),
          nrow = 3
        )
        testthat::expect_true(
          object = TestPhi(phi = phi)
        )
        # a stricter margin than the spectral abscissa fails
        testthat::expect_false(
          object = TestPhi(phi = phi, margin = -0.5)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "positive diagonal"),
      code = {
        testthat::skip_on_cran()
        # stable, but a diagonal value is above auto_ubound = 0
        phi <- matrix(
          data = c(0.10, -2.00, 1.00, -1.00),
          nrow = 2
        )
        testthat::expect_true(
          object = TestPhiHurwitz(phi = phi)
        )
        testthat::expect_false(
          object = TestPhi(phi = phi)
        )
        testthat::expect_true(
          object = TestPhi(phi = phi, auto_ubound = 0.2)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "unstable"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_false(
          object = TestPhi(phi = diag(x = 0.1, nrow = 2))
        )
      }
    )
  },
  text = "test-simStateSpace-test-phi",
  tol = 1e-10
)
