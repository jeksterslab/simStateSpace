## ---- test-simStateSpace-test-phi-hurwitz
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "Hurwitz"),
      code = {
        testthat::skip_on_cran()
        phi <- matrix(
          data = c(
            0.10, -0.40,
            0.50, 0.20
          ),
          nrow = 2
        )
        testthat::expect_false(
          object = TestPhiHurwitz(phi = phi)
        )
        phi <- matrix(
          data = c(
            -0.50, -0.20,
            1.00, -0.30
          ),
          nrow = 2
        )
        testthat::expect_true(
          object = TestPhiHurwitz(phi = phi)
        )
        testthat::expect_true(
          object = TestPhiHurwitz(phi = phi, eps = 1e-12)
        )
      }
    )
  },
  text = "test-simStateSpace-test-phi-hurwitz",
  tol = 1e-10
)
