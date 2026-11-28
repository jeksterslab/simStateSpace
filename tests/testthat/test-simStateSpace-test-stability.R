## ---- test-simStateSpace-test-stability
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "stable"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_true(
          object = TestStability(
            x = matrix(
              data = c(
                -0.357, 0.771, -0.450,
                0.0, -0.511, 0.729,
                0, 0, -0.693
              ),
              nrow = 3
            )
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "unstable"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_false(
          object = TestStability(
            x = matrix(
              data = c(0.10, -0.40, 0.50, 0.20),
              nrow = 2
            )
          )
        )
      }
    )
  },
  text = "test-simStateSpace-test-stability",
  tol = 1e-10
)
