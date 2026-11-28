## ---- test-simStateSpace-test-stationarity
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "stationary"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_true(
          object = TestStationarity(
            x = matrix(
              data = c(0.5, 0.3, 0.2, 0.4),
              nrow = 2
            )
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "nonstationary"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_false(
          object = TestStationarity(
            x = matrix(
              data = c(0.9, -0.5, 0.8, 0.7),
              nrow = 2
            )
          )
        )
      }
    )
  },
  text = "test-simStateSpace-test-stationarity",
  tol = 1e-10
)
