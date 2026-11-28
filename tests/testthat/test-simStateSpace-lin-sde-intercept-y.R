## ---- test-simStateSpace-lin-sde-intercept-y
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "inverse of LinSDEMeanY"),
      code = {
        testthat::skip_on_cran()
        nu <- c(0.1, -0.3, 0.2, 0)
        lambda <- matrix(
          data = c(1, 0.8, 0, 0, 0, 0, 1, 0.6),
          nrow = 4
        )
        mean_eta <- c(1.5, -0.5)
        mean_y <- c(2, 1, -1, 0.5)
        intercept <- LinSDEInterceptY(
          mean_y = mean_y,
          mean_eta = mean_eta,
          lambda = lambda
        )
        # nu = mean_y - lambda mean_eta
        testthat::expect_equal(
          object = c(intercept),
          expected = c(mean_y - lambda %*% mean_eta),
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(
            LinSDEInterceptY(
              mean_y = LinSDEMeanY(
                nu = nu,
                lambda = lambda,
                mean_eta = mean_eta
              ),
              mean_eta = mean_eta,
              lambda = lambda
            )
          ),
          expected = nu,
          tolerance = tol
        )
      }
    )
  },
  text = "test-simStateSpace-lin-sde-intercept-y",
  tol = 1e-10
)
