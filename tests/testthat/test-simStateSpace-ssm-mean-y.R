## ---- test-simStateSpace-ssm-mean-y
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        nu <- c(0.5, 1, -0.5, 0.2)
        lambda <- matrix(
          data = c(1, 0.8, 0, 0, 0, 0, 1, 0.6, 0, 0, 0, 1),
          nrow = 4
        )
        mean_eta <- c(1, -2, 0.5)
        mean_y <- SSMMeanY(
          nu = nu,
          lambda = lambda,
          mean_eta = mean_eta
        )
        testthat::expect_true(
          object = is.null(x = dim(x = mean_y)) && length(x = mean_y) == 4
        )
        # mean_y = nu + lambda mean_eta
        testthat::expect_true(
          object = all(
            abs(x = mean_y - c(nu + lambda %*% mean_eta)) <= tol
          )
        )
        # round trip
        testthat::expect_true(
          object = all(
            abs(
              x = SSMInterceptY(
                mean_y = mean_y,
                mean_eta = mean_eta,
                lambda = lambda
              ) - nu
            ) <= tol
          )
        )
      }
    )
  },
  text = "test-simStateSpace-ssm-mean-y",
  tol = 1e-10
)
