## ---- test-simStateSpace-ssm-intercept-eta
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "inverse of SSMMeanEta"),
      code = {
        testthat::skip_on_cran()
        alpha <- c(0.5, -0.2, 1)
        beta <- matrix(
          data = c(0.7, 0.5, -0.1, 0.0, 0.6, 0.4, 0, 0, 0.5),
          nrow = 3
        )
        mean_eta <- c(1, 2, 3)
        intercept <- SSMInterceptEta(beta = beta, mean_eta = mean_eta)
        # alpha = (I - beta) mean
        testthat::expect_equal(
          object = c(intercept),
          expected = c((diag(x = 3) - beta) %*% mean_eta),
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(SSMMeanEta(beta = beta, alpha = intercept)),
          expected = mean_eta,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(
            SSMInterceptEta(
              beta = beta,
              mean_eta = SSMMeanEta(beta = beta, alpha = alpha)
            )
          ),
          expected = alpha,
          tolerance = tol
        )
      }
    )
  },
  text = "test-simStateSpace-ssm-intercept-eta",
  tol = 1e-10
)
