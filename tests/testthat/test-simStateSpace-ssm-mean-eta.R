## ---- test-simStateSpace-ssm-mean-eta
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
        alpha <- c(0.5, -0.2, 1)
        beta <- matrix(
          data = c(0.7, 0.5, -0.1, 0.0, 0.6, 0.4, 0, 0, 0.5),
          nrow = 3
        )
        mean_eta <- SSMMeanEta(
          beta = beta,
          alpha = alpha
        )
        testthat::expect_true(
          object = is.null(x = dim(x = mean_eta)) && length(x = mean_eta) == 3
        )
        # mean = alpha + beta mean
        testthat::expect_true(
          object = all(
            abs(x = mean_eta - c(alpha + beta %*% mean_eta)) <= tol
          )
        )
        # round trip
        testthat::expect_true(
          object = all(
            abs(
              x = SSMInterceptEta(
                beta = beta,
                mean_eta = mean_eta
              ) - alpha
            ) <= tol
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "a system that is not stable stops"),
      code = {
        testthat::skip_on_cran()
        systems <- list(
          unstable = matrix(data = c(2, 0.2, 0, 0.5), nrow = 2),
          negative = matrix(data = c(-1.5, 0.2, 0, 0.5), nrow = 2),
          unit_root = matrix(data = c(1, 0.2, 0, 0.5), nrow = 2)
        )
        for (beta in systems) {
          testthat::expect_error(
            object = SSMMeanEta(
              beta = beta,
              alpha = c(1, 1)
            ),
            regexp = "`beta` is not stable",
            fixed = TRUE
          )
        }
      }
    )
  },
  text = "test-simStateSpace-ssm-mean-eta",
  tol = 1e-10
)
