## ---- test-simStateSpace-ssm-cov-eta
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
        beta <- matrix(
          data = c(0.7, 0.5, -0.1, 0.0, 0.6, 0.4, 0, 0, 0.5),
          nrow = 3
        )
        psi <- matrix(
          data = c(0.3, 0.1, 0, 0.1, 0.2, 0.05, 0, 0.05, 0.4),
          nrow = 3
        )
        cov_eta <- SSMCovEta(
          beta = beta,
          psi = psi
        )
        testthat::expect_true(
          object = isSymmetric(object = cov_eta)
        )
        # cov = beta cov beta' + psi
        testthat::expect_true(
          object = all(
            abs(x = cov_eta - (beta %*% cov_eta %*% t(x = beta) + psi)) <= tol
          )
        )
        testthat::expect_true(
          object = all(eigen(x = cov_eta, symmetric = TRUE)$values > 0)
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
            object = SSMCovEta(
              beta = beta,
              psi = diag(x = 2)
            ),
            regexp = "`beta` is not stable",
            fixed = TRUE
          )
        }
      }
    )
  },
  text = "test-simStateSpace-ssm-cov-eta",
  tol = 1e-10
)
