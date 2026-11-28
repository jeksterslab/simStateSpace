## ---- test-simStateSpace-lin-sde-intercept-eta
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, "inverse of LinSDEMeanEta"),
      code = {
        testthat::skip_on_cran()
        iota <- c(0.5, -0.2, 1)
        phi <- matrix(
          data = c(-0.357, 0.771, -0.450, 0.0, -0.511, 0.729, 0, 0, -0.693),
          nrow = 3
        )
        mean_eta <- c(1, 2, 3)
        intercept <- LinSDEInterceptEta(phi = phi, mean_eta = mean_eta)
        # iota = -phi mean
        testthat::expect_equal(
          object = c(intercept),
          expected = c(-phi %*% mean_eta),
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(
            LinSDEInterceptEta(
              phi = phi,
              mean_eta = LinSDEMeanEta(phi = phi, iota = iota)
            )
          ),
          expected = iota,
          tolerance = tol
        )
      }
    )
  },
  text = "test-simStateSpace-lin-sde-intercept-eta",
  tol = 1e-10
)
