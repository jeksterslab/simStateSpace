## ---- test-simStateSpace-lin-sde-cov-eta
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
        phi <- matrix(
          data = c(-0.357, 0.771, -0.450, 0.0, -0.511, 0.729, 0, 0, -0.693),
          nrow = 3
        )
        sigma <- matrix(
          data = c(
            0.24455556, 0.02201587, -0.05004762,
            0.02201587, 0.07067800, 0.01539456,
            -0.05004762, 0.01539456, 0.07553061
          ),
          nrow = 3
        )
        cov_eta <- LinSDECovEta(
          phi = phi,
          sigma = sigma
        )
        testthat::expect_true(
          object = isSymmetric(object = cov_eta)
        )
        # phi cov + cov phi' + sigma = 0
        testthat::expect_true(
          object = all(
            abs(x = phi %*% cov_eta + cov_eta %*% t(x = phi) + sigma) <= tol
          )
        )
        # internal solvers: A X + X B + C = 0
        syl <- .SolveSyl(
          A = phi,
          B = t(x = phi),
          C = sigma
        )
        testthat::expect_true(
          object = all(
            abs(x = phi %*% syl + syl %*% t(x = phi) + sigma) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = .SolveLya(
                A = phi,
                Q = sigma
              ) - cov_eta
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
          unstable = matrix(data = c(0.5, 0.2, 0, 0.1), nrow = 2),
          unit_root = matrix(data = c(0, 0.2, 0, -0.5), nrow = 2),
          oscillator = matrix(data = c(0, 1, -1, 0), nrow = 2)
        )
        for (phi in systems) {
          testthat::expect_error(
            object = LinSDECovEta(
              phi = phi,
              sigma = diag(x = 2)
            ),
            regexp = "`phi` is not stable",
            fixed = TRUE
          )
        }
      }
    )
  },
  text = "test-simStateSpace-lin-sde-cov-eta",
  tol = 1e-10
)
