## ---- test-simStateSpace-lcs-2-ssm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    b <- matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2)
    testthat::test_that(
      desc = paste(text, "vignette matrices"),
      code = {
        ssm <- simStateSpace::LCS2SSM(
          mu0 = c(2, 1, 0.5, 0.4),
          sigma0_l = diag(x = 4),
          b = b,
          theta_l = diag(x = sqrt(x = 0.2), nrow = 2)
        )
        testthat::expect_equal(
          object = ssm$beta,
          expected = matrix(
            data = c(
              0.8, 0.2, 0, 0,
              0.1, 0.7, 0, 0,
              1, 0, 1, 0,
              0, 1, 0, 1
            ),
            nrow = 4
          )
        )
        testthat::expect_equal(
          object = ssm$psi_l,
          expected = matrix(data = 0, nrow = 4, ncol = 4)
        )
        testthat::expect_equal(
          object = ssm$lambda,
          expected = cbind(diag(x = 2), matrix(data = 0, nrow = 2, ncol = 2))
        )
        testthat::expect_identical(
          object = ssm$states,
          expected = c("level_1", "level_2", "slope_1", "slope_2")
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "no slope, innovations"),
      code = {
        ssm <- simStateSpace::LCS2SSM(
          mu0 = c(2, 1),
          sigma0_l = diag(x = 2),
          b = b,
          psi_l = diag(x = 0.3, nrow = 2),
          slope = FALSE
        )
        testthat::expect_equal(object = ssm$beta, expected = diag(x = 2) + b)
        testthat::expect_equal(
          object = ssm$psi_l,
          expected = diag(x = 0.3, nrow = 2)
        )
        testthat::expect_error(
          object = simStateSpace::LCS2SSM(
            mu0 = c(2, 1),
            sigma0_l = diag(x = 2),
            b = b
          ),
          regexp = "mu0"
        )
      }
    )
  },
  text = "test-simStateSpace-lcs-2-ssm"
)
