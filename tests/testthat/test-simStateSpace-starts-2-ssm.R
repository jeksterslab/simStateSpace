## ---- test-simStateSpace-starts-2-ssm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "vignette matrices"),
      code = {
        ssm <- simStateSpace::STARTS2SSM(
          mu = 3,
          sigma_trait_l = sqrt(x = 0.5),
          beta = 0.6,
          psi_l = sqrt(x = 0.32),
          theta_l = sqrt(x = 0.3)
        )
        testthat::expect_equal(
          object = tcrossprod(x = ssm$sigma0_l),
          expected = diag(x = c(0.5, 0.32 / (1 - 0.6^2)))
        )
        testthat::expect_equal(
          object = ssm$beta,
          expected = diag(x = c(1, 0.6))
        )
        testthat::expect_equal(
          object = ssm$lambda,
          expected = matrix(data = c(1, 1), nrow = 1)
        )
        testthat::expect_equal(
          object = ssm$theta_l,
          expected = matrix(data = sqrt(x = 0.3))
        )
        testthat::expect_identical(
          object = ssm$states,
          expected = c("trait_1", "ar_1")
        )
        testthat::expect_identical(object = ssm$model, expected = "starts")
      }
    )
    testthat::test_that(
      desc = paste(text, "theta_l is required"),
      code = {
        testthat::expect_error(
          object = simStateSpace::STARTS2SSM(
            mu = 3,
            sigma_trait_l = 1,
            beta = 0.6,
            psi_l = 1
          )
        )
      }
    )
  },
  text = "test-simStateSpace-starts-2-ssm"
)
