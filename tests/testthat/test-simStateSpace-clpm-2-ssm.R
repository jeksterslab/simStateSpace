## ---- test-simStateSpace-clpm-2-ssm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "stationary mean and covariance"),
      code = {
        beta <- matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2)
        psi <- matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)
        ssm <- simStateSpace::CLPM2SSM(
          mu = c(3, 2),
          beta = beta,
          psi_l = t(x = chol(x = psi))
        )
        testthat::expect_equal(
          object = simStateSpace::SSMMeanEta(
            beta = ssm$beta,
            alpha = ssm$alpha
          ),
          expected = c(3, 2)
        )
        testthat::expect_equal(
          object = tcrossprod(x = ssm$sigma0_l),
          expected = simStateSpace::SSMCovEta(beta = beta, psi = psi)
        )
        testthat::expect_equal(object = ssm$lambda, expected = diag(x = 2))
        testthat::expect_identical(object = ssm$dynamic, expected = 1:2)
      }
    )
  },
  text = "test-simStateSpace-clpm-2-ssm"
)
