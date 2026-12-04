## ---- test-simStateSpace-lcmsr-2-ssm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "vignette matrices"),
      code = {
        sigma_growth <- diag(x = c(1, 1, 0.1, 0.1))
        beta <- matrix(data = c(0.40, 0.10, 0.15, 0.30), nrow = 2)
        psi <- matrix(data = c(0.4, 0.1, 0.1, 0.4), nrow = 2)
        ssm <- simStateSpace::LCMSR2SSM(
          mu_growth = c(2, 1, 0.5, 0.3),
          sigma_growth_l = t(x = chol(x = sigma_growth)),
          beta = beta,
          psi_l = t(x = chol(x = psi))
        )
        zero <- matrix(data = 0, nrow = 2, ncol = 2)
        growth <- rbind(
          cbind(diag(x = 2), diag(x = 2)),
          cbind(zero, diag(x = 2))
        )
        testthat::expect_equal(
          object = ssm$beta,
          expected = rbind(
            cbind(growth, rbind(zero, zero)),
            cbind(zero, zero, beta)
          )
        )
        testthat::expect_equal(
          object = tcrossprod(x = ssm$sigma0_l)[5:6, 5:6],
          expected = simStateSpace::SSMCovEta(beta = beta, psi = psi)
        )
        testthat::expect_equal(
          object = ssm$lambda,
          expected = cbind(diag(x = 2), zero, diag(x = 2))
        )
        testthat::expect_equal(
          object = ssm$mu0,
          expected = c(2, 1, 0.5, 0.3, 0, 0)
        )
        testthat::expect_identical(object = ssm$dynamic, expected = 5:6)
      }
    )
  },
  text = "test-simStateSpace-lcmsr-2-ssm"
)
