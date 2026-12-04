## ---- test-simStateSpace-gclm-2-ssm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "stationary start and structure"),
      code = {
        beta <- matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2)
        m <- matrix(data = c(0.2, 0.1, 0.1, 0.2), nrow = 2)
        psi_l <- t(x = chol(x = matrix(data = c(0.4, 0.1, 0.1, 0.4), nrow = 2)))
        ssm <- simStateSpace::GCLM2SSM(
          mu = c(1, 2),
          sigma_trait_l = diag(x = 0.5, nrow = 2),
          beta = beta,
          m = m,
          psi_l = psi_l
        )
        cov_1 <- tcrossprod(x = ssm$sigma0_l)
        cov_2 <- ssm$beta %*% cov_1 %*% t(x = ssm$beta) +
          tcrossprod(x = ssm$psi_l)
        testthat::expect_equal(object = cov_2, expected = cov_1)
        testthat::expect_equal(object = ssm$beta[3:4, 5:6], expected = m)
        testthat::expect_equal(
          object = ssm$psi_l[5:6, 3:4],
          expected = psi_l
        )
        testthat::expect_equal(
          object = ssm$lambda[, 5:6],
          expected = matrix(data = 0, nrow = 2, ncol = 2)
        )
        testthat::expect_identical(
          object = ssm$states[5:6],
          expected = c("shock_1", "shock_2")
        )
        testthat::expect_identical(object = ssm$dynamic, expected = 3:4)
      }
    )
  },
  text = "test-simStateSpace-gclm-2-ssm"
)
