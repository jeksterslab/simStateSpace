## ---- test-simStateSpace-sim-ssm-lcs
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "same data as SimSSMFixed()"),
      code = {
        ssm <- simStateSpace::LCS2SSM(
          mu0 = c(2, 1, 0.5, 0.4),
          sigma0_l = diag(x = 4),
          b = matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2),
          theta_l = diag(x = 0.4, nrow = 2)
        )
        set.seed(seed = 42)
        sim <- simStateSpace::SimSSMLCS(
          n = 3,
          time = 4,
          mu0 = c(2, 1, 0.5, 0.4),
          sigma0_l = diag(x = 4),
          b = matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2),
          theta_l = diag(x = 0.4, nrow = 2)
        )
        set.seed(seed = 42)
        fixed <- simStateSpace::SimSSMFixed(
          n = 3,
          time = 4,
          mu0 = ssm$mu0,
          sigma0_l = ssm$sigma0_l,
          alpha = ssm$alpha,
          beta = ssm$beta,
          psi_l = ssm$psi_l,
          nu = ssm$nu,
          lambda = ssm$lambda,
          theta_l = ssm$theta_l
        )
        testthat::expect_equal(
          object = as.data.frame(x = sim),
          expected = as.data.frame(x = fixed)
        )
        testthat::expect_identical(
          object = sim$model$model,
          expected = "lcs"
        )
        testthat::expect_identical(object = sim$args$ssm, expected = ssm)
        testthat::expect_s3_class(object = sim, class = "simstatespace")
      }
    )
  },
  text = "test-simStateSpace-sim-ssm-lcs"
)
