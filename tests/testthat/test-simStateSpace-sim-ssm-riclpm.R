## ---- test-simStateSpace-sim-ssm-riclpm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "same data as SimSSMFixed()"),
      code = {
        ssm <- simStateSpace::RICLPM2SSM(
          mu = c(3, 2),
          sigma_trait_l = diag(x = 2),
          beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
          psi_l = diag(x = 0.7, nrow = 2)
        )
        set.seed(seed = 42)
        sim <- simStateSpace::SimSSMRICLPM(
          n = 3,
          time = 4,
          mu = c(3, 2),
          sigma_trait_l = diag(x = 2),
          beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
          psi_l = diag(x = 0.7, nrow = 2)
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
          expected = "riclpm"
        )
        testthat::expect_identical(object = sim$args$ssm, expected = ssm)
        testthat::expect_s3_class(object = sim, class = "simstatespace")
      }
    )
  },
  text = "test-simStateSpace-sim-ssm-riclpm"
)
