## ---- test-simStateSpace-riclpm-2-ssm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sigma_trait <- matrix(data = c(1, 0.5, 0.5, 1), nrow = 2)
    beta <- matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2)
    psi <- matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)
    zero <- matrix(data = 0, nrow = 2, ncol = 2)
    ssm <- simStateSpace::RICLPM2SSM(
      mu = c(3, 2),
      sigma_trait_l = t(x = chol(x = sigma_trait)),
      beta = beta,
      psi_l = t(x = chol(x = psi))
    )
    testthat::test_that(
      desc = paste(text, "vignette matrices"),
      code = {
        sigma_within <- simStateSpace::SSMCovEta(beta = beta, psi = psi)
        sigma0 <- rbind(
          cbind(sigma_trait, zero),
          cbind(zero, sigma_within)
        )
        testthat::expect_equal(
          object = ssm$sigma0_l,
          expected = t(x = chol(x = sigma0))
        )
        testthat::expect_equal(
          object = ssm$beta,
          expected = rbind(cbind(diag(x = 2), zero), cbind(zero, beta))
        )
        testthat::expect_equal(
          object = tcrossprod(x = ssm$psi_l),
          expected = rbind(cbind(zero, zero), cbind(zero, psi))
        )
        testthat::expect_equal(
          object = ssm$lambda,
          expected = cbind(diag(x = 2), diag(x = 2))
        )
        testthat::expect_equal(object = ssm$mu0, expected = c(3, 2, 0, 0))
        testthat::expect_equal(object = ssm$theta_l, expected = zero)
        testthat::expect_identical(
          object = ssm$states,
          expected = c("trait_1", "trait_2", "within_1", "within_2")
        )
        testthat::expect_identical(object = ssm$dynamic, expected = 3:4)
        testthat::expect_s3_class(
          object = ssm,
          class = c("riclpm", "ssmmodel"),
          exact = FALSE
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "sigma0_dyn_l"),
      code = {
        out <- simStateSpace::RICLPM2SSM(
          mu = c(3, 2),
          sigma_trait_l = t(x = chol(x = sigma_trait)),
          beta = diag(x = 2),
          psi_l = t(x = chol(x = psi)),
          sigma0_dyn_l = diag(x = 2)
        )
        testthat::expect_equal(
          object = out$sigma0_l[3:4, 3:4],
          expected = diag(x = 2)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "column matrix mu"),
      code = {
        testthat::expect_identical(
          object = simStateSpace::RICLPM2SSM(
            mu = matrix(data = c(3, 2), ncol = 1),
            sigma_trait_l = t(x = chol(x = sigma_trait)),
            beta = beta,
            psi_l = t(x = chol(x = psi))
          )$mu0,
          expected = ssm$mu0
        )
        testthat::expect_error(
          object = simStateSpace::LCS2SSM(
            mu0 = diag(x = 4),
            sigma0_l = diag(x = 4),
            b = diag(x = 2)
          ),
          regexp = "vector of length"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::expect_error(
          object = simStateSpace::RICLPM2SSM(
            mu = 1,
            sigma_trait_l = 1,
            beta = 1.1,
            psi_l = 1
          ),
          regexp = "not stable"
        )
        testthat::expect_error(
          object = simStateSpace::RICLPM2SSM(
            mu = c(1, 2),
            sigma_trait_l = 1,
            beta = beta,
            psi_l = diag(x = 2)
          ),
          regexp = "sigma_trait_l"
        )
        testthat::expect_error(
          object = simStateSpace::RICLPM2SSM(
            mu = c(1, 2),
            sigma_trait_l = diag(x = 2),
            beta = beta,
            psi_l = matrix(data = 1, nrow = 2, ncol = 2)
          ),
          regexp = "lower triangular"
        )
        testthat::expect_error(
          object = simStateSpace::RICLPM2SSM(
            mu = c(1, NA),
            sigma_trait_l = diag(x = 2),
            beta = beta,
            psi_l = diag(x = 2)
          ),
          regexp = "finite"
        )
      }
    )
  },
  text = "test-simStateSpace-riclpm-2-ssm"
)
