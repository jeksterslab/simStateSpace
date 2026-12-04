## ---- test-simStateSpace-ct-panel-2-ssm
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    phi <- matrix(data = c(-0.7, 0.2, 0.1, -0.7), nrow = 2)
    sigma_l <- diag(x = 0.8, nrow = 2)
    ssm <- simStateSpace::CTPanel2SSM(
      mu = c(1, 2),
      sigma_trait_l = diag(x = 0.5, nrow = 2),
      phi = phi,
      sigma_l = sigma_l,
      theta_l = diag(x = 0.4, nrow = 2),
      delta_t = 0.5
    )
    testthat::test_that(
      desc = paste(text, "discretization and stationary start"),
      code = {
        within <- simStateSpace::LinSDE2SSM(
          iota = c(0, 0),
          phi = phi,
          sigma_l = sigma_l,
          delta_t = 0.5
        )
        testthat::expect_equal(
          object = ssm$beta[3:4, 3:4],
          expected = within$beta
        )
        testthat::expect_equal(
          object = tcrossprod(x = ssm$sigma0_l)[3:4, 3:4],
          expected = simStateSpace::LinSDECovEta(
            phi = phi,
            sigma = tcrossprod(x = sigma_l)
          )
        )
        testthat::expect_equal(object = ssm$delta_t, expected = 0.5)
        testthat::expect_equal(
          object = ssm$linsde$phi[3:4, 3:4],
          expected = phi
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "LinSDE form gives the same transition"),
      code = {
        full <- simStateSpace::LinSDE2SSM(
          iota = ssm$linsde$iota,
          phi = ssm$linsde$phi,
          sigma_l = ssm$linsde$sigma_l,
          delta_t = 0.5
        )
        testthat::expect_equal(object = full$beta, expected = ssm$beta)
        testthat::expect_equal(
          object = tcrossprod(x = full$psi_l),
          expected = tcrossprod(x = ssm$psi_l)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::expect_error(
          object = simStateSpace::CTPanel2SSM(
            mu = 0,
            sigma_trait_l = 1,
            phi = 0.1,
            sigma_l = 1
          ),
          regexp = "Hurwitz"
        )
        testthat::expect_error(
          object = simStateSpace::CTPanel2SSM(
            mu = 0,
            sigma_trait_l = 1,
            phi = -0.1,
            sigma_l = 1,
            delta_t = 0
          ),
          regexp = "delta_t"
        )
      }
    )
  },
  text = "test-simStateSpace-ct-panel-2-ssm"
)
