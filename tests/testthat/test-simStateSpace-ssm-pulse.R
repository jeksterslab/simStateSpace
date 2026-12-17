## ---- test-simStateSpace-ssm-pulse
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    beta <- matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2)
    psi <- matrix(data = c(0.5, 0.1, 0.1, 0.8), nrow = 2)
    ssm <- simStateSpace::RICLPM2SSM(
      mu = c(1, 2),
      sigma_trait_l = diag(x = 2),
      beta = beta,
      psi_l = t(x = chol(x = psi))
    )
    testthat::test_that(
      desc = paste(text, "powers of beta"),
      code = {
        out <- simStateSpace::SSMPulse(x = ssm, lag = 1:2)
        testthat::expect_equal(
          object = out$effect[out$lag == 1],
          expected = as.vector(x = beta)
        )
        testthat::expect_equal(
          object = out$effect[out$lag == 2],
          expected = as.vector(x = beta %*% beta)
        )
        testthat::expect_identical(
          object = out$from[1:4],
          expected = c("y1", "y1", "y2", "y2")
        )
        testthat::expect_identical(
          object = out$to[1:4],
          expected = c("y1", "y2", "y1", "y2")
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "standardized"),
      code = {
        sd_within <- sqrt(
          x = diag(x = simStateSpace::SSMCovEta(beta = beta, psi = psi))
        )
        out <- simStateSpace::SSMPulse(x = ssm, lag = 1, std = TRUE)
        testthat::expect_equal(
          object = out$effect[2],
          expected = beta[2, 1] * sd_within[1] / sd_within[2]
        )
        testthat::expect_error(
          object = simStateSpace::SSMPulse(x = ssm, lag = 0),
          regexp = "lag"
        )
        testthat::expect_error(
          object = simStateSpace::SSMPulse(x = unclass(x = ssm)[1:8]),
          regexp = "dynamic"
        )
        bad <- ssm
        bad$dynamic <- 3L
        testthat::expect_error(
          object = simStateSpace::SSMPulse(x = bad),
          regexp = "one state per observed variable"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "standardized effects need positive variances"),
      code = {
        testthat::skip_on_cran()
        x <- simStateSpace::CLPM2SSM(
          mu = c(0, 0),
          beta = diag(x = 0.5, nrow = 2),
          psi_l = diag(x = 2),
          sigma0_dyn_l = diag(x = c(1, 0))
        )
        testthat::expect_s3_class(
          object = simStateSpace::SSMPulse(x = x),
          class = "data.frame"
        )
        testthat::expect_error(
          object = simStateSpace::SSMPulse(x = x, std = TRUE),
          regexp = "positive variances"
        )
        testthat::expect_error(
          object = simStateSpace::SSMPseudoTrue(
            x = x,
            fit = simStateSpace::CLPM2SSM(
              mu = c(0.1, 0.1),
              beta = diag(x = 0.5, nrow = 2),
              psi_l = diag(x = 2)
            ),
            time = 3,
            std = TRUE
          )
        )
      }
    )
  },
  text = "test-simStateSpace-ssm-pulse"
)
