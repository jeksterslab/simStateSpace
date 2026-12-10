## ---- test-simStateSpace-ssm-moments-wide
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sigma_trait <- matrix(data = c(1, 0.5, 0.5, 1), nrow = 2)
    beta <- matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2)
    psi <- matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)
    ssm <- simStateSpace::RICLPM2SSM(
      mu = c(1, 2),
      sigma_trait_l = t(x = chol(x = sigma_trait)),
      beta = beta,
      psi_l = t(x = chol(x = psi))
    )
    testthat::test_that(
      desc = paste(text, "RI-CLPM closed form"),
      code = {
        out <- simStateSpace::SSMMomentsWide(x = ssm, time = 4)
        sigma_within <- simStateSpace::SSMCovEta(beta = beta, psi = psi)
        expected <- matrix(data = 0, nrow = 8, ncol = 8)
        for (s in 1:4) {
          for (t in 1:4) {
            power <- diag(x = 2)
            for (j in seq_len(length.out = abs(x = s - t))) {
              power <- beta %*% power
            }
            block <- if (s >= t) {
              power %*% sigma_within
            } else {
              sigma_within %*% t(x = power)
            }
            expected[(s - 1) * 2 + 1:2, (t - 1) * 2 + 1:2] <- sigma_trait +
              block
          }
        }
        testthat::expect_equal(
          object = unname(obj = out$cov),
          expected = expected
        )
        testthat::expect_equal(
          object = unname(obj = out$mean),
          expected = rep(x = c(1, 2), times = 4)
        )
        testthat::expect_identical(
          object = names(x = out$mean),
          expected = c(
            "y1_1", "y2_1", "y1_2", "y2_2", "y1_3", "y2_3", "y1_4", "y2_4"
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "irregular intervals"),
      code = {
        phi <- matrix(data = c(-0.7, 0.2, 0.1, -0.7), nrow = 2)
        ct <- simStateSpace::CTPanel2SSM(
          mu = c(0, 0),
          sigma_trait_l = diag(x = 0.5, nrow = 2),
          phi = phi,
          sigma_l = diag(x = 0.8, nrow = 2),
          theta_l = diag(x = 0.4, nrow = 2),
          delta_t = 0.5
        )
        testthat::expect_equal(
          object = simStateSpace::SSMMomentsWide(
            x = ct,
            time = 3,
            delta_t = c(0.5, 0.5)
          ),
          expected = simStateSpace::SSMMomentsWide(x = ct, time = 3)
        )
        out <- simStateSpace::SSMMomentsWide(
          x = ct,
          time = 3,
          delta_t = c(0.5, 2)
        )
        sigma_within <- tcrossprod(x = ct$sigma0_l)[3:4, 3:4]
        testthat::expect_equal(
          object = unname(obj = out$cov[5:6, 1:2]),
          expected = diag(x = 0.25, nrow = 2) +
            simStateSpace::ExpMat(x = phi * 2.5) %*% sigma_within
        )
        testthat::expect_error(
          object = simStateSpace::SSMMomentsWide(
            x = ssm,
            time = 3,
            delta_t = c(1, 2)
          ),
          regexp = "continuous-time"
        )
        testthat::expect_error(
          object = simStateSpace::SSMMomentsWide(x = ssm, time = 1),
          regexp = "time"
        )
      }
    )
  },
  text = "test-simStateSpace-ssm-moments-wide"
)
