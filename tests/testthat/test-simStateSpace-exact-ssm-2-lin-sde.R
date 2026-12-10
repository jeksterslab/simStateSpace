## ---- test-simStateSpace-exact-ssm-2-lin-sde
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        delta_t <- 0.2
        k <- p <- 2
        iota <- c(
          0.32,
          0.23
        )
        phi <- matrix(
          data = c(
            -0.10,
            0.05,
            0.05,
            -0.10
          ),
          nrow = k
        )
        sigma <- matrix(
          data = c(
            2.79,
            0.06,
            0.06,
            3.27
          ),
          nrow = p
        )
        sigma_l <- t(x = chol(x = sigma))
        I <- diag(x = p)
        beta <- simStateSpace::ExpMat(
          x = phi * delta_t
        )
        alpha <- solve(
          a = phi,
          b = (beta - I) %*% iota
        )
        phi_hashtag <- kronecker(X = phi, Y = I) + kronecker(X = I, Y = phi)
        J <- diag(x = p * p)
        psi_vec <- solve(
          a = phi_hashtag,
          b = (
            simStateSpace::ExpMat(
              x = phi_hashtag * delta_t
            ) - J
          ) %*% c(sigma)
        )
        psi <- matrix(
          data = psi_vec,
          nrow = p
        )
        psi <- (psi + t(x = psi)) / 2
        psi_l <- t(x = chol(x = psi))
        linsde <- simStateSpace::SSM2LinSDE(
          alpha = alpha,
          beta = beta,
          psi_l = psi_l,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(linsde$iota) - c(iota)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(linsde$phi) - c(phi)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(linsde$sigma_l) - c(sigma_l)
            ) <= tol
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "zero and non-finite process noise"),
      code = {
        testthat::skip_on_cran()
        out <- simStateSpace:::.SSM2LinSDE(
          alpha = 0,
          beta = matrix(data = 0.5),
          psi_l = matrix(data = 0),
          delta_t = 1,
          tol = 1e-8
        )
        testthat::expect_equal(
          object = out$sigma_l,
          expected = matrix(data = 0)
        )
        testthat::expect_error(
          object = simStateSpace:::.SSM2LinSDE(
            alpha = 0,
            beta = matrix(data = 0.5),
            psi_l = matrix(data = Inf),
            delta_t = 1,
            tol = 1e-8
          ),
          regexp = "sigma must be finite."
        )
      }
    )
  },
  text = "test-simStateSpace-exact-ssm-2-lin-sde",
  tol = 1.0e-08
)
