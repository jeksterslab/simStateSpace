## ---- test-simStateSpace-sim-mu-n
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
        n <- 20
        mu <- c(1, -0.5, 0.2)
        vcov_mu_l <- t(
          x = chol(
            x = matrix(
              data = c(1, 0.3, 0, 0.3, 0.5, 0.1, 0, 0.1, 0.8),
              nrow = 3
            )
          )
        )
        set.seed(seed = 42)
        draws <- SimMuN(
          n = n,
          mu = mu,
          vcov_mu_l = vcov_mu_l
        )
        set.seed(seed = 42)
        z <- .RefStdNormal(n = n, q = 3)
        ref <- .RefDraw(
          n = n,
          z = z,
          make = function(i, z_i) {
            c(mu + vcov_mu_l %*% z_i)
          }
        )
        attr(x = ref, which = "attempts") <- NULL
        testthat::expect_equal(
          object = draws,
          expected = ref,
          tolerance = tol
        )
      }
    )
  },
  text = "test-simStateSpace-sim-mu-n",
  tol = 1e-12
)
