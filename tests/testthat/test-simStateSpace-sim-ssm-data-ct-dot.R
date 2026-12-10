## ---- test-simStateSpace-sim-ssm-data-ct-dot
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "one person, latent states only"),
      code = {
        testthat::skip_on_cran()
        set.seed(seed = 42)
        out <- simStateSpace:::.SimSSMDataCT(
          n = 1,
          time = 4,
          delta_t = c(0.5, 1, 0.25),
          mu0 = 0,
          sigma0_l = matrix(data = 1),
          iota = 0,
          phi = matrix(data = -0.5),
          sigma_l = matrix(data = 1)
        )
        testthat::expect_length(
          object = out,
          n = 1
        )
        testthat::expect_identical(
          object = out[[1]]$y,
          expected = out[[1]]$eta
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "a full cache is cleared between persons"),
      code = {
        testthat::skip_on_cran()
        set.seed(seed = 42)
        time <- 10003
        # more distinct intervals than the cache holds (10,000)
        delta_t <- 0.1 + stats::runif(n = time - 1)
        out <- simStateSpace:::.SimSSMDataCT(
          n = 2,
          time = time,
          delta_t = delta_t,
          mu0 = 0,
          sigma0_l = matrix(data = 1),
          iota = 0,
          phi = matrix(data = -0.5),
          sigma_l = matrix(data = 1),
          nu = 0,
          lambda = matrix(data = 1),
          theta_l = matrix(data = 0.5)
        )
        testthat::expect_true(
          object = all(
            is.finite(x = unlist(x = lapply(X = out, FUN = `[[`, "y")))
          )
        )
      }
    )
  },
  text = "test-simStateSpace-sim-ssm-data-ct-dot"
)
