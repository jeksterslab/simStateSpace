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

## ---- test-simStateSpace-sim-ssm-data-ct-dot-covariates
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    p <- 2
    time <- 5
    # singular drift: the first state has no decay
    phi <- matrix(data = c(0, 0, 0.6, -0.5), nrow = p)
    mu0 <- c(1, -1)
    iota <- c(0.2, -0.1)
    gamma <- matrix(data = c(0.5, 0, -0.3, 0.2), nrow = p)
    zero <- matrix(data = 0, nrow = p, ncol = p)
    x <- matrix(
      data = c(1, -1, 2, 0.5, -0.5, 3, 0, 1, -2, 0.25),
      nrow = p
    )
    Run <- function(fun, delta_t, type, sigma0_l = zero, sigma_l = zero) {
      vary <- grepl(pattern = "IVary", x = fun)
      Set <- function(v) {
        if (vary) {
          list(v)
        } else {
          v
        }
      }
      set.seed(seed = 42)
      do.call(
        what = fun,
        args = list(
          n = 1,
          time = time,
          delta_t = delta_t,
          mu0 = Set(mu0),
          sigma0_l = Set(sigma0_l),
          iota = Set(iota),
          phi = Set(phi),
          sigma_l = Set(sigma_l),
          nu = Set(c(0, 0)),
          lambda = Set(diag(x = p)),
          theta_l = Set(zero),
          type = type,
          x = list(x),
          gamma = Set(gamma)
        )
      )$data[[1]]$eta
    }
    # Runge-Kutta solution of d eta / dt = iota + phi eta + gamma x_j
    # over (t_{j - 1}, t_j], with `x_j` held constant
    Solve <- function(delta_t, steps = 2000) {
      eta <- matrix(data = 0, nrow = time, ncol = p)
      eta[1, ] <- mu0
      for (j in 2:time) {
        h <- delta_t[j - 1] / steps
        drift <- iota + gamma %*% x[, j]
        state <- eta[j - 1, ]
        for (s in seq_len(length.out = steps)) {
          k1 <- drift + phi %*% state
          k2 <- drift + phi %*% (state + h / 2 * k1)
          k3 <- drift + phi %*% (state + h / 2 * k2)
          k4 <- drift + phi %*% (state + h * k3)
          state <- state + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        }
        eta[j, ] <- state
      }
      eta
    }
    funs <- c("SimSSMLinSDEFixed", "SimSSMLinSDEIVary")
    testthat::test_that(
      desc = paste(text, "zero-order hold in the drift"),
      code = {
        testthat::skip_on_cran()
        irregular <- c(0.25, 2, 0.75, 1.5)
        for (fun in funs) {
          testthat::expect_equal(
            object = unname(obj = Run(fun = fun, delta_t = 0.8, type = 1)),
            expected = Solve(delta_t = rep(x = 0.8, times = time - 1)),
            tolerance = tol
          )
          testthat::expect_equal(
            object = unname(
              obj = Run(fun = fun, delta_t = irregular, type = 1)
            ),
            expected = Solve(delta_t = irregular),
            tolerance = tol
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "no covariate effect on the first occasion"),
      code = {
        testthat::skip_on_cran()
        chol_l <- diag(x = c(0.5, 0.4))
        for (fun in funs) {
          testthat::expect_identical(
            object = Run(
              fun = fun,
              delta_t = 0.8,
              type = 1,
              sigma0_l = chol_l,
              sigma_l = chol_l
            )[1, ],
            expected = Run(
              fun = fun,
              delta_t = 0.8,
              type = 0,
              sigma0_l = chol_l,
              sigma_l = chol_l
            )[1, ]
          )
        }
      }
    )
  },
  text = "test-simStateSpace-sim-ssm-data-ct-dot-covariates",
  tol = 1e-8
)
