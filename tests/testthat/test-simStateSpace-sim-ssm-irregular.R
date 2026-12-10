## ---- test-simStateSpace-sim-ssm-irregular
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    n <- 3
    time <- 6
    p <- 2
    k <- 3
    j <- 2
    mu0 <- c(1, -1)
    sigma0_l <- diag(x = c(1, 0.7))
    iota <- c(0.2, -0.1)
    mu <- c(0.5, -0.3)
    phi <- matrix(data = c(-0.4, -0.6, 0.6, -0.4), nrow = p)
    sigma_l <- diag(x = c(0.5, 0.4))
    nu <- c(0.5, 1, -0.5)
    lambda <- matrix(data = c(1, 0.8, 0, 0, 0.5, 1), nrow = k)
    theta_l <- diag(x = c(0.2, 0.3, 0.4))
    x <- lapply(
      X = seq_len(length.out = n),
      FUN = function(i) {
        matrix(data = seq_len(length.out = j * time) / 10, nrow = j)
      }
    )
    gamma <- matrix(data = c(0.5, 0, -0.3, 0.2), nrow = p)
    kappa <- matrix(data = c(0.1, 0.2, 0.3, -0.1, 0, 0.4), nrow = k)
    Run <- function(fun, delta_t, type) {
      vary <- grepl(pattern = "IVary", x = fun)
      Set <- function(v) {
        if (vary) {
          list(v)
        } else {
          v
        }
      }
      args <- list(
        n = n,
        time = time,
        delta_t = delta_t,
        mu0 = Set(mu0),
        sigma0_l = Set(sigma0_l),
        phi = Set(phi),
        sigma_l = Set(sigma_l),
        nu = Set(nu),
        lambda = Set(lambda),
        theta_l = Set(theta_l),
        type = type,
        x = x,
        gamma = Set(gamma),
        kappa = Set(kappa)
      )
      if (grepl(pattern = "OU", x = fun)) {
        args$mu <- Set(mu)
      } else {
        args$iota <- Set(iota)
      }
      set.seed(seed = 42)
      do.call(what = fun, args = args)
    }
    funs <- c(
      "SimSSMLinSDEFixed", "SimSSMLinSDEIVary",
      "SimSSMOUFixed", "SimSSMOUIVary"
    )
    testthat::test_that(
      desc = paste(text, "equal intervals reproduce the scalar path"),
      code = {
        for (fun in funs) {
          for (type in 0:2) {
            scalar <- Run(fun = fun, delta_t = 0.5, type = type)
            vector <- Run(
              fun = fun,
              delta_t = rep(x = 0.5, times = time - 1),
              type = type
            )
            listed <- Run(
              fun = fun,
              delta_t = rep(
                x = list(rep(x = 0.5, times = time - 1)),
                times = n
              ),
              type = type
            )
            for (person in seq_len(length.out = n)) {
              for (element in c("time", "y", "eta")) {
                testthat::expect_equal(
                  object = vector$data[[person]][[element]],
                  expected = scalar$data[[person]][[element]],
                  tolerance = tol
                )
                testthat::expect_equal(
                  object = listed$data[[person]][[element]],
                  expected = scalar$data[[person]][[element]],
                  tolerance = tol
                )
              }
            }
            testthat::expect_identical(
              object = vector$model$model,
              expected = scalar$model$model
            )
          }
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "person-specific times"),
      code = {
        delta_t <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            seq_len(length.out = time - 1) / i
          }
        )
        sim <- Run(fun = "SimSSMOUIVary", delta_t = delta_t, type = 1)
        for (person in seq_len(length.out = n)) {
          testthat::expect_equal(
            object = as.vector(x = sim$data[[person]]$time),
            expected = c(0, cumsum(x = delta_t[[person]])),
            tolerance = tol
          )
        }
        long <- as.data.frame(x = sim, burnin = 2)
        testthat::expect_identical(
          object = nrow(x = long),
          expected = as.integer(x = n * (time - 2))
        )
        testthat::expect_true(
          object = all(
            tapply(X = long$time, INDEX = long$id, FUN = min) == 0
          )
        )
        testthat::expect_error(
          object = as.data.frame(x = sim, long = FALSE)
        )
        grDevices::pdf(file = NULL)
        testthat::expect_silent(object = plot(x = sim))
        grDevices::dev.off()
      }
    )
    testthat::test_that(
      desc = paste(text, "exact transition over each interval"),
      code = {
        testthat::skip_on_cran()
        # one-dimensional OU, stationary start
        set.seed(seed = 42)
        sim <- SimSSMOUFixed(
          n = 5000,
          time = 3,
          delta_t = c(0.5, 2),
          mu0 = 0,
          sigma0_l = matrix(data = 1),
          mu = 0,
          phi = matrix(data = -0.5),
          sigma_l = matrix(data = 1),
          nu = 0,
          lambda = matrix(data = 1),
          theta_l = matrix(data = 0)
        )
        eta <- t(
          x = vapply(
            X = sim$data,
            FUN = function(i) {
              as.vector(x = i$eta)
            },
            FUN.VALUE = numeric(length = 3)
          )
        )
        testthat::expect_equal(
          object = stats::cov(x = eta[, 1], y = eta[, 2]) /
            stats::var(x = eta[, 1]),
          expected = exp(x = -0.25),
          tolerance = 0.05
        )
        testthat::expect_equal(
          object = stats::cov(x = eta[, 2], y = eta[, 3]) /
            stats::var(x = eta[, 2]),
          expected = exp(x = -1),
          tolerance = 0.1
        )
        testthat::expect_equal(
          object = stats::var(x = eta[, 3]),
          expected = 1,
          tolerance = 0.1
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::expect_error(
          object = Run(fun = "SimSSMOUFixed", delta_t = c(1, 2), type = 0)
        )
        testthat::expect_error(
          object = Run(
            fun = "SimSSMLinSDEIVary",
            delta_t = list(rep(x = 1, times = time - 1)),
            type = 0
          )
        )
        testthat::expect_error(
          object = Run(
            fun = "SimSSMLinSDEFixed",
            delta_t = c(1, 1, -1, 1, 1),
            type = 0
          )
        )
      }
    )
  },
  text = "test-simStateSpace-sim-ssm-irregular",
  tol = 1e-8
)
