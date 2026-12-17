## ---- test-simStateSpace-check-simulation
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        p <- 2
        k <- 3
        j <- 2
        n <- 2
        time <- 4
        x <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            matrix(data = 0.1 * seq_len(length.out = j * time), nrow = j)
          }
        )
        args <- list(
          n = n,
          time = time,
          mu0 = rep(x = 0, times = p),
          sigma0_l = diag(x = p),
          alpha = rep(x = 0, times = p),
          beta = diag(x = 0.5, nrow = p),
          psi_l = diag(x = p),
          nu = rep(x = 0, times = k),
          lambda = matrix(data = 1, nrow = k, ncol = p),
          theta_l = diag(x = k),
          type = 2,
          x = x,
          gamma = matrix(data = 0.1, nrow = p, ncol = j),
          kappa = matrix(data = 0.1, nrow = k, ncol = j)
        )
        Run <- function(fun = SimSSMFixed, ...) {
          a <- args
          val <- list(...)
          a[names(x = val)] <- val
          do.call(what = fun, args = a)
        }
        Err <- function(regexp, ...) {
          testthat::expect_error(
            object = Run(...),
            regexp = regexp,
            fixed = TRUE
          )
        }
        # valid inputs pass, with vectors also as one-column matrices
        testthat::expect_s3_class(
          object = Run(alpha = matrix(data = 0, nrow = p)),
          class = "simstatespace"
        )
        Err("`n` must be a positive integer.", n = 1.5)
        Err("`time` must be a positive integer.", time = 0)
        Err("`delta_t` must be a positive number.", delta_t = -1)
        Err("`type` must be one of the types", type = 3)
        Err("`x` and `gamma` are required", gamma = NULL, type = 1)
        Err("`kappa` is required", kappa = NULL)
        Err(
          "`beta` must be a numeric 2 by 2 matrix.",
          beta = diag(x = 0.5, nrow = p + 1)
        )
        Err("`alpha` must be a numeric vector of length 2.", alpha = 0)
        Err(
          "`theta_l` must be a numeric 3 by 3 matrix.",
          theta_l = diag(x = c(1, 1, NA))
        )
        Err(
          "`kappa` must be a numeric 3 by 2 matrix.",
          kappa = matrix(data = 0, nrow = k, ncol = j + 1)
        )
        Err(
          "`x` must be a list of numeric matrices with 2 rows",
          x = lapply(
            X = x,
            FUN = function(i) {
              i[, -1]
            }
          )
        )
        # VAR: types 0 and 1 only
        testthat::expect_error(
          object = SimSSMVARFixed(
            n = n,
            time = time,
            mu0 = args$mu0,
            sigma0_l = args$sigma0_l,
            alpha = args$alpha,
            beta = args$beta,
            psi_l = args$psi_l,
            type = 2
          ),
          regexp = "`type` must be one of the types",
          fixed = TRUE
        )
        # individual-varying: every element is checked
        testthat::expect_error(
          object = SimSSMIVary(
            n = n,
            time = time,
            mu0 = list(args$mu0),
            sigma0_l = list(args$sigma0_l),
            alpha = list(args$alpha),
            beta = list(args$beta, diag(x = p + 1)),
            psi_l = list(args$psi_l),
            nu = list(args$nu),
            lambda = list(args$lambda),
            theta_l = list(args$theta_l)
          ),
          regexp = "Every element of `beta` must be a numeric 2 by 2 matrix.",
          fixed = TRUE
        )
        testthat::expect_error(
          object = SimSSMIVary(
            n = n,
            time = time,
            mu0 = args$mu0,
            sigma0_l = list(args$sigma0_l),
            alpha = list(args$alpha),
            beta = list(args$beta),
            psi_l = list(args$psi_l),
            nu = list(args$nu),
            lambda = list(args$lambda),
            theta_l = list(args$theta_l)
          ),
          regexp = "`mu0` must be a list with at least one element.",
          fixed = TRUE
        )
        # continuous-time parameters of the individual-varying linear SDE
        testthat::expect_error(
          object = SimSSMLinSDEIVary(
            n = n,
            time = time,
            mu0 = list(args$mu0),
            sigma0_l = list(args$sigma0_l),
            iota = list(c(0, 0, 0)),
            phi = list(-diag(x = p)),
            sigma_l = list(diag(x = p)),
            nu = list(args$nu),
            lambda = list(args$lambda),
            theta_l = list(args$theta_l)
          ),
          regexp = "Every element of `iota` must be a numeric vector of length",
          fixed = TRUE
        )
        testthat::expect_error(
          object = SimSSMOUIVary(
            n = n,
            time = time,
            mu0 = list(args$mu0),
            sigma0_l = list(args$sigma0_l),
            mu = list(args$mu0),
            phi = list(-diag(x = p)),
            sigma_l = list(diag(x = p + 1)),
            nu = list(args$nu),
            lambda = list(args$lambda),
            theta_l = list(args$theta_l)
          ),
          regexp = "Every element of `sigma_l` must be a numeric 2 by 2",
          fixed = TRUE
        )
        testthat::expect_error(
          object = SimSSMOUFixed(
            n = n,
            time = time,
            mu0 = args$mu0,
            sigma0_l = args$sigma0_l,
            mu = c(0, 0, 0),
            phi = -diag(x = p),
            sigma_l = diag(x = p),
            nu = args$nu,
            lambda = args$lambda,
            theta_l = args$theta_l
          ),
          regexp = "`mu` must be a numeric vector of length 2.",
          fixed = TRUE
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "required parameters cannot be NULL"),
      code = {
        testthat::skip_on_cran()
        args <- list(
          mu0 = c(0, 0),
          sigma0_l = diag(x = 2),
          alpha = c(0, 0),
          beta = diag(x = 0.5, nrow = 2),
          psi_l = diag(x = 2),
          nu = c(0, 0),
          lambda = diag(x = 2),
          theta_l = diag(x = 2)
        )
        Error <- function(fun, args, name) {
          args[name] <- list(NULL)
          testthat::expect_error(
            object = do.call(what = fun, args = c(list(n = 2, time = 3), args)),
            regexp = paste0("`", name, "` is required"),
            fixed = TRUE
          )
        }
        sde <- args
        names(x = sde)[3:5] <- c("iota", "phi", "sigma_l")
        sde$phi <- -sde$phi
        ou <- sde
        names(x = ou)[3] <- "mu"
        var <- args[1:5]
        fixed <- list(
          SimSSMFixed = args,
          SimSSMLinSDEFixed = sde,
          SimSSMOUFixed = ou,
          SimSSMVARFixed = var
        )
        vary <- lapply(
          X = fixed,
          FUN = function(i) {
            lapply(X = i, FUN = list)
          }
        )
        names(x = vary) <- c(
          "SimSSMIVary", "SimSSMLinSDEIVary", "SimSSMOUIVary", "SimSSMVARIVary"
        )
        all_args <- c(fixed, vary)
        for (fun in names(x = all_args)) {
          for (name in names(x = all_args[[fun]])) {
            Error(fun = fun, args = all_args[[fun]], name = name)
          }
          # the complete arguments run, with and without a measurement model
          testthat::expect_s3_class(
            object = do.call(
              what = fun,
              args = c(list(n = 2, time = 3), all_args[[fun]])
            ),
            class = "simstatespace"
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "at least one state and one observed variable"),
      code = {
        testthat::skip_on_cran()
        none <- matrix(data = 0, nrow = 0, ncol = 0)
        testthat::expect_error(
          object = SimSSMVARFixed(
            n = 2,
            time = 3,
            mu0 = numeric(length = 0),
            sigma0_l = none,
            alpha = numeric(length = 0),
            beta = none,
            psi_l = none
          ),
          regexp = "`mu0` must have at least one element.",
          fixed = TRUE
        )
        testthat::expect_error(
          object = SimSSMFixed(
            n = 2,
            time = 3,
            mu0 = 0,
            sigma0_l = diag(x = 1),
            alpha = 0,
            beta = matrix(data = 0.5),
            psi_l = diag(x = 1),
            nu = numeric(length = 0),
            lambda = matrix(data = 0, nrow = 0, ncol = 1),
            theta_l = none
          ),
          regexp = "`nu` must have at least one element.",
          fixed = TRUE
        )
      }
    )
  },
  text = "test-simStateSpace-check-simulation"
)
