## ---- test-simStateSpace-ssm-2-open-mx
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    models <- .SyntaxModels()
    ssm <- list(
      mu0 = 0,
      sigma0_l = matrix(data = 1),
      alpha = 0.3,
      beta = matrix(data = 0.5),
      psi_l = matrix(data = 0.8),
      nu = 0,
      lambda = matrix(data = 1),
      theta_l = matrix(data = 0.5)
    )
    # -2 log-likelihood at the starting values
    Deviance <- function(x, data) {
      run <- .SyntaxRun(
        code = simStateSpace::SSM2OpenMx(x = x),
        data = data,
        fit = FALSE
      )
      OpenMx::mxRun(
        model = run$model,
        silent = TRUE,
        useOptimizer = FALSE
      )$output$fit
    }
    testthat::test_that(
      desc = paste(text, "exact likelihood at the starting values"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "OpenMx")
        set.seed(seed = 42)
        all_models <- c(models, list(list = ssm))
        for (j in names(x = all_models)) {
          x <- all_models[[j]]
          data <- .SyntaxData(x = x, n = 5, time = 4)
          testthat::expect_equal(
            object = Deviance(x = x, data = data),
            expected = .SyntaxDeviance(
              moments = simStateSpace::SSMMomentsWide(x = x, time = 4),
              data = data
            ),
            tolerance = 1e-5,
            label = j
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "irregular intervals, time not from zero"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "OpenMx")
        set.seed(seed = 42)
        x <- models$ctpanel
        delta_t <- c(0.3, 1.2, 0.7)
        data <- .SyntaxData(x = x, n = 5, time = 4)
        data$time <- rep(x = 10 + cumsum(x = c(0, delta_t)), times = 5)
        testthat::expect_equal(
          object = Deviance(x = x, data = data),
          expected = .SyntaxDeviance(
            moments = simStateSpace::SSMMomentsWide(
              x = x,
              time = 4,
              delta_t = delta_t
            ),
            data = data
          ),
          tolerance = 1e-5
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "estimates agree with lavaan"),
      code = {
        .SkipSlow()
        testthat::skip_if_not_installed(pkg = "OpenMx")
        testthat::skip_if_not_installed(pkg = "lavaan")
        set.seed(seed = 42)
        x <- models$riclpm
        sim <- do.call(
          what = simStateSpace::SimSSMRICLPM,
          args = c(list(n = 200, time = 5), x$par)
        )
        run <- .SyntaxRun(
          code = simStateSpace::SSM2OpenMx(x = x),
          data = as.data.frame(x = sim)
        )
        est <- OpenMx::omxGetParameters(model = run$fit)
        fit <- .SyntaxRun(
          code = simStateSpace::SSM2Lavaan(x = x, time = 5),
          data = as.data.frame(x = sim, long = FALSE)
        )$fit
        testthat::expect_equal(
          object = est,
          expected = c(lavaan::coef(object = fit))[names(x = est)],
          tolerance = 1e-3
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "free and fixed parameters of a list"),
      code = {
        code <- simStateSpace::SSM2OpenMx(x = ssm)
        testthat::expect_type(
          object = parse(text = code),
          type = "expression"
        )
        testthat::expect_match(object = code, regexp = "\"beta_1_1\"")
        testthat::expect_match(object = code, regexp = "\"sigma0_1_1\"")
        # held by default, and zero
        testthat::expect_no_match(object = code, regexp = "lambda_1_1")
        testthat::expect_no_match(object = code, regexp = "mu0_1")
        code <- simStateSpace::SSM2OpenMx(
          x = ssm,
          data = "my_data",
          fixed = "sigma0"
        )
        testthat::expect_match(object = code, regexp = "\"lambda_1_1\"")
        testthat::expect_no_match(object = code, regexp = "sigma0_1_1")
        testthat::expect_match(
          object = code,
          regexp = "my_data$id",
          fixed = TRUE
        )
        code <- simStateSpace::SSM2OpenMx(
          x = list(
            mu0 = 0,
            sigma0_l = 1,
            iota = 0.3,
            phi = -0.5,
            sigma_l = 0.8,
            nu = 0,
            lambda = 1,
            theta_l = 0.5
          )
        )
        testthat::expect_match(object = code, regexp = "ContinuousTime")
        testthat::expect_match(object = code, regexp = "\"phi_1_1\"")
        testthat::expect_match(object = code, regexp = "\"iota_1\"")
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::expect_error(
          object = simStateSpace::SSM2OpenMx(x = 1),
          regexp = "translator's result or a list"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2OpenMx(x = ssm[-1]),
          regexp = "not valid: `mu0`"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2OpenMx(
            x = utils::modifyList(x = ssm, val = list(mu0 = c(0, 0)))
          ),
          regexp = "dimensions"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2OpenMx(x = ssm, fixed = "psi_l"),
          regexp = "`fixed`"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2OpenMx(x = ssm, data = "my data"),
          regexp = "`data`"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "exact likelihood with an asymmetric drift matrix"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "OpenMx")
        # the reference uses the eigendecomposition of phi, not the package
        phi <- matrix(data = c(-0.4, 0.8, 0, -0.9), nrow = 2)
        sigma <- matrix(data = c(1, 0.2, 0.2, 0.8), nrow = 2)
        x <- list(
          mu0 = c(0.3, -0.2),
          sigma0_l = t(
            x = chol(x = matrix(data = c(1, 0.3, 0.3, 1), nrow = 2))
          ),
          iota = c(0.1, 0.2),
          phi = phi,
          sigma_l = t(x = chol(x = sigma)),
          nu = c(0, 0),
          lambda = diag(x = 2),
          theta_l = diag(x = 0.5, nrow = 2)
        )
        time <- 4
        for (delta_t in c(0.1, 1, 2)) {
          set.seed(seed = 42)
          data <- as.data.frame(
            x = do.call(
              what = simStateSpace::SimSSMLinSDEFixed,
              args = c(list(n = 3, time = time, delta_t = delta_t), x)
            )
          )
          ref <- .RefDiscretize(
            iota = x$iota,
            phi = phi,
            sigma = sigma,
            delta_t = delta_t
          )
          mean_eta <- x$mu0
          cov_eta <- tcrossprod(x = x$sigma0_l)
          moments <- list(
            mean = numeric(length = 2 * time),
            cov = matrix(data = 0, nrow = 2 * time, ncol = 2 * time)
          )
          for (j in seq_len(length.out = time)) {
            if (j > 1) {
              mean_eta <- as.vector(x = ref$alpha + ref$beta %*% mean_eta)
              cov_eta <- ref$beta %*% cov_eta %*% t(x = ref$beta) + ref$psi
            }
            cols <- 2 * j - 1:0
            moments$mean[cols] <- mean_eta
            block <- cov_eta
            for (k in j:time) {
              rows <- 2 * k - 1:0
              moments$cov[rows, cols] <- block
              moments$cov[cols, rows] <- t(x = block)
              block <- ref$beta %*% block
            }
          }
          moments$cov <- moments$cov + diag(x = 0.25, nrow = 2 * time)
          testthat::expect_equal(
            object = Deviance(x = x, data = data),
            expected = .SyntaxDeviance(moments = moments, data = data),
            tolerance = 1e-8
          )
        }
      }
    )
  },
  text = "test-simStateSpace-ssm-2-open-mx"
)
