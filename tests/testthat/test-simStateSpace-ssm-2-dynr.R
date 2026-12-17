## ---- test-simStateSpace-ssm-2-dynr
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    models <- .SyntaxModels()
    testthat::test_that(
      desc = paste(text, "the code parses and has the model equations"),
      code = {
        for (j in setdiff(x = names(x = models), y = "gclm")) {
          testthat::expect_length(
            object = parse(text = simStateSpace::SSM2Dynr(x = models[[j]])),
            n = 7
          )
        }
        testthat::expect_match(
          object = simStateSpace::SSM2Dynr(x = models$lcs),
          regexp = paste0(
            "level_1 ~ (1 + b_1_1) * level_1",
            " + b_1_2 * level_2 + slope_1"
          ),
          fixed = TRUE
        )
        code <- simStateSpace::SSM2Dynr(x = models$ctpanel)
        testthat::expect_match(
          object = code,
          regexp = "trait_1 ~ 0",
          fixed = TRUE
        )
        testthat::expect_match(
          object = code,
          regexp = "isContinuousTime = TRUE",
          fixed = TRUE
        )
        # the means of the CLPM are intercepts of y
        testthat::expect_match(
          object = simStateSpace::SSM2Dynr(x = models$clpm),
          regexp = "params.int",
          fixed = TRUE
        )
        ssm <- list(
          mu0 = 0,
          sigma0_l = 1,
          alpha = 0.3,
          beta = 0.5,
          psi_l = 0.8,
          nu = 0,
          lambda = 1,
          theta_l = 0.5
        )
        testthat::expect_match(
          object = simStateSpace::SSM2Dynr(x = ssm),
          regexp = "eta_1 ~ alpha_1 + beta_1_1 * eta_1",
          fixed = TRUE
        )
        # no free parameters in the dynamics
        code <- simStateSpace::SSM2Dynr(
          x = ssm,
          fixed = c("alpha", "beta", "lambda")
        )
        testthat::expect_match(
          object = code,
          regexp = "eta_1 ~ 0.3 + 0.5 * eta_1",
          fixed = TRUE
        )
        testthat::expect_no_match(object = code, regexp = "startval")
        # a variance fixed at 1
        ssm$psi_l <- 1
        testthat::expect_match(
          object = simStateSpace::SSM2Dynr(
            x = ssm,
            fixed = c("lambda", "psi")
          ),
          regexp = "1.00000001",
          fixed = TRUE
        )
        # unit shocks, with `psi_l` in the dynamics
        code <- simStateSpace::SSM2Dynr(x = models$gclm)
        testthat::expect_length(object = parse(text = code), n = 10)
        testthat::expect_match(
          object = code,
          regexp = "(beta_1_2 + m_1_2) * psi_l_2_1 * shock_1",
          fixed = TRUE
        )
        testthat::expect_no_match(object = code, regexp = "\"psi_1_1\"")
      }
    )
    testthat::test_that(
      desc = paste(text, "estimates agree with lavaan"),
      code = {
        .SkipSlow()
        testthat::skip_if_not_installed(pkg = "dynr")
        .SkipNoGSL()
        .SkipDynrTempdir()
        testthat::skip_if_not_installed(pkg = "lavaan")
        set.seed(seed = 42)
        x <- models$riclpm
        sim <- do.call(
          what = simStateSpace::SimSSMRICLPM,
          args = c(list(n = 200, time = 5), x$par)
        )
        run <- .SyntaxRun(
          code = simStateSpace::SSM2Dynr(x = x),
          data = as.data.frame(x = sim)
        )
        est <- stats::coef(object = run$fit)
        fit <- .SyntaxRun(
          code = simStateSpace::SSM2Lavaan(x = x, time = 5),
          data = as.data.frame(x = sim, long = FALSE)
        )$fit
        testthat::expect_equal(
          object = est,
          expected = c(lavaan::coef(object = fit))[names(x = est)],
          tolerance = 1e-2
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "general cross-lagged model agrees with lavaan"),
      code = {
        .SkipSlow()
        testthat::skip_if_not_installed(pkg = "dynr")
        .SkipNoGSL()
        .SkipDynrTempdir()
        testthat::skip_if_not_installed(pkg = "lavaan")
        set.seed(seed = 1)
        x <- models$gclm
        args <- c(
          "mu0", "sigma0_l", "alpha", "beta", "psi_l", "nu", "lambda",
          "theta_l"
        )
        sim <- do.call(
          what = simStateSpace::SimSSMFixed,
          args = c(list(n = 100, time = 6), unclass(x = x)[args])
        )
        run <- .SyntaxRun(
          code = simStateSpace::SSM2Dynr(x = x),
          data = as.data.frame(x = sim)
        )
        fit <- .SyntaxRun(
          code = simStateSpace::SSM2Lavaan(x = x, time = 6),
          data = as.data.frame(x = sim, long = FALSE)
        )$fit
        est <- c(lavaan::coef(object = fit))
        testthat::expect_equal(
          object = run$psi[c(1, 2, 4)],
          expected = unname(obj = est[c("psi_1_1", "psi_2_1", "psi_2_2")]),
          tolerance = 1e-2
        )
        same <- intersect(x = names(x = run$est), y = names(x = est))
        testthat::expect_length(object = same, n = 16)
        testthat::expect_equal(
          object = run$est[same],
          expected = est[same],
          tolerance = 1e-2
        )
      }
    )
  },
  text = "test-simStateSpace-ssm-2-dynr"
)
