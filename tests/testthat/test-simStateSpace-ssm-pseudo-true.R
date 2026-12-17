## ---- test-simStateSpace-ssm-pseudo-true
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    sigma_trait <- matrix(data = c(1, 0.5, 0.5, 1), nrow = 2)
    beta <- matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2)
    psi <- matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)
    riclpm <- simStateSpace::RICLPM2SSM(
      mu = c(1, 2),
      sigma_trait_l = t(x = chol(x = sigma_trait)),
      beta = beta,
      psi_l = t(x = chol(x = psi))
    )
    # starting values: the true values times 0.9 (same zero pattern)
    Perturb <- function(x) {
      par <- lapply(
        X = x$par,
        FUN = function(j) {
          if (is.numeric(x = j)) {
            j * 0.9
          } else {
            j
          }
        }
      )
      par$delta_t <- x$par$delta_t
      do.call(
        what = simStateSpace:::.Translator(model = x$model),
        args = par
      )
    }
    Recovered <- function(x, time, stationary = FALSE) {
      out <- simStateSpace::SSMPseudoTrue(
        x = x,
        fit = Perturb(x = x),
        time = time,
        stationary = stationary
      )
      testthat::expect_true(object = out$converged)
      testthat::expect_lt(object = out$discrepancy, expected = 1e-10)
      for (j in c("beta", "b", "phi", "m")) {
        if (!is.null(x = x$par[[j]])) {
          testthat::expect_equal(
            object = out$fit$par[[j]],
            expected = x$par[[j]],
            tolerance = 1e-6
          )
        }
      }
      testthat::expect_equal(
        object = out$pulse$mismatch,
        expected = rep(x = 0, times = nrow(x = out$pulse)),
        tolerance = 1e-6
      )
    }
    testthat::test_that(
      desc = paste(text, "RI-CLPM fitted to RI-CLPM"),
      code = {
        testthat::skip_on_cran()
        Recovered(x = riclpm, time = 5)
      }
    )
    testthat::test_that(
      desc = paste(text, "each model fitted to its own moments"),
      code = {
        .SkipSlow()
        Recovered(
          x = simStateSpace::CLPM2SSM(
            mu = c(1, 2),
            beta = beta,
            psi_l = t(x = chol(x = psi))
          ),
          time = 4
        )
        Recovered(
          x = simStateSpace::STARTS2SSM(
            mu = 3,
            sigma_trait_l = sqrt(x = 0.5),
            beta = 0.6,
            psi_l = sqrt(x = 0.32),
            theta_l = sqrt(x = 0.3)
          ),
          time = 6
        )
        Recovered(
          x = simStateSpace::LCS2SSM(
            mu0 = c(2, 1, 0.5, 0.4),
            sigma0_l = t(
              x = chol(x = diag(x = c(1, 1, 0.25, 0.25)) + 0.05)
            ),
            b = matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2),
            theta_l = diag(x = sqrt(x = 0.2), nrow = 2)
          ),
          time = 6
        )
        Recovered(
          x = simStateSpace::LCMSR2SSM(
            mu_growth = c(2, 1, 0.5, 0.3),
            sigma_growth_l = t(
              x = chol(x = diag(x = c(1, 1, 0.1, 0.1)) + 0.02)
            ),
            beta = matrix(data = c(0.40, 0.10, 0.15, 0.30), nrow = 2),
            psi_l = t(x = chol(x = psi))
          ),
          time = 6
        )
        Recovered(
          x = simStateSpace::GCLM2SSM(
            mu = c(1, 2),
            sigma_trait_l = t(x = chol(x = sigma_trait)),
            beta = beta,
            m = matrix(data = c(0.2, 0.1, 0.1, 0.2), nrow = 2),
            psi_l = t(x = chol(x = psi))
          ),
          time = 6,
          stationary = TRUE
        )
        Recovered(
          x = simStateSpace::CTPanel2SSM(
            mu = c(1, 2),
            sigma_trait_l = t(x = chol(x = sigma_trait)),
            phi = matrix(data = c(-0.7, 0.2, 0.1, -0.7), nrow = 2),
            sigma_l = t(x = chol(x = psi)),
            theta_l = diag(x = 0.4, nrow = 2),
            delta_t = 0.5
          ),
          time = 5
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "RI-CLPM generating, CLPM fitted: lavaan"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "lavaan")
        out <- simStateSpace::SSMPseudoTrue(
          x = riclpm,
          fit = simStateSpace::CLPM2SSM(
            mu = c(0.1, 0.1),
            beta = beta,
            psi_l = t(x = chol(x = psi))
          ),
          time = 5
        )
        y1 <- paste0("y1_", 1:5)
        y2 <- paste0("y2_", 1:5)
        syntax <- c("y1_1 ~~ y1_1", "y2_1 ~~ y2_1", "y1_1 ~~ y2_1")
        for (t in 2:5) {
          syntax <- c(
            syntax,
            paste0(y1[t], " ~ b11*", y1[t - 1], " + b12*", y2[t - 1]),
            paste0(y2[t], " ~ b21*", y1[t - 1], " + b22*", y2[t - 1]),
            paste0(y1[t], " ~~ p11*", y1[t]),
            paste0(y2[t], " ~~ p22*", y2[t]),
            paste0(y1[t], " ~~ p12*", y2[t])
          )
        }
        fit <- lavaan::lavaan(
          model = paste(syntax, collapse = "\n"),
          sample.cov = simStateSpace::SSMMomentsWide(x = riclpm, time = 5)$cov,
          sample.nobs = 1000,
          sample.cov.rescale = FALSE
        )
        est <- lavaan::coef(object = fit)
        testthat::expect_equal(
          object = out$fit$par$beta,
          expected = matrix(
            data = est[c("b11", "b21", "b12", "b22")],
            nrow = 2
          ),
          tolerance = 1e-6
        )
        testthat::expect_equal(
          object = out$discrepancy,
          expected = 2 * as.numeric(
            x = lavaan::fitMeasures(
              object = fit,
              fit.measures = "fmin"
            )
          ),
          tolerance = 1e-6
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "STARTS generating, RI-CLPM fitted: lavaan"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "lavaan")
        starts <- simStateSpace::STARTS2SSM(
          mu = c(0, 0),
          sigma_trait_l = t(x = chol(x = 0.5 * sigma_trait)),
          beta = beta,
          psi_l = t(x = chol(x = psi)),
          theta_l = diag(x = 0.5, nrow = 2)
        )
        out <- simStateSpace::SSMPseudoTrue(
          x = starts,
          fit = simStateSpace::RICLPM2SSM(
            mu = c(0.1, 0.1),
            sigma_trait_l = t(x = chol(x = sigma_trait)),
            beta = beta,
            psi_l = t(x = chol(x = psi))
          ),
          time = 5
        )
        w1 <- paste0("w1_", 1:5)
        w2 <- paste0("w2_", 1:5)
        syntax <- c(
          paste0("RI1 =~ ", paste0("1*y1_", 1:5, collapse = " + ")),
          paste0("RI2 =~ ", paste0("1*y2_", 1:5, collapse = " + ")),
          paste0(w1, " =~ 1*y1_", 1:5),
          paste0(w2, " =~ 1*y2_", 1:5),
          paste0("y1_", 1:5, " ~~ 0*y1_", 1:5),
          paste0("y2_", 1:5, " ~~ 0*y2_", 1:5),
          "RI1 ~~ RI1", "RI2 ~~ RI2", "RI1 ~~ RI2",
          "RI1 ~~ 0*w1_1", "RI1 ~~ 0*w2_1", "RI2 ~~ 0*w1_1", "RI2 ~~ 0*w2_1",
          "w1_1 ~~ w1_1", "w2_1 ~~ w2_1", "w1_1 ~~ w2_1"
        )
        for (t in 2:5) {
          syntax <- c(
            syntax,
            paste0(w1[t], " ~ b11*", w1[t - 1], " + b12*", w2[t - 1]),
            paste0(w2[t], " ~ b21*", w1[t - 1], " + b22*", w2[t - 1]),
            paste0(w1[t], " ~~ p11*", w1[t]),
            paste0(w2[t], " ~~ p22*", w2[t]),
            paste0(w1[t], " ~~ p12*", w2[t])
          )
        }
        fit <- lavaan::lavaan(
          model = paste(syntax, collapse = "\n"),
          sample.cov = simStateSpace::SSMMomentsWide(x = starts, time = 5)$cov,
          sample.nobs = 1000,
          sample.cov.rescale = FALSE
        )
        est <- lavaan::coef(object = fit)
        testthat::expect_equal(
          object = out$fit$par$beta,
          expected = matrix(
            data = est[c("b11", "b21", "b12", "b22")],
            nrow = 2
          ),
          tolerance = 1e-6
        )
        testthat::expect_equal(
          object = out$discrepancy,
          expected = 2 * as.numeric(
            x = lavaan::fitMeasures(
              object = fit,
              fit.measures = "fmin"
            )
          ),
          tolerance = 1e-6
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "power, df, print, errors"),
      code = {
        x <- simStateSpace::STARTS2SSM(
          mu = 0,
          sigma_trait_l = sqrt(x = 0.5),
          beta = 0.6,
          psi_l = sqrt(x = 0.32),
          theta_l = sqrt(x = 0.3)
        )
        out <- simStateSpace::SSMPseudoTrue(
          x = x,
          fit = simStateSpace::CLPM2SSM(mu = 0.1, beta = 0.5, psi_l = 1),
          time = 4
        )
        # 4 means + 10 covariances; mu, beta, psi_l, sigma0_dyn_l
        testthat::expect_identical(object = out$npar, expected = 4L)
        testthat::expect_equal(object = out$df, expected = 10)
        power <- out$power(n = c(50, 500))
        testthat::expect_true(object = power[2] > power[1])
        testthat::expect_equal(
          object = out$rmsea,
          expected = sqrt(x = out$discrepancy / 10)
        )
        testthat::expect_output(object = print(x = out), regexp = "Pseudo-true")
        # more free parameters than moments: no df, no power
        under <- simStateSpace::SSMPseudoTrue(
          x = x,
          fit = x,
          time = 2,
          lag = 1
        )
        testthat::expect_lt(object = under$df, expected = 1)
        testthat::expect_true(object = is.na(x = under$rmsea))
        testthat::expect_true(object = is.na(x = under$power(n = 100)))
        testthat::expect_error(
          object = simStateSpace:::.Translator(model = "none"),
          regexp = "No translator"
        )
        models <- c(
          clpm = "CLPM2SSM",
          riclpm = "RICLPM2SSM",
          starts = "STARTS2SSM",
          lcs = "LCS2SSM",
          lcmsr = "LCMSR2SSM",
          gclm = "GCLM2SSM",
          ctpanel = "CTPanel2SSM"
        )
        for (j in names(x = models)) {
          testthat::expect_identical(
            object = simStateSpace:::.Translator(model = j),
            expected = getExportedValue(
              ns = "simStateSpace",
              name = models[[j]]
            )
          )
        }
        testthat::expect_identical(
          object = simStateSpace:::.MLDiscrepancy(
            mean_s = c(0, 0),
            cov_s = diag(x = 2),
            mean_m = c(0, 0),
            cov_m = diag(x = c(1, -1))
          ),
          expected = Inf
        )
        testthat::expect_equal(
          object = simStateSpace:::.MLDiscrepancy(
            mean_s = c(0, 0),
            cov_s = diag(x = 2),
            mean_m = c(0, 0),
            cov_m = diag(x = 2)
          ),
          expected = 0
        )
        testthat::expect_error(
          object = simStateSpace::SSMPseudoTrue(
            x = x,
            fit = unclass(x = x),
            time = 4
          ),
          regexp = "translator"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "standardized pulse responses"),
      code = {
        testthat::skip_on_cran()
        x <- simStateSpace::CLPM2SSM(
          mu = c(0, 0),
          beta = matrix(
            data = c(
              0.5, 0.1,
              0.2, 0.4
            ),
            nrow = 2
          ),
          psi_l = diag(x = c(1, 2))
        )
        raw <- simStateSpace::SSMPseudoTrue(
          x = x,
          fit = x,
          time = 3,
          lag = 1
        )
        std <- simStateSpace::SSMPseudoTrue(
          x = x,
          fit = x,
          time = 3,
          lag = 1,
          std = TRUE
        )
        # a cross effect is rescaled by the ratio of the standard deviations
        testthat::expect_false(
          object = isTRUE(
            x = all.equal(
              target = raw$pulse,
              current = std$pulse
            )
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "a singular generating covariance matrix stops"),
      code = {
        testthat::skip_on_cran()
        fit <- simStateSpace::CLPM2SSM(
          mu = c(0.1, 0.1),
          beta = beta,
          psi_l = t(x = chol(x = psi))
        )
        # no process noise: the second occasion is a function of the first
        singular <- simStateSpace::CLPM2SSM(
          mu = c(0, 0),
          beta = beta,
          psi_l = matrix(data = 0, nrow = 2, ncol = 2),
          sigma0_dyn_l = diag(x = 2)
        )
        # no variance at all
        constant <- simStateSpace::CLPM2SSM(
          mu = c(0, 0),
          beta = beta,
          psi_l = matrix(data = 0, nrow = 2, ncol = 2)
        )
        for (x in list(singular, constant)) {
          testthat::expect_error(
            object = simStateSpace::SSMPseudoTrue(x = x, fit = fit, time = 3),
            regexp = "not positive definite"
          )
        }
        # very different scales are not singular
        scaled <- simStateSpace::CLPM2SSM(
          mu = c(0, 0),
          beta = diag(x = 0.5, nrow = 2),
          psi_l = diag(x = c(1e-5, 1e5))
        )
        testthat::expect_lt(
          object = simStateSpace::SSMPseudoTrue(
            x = scaled,
            fit = scaled,
            time = 3
          )$discrepancy,
          expected = 1e-6
        )
      }
    )
  },
  text = "test-simStateSpace-ssm-pseudo-true"
)
