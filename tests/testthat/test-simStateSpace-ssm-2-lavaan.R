## ---- test-simStateSpace-ssm-2-lavaan
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    models <- .SyntaxModels()
    models$ctpanel <- NULL
    Fit <- function(code, moments, ...) {
      lavaan::lavaan(
        model = .SyntaxLavaan(code = code),
        sample.cov = moments$cov,
        sample.mean = moments$mean,
        sample.nobs = 1000,
        sample.cov.rescale = FALSE,
        ...
      )
    }
    testthat::test_that(
      desc = paste(text, "starting values give the exact moments"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "lavaan")
        for (j in names(x = models)) {
          moments <- simStateSpace::SSMMomentsWide(
            x = models[[j]],
            time = 5
          )
          vars <- names(x = moments$mean)
          for (psi_equal in c(TRUE, FALSE)) {
            implied <- lavaan::lavInspect(
              object = Fit(
                code = simStateSpace::SSM2Lavaan(
                  x = models[[j]],
                  time = 5,
                  first = 1,
                  psi_equal = psi_equal
                ),
                moments = moments,
                do.fit = FALSE
              ),
              what = "implied"
            )
            testthat::expect_lt(
              object = max(abs(x = implied$cov[vars, vars] - moments$cov)),
              expected = 1e-5,
              label = j
            )
            testthat::expect_lt(
              object = max(abs(x = implied$mean[vars] - moments$mean)),
              expected = 1e-5,
              label = j
            )
          }
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "other starting values return the parameters"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "lavaan")
        x <- models$riclpm
        # zero starting values are free
        start <- simStateSpace::RICLPM2SSM(
          mu = c(0, 0),
          sigma_trait_l = diag(x = 2),
          beta = matrix(data = c(0.3, 0, 0, 0.3), nrow = 2),
          psi_l = diag(x = 2)
        )
        fit <- Fit(
          code = simStateSpace::SSM2Lavaan(
            x = start,
            time = 5,
            first = 1
          ),
          moments = simStateSpace::SSMMomentsWide(x = x, time = 5)
        )
        est <- lavaan::coef(object = fit)
        testthat::expect_equal(
          object = unname(
            obj = est[c("beta_1_1", "beta_2_1", "beta_1_2", "beta_2_2")]
          ),
          expected = as.vector(x = x$par$beta),
          tolerance = 1e-4
        )
        testthat::expect_equal(
          object = unname(
            obj = est[c("psi_1_1", "psi_2_1", "psi_2_2", "mu_1", "mu_2")]
          ),
          expected = c(0.5, 0.1, 0.5, 1, 2),
          tolerance = 1e-4
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "Bailey et al. (2024), Table 2"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "lavaan")
        # no traits; x, y, and five omitted processes for each
        beta <- matrix(data = 0.01, nrow = 12, ncol = 12)
        group_x <- c(1, 3:7)
        group_y <- c(2, 8:12)
        beta[group_x, group_x] <- 0.1
        beta[group_y, group_y] <- 0.1
        beta[1, 2] <- 0.1
        beta[2, 1] <- 0.1
        diag(x = beta) <- 0.3
        psi <- diag(x = 0.5, nrow = 12)
        moments <- simStateSpace::SSMMomentsWide(
          x = list(
            mu0 = rep(x = 0, times = 12),
            sigma0_l = t(
              x = chol(x = simStateSpace::SSMCovEta(beta = beta, psi = psi))
            ),
            alpha = rep(x = 0, times = 12),
            beta = beta,
            psi_l = sqrt(x = psi),
            nu = c(0, 0),
            lambda = diag(x = 1, nrow = 2, ncol = 12),
            theta_l = matrix(data = 0, nrow = 2, ncol = 2)
          ),
          time = 5
        )
        fit <- Fit(
          code = simStateSpace::SSM2Lavaan(
            x = models$riclpm,
            time = 5,
            first = 1,
            psi_equal = FALSE
          ),
          moments = moments
        )
        est <- lavaan::coef(object = fit)
        # published: one sample of 20,000, so equal up to sampling error
        published <- c(
          beta_1_1 = 0.273,
          beta_2_2 = 0.288,
          beta_1_2 = 0.104,
          beta_2_1 = 0.096,
          sigma_trait_1_1 = 0.17,
          sigma_trait_2_2 = 0.17
        )
        testthat::expect_lt(
          object = max(abs(x = est[names(x = published)] - published)),
          expected = 0.02
        )
      }
    )
    ssm <- list(
      mu0 = c(0.5, -0.5),
      sigma0_l = t(x = chol(x = matrix(data = c(1, 0.3, 0.3, 1), nrow = 2))),
      alpha = c(0.2, 0.1),
      beta = matrix(data = c(0.5, 0.2, 0, 0.4), nrow = 2),
      psi_l = diag(x = 0.7, nrow = 2),
      nu = c(0, 0),
      lambda = diag(x = 2),
      theta_l = diag(x = 0.5, nrow = 2)
    )
    testthat::test_that(
      desc = paste(text, "a list: starting values give the exact moments"),
      code = {
        testthat::skip_on_cran()
        testthat::skip_if_not_installed(pkg = "lavaan")
        moments <- simStateSpace::SSMMomentsWide(x = ssm, time = 4)
        vars <- names(x = moments$mean)
        for (psi_equal in c(TRUE, FALSE)) {
          implied <- lavaan::lavInspect(
            object = Fit(
              code = simStateSpace::SSM2Lavaan(
                x = ssm,
                time = 4,
                first = 1,
                psi_equal = psi_equal
              ),
              moments = moments,
              do.fit = FALSE
            ),
            what = "implied"
          )
          testthat::expect_lt(
            object = max(abs(x = implied$cov[vars, vars] - moments$cov)),
            expected = 1e-8
          )
          testthat::expect_lt(
            object = max(abs(x = implied$mean[vars] - moments$mean)),
            expected = 1e-8
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "a list: estimates agree with OpenMx"),
      code = {
        .SkipSlow()
        testthat::skip_if_not_installed(pkg = "lavaan")
        testthat::skip_if_not_installed(pkg = "OpenMx")
        set.seed(seed = 42)
        sim <- do.call(
          what = simStateSpace::SimSSMFixed,
          args = c(list(n = 200, time = 5), ssm)
        )
        lav <- .SyntaxRun(
          code = simStateSpace::SSM2Lavaan(x = ssm, time = 5),
          data = as.data.frame(x = sim, long = FALSE)
        )$fit
        mx <- .SyntaxRun(
          code = simStateSpace::SSM2OpenMx(x = ssm),
          data = as.data.frame(x = sim)
        )$fit
        est <- OpenMx::omxGetParameters(model = mx)
        testthat::expect_equal(
          object = est,
          expected = c(lavaan::coef(object = lav))[names(x = est)],
          tolerance = 1e-3
        )
        testthat::expect_equal(
          object = -2 * as.numeric(x = lavaan::logLik(object = lav)),
          expected = mx$output$Minus2LogLikelihood,
          tolerance = 1e-6
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "a list: free and fixed parameters"),
      code = {
        code <- simStateSpace::SSM2Lavaan(x = ssm, time = 3)
        testthat::expect_match(
          object = code,
          regexp = "eta1_0 =~ 1 * y1_0",
          fixed = TRUE
        )
        # zero, so fixed
        testthat::expect_no_match(object = code, regexp = "beta_1_2")
        testthat::expect_match(
          object = code,
          regexp = "eta2_1 ~\n  beta_2_1 * eta1_0",
          fixed = TRUE
        )
        testthat::expect_match(
          object = code,
          regexp = "mu0_2 * 1",
          fixed = TRUE
        )
        testthat::expect_match(
          object = code,
          regexp = "sigma0_2_1 * eta1_0",
          fixed = TRUE
        )
        testthat::expect_no_match(object = code, regexp = "lambda_")
        code <- simStateSpace::SSM2Lavaan(
          x = ssm,
          data = "my_data",
          fixed = c("lambda", "sigma0"),
          time = 3,
          psi_equal = FALSE
        )
        testthat::expect_no_match(object = code, regexp = "sigma0_")
        testthat::expect_match(object = code, regexp = "psi_1_1_t2")
        testthat::expect_match(object = code, regexp = "data = my_data")
        # a state without loadings
        code <- simStateSpace::SSM2Lavaan(
          x = utils::modifyList(
            x = ssm,
            val = list(lambda = matrix(data = c(1, 0, 0, 0), nrow = 2))
          ),
          time = 2
        )
        testthat::expect_match(
          object = code,
          regexp = "eta2_0 =~ 0 * y1_0",
          fixed = TRUE
        )
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(
            x = list(
              mu0 = 0,
              sigma0_l = 1,
              iota = 0.3,
              phi = -0.5,
              sigma_l = 0.8,
              nu = 0,
              lambda = 1,
              theta_l = 0.5
            ),
            time = 3
          ),
          regexp = "continuous-time"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "names, labels, and errors"),
      code = {
        x <- models$riclpm
        code <- simStateSpace::SSM2Lavaan(x = x, time = 3)
        testthat::expect_type(object = code, type = "character")
        testthat::expect_length(object = code, n = 1)
        testthat::expect_type(
          object = parse(text = code),
          type = "expression"
        )
        testthat::expect_match(
          object = code,
          regexp = "fit <- lavaan::lavaan(",
          fixed = TRUE
        )
        testthat::expect_match(
          object = code,
          regexp = "trait_1 =~ 1 * y1_0 + 1 * y1_1 + 1 * y1_2",
          fixed = TRUE
        )
        testthat::expect_no_match(object = code, regexp = "_t1")
        testthat::expect_match(
          object = simStateSpace::SSM2Lavaan(
            x = x,
            time = 3,
            psi_equal = FALSE
          ),
          regexp = "psi_2_1_t2 * within_1_2",
          fixed = TRUE
        )
        # one variable
        testthat::expect_match(
          object = simStateSpace::SSM2Lavaan(
            x = simStateSpace::CLPM2SSM(mu = 1, beta = 0.5, psi_l = 1),
            time = 2
          ),
          regexp = "process_1_1 ~\n  beta_1_1 * process_1_0",
          fixed = TRUE
        )
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(x = list(), time = 3),
          regexp = "numeric elements"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(
            x = x,
            data = "my data",
            time = 3
          ),
          regexp = "`data`"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(x = x, time = 1),
          regexp = "`time`"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(x = x, time = 3, first = -1),
          regexp = "`first`"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(x = x, time = 3, psi_equal = NA),
          regexp = "`psi_equal`"
        )
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(
            x = .SyntaxModels()$ctpanel,
            time = 3
          ),
          regexp = "continuous-time"
        )
        # the first shock has covariance psi
        bad <- models$gclm$par
        bad$sigma0_dyn_l <- diag(x = 0.1, nrow = 4)
        testthat::expect_error(
          object = simStateSpace::SSM2Lavaan(
            x = do.call(what = simStateSpace::GCLM2SSM, args = bad),
            time = 3
          ),
          regexp = "at least `psi`"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "a list: fixed covariances keep their values"),
      code = {
        testthat::skip_on_cran()
        x <- ssm
        x$theta_l <- t(
          x = chol(x = matrix(data = c(0.5, 0.2, 0.2, 0.5), nrow = 2))
        )
        x$psi_l <- t(
          x = chol(x = matrix(data = c(0.7, 0.1, 0.1, 0.7), nrow = 2))
        )
        code <- simStateSpace::SSM2Lavaan(
          x = x,
          time = 4,
          first = 1,
          fixed = c("lambda", "theta", "psi", "sigma0")
        )
        testthat::expect_match(
          object = code,
          regexp = "y2_1 ~~ 0.2 * y1_1",
          fixed = TRUE
        )
        # zero fixed covariances are still not written
        testthat::expect_no_match(
          object = simStateSpace::SSM2Lavaan(
            x = ssm,
            time = 4,
            first = 1,
            fixed = c("lambda", "theta")
          ),
          regexp = "y2_1 ~~ [0-9.]+ \\* y1_1"
        )
        testthat::skip_if_not_installed(pkg = "lavaan")
        # the moments, so also the normal likelihood, are exact
        moments <- simStateSpace::SSMMomentsWide(x = x, time = 4)
        vars <- names(x = moments$mean)
        implied <- lavaan::lavInspect(
          object = Fit(code = code, moments = moments, do.fit = FALSE),
          what = "implied"
        )
        testthat::expect_lt(
          object = max(abs(x = implied$cov[vars, vars] - moments$cov)),
          expected = 1e-8
        )
        testthat::expect_lt(
          object = max(abs(x = implied$mean[vars] - moments$mean)),
          expected = 1e-8
        )
      }
    )
  },
  text = "test-simStateSpace-ssm-2-lavaan"
)
