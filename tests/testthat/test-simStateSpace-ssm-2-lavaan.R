## ---- test-simStateSpace-ssm-2-lavaan
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    models <- .SyntaxModels()
    models$ctpanel <- NULL
    Fit <- function(syntax, moments, ...) {
      lavaan::lavaan(
        model = syntax,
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
                syntax = simStateSpace::SSM2Lavaan(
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
          syntax = simStateSpace::SSM2Lavaan(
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
          syntax = simStateSpace::SSM2Lavaan(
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
    testthat::test_that(
      desc = paste(text, "names, labels, and errors"),
      code = {
        x <- models$riclpm
        syntax <- simStateSpace::SSM2Lavaan(x = x, time = 3)
        testthat::expect_type(object = syntax, type = "character")
        testthat::expect_length(object = syntax, n = 1)
        testthat::expect_match(
          object = syntax,
          regexp = "trait_1 =~ 1 * y1_0 + 1 * y1_1 + 1 * y1_2",
          fixed = TRUE
        )
        testthat::expect_no_match(object = syntax, regexp = "_t1")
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
          regexp = "translator"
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
  },
  text = "test-simStateSpace-ssm-2-lavaan"
)
