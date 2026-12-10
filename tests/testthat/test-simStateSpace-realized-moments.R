## ---- test-simStateSpace-realized-moments
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    beta <- matrix(
      data = c(0.7, 0.0, 0.0, 0.6),
      nrow = 2
    )
    vcov_beta_vec_l <- t(x = chol(x = 0.04 * diag(x = 4)))
    testthat::test_that(
      desc = paste(text, "moments"),
      code = {
        x <- list(
          matrix(data = c(1, 2, 3, 4), nrow = 2),
          matrix(data = c(3, 2, 1, 0), nrow = 2),
          matrix(data = c(2, 5, 2, 2), nrow = 2)
        )
        out <- RealizedMoments(x = x)
        vec <- rbind(
          c(1, 2, 3, 4),
          c(3, 2, 1, 0),
          c(2, 5, 2, 2)
        )
        testthat::expect_s3_class(
          object = out,
          class = "realizedmoments"
        )
        testthat::expect_equal(
          object = out$mean,
          expected = matrix(data = colMeans(x = vec), nrow = 2),
          tolerance = tol
        )
        testthat::expect_equal(
          object = out$vcov,
          expected = stats::cov(x = vec),
          tolerance = tol
        )
        testthat::expect_equal(
          object = out$se_mean,
          expected = matrix(
            data = sqrt(x = diag(x = stats::cov(x = vec)) / 3),
            nrow = 2
          ),
          tolerance = tol
        )
        testthat::expect_equal(
          object = out$n,
          expected = 3
        )
        testthat::expect_true(
          object = is.na(x = out$draws) &&
            is.na(x = out$rejection_rate) &&
            is.na(x = out$projection_rate)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "rejection rate"),
      code = {
        set.seed(seed = 42)
        x <- SimBetaN(
          n = 200,
          beta = beta,
          vcov_beta_vec_l = vcov_beta_vec_l
        )
        out <- RealizedMoments(x = x)
        draws <- sum(attr(x = x, which = "draws"))
        testthat::expect_equal(
          object = out$draws,
          expected = draws
        )
        testthat::expect_equal(
          object = out$rejection_rate,
          expected = 1 - 200 / draws,
          tolerance = tol
        )
        testthat::expect_true(
          object = out$rejection_rate > 0 && out$rejection_rate < 1
        )
        testthat::expect_true(
          object = is.na(x = out$projection_rate)
        )
        testthat::expect_output(
          object = print(x = out),
          regexp = "Rejection rate"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "projection rate"),
      code = {
        set.seed(seed = 42)
        x <- SimBetaN2(
          n = 200,
          beta = beta,
          vcov_beta_vec_l = vcov_beta_vec_l
        )
        out <- RealizedMoments(x = x)
        testthat::expect_equal(
          object = out$projection_rate,
          expected = mean(x = attr(x = x, which = "projected")),
          tolerance = tol
        )
        testthat::expect_true(
          object = out$projection_rate > 0
        )
        testthat::expect_true(
          object = is.na(x = out$rejection_rate)
        )
        testthat::expect_output(
          object = print(x = out),
          regexp = "Projection rate"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "zero variance"),
      code = {
        x <- SimBetaN2(
          n = 5,
          beta = beta,
          vcov_beta_vec_l = matrix(data = 0, nrow = 4, ncol = 4)
        )
        testthat::expect_false(
          object = any(attr(x = x, which = "projected"))
        )
        x <- SimBetaN(
          n = 5,
          beta = beta,
          vcov_beta_vec_l = matrix(data = 0, nrow = 4, ncol = 4)
        )
        testthat::expect_identical(
          object = attr(x = x, which = "draws"),
          expected = rep(x = 1L, times = 5)
        )
        out <- RealizedMoments(x = x)
        testthat::expect_equal(
          object = out$mean,
          expected = beta,
          tolerance = tol
        )
        testthat::expect_equal(
          object = out$rejection_rate,
          expected = 0,
          tolerance = tol
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::expect_error(
          object = RealizedMoments(x = list())
        )
        testthat::expect_error(
          object = RealizedMoments(x = list(1, 2))
        )
        testthat::expect_error(
          object = RealizedMoments(
            x = list(diag(x = 2), diag(x = 3))
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "one matrix: no sampling covariance"),
      code = {
        testthat::skip_on_cran()
        out <- RealizedMoments(x = list(diag(x = 2)))
        testthat::expect_equal(
          object = out$mean,
          expected = diag(x = 2)
        )
        testthat::expect_true(object = all(is.na(x = out$vcov)))
      }
    )
  },
  text = "test-simStateSpace-realized-moments",
  tol = 1e-10
)
