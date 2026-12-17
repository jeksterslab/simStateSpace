## ---- test-simStateSpace-sim-missing
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    set.seed(seed = 42)
    sim <- SimSSMVARFixed(
      n = 200,
      time = 50,
      mu0 = c(0, 0),
      sigma0_l = diag(x = 2),
      alpha = c(0, 0),
      beta = 0.5 * diag(x = 2),
      psi_l = diag(x = 2)
    )
    Y <- function(x) {
      do.call(
        what = rbind,
        args = lapply(
          X = x$data,
          FUN = function(i) {
            i$y
          }
        )
      )
    }
    Eta <- function(x) {
      do.call(
        what = rbind,
        args = lapply(
          X = x$data,
          FUN = function(i) {
            i$eta
          }
        )
      )
    }
    testthat::test_that(
      desc = paste(text, "MCAR"),
      code = {
        miss <- SimMissing(x = sim, prob = 0.2)
        testthat::expect_equal(
          object = miss$missing$rate,
          expected = 0.2,
          tolerance = 0.05
        )
        testthat::expect_equal(
          object = mean(x = is.na(x = Y(miss))),
          expected = miss$missing$rate,
          tolerance = tol
        )
        testthat::expect_identical(object = Eta(miss), expected = Eta(sim))
        whole <- SimMissing(x = sim, prob = 0.3, occasion = TRUE)
        y <- Y(whole)
        testthat::expect_identical(
          object = is.na(x = y[, 1]),
          expected = is.na(x = y[, 2])
        )
        by_person <- SimMissing(
          x = sim,
          prob = matrix(
            data = rep(x = c(0, 1), each = 100),
            nrow = 200,
            ncol = 50
          )
        )
        testthat::expect_false(object = anyNA(x = by_person$data[[1]]$y))
        testthat::expect_true(object = all(is.na(x = by_person$data[[200]]$y)))
      }
    )
    testthat::test_that(
      desc = paste(text, "dropout"),
      code = {
        miss <- SimMissing(x = sim, dropout = 0.05)
        for (person in miss$data) {
          gone <- is.na(x = person$y[, 1])
          testthat::expect_false(object = gone[1])
          # monotone: once missing, missing from then on
          testthat::expect_true(object = all(diff(x = gone) >= 0))
        }
        testthat::expect_equal(
          object = mean(
            x = vapply(
              X = miss$data,
              FUN = function(i) {
                anyNA(x = i$y)
              },
              FUN.VALUE = logical(length = 1)
            )
          ),
          expected = 1 - 0.95^49,
          tolerance = 0.1
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "MAR"),
      code = {
        miss <- SimMissing(
          x = sim,
          mar = list(a = -1, b = c(2, 0)),
          occasion = TRUE
        )
        miss_t <- unlist(
          x = lapply(
            X = miss$data,
            FUN = function(i) {
              is.na(x = i$y[-1, 1])
            }
          )
        )
        y_lag <- unlist(
          x = lapply(
            X = miss$data,
            FUN = function(i) {
              i$y[-nrow(x = i$y), 1]
            }
          )
        )
        # with an observed lag, the missingness follows the logistic model
        ok <- !is.na(x = y_lag)
        fit <- stats::glm(
          formula = miss_t[ok] ~ y_lag[ok],
          family = stats::binomial()
        )
        testthat::expect_equal(
          object = unname(obj = stats::coef(object = fit)),
          expected = c(-1, 2),
          tolerance = 0.2
        )
        testthat::expect_false(
          object = any(
            vapply(
              X = miss$data,
              FUN = function(i) {
                anyNA(x = i$y[1, ])
              },
              FUN.VALUE = logical(length = 1)
            )
          )
        )
        by_variable <- SimMissing(
          x = sim,
          mar = list(a = c(-1, -50), b = diag(x = c(1, 0)))
        )
        testthat::expect_false(object = anyNA(x = Y(by_variable)[, 2]))
        testthat::expect_true(object = anyNA(x = Y(by_variable)[, 1]))
        testthat::expect_error(
          object = SimMissing(
            x = sim,
            mar = list(a = 1, b = diag(x = 2)),
            occasion = TRUE
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "keep"),
      code = {
        keep <- rep(x = list(c(1, 3, 5), 2:4), times = 100)
        miss <- SimMissing(x = sim, keep = keep)
        testthat::expect_identical(
          object = miss$data[[1]]$time,
          expected = sim$data[[1]]$time[c(1, 3, 5), , drop = FALSE]
        )
        testthat::expect_identical(
          object = miss$data[[2]]$eta,
          expected = sim$data[[2]]$eta[2:4, ]
        )
        testthat::expect_identical(
          object = miss$data[[3]]$y,
          expected = sim$data[[3]]$y[c(1, 3, 5), ]
        )
        long <- as.data.frame(x = miss)
        testthat::expect_identical(
          object = nrow(x = long),
          expected = 3L * 200L
        )
        wide <- as.data.frame(x = miss, long = FALSE)
        testthat::expect_identical(object = nrow(x = wide), expected = 200L)
        testthat::expect_identical(
          object = SimMissing(x = sim, keep = 1:3)$data[[200]]$y,
          expected = sim$data[[200]]$y[1:3, ]
        )
        testthat::expect_error(
          object = as.data.frame(x = miss, burnin = 5)
        )
        testthat::expect_error(object = SimMissing(x = sim, keep = 0:2))
        testthat::expect_error(object = SimMissing(x = list(), prob = 0.1))
      }
    )
    testthat::test_that(
      desc = paste(text, "other arguments and errors"),
      code = {
        by_occasion <- SimMissing(x = sim, prob = rep(x = c(0, 1), times = 25))
        y <- by_occasion$data[[1]]$y
        testthat::expect_false(object = anyNA(x = y[c(1, 3, 5), ]))
        testthat::expect_true(object = all(is.na(x = y[c(2, 4, 6), ])))
        own_lag <- SimMissing(x = sim, mar = list(a = c(-50, 0), b = 0))
        testthat::expect_false(object = anyNA(x = Y(own_lag)[, 1]))
        testthat::expect_true(object = anyNA(x = Y(own_lag)[, 2]))
        testthat::expect_error(object = SimMissing(x = sim, prob = c(0.1, 0.2)))
        testthat::expect_error(object = SimMissing(x = sim, prob = 2))
        testthat::expect_error(object = SimMissing(x = sim, dropout = -1))
        testthat::expect_error(
          object = SimMissing(x = sim, prob = matrix(data = 0.1, nrow = 2))
        )
        testthat::expect_error(object = SimMissing(x = sim, occasion = NA))
        testthat::expect_error(object = SimMissing(x = sim, mar = list(a = 1)))
        testthat::expect_error(
          object = SimMissing(x = sim, mar = list(a = "a", b = 1))
        )
        testthat::expect_error(
          object = SimMissing(x = sim, mar = list(a = c(1, 2, 3), b = 1))
        )
        testthat::expect_error(
          object = SimMissing(x = sim, mar = list(a = 1, b = diag(x = 3)))
        )
        testthat::expect_error(
          object = SimMissing(
            x = sim,
            mar = list(a = c(1, 2), b = 1),
            occasion = TRUE
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "lengths of dropout and keep"),
      code = {
        testthat::skip_on_cran()
        testthat::expect_error(
          object = SimMissing(x = sim, dropout = c(0, 0.1)),
          regexp = "A vector `dropout` must have one probability per occasion"
        )
        testthat::expect_error(
          object = SimMissing(x = sim, keep = list(1:3, 2:4)),
          regexp = "A list `keep` must have 1 or `n` elements"
        )
        # everyone leaves at the third occasion
        miss <- SimMissing(
          x = sim,
          dropout = rep(x = c(0, 0, 1), times = c(1, 1, 48))
        )
        testthat::expect_identical(
          object = is.na(x = miss$data[[1]]$y[, 1]),
          expected = rep(x = c(FALSE, TRUE), times = c(2, 48))
        )
      }
    )
  },
  text = "test-simStateSpace-sim-missing",
  tol = 1e-8
)
