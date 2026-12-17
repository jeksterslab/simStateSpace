## ---- test-simStateSpace-wide-unbalanced
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        # Sim* output is balanced; drop one occasion of the second person
        # so the wide format falls back to stats::reshape()
        set.seed(seed = 42)
        sim <- simStateSpace::SimSSMOUFixed(
          n = 3,
          time = 4,
          delta_t = 0.5,
          mu0 = c(0, 0),
          sigma0_l = diag(x = 2),
          mu = c(0, 0),
          phi = -diag(x = 2),
          sigma_l = diag(x = 2),
          nu = c(0, 0),
          lambda = diag(x = 2),
          theta_l = diag(x = 2)
        )
        sim$data[[2]] <- lapply(
          X = sim$data[[2]],
          FUN = function(x) {
            x[-2, , drop = FALSE]
          }
        )
        long <- as.matrix(x = sim, eta = TRUE)
        wide <- as.matrix(
          x = stats::reshape(
            data = as.data.frame(x = long),
            timevar = "time",
            idvar = "id",
            direction = "wide",
            sep = "_"
          )
        )
        rownames(x = wide) <- NULL
        object <- as.matrix(x = sim, eta = TRUE, long = FALSE)
        attributes(x = object)[c("n", "m", "k", "p", "j")] <- NULL
        testthat::expect_identical(
          object = object,
          expected = wide
        )
        testthat::expect_true(
          object = is.na(x = object[2, "y1_0.5"])
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "the wide format uses burnin and reset_time"),
      code = {
        testthat::skip_on_cran()
        set.seed(seed = 42)
        sim <- simStateSpace::SimSSMVARFixed(
          n = 3,
          time = 5,
          mu0 = c(0, 0),
          sigma0_l = diag(x = 2),
          alpha = c(0, 0),
          beta = diag(x = 0.5, nrow = 2),
          psi_l = diag(x = 2)
        )
        for (reset_time in c(TRUE, FALSE)) {
          long <- as.data.frame(
            x = sim,
            burnin = 2,
            reset_time = reset_time
          )
          times <- if (reset_time) {
            0:2
          } else {
            2:4
          }
          wide <- as.matrix(
            x = sim,
            long = FALSE,
            burnin = 2,
            reset_time = reset_time
          )
          testthat::expect_identical(
            object = colnames(x = wide),
            expected = c(
              "id",
              paste0(c("y1_", "y2_"), rep(x = times, each = 2))
            )
          )
          for (time in times) {
            for (y in c("y1", "y2")) {
              testthat::expect_identical(
                object = unname(obj = wide[, paste0(y, "_", time)]),
                expected = long[long$time == time, y]
              )
            }
          }
          testthat::expect_identical(
            object = as.data.frame(
              x = sim,
              long = FALSE,
              burnin = 2,
              reset_time = reset_time
            ),
            expected = as.data.frame(x = wide)
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "the long format keeps a single row"),
      code = {
        testthat::skip_on_cran()
        set.seed(seed = 42)
        sim <- simStateSpace::SimSSMVARFixed(
          n = 1,
          time = 3,
          mu0 = 0,
          sigma0_l = diag(x = 1),
          alpha = 0,
          beta = matrix(data = 0.5),
          psi_l = diag(x = 1)
        )
        for (reset_time in c(TRUE, FALSE)) {
          long <- as.matrix(x = sim, burnin = 2, reset_time = reset_time)
          testthat::expect_identical(
            object = dim(x = long),
            expected = c(1L, 3L)
          )
          testthat::expect_identical(
            object = unname(obj = long[1, "y1"]),
            expected = sim$data[[1]]$y[3, 1]
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "plot() errors"),
      code = {
        testthat::skip_on_cran()
        set.seed(seed = 42)
        sim <- simStateSpace::SimSSMVARFixed(
          n = 2,
          time = 3,
          mu0 = 0,
          sigma0_l = diag(x = 1),
          alpha = 0,
          beta = matrix(data = 0.5),
          psi_l = diag(x = 1)
        )
        grDevices::pdf(file = NULL)
        testthat::expect_error(
          object = plot(x = sim, id = c(1, 9)),
          regexp = "`id` has values that are not in the data: 9"
        )
        testthat::expect_error(
          object = plot(x = sim, time = 7),
          regexp = "`time` has values that are not in the data: 7"
        )
        testthat::expect_error(
          object = plot(x = simStateSpace::SimMissing(x = sim, prob = 1)),
          regexp = "No observed value to plot for `y1`"
        )
        testthat::expect_silent(object = plot(x = sim, id = 1))
        grDevices::dev.off()
      }
    )
  },
  text = "test-simStateSpace-wide-unbalanced"
)
