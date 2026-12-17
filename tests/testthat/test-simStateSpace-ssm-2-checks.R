## ---- test-simStateSpace-ssm-2-checks
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    ssm <- list(
      mu0 = c(0, 0),
      sigma0_l = diag(x = 2),
      alpha = c(0, 0),
      beta = diag(x = 0.5, nrow = 2),
      psi_l = diag(x = 2),
      nu = c(0, 0),
      lambda = diag(x = 2),
      theta_l = diag(x = 0.5, nrow = 2)
    )
    writers <- list(
      lavaan = function(...) {
        simStateSpace::SSM2Lavaan(..., time = 3)
      },
      openmx = simStateSpace::SSM2OpenMx,
      dynr = simStateSpace::SSM2Dynr
    )
    testthat::test_that(
      desc = paste(text, "shapes and covariates"),
      code = {
        testthat::skip_on_cran()
        for (Write in writers) {
          for (shape in list(c(1, 4), c(4, 1), NULL)) {
            x <- ssm
            x$beta <- as.vector(x = x$beta)
            dim(x = x$beta) <- shape
            testthat::expect_error(
              object = Write(x = x),
              regexp = "Not a square matrix in `x`: `beta`"
            )
          }
          for (
            extra in list(
              list(gamma = diag(x = 2)),
              list(kappa = diag(x = 2)),
              list(type = 1)
            )
          ) {
            testthat::expect_error(
              object = Write(x = c(ssm, extra)),
              regexp = "has covariates"
            )
          }
          testthat::expect_type(
            object = Write(x = c(ssm, list(type = 0))),
            type = "character"
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "names the code uses"),
      code = {
        testthat::skip_on_cran()
        taken <- list(
          lavaan = c("model", "fit"),
          openmx = c("observed", "states", "mx_matrices", "model", "fit"),
          dynr = c("dynr_data", "dynr_noise", "model", "fit")
        )
        for (name in names(x = writers)) {
          for (data in taken[[name]]) {
            testthat::expect_error(
              object = writers[[name]](x = ssm, data = data),
              regexp = paste0("`data` cannot be \"", data, "\""),
              fixed = TRUE
            )
          }
          testthat::expect_match(
            object = writers[[name]](x = ssm, data = "my_data"),
            regexp = "my_data"
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "the first shock of a GCLM"),
      code = {
        testthat::skip_on_cran()
        par <- list(
          mu = c(0, 0),
          sigma_trait_l = diag(x = 2),
          beta = diag(x = 0.5, nrow = 2),
          m = diag(x = 0.2, nrow = 2),
          psi_l = diag(x = 2)
        )
        ok <- do.call(what = simStateSpace::GCLM2SSM, args = par)
        sigma0 <- rbind(
          cbind(diag(x = 3, nrow = 2), diag(x = 2)),
          cbind(diag(x = 2), diag(x = 2))
        )
        wrong <- sigma0
        wrong[3:4, 3:4] <- diag(x = 2, nrow = 2)
        Given <- function(sigma0) {
          do.call(
            what = simStateSpace::GCLM2SSM,
            args = c(par, list(sigma0_dyn_l = t(x = chol(x = sigma0))))
          )
        }
        for (Write in writers) {
          testthat::expect_type(object = Write(x = ok), type = "character")
          testthat::expect_type(
            object = Write(x = Given(sigma0 = sigma0)),
            type = "character"
          )
          testthat::expect_error(
            object = Write(x = Given(sigma0 = wrong)),
            regexp = "gives the first shock the covariance matrix `psi`"
          )
        }
      }
    )
  },
  text = "test-simStateSpace-ssm-2-checks"
)
