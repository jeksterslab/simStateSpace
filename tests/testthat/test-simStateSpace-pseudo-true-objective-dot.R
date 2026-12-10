## ---- test-simStateSpace-pseudo-true-objective-dot
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "discrepancy, or 1e10 when it cannot be computed"),
      code = {
        testthat::skip_on_cran()
        x <- simStateSpace::CLPM2SSM(
          mu = 0,
          beta = 0.5,
          psi_l = 1
        )
        target <- simStateSpace::SSMMomentsWide(
          x = x,
          time = 3
        )
        Unpack <- function(theta) {
          list(
            mu = 0,
            beta = theta,
            psi_l = 1
          )
        }
        # the true value: no discrepancy
        testthat::expect_lt(
          object = simStateSpace:::.PseudoTrueObjective(
            theta = 0.5,
            translator = simStateSpace::CLPM2SSM,
            unpack = Unpack,
            target = target,
            time = 3
          ),
          expected = 1e-10
        )
        # the translator stops
        testthat::expect_identical(
          object = simStateSpace:::.PseudoTrueObjective(
            theta = 0.5,
            translator = function(...) {
              stop("no model")
            },
            unpack = Unpack,
            target = target,
            time = 3
          ),
          expected = 1e10
        )
        # a discrepancy that is not finite
        target$mean[1] <- NA_real_
        testthat::expect_identical(
          object = simStateSpace:::.PseudoTrueObjective(
            theta = 0.5,
            translator = simStateSpace::CLPM2SSM,
            unpack = Unpack,
            target = target,
            time = 3
          ),
          expected = 1e10
        )
      }
    )
  },
  text = "test-simStateSpace-pseudo-true-objective-dot"
)
