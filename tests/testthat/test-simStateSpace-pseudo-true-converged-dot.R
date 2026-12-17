## ---- test-simStateSpace-pseudo-true-converged-dot
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "code 0 is converged"),
      code = {
        testthat::expect_true(
          object = simStateSpace:::.PseudoTrueConverged(
            convergence = 0,
            discrepancy = 0.5
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "an exact fit is converged whatever the code"),
      code = {
        testthat::expect_true(
          object = simStateSpace:::.PseudoTrueConverged(
            convergence = 1,
            discrepancy = 1e-16
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "a misfit with a nonzero code is not converged"),
      code = {
        testthat::expect_false(
          object = simStateSpace:::.PseudoTrueConverged(
            convergence = 1,
            discrepancy = 0.01
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "the penalty is never converged"),
      code = {
        testthat::expect_false(
          object = simStateSpace:::.PseudoTrueConverged(
            convergence = 0,
            discrepancy = 1e10
          )
        )
      }
    )
  },
  text = "test-simStateSpace-pseudo-true-converged-dot"
)
