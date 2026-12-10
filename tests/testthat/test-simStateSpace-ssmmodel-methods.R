## ---- test-simStateSpace-ssmmodel-methods
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste(text, "print"),
      code = {
        ssm <- simStateSpace::CTPanel2SSM(
          mu = 0,
          sigma_trait_l = 1,
          phi = -0.5,
          sigma_l = 1,
          delta_t = 2
        )
        testthat::expect_output(
          object = print(x = ssm),
          regexp = "ctpanel"
        )
        testthat::expect_output(
          object = print(x = ssm),
          regexp = "delta_t: 2"
        )
        utils::capture.output(
          out <- testthat::expect_invisible(call = print(x = ssm))
        )
        testthat::expect_identical(object = out, expected = ssm)
      }
    )
  },
  text = "test-simStateSpace-ssmmodel-methods"
)
