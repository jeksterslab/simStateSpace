## ---- test-simStateSpace-project-to-stability
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = paste0(text, "< 1"),
      code = {
        testthat::skip_on_cran()
        x <- matrix(
          data = c(
            0.5, 0.3,
            0.2, 0.4
          ),
          nrow = 2
        )
        testthat::expect_true(
          object = identical(x = ProjectToStability(x = x), y = x)
        )
      }
    )
    testthat::test_that(
      desc = paste0(text, "> 1"),
      code = {
        testthat::skip_on_cran()
        x <- matrix(
          data = c(
            1.2, 0.3,
            0.4, 0.9
          ),
          nrow = 2
        )
        testthat::expect_true(
          object = SpectralRadius(x = x) > 1
        )
        testthat::expect_true(
          object = SpectralRadius(x = ProjectToStability(x = x)) < 1
        )
      }
    )
  },
  text = "test-simStateSpace-project-to-stability"
)
