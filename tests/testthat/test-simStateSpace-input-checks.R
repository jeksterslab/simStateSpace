## ---- test-simStateSpace-input-checks
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    Err <- function(object, regexp) {
      testthat::expect_error(
        object = object,
        regexp = regexp,
        fixed = TRUE
      )
    }
    bad <- matrix(data = c(0.5, NA, 0, 0.5), nrow = 2)
    wide <- matrix(data = 0.1, nrow = 2, ncol = 3)
    testthat::test_that(
      desc = paste(text, "functions of one square matrix"),
      code = {
        testthat::skip_on_cran()
        funs <- list(
          ExpMat = ExpMat,
          ProjectToHurwitz = ProjectToHurwitz,
          ProjectToStability = ProjectToStability,
          SpectralAbscissa = SpectralAbscissa,
          SpectralRadius = SpectralRadius,
          TestPhi = TestPhi,
          TestPhiHurwitz = TestPhiHurwitz,
          TestStability = TestStability,
          TestStationarity = TestStationarity
        )
        for (name in names(x = funs)) {
          fun <- funs[[name]]
          Err(object = fun(0.5), regexp = "must be a numeric matrix")
          Err(
            object = fun(matrix(data = "a")),
            regexp = "must be a numeric matrix"
          )
          Err(
            object = fun(matrix(data = 0, nrow = 0, ncol = 0)),
            regexp = "must be a numeric matrix"
          )
          Err(object = fun(bad), regexp = "must contain only finite values")
          Err(object = fun(wide), regexp = "must be a square matrix")
          if (name != "ExpMat" && !grepl(pattern = "Spectral", x = name)) {
            Err(
              object = fun(diag(x = 2), c(0, 1)),
              regexp = "must be a number"
            )
          }
        }
        Err(
          object = ProjectToStability(x = diag(x = 2), margin = -1),
          regexp = "`margin` must be greater than 0"
        )
        Err(
          object = ProjectToStability(x = diag(x = 2), tol = -1),
          regexp = "`tol` must be at least 0"
        )
        Err(
          object = ProjectToHurwitz(x = diag(x = 2), margin = Inf),
          regexp = "`margin` must be finite"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "state space moments and intercepts"),
      code = {
        testthat::skip_on_cran()
        half <- diag(x = 0.5, nrow = 2)
        Err(
          object = SSMMeanEta(beta = half, alpha = 1),
          regexp = "`alpha` must be a numeric vector of length 2"
        )
        Err(
          object = SSMCovEta(beta = half, psi = diag(x = 3)),
          regexp = "`psi` must be a numeric 2 by 2 matrix"
        )
        Err(
          object = SSMInterceptEta(beta = half, mean_eta = c(1, NA)),
          regexp = "`mean_eta` must contain only finite values"
        )
        Err(
          object = SSMMeanY(nu = 0, lambda = half, mean_eta = c(0, 0)),
          regexp = "`nu` must be a numeric vector of length 2"
        )
        Err(
          object = SSMInterceptY(
            mean_y = c(0, 0),
            mean_eta = 0,
            lambda = half
          ),
          regexp = "`mean_eta` must be a numeric vector of length 2"
        )
        Err(
          object = SSMCovY(lambda = half, theta = half, cov_eta = diag(x = 3)),
          regexp = "`cov_eta` must be a numeric 2 by 2 matrix"
        )
        # a one-column matrix is a vector
        testthat::expect_equal(
          object = SSMMeanEta(beta = half, alpha = matrix(data = 1:2)),
          expected = SSMMeanEta(beta = half, alpha = 1:2)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "multivariate normal vectors"),
      code = {
        testthat::skip_on_cran()
        funs <- list(
          mu = SimMVN,
          alpha = SimAlphaN,
          iota = SimIotaN,
          mu = SimMuN,
          nu = SimNuN
        )
        for (i in seq_along(along.with = funs)) {
          fun <- funs[[i]]
          name <- names(x = funs)[i]
          Err(
            object = fun(0, c(0, 0), diag(x = 2)),
            regexp = "`n` must be a positive integer"
          )
          Err(
            object = fun(2, c(0, Inf), diag(x = 2)),
            regexp = paste0("`", name, "` must contain only finite values")
          )
          Err(
            object = fun(2, c(0, 0), diag(x = 3)),
            regexp = "must be a numeric 2 by 2 matrix"
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "random matrices"),
      code = {
        testthat::skip_on_cran()
        beta <- diag(x = 0.3, nrow = 2)
        vcov_l <- diag(x = 0.01, nrow = 4)
        for (sign in c(1, -1)) {
          funs <- if (sign == 1) {
            list(SimBetaN, SimBetaN2)
          } else {
            list(SimPhiN, SimPhiN2)
          }
          for (fun in funs) {
            Err(
              object = fun(1.5, sign * beta, vcov_l),
              regexp = "`n` must be a positive integer"
            )
            Err(
              object = fun(2, wide, vcov_l),
              regexp = "must be a square matrix"
            )
            Err(
              object = fun(2, sign * beta, diag(x = 3)),
              regexp = "must be a numeric 4 by 4 matrix"
            )
            Err(
              object = fun(2, sign * beta, vcov_l, margin = NA_real_),
              regexp = "`margin` must be a number"
            )
          }
          Err(
            object = funs[[1]](2, sign * beta, vcov_l, bound = NA),
            regexp = "`bound` must be `TRUE` or `FALSE`"
          )
          Err(
            object = funs[[1]](2, sign * beta, vcov_l, max_iter = 0),
            regexp = "`max_iter` must be a positive integer"
          )
        }
        covariate <- list(beta1 = SimBetaNCovariate, phi1 = SimPhiNCovariate)
        for (name in names(x = covariate)) {
          fun <- covariate[[name]]
          start <- if (name == "beta1") {
            beta
          } else {
            -beta
          }
          effect <- matrix(data = 0, nrow = 4, ncol = 1)
          for (x in list(list(0), list(0, 1, c(1, 2)), list(0, 1, NA), 0)) {
            Err(
              object = fun(3, start, vcov_l, effect, x),
              regexp = "`x` must be a list of `n` numeric vectors of length 1"
            )
          }
          Err(
            object = fun(1, start, vcov_l, diag(x = 2), list(c(0, 0))),
            regexp = paste0("`", name, "` must be a numeric 4 by 2 matrix")
          )
        }
        Err(
          object = SimCovN(
            n = 1,
            sigma = matrix(data = 1, nrow = 3),
            vcov_sigma_vech_l = diag(x = 6)
          ),
          regexp = "`sigma` must be a square matrix"
        )
        Err(
          object = SimCovN(
            n = 1,
            sigma = diag(x = 2),
            vcov_sigma_vech_l = diag(x = 4)
          ),
          regexp = "`vcov_sigma_vech_l` must be a numeric 3 by 3 matrix"
        )
        Err(
          object = SimCovDiagN(
            n = 1,
            sigma_diag = c(1, 1),
            vcov_sigma_diag_l = diag(x = 3)
          ),
          regexp = "`vcov_sigma_diag_l` must be a numeric 2 by 2 matrix"
        )
        # missing bounds are no bounds
        set.seed(seed = 42)
        free <- SimBetaN(n = 2, beta = beta, vcov_beta_vec_l = vcov_l)
        set.seed(seed = 42)
        testthat::expect_identical(
          object = SimBetaN(
            n = 2,
            beta = beta,
            vcov_beta_vec_l = vcov_l,
            beta_lbound = matrix(data = NA, nrow = 2, ncol = 2),
            bound = TRUE
          ),
          expected = free
        )
      }
    )
  },
  text = "test-simStateSpace-input-checks"
)
