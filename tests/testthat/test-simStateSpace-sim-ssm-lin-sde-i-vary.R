## ---- test-simStateSpace-sim-ssm-lin-sde-i-vary
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        # parameters are lists of length 2, recycled over n = 5;
        # the second person has iota = 0 and sigma_l = 0
        n <- 5
        time <- 8
        delta_t <- 0.5
        p <- 2
        k <- 3
        j <- 2
        mu0 <- list(c(1, -1), c(0, 0.5))
        sigma0_l <- list(
          t(x = chol(x = matrix(data = c(1, 0.3, 0.3, 0.5), nrow = p))),
          diag(x = c(0.5, 0.2))
        )
        iota <- list(c(0.3, -0.2), c(0, 0))
        phi <- list(
          # real eigenvalues
          matrix(data = c(-0.5, 0.2, 0.1, -0.8), nrow = p),
          # complex eigenvalues -0.4 +/- 0.6i
          matrix(data = c(-0.4, -0.6, 0.6, -0.4), nrow = p)
        )
        sigma_l <- list(
          t(x = chol(x = matrix(data = c(0.3, 0.1, 0.1, 0.2), nrow = p))),
          matrix(data = 0, nrow = p, ncol = p)
        )
        nu <- list(c(0.5, 1, -0.5), c(0, 0, 1))
        lambda <- list(
          matrix(data = c(1, 0.8, 0, 0, 0.5, 1), nrow = k),
          matrix(data = c(1, 0, 0.3, 0, 1, 0.7), nrow = k)
        )
        theta_l <- list(diag(x = c(0.2, 0.3, 0.4)), diag(x = c(0.5, 0.1, 0.2)))
        set.seed(seed = 42)
        x <- lapply(
          X = seq_len(length.out = n),
          FUN = function(i) {
            matrix(data = stats::rnorm(n = j * time), nrow = j, ncol = time)
          }
        )
        gamma <- list(
          matrix(data = c(0.5, 0, -0.3, 0.2), nrow = p),
          matrix(data = c(0, 0.4, 0.1, 0), nrow = p)
        )
        kappa <- list(
          matrix(data = c(0.1, 0.2, 0.3, -0.1, 0, 0.4), nrow = k),
          matrix(data = c(0, 0.3, 0, 0.2, 0.1, 0), nrow = k)
        )
        disc <- lapply(
          X = 1:2,
          FUN = function(i) {
            .RefDiscretize(
              iota = iota[[i]],
              phi = phi[[i]],
              sigma = sigma_l[[i]] %*% t(x = sigma_l[[i]]),
              delta_t = delta_t
            )
          }
        )
        gamma_d <- lapply(
          X = 1:2,
          FUN = function(i) {
            .RefGammaCT(
              gamma = gamma[[i]],
              phi = phi[[i]],
              sigma = sigma_l[[i]] %*% t(x = sigma_l[[i]]),
              delta_t = delta_t
            )
          }
        )
        for (type in 0:2) {
          set.seed(seed = type)
          ssm <- SimSSMLinSDEIVary(
            n = n,
            time = time,
            delta_t = delta_t,
            mu0 = mu0,
            sigma0_l = sigma0_l,
            iota = iota,
            phi = phi,
            sigma_l = sigma_l,
            nu = nu,
            lambda = lambda,
            theta_l = theta_l,
            type = type,
            x = x,
            gamma = gamma,
            kappa = kappa
          )
          set.seed(seed = type)
          noise <- .RefNoise(n = n, time = time, p = p, k = k)
          ref <- .RefSim(
            noise = noise,
            delta_t = delta_t,
            mu0 = mu0,
            sigma0_l = sigma0_l,
            alpha = lapply(X = disc, FUN = "[[", "alpha"),
            beta = lapply(X = disc, FUN = "[[", "beta"),
            psi_l = lapply(X = disc, FUN = "[[", "psi_l"),
            nu = nu,
            lambda = lambda,
            theta_l = theta_l,
            x = if (type > 0) {
              x
            },
            gamma = if (type > 0) {
              gamma_d
            },
            kappa = if (type > 1) {
              kappa
            }
          )
          .RefExpectData(object = ssm, ref = ref)
          .RefExpectMethods(object = ssm, ref = ref)
          .RefExpectModel(
            object = ssm,
            model = "linsde",
            type = type,
            fixed = FALSE,
            fun = "SimSSMLinSDEIVary"
          )
        }
      }
    )
  },
  text = "test-simStateSpace-sim-ssm-lin-sde-i-vary"
)
