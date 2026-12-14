## ---- test-external-simStateSpace-moments
# Correctness check of the generators (Layer 1 of the spec
# `.setup/ai/specs/2026-12-14-sim-correctness.md`).
# Every simulator is run with a large n, and the sample mean and covariance
# of the stacked (wide) data are compared with implied moments computed here
# in base R, apart from the package's code: a recursion for the discrete
# models and Van Loan's block-matrix exponential (Matrix::expm()) for the
# exact discretization of the continuous models.
# Each call gets a likelihood-ratio test of the mean and covariance and
# elementwise z-scores; both are judged with Bonferroni across all calls.
# Set SIMSTATESPACE_MOMENTS_N for a smaller n while developing.
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 n,
                 alpha) {
    message(text)
    Expm <- function(x) {
      as.matrix(x = Matrix::expm(x = Matrix::Matrix(data = x)))
    }
    Lyap <- function(beta, psi) {
      p <- nrow(x = beta)
      matrix(
        data = solve(
          a = diag(x = p * p) - kronecker(X = beta, Y = beta),
          b = as.vector(x = psi)
        ),
        nrow = p
      )
    }
    # exact discretization of d eta = (iota + phi eta) dt + sigma^(1/2) dW
    Disc <- function(phi, iota, sigma, delta_t) {
      p <- nrow(x = phi)
      a <- rbind(
        cbind(phi, iota),
        matrix(data = 0, nrow = 1, ncol = p + 1)
      )
      e_a <- Expm(x = a * delta_t)
      m <- rbind(
        cbind(-phi, sigma),
        cbind(matrix(data = 0, nrow = p, ncol = p), t(x = phi))
      )
      e_m <- Expm(x = m * delta_t)
      f3 <- e_m[p + seq_len(length.out = p), p + seq_len(length.out = p)]
      g2 <- e_m[seq_len(length.out = p), p + seq_len(length.out = p)]
      psi <- t(x = f3) %*% g2
      list(
        alpha = e_a[seq_len(length.out = p), p + 1],
        beta = e_a[seq_len(length.out = p), seq_len(length.out = p)],
        psi = (psi + t(x = psi)) / 2
      )
    }
    Steps <- function(alpha, beta, psi, time) {
      rep(
        x = list(list(alpha = alpha, beta = beta, psi = psi)),
        times = time - 1
      )
    }
    # `gamma`: covariates in the drift, held constant over each interval;
    # the step's `gamma` is obtained as `alpha` is from `iota`
    StepsCT <- function(phi, iota, sigma, delta_t, gamma = NULL) {
      lapply(
        X = delta_t,
        FUN = function(h) {
          out <- Disc(phi = phi, iota = iota, sigma = sigma, delta_t = h)
          if (!is.null(x = gamma)) {
            out$gamma <- vapply(
              X = seq_len(length.out = ncol(x = gamma)),
              FUN = function(j) {
                Disc(
                  phi = phi,
                  iota = gamma[, j],
                  sigma = sigma,
                  delta_t = h
                )$alpha
              },
              FUN.VALUE = numeric(length = nrow(x = gamma))
            )
          }
          out
        }
      )
    }
    # implied moments of y, stacked time-major (y1_1, ..., yk_1, y1_2, ...);
    # lambda = NULL means y = eta; x is j by time, the same for everyone
    Implied <- function(mu0,
                        sigma0,
                        steps,
                        nu = NULL,
                        lambda = NULL,
                        theta = NULL,
                        x = NULL,
                        gamma = NULL,
                        kappa = NULL) {
      time <- length(x = steps) + 1
      p <- length(x = mu0)
      shift <- matrix(data = 0, nrow = p, ncol = time)
      if (!is.null(x = gamma)) {
        shift <- gamma %*% x
      }
      # a step's own `gamma` (the linear SDE) replaces the common one
      for (t in seq_len(length.out = time)[-1]) {
        if (!is.null(x = steps[[t - 1]]$gamma)) {
          shift[, t] <- steps[[t - 1]]$gamma %*% x[, t]
        }
      }
      m <- matrix(data = 0, nrow = p, ncol = time)
      v <- vector(mode = "list", length = time)
      m[, 1] <- mu0
      v[[1]] <- sigma0
      for (t in seq_len(length.out = time)[-1]) {
        s <- steps[[t - 1]]
        m[, t] <- s$alpha + s$beta %*% m[, t - 1] + shift[, t]
        v[[t]] <- s$beta %*% v[[t - 1]] %*% t(x = s$beta) + s$psi
      }
      cov_eta <- matrix(data = 0, nrow = p * time, ncol = p * time)
      for (s in seq_len(length.out = time)) {
        rows_s <- (s - 1) * p + seq_len(length.out = p)
        cc <- v[[s]]
        cov_eta[rows_s, rows_s] <- cc
        for (t in seq_len(length.out = time)[seq_len(length.out = time) > s]) {
          cc <- steps[[t - 1]]$beta %*% cc
          rows_t <- (t - 1) * p + seq_len(length.out = p)
          cov_eta[rows_t, rows_s] <- cc
          cov_eta[rows_s, rows_t] <- t(x = cc)
        }
      }
      if (is.null(x = lambda)) {
        return_mean <- as.vector(x = m)
        return_cov <- cov_eta
      } else {
        lambda <- as.matrix(x = lambda)
        big_l <- kronecker(X = diag(x = time), Y = lambda)
        return_mean <- rep(x = nu, times = time) +
          as.vector(x = big_l %*% as.vector(x = m))
        if (!is.null(x = kappa)) {
          return_mean <- return_mean + as.vector(x = kappa %*% x)
        }
        return_cov <- big_l %*% cov_eta %*% t(x = big_l) +
          kronecker(X = diag(x = time), Y = as.matrix(x = theta))
      }
      list(
        mean = return_mean,
        cov = (return_cov + t(x = return_cov)) / 2
      )
    }
    ImpliedSSM <- function(ssm, time) {
      Implied(
        mu0 = ssm$mu0,
        sigma0 = tcrossprod(x = ssm$sigma0_l),
        steps = Steps(
          alpha = ssm$alpha,
          beta = ssm$beta,
          psi = tcrossprod(x = ssm$psi_l),
          time = time
        ),
        nu = ssm$nu,
        lambda = ssm$lambda,
        theta = tcrossprod(x = ssm$theta_l)
      )
    }
    Wide <- function(sim, index = NULL) {
      data <- sim$data
      if (!is.null(x = index)) {
        data <- data[index]
      }
      do.call(
        what = "rbind",
        args = lapply(
          X = data,
          FUN = function(d) {
            as.vector(x = t(x = d$y))
          }
        )
      )
    }
    # sample moments of the rows of y against ref (mean and cov)
    Check <- function(label, y, ref) {
      n_y <- nrow(x = y)
      k <- ncol(x = y)
      y_bar <- colMeans(x = y)
      d <- y_bar - ref$mean
      centered <- sweep(x = y, MARGIN = 2, STATS = y_bar)
      s_ml <- crossprod(x = centered) / n_y
      sigma_inv <- solve(a = ref$cov)
      a <- sigma_inv %*% s_ml
      lr <- n_y * (
        sum(diag(x = a)) -
          as.numeric(x = determinant(x = a)$modulus) -
          k +
          as.numeric(x = t(x = d) %*% sigma_inv %*% d)
      )
      df <- k + k * (k + 1) / 2
      s_u <- s_ml * n_y / (n_y - 1)
      upper <- upper.tri(x = ref$cov, diag = TRUE)
      sd_diag <- sqrt(x = diag(x = ref$cov))
      z_mean <- d / (sd_diag / sqrt(x = n_y))
      var_diag <- diag(x = ref$cov)
      se_cov <- sqrt(x = (outer(X = var_diag, Y = var_diag) + ref$cov^2) / n_y)
      z_cov <- ((s_u - ref$cov) / se_cov)[upper]
      z <- c(z_mean, z_cov)
      data.frame(
        label = label,
        n = n_y,
        k = k,
        lr = lr,
        df = df,
        p = stats::pchisq(q = lr, df = df, lower.tail = FALSE),
        max_z = max(abs(x = z)),
        n_z = length(x = z)
      )
    }
    # parameter draws (a list of matrices or vectors) as rows
    Draws <- function(x) {
      do.call(
        what = "rbind",
        args = lapply(X = x, FUN = as.vector)
      )
    }
    Group <- function(n, sets) {
      lapply(
        X = seq_len(length.out = sets),
        FUN = function(g) {
          which(x = (seq_len(length.out = n) - 1) %% sets == g - 1)
        }
      )
    }
    store <- new.env()
    store$results <- list()
    start <- proc.time()[["elapsed"]]
    Progress <- function(label) {
      message(
        sprintf(
          fmt = "%6.1f s  %s",
          proc.time()[["elapsed"]] - start,
          label
        )
      )
    }
    Add <- function(row) {
      Progress(label = row$label)
      store$results[[length(x = store$results) + 1]] <- row
    }
    time <- 6
    # ---- parameter sets ----------------------------------------------------
    # A: the ssm and var vignettes
    beta_a <- matrix(
      data = c(0.7, 0.5, -0.1, 0.0, 0.6, 0.4, 0, 0, 0.5),
      nrow = 3
    )
    psi_a <- 0.1 * diag(x = 3)
    theta_a <- 0.2 * diag(x = 3)
    mu0_a <- rep(x = 0, times = 3)
    sigma0_a <- Lyap(beta = beta_a, psi = psi_a)
    # B: near the boundary (spectral radius 0.95), loadings, intercepts,
    # correlated noise, and a start away from the stationary distribution
    beta_b <- matrix(data = c(0.9, 0.2, -0.15, 0.85), nrow = 2)
    alpha_b <- c(0.3, -0.2)
    psi_b <- matrix(data = c(0.3, 0.1, 0.1, 0.2), nrow = 2)
    mu0_b <- c(1, -1)
    sigma0_b <- matrix(data = c(1.0, 0.3, 0.3, 0.8), nrow = 2)
    nu_b <- c(0.5, 1.0, -0.5, 0.2)
    lambda_b <- matrix(
      data = c(1, 0.8, 0, 0, 0, 0, 1, 1.2),
      nrow = 4
    )
    theta_b <- diag(x = c(0.2, 0.3, 0.25, 0.15))
    theta_b[1, 2] <- theta_b[2, 1] <- 0.05
    x_b <- rbind(
      sin(x = seq_len(length.out = time)),
      seq(from = -1, to = 1, length.out = time)
    )
    gamma_b <- matrix(data = c(0.4, 0, 0.2, -0.3), nrow = 2)
    kappa_b <- matrix(data = c(0.5, 0, 0, 0.3, 0, 0.2, 0.1, 0), nrow = 4)
    # C: the ou vignette
    phi_c <- matrix(
      data = c(-0.357, 0.771, -0.450, 0.0, -0.511, 0.729, 0, 0, -0.693),
      nrow = 3
    )
    sigma_c <- matrix(
      data = c(
        0.24455556, 0.02201587, -0.05004762,
        0.02201587, 0.07067800, 0.01539456,
        -0.05004762, 0.01539456, 0.07553061
      ),
      nrow = 3
    )
    # D: a linear SDE with an intercept and a start away from equilibrium
    phi_d <- matrix(data = c(-0.6, 0.3, -0.2, -0.4), nrow = 2)
    iota_d <- c(0.3, -0.2)
    sigma_d <- matrix(data = c(0.4, 0.1, 0.1, 0.3), nrow = 2)
    chol_l <- function(x) {
      t(x = chol(x = x))
    }
    # ---- discrete state space models ---------------------------------------
    set.seed(1)
    sim <- simStateSpace::SimSSMFixed(
      n = n,
      time = time,
      mu0 = mu0_a,
      sigma0_l = chol_l(sigma0_a),
      alpha = rep(x = 0, times = 3),
      beta = beta_a,
      psi_l = chol_l(psi_a),
      nu = rep(x = 0, times = 3),
      lambda = diag(x = 3),
      theta_l = chol_l(theta_a)
    )
    Add(
      row = Check(
        label = "SimSSMFixed A",
        y = Wide(sim = sim),
        ref = Implied(
          mu0 = mu0_a,
          sigma0 = sigma0_a,
          steps = Steps(
            alpha = rep(x = 0, times = 3),
            beta = beta_a,
            psi = psi_a,
            time = time
          ),
          nu = rep(x = 0, times = 3),
          lambda = diag(x = 3),
          theta = theta_a
        )
      )
    )
    steps_b <- Steps(alpha = alpha_b, beta = beta_b, psi = psi_b, time = time)
    for (type in 0:2) {
      set.seed(10 + type)
      sim <- simStateSpace::SimSSMFixed(
        n = n,
        time = time,
        mu0 = mu0_b,
        sigma0_l = chol_l(sigma0_b),
        alpha = alpha_b,
        beta = beta_b,
        psi_l = chol_l(psi_b),
        nu = nu_b,
        lambda = lambda_b,
        theta_l = chol_l(theta_b),
        type = type,
        x = if (type > 0) list(x_b) else NULL,
        gamma = if (type > 0) gamma_b else NULL,
        kappa = if (type > 1) kappa_b else NULL
      )
      Add(
        row = Check(
          label = paste0("SimSSMFixed B type ", type),
          y = Wide(sim = sim),
          ref = Implied(
            mu0 = mu0_b,
            sigma0 = sigma0_b,
            steps = steps_b,
            nu = nu_b,
            lambda = lambda_b,
            theta = theta_b,
            x = x_b,
            gamma = if (type > 0) gamma_b else NULL,
            kappa = if (type > 1) kappa_b else NULL
          )
        )
      )
    }
    # three parameter sets, recycled over people
    betas_iv <- list(beta_b, 0.5 * beta_b, t(x = beta_b))
    alphas_iv <- list(alpha_b, -alpha_b, 2 * alpha_b)
    set.seed(20)
    sim <- simStateSpace::SimSSMIVary(
      n = n,
      time = time,
      mu0 = list(mu0_b),
      sigma0_l = list(chol_l(sigma0_b)),
      alpha = alphas_iv,
      beta = betas_iv,
      psi_l = list(chol_l(psi_b)),
      nu = list(nu_b),
      lambda = list(lambda_b),
      theta_l = list(chol_l(theta_b))
    )
    groups <- Group(n = n, sets = 3)
    for (g in 1:3) {
      Add(
        row = Check(
          label = paste0("SimSSMIVary set ", g),
          y = Wide(sim = sim, index = groups[[g]]),
          ref = Implied(
            mu0 = mu0_b,
            sigma0 = sigma0_b,
            steps = Steps(
              alpha = alphas_iv[[g]],
              beta = betas_iv[[g]],
              psi = psi_b,
              time = time
            ),
            nu = nu_b,
            lambda = lambda_b,
            theta = theta_b
          )
        )
      )
    }
    # ---- vector autoregressive models -------------------------------------
    for (type in 0:1) {
      set.seed(30 + type)
      sim <- simStateSpace::SimSSMVARFixed(
        n = n,
        time = time,
        mu0 = mu0_a,
        sigma0_l = chol_l(sigma0_a),
        alpha = c(0.1, 0, -0.1),
        beta = beta_a,
        psi_l = chol_l(psi_a),
        type = type,
        x = if (type > 0) list(x_b) else NULL,
        gamma = if (type > 0) {
          matrix(data = c(0.3, 0, 0.1, 0, 0.2, -0.2), nrow = 3)
        } else {
          NULL
        }
      )
      Add(
        row = Check(
          label = paste0("SimSSMVARFixed A type ", type),
          y = Wide(sim = sim),
          ref = Implied(
            mu0 = mu0_a,
            sigma0 = sigma0_a,
            steps = Steps(
              alpha = c(0.1, 0, -0.1),
              beta = beta_a,
              psi = psi_a,
              time = time
            ),
            x = x_b,
            gamma = if (type > 0) {
              matrix(data = c(0.3, 0, 0.1, 0, 0.2, -0.2), nrow = 3)
            } else {
              NULL
            }
          )
        )
      )
    }
    set.seed(32)
    sim <- simStateSpace::SimSSMVARIVary(
      n = n,
      time = time,
      mu0 = list(mu0_b),
      sigma0_l = list(chol_l(sigma0_b)),
      alpha = alphas_iv,
      beta = betas_iv,
      psi_l = list(chol_l(psi_b))
    )
    for (g in 1:3) {
      Add(
        row = Check(
          label = paste0("SimSSMVARIVary set ", g),
          y = Wide(sim = sim, index = groups[[g]]),
          ref = Implied(
            mu0 = mu0_b,
            sigma0 = sigma0_b,
            steps = Steps(
              alpha = alphas_iv[[g]],
              beta = betas_iv[[g]],
              psi = psi_b,
              time = time
            )
          )
        )
      )
    }
    # ---- continuous-time models -------------------------------------------
    # OU: d eta = phi (eta - mu) dt + ..., so iota = -phi mu
    for (h in c(0.1, 0.5)) {
      mu_c <- if (h == 0.1) rep(x = 0, times = 3) else c(1, -0.5, 0.25)
      set.seed(40 + 10 * h)
      sim <- simStateSpace::SimSSMOUFixed(
        n = n,
        time = time,
        delta_t = h,
        mu0 = c(0.5, 0, -0.5),
        sigma0_l = chol_l(diag(x = 3)),
        mu = mu_c,
        phi = phi_c,
        sigma_l = chol_l(sigma_c),
        nu = rep(x = 0, times = 3),
        lambda = diag(x = 3),
        theta_l = chol_l(0.2 * diag(x = 3))
      )
      Add(
        row = Check(
          label = paste0("SimSSMOUFixed C delta_t ", h),
          y = Wide(sim = sim),
          ref = Implied(
            mu0 = c(0.5, 0, -0.5),
            sigma0 = diag(x = 3),
            steps = StepsCT(
              phi = phi_c,
              iota = -phi_c %*% mu_c,
              sigma = sigma_c,
              delta_t = rep(x = h, times = time - 1)
            ),
            nu = rep(x = 0, times = 3),
            lambda = diag(x = 3),
            theta = 0.2 * diag(x = 3)
          )
        )
      )
    }
    phis_iv <- list(phi_c, 0.5 * phi_c, phi_c - 0.2 * diag(x = 3))
    set.seed(45)
    sim <- simStateSpace::SimSSMOUIVary(
      n = n,
      time = time,
      delta_t = 0.5,
      mu0 = list(rep(x = 0, times = 3)),
      sigma0_l = list(diag(x = 3)),
      mu = list(c(1, -0.5, 0.25)),
      phi = phis_iv,
      sigma_l = list(chol_l(sigma_c)),
      nu = list(rep(x = 0, times = 3)),
      lambda = list(diag(x = 3)),
      theta_l = list(chol_l(0.2 * diag(x = 3)))
    )
    for (g in 1:3) {
      Add(
        row = Check(
          label = paste0("SimSSMOUIVary set ", g),
          y = Wide(sim = sim, index = groups[[g]]),
          ref = Implied(
            mu0 = rep(x = 0, times = 3),
            sigma0 = diag(x = 3),
            steps = StepsCT(
              phi = phis_iv[[g]],
              iota = -phis_iv[[g]] %*% c(1, -0.5, 0.25),
              sigma = sigma_c,
              delta_t = rep(x = 0.5, times = time - 1)
            ),
            nu = rep(x = 0, times = 3),
            lambda = diag(x = 3),
            theta = 0.2 * diag(x = 3)
          )
        )
      )
    }
    # linear SDE: regular, irregular (shared), irregular (two schedules),
    # and covariates
    delta_t_1 <- c(0.2, 1.5, 0.7, 0.1, 2.0)
    delta_t_2 <- c(1.0, 0.3, 0.3, 1.8, 0.5)
    lin_sde <- list(
      list(label = "regular", delta_t = 0.8, type = 0),
      list(label = "irregular", delta_t = delta_t_1, type = 0),
      list(
        label = "two schedules",
        delta_t = list(delta_t_1, delta_t_2),
        type = 0
      ),
      list(label = "type 1", delta_t = 0.8, type = 1),
      list(label = "type 2", delta_t = 0.8, type = 2)
    )
    for (j in seq_along(along.with = lin_sde)) {
      cond <- lin_sde[[j]]
      set.seed(50 + j)
      sim <- simStateSpace::SimSSMLinSDEFixed(
        n = n,
        time = time,
        delta_t = if (is.list(x = cond$delta_t)) {
          rep_len(x = cond$delta_t, length.out = n)
        } else {
          cond$delta_t
        },
        mu0 = mu0_b,
        sigma0_l = chol_l(sigma0_b),
        iota = iota_d,
        phi = phi_d,
        sigma_l = chol_l(sigma_d),
        nu = nu_b,
        lambda = lambda_b,
        theta_l = chol_l(theta_b),
        type = cond$type,
        x = if (cond$type > 0) list(x_b) else NULL,
        gamma = if (cond$type > 0) gamma_b else NULL,
        kappa = if (cond$type > 1) kappa_b else NULL
      )
      schedules <- if (is.list(x = cond$delta_t)) {
        cond$delta_t
      } else {
        list(rep_len(x = cond$delta_t, length.out = time - 1))
      }
      sched_groups <- Group(n = n, sets = length(x = schedules))
      for (g in seq_along(along.with = schedules)) {
        Add(
          row = Check(
            label = paste0(
              "SimSSMLinSDEFixed D ",
              cond$label,
              if (length(x = schedules) > 1) paste0(" set ", g) else ""
            ),
            y = Wide(sim = sim, index = sched_groups[[g]]),
            ref = Implied(
              mu0 = mu0_b,
              sigma0 = sigma0_b,
              steps = StepsCT(
                phi = phi_d,
                iota = iota_d,
                sigma = sigma_d,
                delta_t = schedules[[g]],
                gamma = if (cond$type > 0) gamma_b else NULL
              ),
              nu = nu_b,
              lambda = lambda_b,
              theta = theta_b,
              x = x_b,
              gamma = if (cond$type > 0) gamma_b else NULL,
              kappa = if (cond$type > 1) kappa_b else NULL
            )
          )
        )
      }
    }
    iotas_iv <- list(iota_d, -iota_d, c(0, 0.5))
    set.seed(60)
    sim <- simStateSpace::SimSSMLinSDEIVary(
      n = n,
      time = time,
      delta_t = 0.8,
      mu0 = list(mu0_b),
      sigma0_l = list(chol_l(sigma0_b)),
      iota = iotas_iv,
      phi = list(phi_d),
      sigma_l = list(chol_l(sigma_d)),
      nu = list(nu_b),
      lambda = list(lambda_b),
      theta_l = list(chol_l(theta_b))
    )
    for (g in 1:3) {
      Add(
        row = Check(
          label = paste0("SimSSMLinSDEIVary set ", g),
          y = Wide(sim = sim, index = groups[[g]]),
          ref = Implied(
            mu0 = mu0_b,
            sigma0 = sigma0_b,
            steps = StepsCT(
              phi = phi_d,
              iota = iotas_iv[[g]],
              sigma = sigma_d,
              delta_t = rep(x = 0.8, times = time - 1)
            ),
            nu = nu_b,
            lambda = lambda_b,
            theta = theta_b
          )
        )
      )
    }
    # ---- growth and panel models ------------------------------------------
    growth_steps <- Steps(
      alpha = c(0, 0),
      beta = matrix(data = c(1, 0, 1, 1), nrow = 2),
      psi = matrix(data = 0, nrow = 2, ncol = 2),
      time = time
    )
    sigma0_g <- matrix(data = c(1, 0.2, 0.2, 0.25), nrow = 2)
    set.seed(70)
    sim <- simStateSpace::SimSSMLinGrowth(
      n = n,
      time = time,
      mu0 = c(0.6, 0.2),
      sigma0_l = chol_l(sigma0_g),
      theta_l = sqrt(x = 0.3)
    )
    Add(
      row = Check(
        label = "SimSSMLinGrowth",
        y = Wide(sim = sim),
        ref = Implied(
          mu0 = c(0.6, 0.2),
          sigma0 = sigma0_g,
          steps = growth_steps,
          nu = 0,
          lambda = matrix(data = c(1, 0), nrow = 1),
          theta = matrix(data = 0.3)
        )
      )
    )
    mu0s_iv <- list(c(0.6, 0.2), c(0, -0.3), c(2, 0.5))
    set.seed(71)
    sim <- simStateSpace::SimSSMLinGrowthIVary(
      n = n,
      time = time,
      mu0 = mu0s_iv,
      sigma0_l = list(chol_l(sigma0_g)),
      theta_l = list(sqrt(x = 0.3))
    )
    for (g in 1:3) {
      Add(
        row = Check(
          label = paste0("SimSSMLinGrowthIVary set ", g),
          y = Wide(sim = sim, index = groups[[g]]),
          ref = Implied(
            mu0 = mu0s_iv[[g]],
            sigma0 = sigma0_g,
            steps = growth_steps,
            nu = 0,
            lambda = matrix(data = c(1, 0), nrow = 1),
            theta = matrix(data = 0.3)
          )
        )
      )
    }
    # the panel simulators call a translator, then the kernel: the reference
    # is the translator's output (the translators are checked against
    # lavaan's implied moments separately)
    sigma_trait <- matrix(data = c(1, 0.4, 0.4, 0.8), nrow = 2)
    beta_dyn <- matrix(data = c(0.5, 0.15, 0.1, 0.4), nrow = 2)
    psi_dyn <- matrix(data = c(0.5, 0.1, 0.1, 0.4), nrow = 2)
    theta_panel <- diag(x = c(0.2, 0.1))
    panel <- list(
      list(
        label = "SimSSMRICLPM",
        sim = simStateSpace::SimSSMRICLPM,
        ssm = simStateSpace::RICLPM2SSM,
        args = list(
          mu = c(3, 2),
          sigma_trait_l = chol_l(sigma_trait),
          beta = beta_dyn,
          psi_l = chol_l(psi_dyn),
          theta_l = chol_l(theta_panel)
        )
      ),
      list(
        label = "SimSSMLCS",
        sim = simStateSpace::SimSSMLCS,
        ssm = simStateSpace::LCS2SSM,
        args = list(
          mu0 = c(2, 1, 0.5, 0.3),
          sigma0_l = chol_l(
            matrix(
              data = c(
                1.0, 0.3, 0.2, 0.1,
                0.3, 1.0, 0.1, 0.2,
                0.2, 0.1, 0.3, 0.05,
                0.1, 0.2, 0.05, 0.3
              ),
              nrow = 4
            )
          ),
          b = matrix(data = c(-0.3, 0.1, 0.05, -0.2), nrow = 2),
          psi_l = chol_l(0.2 * diag(x = 2)),
          theta_l = chol_l(theta_panel)
        )
      ),
      list(
        label = "SimSSMLCMSR",
        sim = simStateSpace::SimSSMLCMSR,
        ssm = simStateSpace::LCMSR2SSM,
        args = list(
          mu_growth = c(2, 1, 0.5, 0.3),
          sigma_growth_l = chol_l(
            matrix(
              data = c(
                1.0, 0.3, 0.2, 0.1,
                0.3, 1.0, 0.1, 0.2,
                0.2, 0.1, 0.3, 0.05,
                0.1, 0.2, 0.05, 0.3
              ),
              nrow = 4
            )
          ),
          beta = beta_dyn,
          psi_l = chol_l(psi_dyn),
          theta_l = chol_l(theta_panel)
        )
      )
    )
    for (j in seq_along(along.with = panel)) {
      model <- panel[[j]]
      set.seed(80 + j)
      sim <- do.call(
        what = model$sim,
        args = c(list(n = n, time = time), model$args)
      )
      Add(
        row = Check(
          label = model$label,
          y = Wide(sim = sim),
          ref = ImpliedSSM(
            ssm = do.call(what = model$ssm, args = model$args),
            time = time
          )
        )
      )
    }
    # ---- parameter generators ---------------------------------------------
    vcov_small <- 0.002 * diag(x = 4)
    vector_gens <- list(
      list(
        label = "SimMVN",
        fun = simStateSpace::SimMVN,
        mu = "mu",
        l = "sigma_l",
        value = c(1, -1, 0.5),
        vcov = matrix(data = c(1, 0.3, 0, 0.3, 1, 0.2, 0, 0.2, 1), 3)
      ),
      list(
        label = "SimAlphaN",
        fun = simStateSpace::SimAlphaN,
        mu = "alpha",
        l = "vcov_alpha_l",
        value = c(0.2, -0.1),
        vcov = matrix(data = c(0.1, 0.02, 0.02, 0.05), 2)
      ),
      list(
        label = "SimIotaN",
        fun = simStateSpace::SimIotaN,
        mu = "iota",
        l = "vcov_iota_l",
        value = c(0.2, -0.1),
        vcov = matrix(data = c(0.1, 0.02, 0.02, 0.05), 2)
      ),
      list(
        label = "SimMuN",
        fun = simStateSpace::SimMuN,
        mu = "mu",
        l = "vcov_mu_l",
        value = c(3, 2),
        vcov = matrix(data = c(0.1, 0.02, 0.02, 0.05), 2)
      ),
      list(
        label = "SimNuN",
        fun = simStateSpace::SimNuN,
        mu = "nu",
        l = "vcov_nu_l",
        value = c(0, 1),
        vcov = matrix(data = c(0.1, 0.02, 0.02, 0.05), 2)
      )
    )
    for (j in seq_along(along.with = vector_gens)) {
      gen <- vector_gens[[j]]
      set.seed(90 + j)
      args <- list(n = n)
      args[[gen$mu]] <- gen$value
      args[[gen$l]] <- chol_l(gen$vcov)
      Add(
        row = Check(
          label = gen$label,
          y = Draws(x = do.call(what = gen$fun, args = args)),
          ref = list(mean = gen$value, cov = gen$vcov)
        )
      )
    }
    # matrices away from the boundary with a small spread, so the rejection
    # or projection step almost never binds: the draws are then normal
    beta_gen <- matrix(data = c(0.5, 0.1, 0.1, 0.4), nrow = 2)
    phi_gen <- matrix(data = c(-0.6, 0.1, 0.1, -0.5), nrow = 2)
    set.seed(100)
    draws_beta <- simStateSpace::SimBetaN(
      n = n,
      beta = beta_gen,
      vcov_beta_vec_l = chol_l(vcov_small)
    )
    Add(
      row = Check(
        label = "SimBetaN",
        y = Draws(x = draws_beta),
        ref = list(mean = as.vector(x = beta_gen), cov = vcov_small)
      )
    )
    set.seed(101)
    draws_phi <- simStateSpace::SimPhiN(
      n = n,
      phi = phi_gen,
      vcov_phi_vec_l = chol_l(vcov_small)
    )
    Add(
      row = Check(
        label = "SimPhiN",
        y = Draws(x = draws_phi),
        ref = list(mean = as.vector(x = phi_gen), cov = vcov_small)
      )
    )
    x_gen <- lapply(
      X = stats::rnorm(n = n),
      FUN = function(v) {
        v
      }
    )
    beta1 <- matrix(data = c(0.1, 0, 0, -0.1), nrow = 4)
    set.seed(102)
    draws_beta_x <- simStateSpace::SimBetaNCovariate(
      n = n,
      beta0 = beta_gen,
      vcov_beta_vec_l = chol_l(vcov_small),
      beta1 = beta1,
      x = x_gen
    )
    Add(
      row = Check(
        label = "SimBetaNCovariate",
        y = Draws(x = draws_beta_x) -
          t(x = beta1 %*% matrix(data = unlist(x = x_gen), nrow = 1)),
        ref = list(mean = as.vector(x = beta_gen), cov = vcov_small)
      )
    )
    set.seed(103)
    draws_phi_x <- simStateSpace::SimPhiNCovariate(
      n = n,
      phi0 = phi_gen,
      vcov_phi_vec_l = chol_l(vcov_small),
      phi1 = beta1,
      x = x_gen
    )
    Add(
      row = Check(
        label = "SimPhiNCovariate",
        y = Draws(x = draws_phi_x) -
          t(x = beta1 %*% matrix(data = unlist(x = x_gen), nrow = 1)),
        ref = list(mean = as.vector(x = phi_gen), cov = vcov_small)
      )
    )
    sigma_gen <- matrix(data = c(1, 0.3, 0.3, 0.8), nrow = 2)
    vcov_vech <- 0.002 * diag(x = 3)
    set.seed(104)
    draws_cov <- simStateSpace::SimCovN(
      n = n,
      sigma = sigma_gen,
      vcov_sigma_vech_l = chol_l(vcov_vech)
    )
    Add(
      row = Check(
        label = "SimCovN",
        y = do.call(
          what = "rbind",
          args = lapply(
            X = draws_cov,
            FUN = function(s) {
              s[lower.tri(x = s, diag = TRUE)]
            }
          )
        ),
        ref = list(
          mean = sigma_gen[lower.tri(x = sigma_gen, diag = TRUE)],
          cov = vcov_vech
        )
      )
    )
    set.seed(105)
    draws_cov_diag <- simStateSpace::SimCovDiagN(
      n = n,
      sigma_diag = c(1, 0.8),
      vcov_sigma_diag_l = chol_l(0.002 * diag(x = 2))
    )
    Add(
      row = Check(
        label = "SimCovDiagN",
        y = do.call(what = "rbind", args = lapply(X = draws_cov_diag, diag)),
        ref = list(mean = c(1, 0.8), cov = 0.002 * diag(x = 2))
      )
    )
    Progress(label = "constraints")
    # constraints, with a spread wide enough to reach the boundary
    vcov_wide <- 0.05 * diag(x = 4)
    beta_edge <- matrix(data = c(0.9, 0.1, 0.1, 0.85), nrow = 2)
    phi_edge <- matrix(data = c(-0.1, 0.1, 0.1, -0.1), nrow = 2)
    set.seed(106)
    rho <- function(x) {
      max(Mod(z = eigen(x = x, only.values = TRUE)$values))
    }
    abscissa <- function(x) {
      max(Re(z = eigen(x = x, only.values = TRUE)$values))
    }
    n_c <- min(n, 10000)
    constraint <- c(
      SimBetaN = all(
        vapply(
          X = simStateSpace::SimBetaN(
            n = n_c,
            beta = beta_edge,
            vcov_beta_vec_l = chol_l(vcov_wide)
          ),
          FUN = rho,
          FUN.VALUE = numeric(length = 1)
        ) < 1
      ),
      SimBetaN2 = all(
        vapply(
          X = simStateSpace::SimBetaN2(
            n = n_c,
            beta = beta_edge,
            vcov_beta_vec_l = chol_l(vcov_wide)
          ),
          FUN = rho,
          FUN.VALUE = numeric(length = 1)
        ) <= 0.98 + 1e-8
      ),
      SimPhiN = all(
        vapply(
          X = simStateSpace::SimPhiN(
            n = n_c,
            phi = phi_edge,
            vcov_phi_vec_l = chol_l(vcov_wide)
          ),
          FUN = abscissa,
          FUN.VALUE = numeric(length = 1)
        ) < 0
      ),
      SimPhiN2 = all(
        vapply(
          X = simStateSpace::SimPhiN2(
            n = n_c,
            phi = phi_edge,
            vcov_phi_vec_l = chol_l(vcov_wide)
          ),
          FUN = abscissa,
          FUN.VALUE = numeric(length = 1)
        ) <= -1e-3 + 1e-8
      ),
      SimCovN = all(
        vapply(
          X = simStateSpace::SimCovN(
            n = n_c,
            sigma = diag(x = c(0.1, 0.1)),
            vcov_sigma_vech_l = chol_l(0.05 * diag(x = 3))
          ),
          FUN = function(s) {
            min(eigen(x = s, symmetric = TRUE, only.values = TRUE)$values)
          },
          FUN.VALUE = numeric(length = 1)
        ) >= -1e-8
      )
    )
    Progress(label = "schedules")
    # ---- schedules ----------------------------------------------------------
    set.seed(110)
    sched_exp <- unlist(
      x = attr(
        x = simStateSpace::ScheduleExp(n = n_c, time = time, rate = 2),
        which = "delta_t"
      )
    )
    p_exp <- suppressWarnings(
      expr = stats::ks.test(x = sched_exp, y = "pexp", rate = 2)$p.value
    )
    set.seed(111)
    jitter <- 0.3
    sched_rand <- do.call(
      what = "rbind",
      args = attr(
        x = simStateSpace::ScheduleRandom(
          n = n,
          time = time,
          delta_t = 1,
          jitter = jitter
        ),
        which = "delta_t"
      )
    )
    # intervals: 1 + u_t - u_(t - 1); mean 1, variance 2 j^2 / 3,
    # lag-1 covariance -j^2 / 3
    ref_rand <- diag(x = 2 * jitter^2 / 3, nrow = time - 1)
    ref_rand[abs(x = row(x = ref_rand) - col(x = ref_rand)) == 1] <-
      -jitter^2 / 3
    Add(
      row = Check(
        label = "ScheduleRandom",
        y = sched_rand,
        ref = list(mean = rep(x = 1, times = time - 1), cov = ref_rand)
      )
    )
    set.seed(112)
    burst <- simStateSpace::ScheduleBurst(n = 200)
    burst_ok <- all(
      vapply(
        X = attr(x = burst, which = "delta_t"),
        FUN = function(d) {
          length(x = d) == 3 * 7 * 5 - 1 &&
            all(d > 0) &&
            sum(d > 48) == 3 - 1 &&
            sum(d > 12 & d <= 48) == 3 * (7 - 1) &&
            sum(d <= 12) == 3 * 7 * (5 - 1)
        },
        FUN.VALUE = logical(length = 1)
      )
    )
    Progress(label = "missing data")
    # ---- missing data -------------------------------------------------------
    set.seed(120)
    sim <- simStateSpace::SimSSMVARFixed(
      n = n_c,
      time = time,
      mu0 = mu0_a,
      sigma0_l = chol_l(sigma0_a),
      alpha = rep(x = 0, times = 3),
      beta = beta_a,
      psi_l = chol_l(psi_a)
    )
    MissY <- function(x) {
      do.call(
        what = "rbind",
        args = lapply(
          X = x$data,
          FUN = function(d) {
            d$y
          }
        )
      )
    }
    BinomZ <- function(x, prob) {
      (mean(x = x) - prob) / sqrt(x = prob * (1 - prob) / length(x = x))
    }
    set.seed(121)
    miss_mcar <- is.na(x = MissY(x = simStateSpace::SimMissing(
      x = sim,
      prob = 0.2
    )))
    set.seed(122)
    miss_drop <- is.na(x = MissY(x = simStateSpace::SimMissing(
      x = sim,
      dropout = 0.1,
      occasion = TRUE
    )))
    at_t <- function(t) {
      seq(from = t, by = time, length.out = n_c)
    }
    z_drop <- vapply(
      X = seq_len(length.out = time),
      FUN = function(t) {
        BinomZ(x = miss_drop[at_t(t = t), 1], prob = 1 - 0.9^(t - 1))
      },
      FUN.VALUE = numeric(length = 1)
    )
    z_drop <- z_drop[-1]
    set.seed(123)
    y_full <- MissY(x = sim)
    miss_mar <- is.na(x = MissY(x = simStateSpace::SimMissing(
      x = sim,
      mar = list(a = -1, b = 0.8)
    )))
    # occasion 2: variable 1 missing given its own value at occasion 1
    mar_fit <- stats::glm(
      formula = miss ~ y_prev,
      family = stats::binomial(),
      data = data.frame(
        miss = miss_mar[at_t(t = 2), 1],
        y_prev = y_full[at_t(t = 1), 1]
      )
    )
    z_mar <- (stats::coef(object = mar_fit) - c(-1, 0.8)) /
      sqrt(x = diag(x = stats::vcov(object = mar_fit)))
    z_missing <- c(
      mcar = BinomZ(x = miss_mcar, prob = 0.2),
      z_drop,
      z_mar
    )
    # ---- negative control ---------------------------------------------------
    # the same check against a reference with one wrong coefficient
    # (beta[1, 2] off by 0.03) must flag
    Progress(label = "negative control")
    set.seed(130)
    beta_wrong <- beta_b
    beta_wrong[1, 2] <- beta_wrong[1, 2] + 0.03
    control <- Check(
      label = "negative control",
      y = Wide(
        sim = simStateSpace::SimSSMFixed(
          n = n,
          time = time,
          mu0 = mu0_b,
          sigma0_l = chol_l(sigma0_b),
          alpha = alpha_b,
          beta = beta_b,
          psi_l = chol_l(psi_b),
          nu = nu_b,
          lambda = lambda_b,
          theta_l = chol_l(theta_b)
        )
      ),
      ref = Implied(
        mu0 = mu0_b,
        sigma0 = sigma0_b,
        steps = Steps(
          alpha = alpha_b,
          beta = beta_wrong,
          psi = psi_b,
          time = time
        ),
        nu = nu_b,
        lambda = lambda_b,
        theta = theta_b
      )
    )
    # ---- translators against the documented equations ----------------------
    # Each panel model's wide moments are built here from its help page
    # (traits, within-person process, and errors added up; no state space
    # form), then compared with the state space form the translator returns
    # (Implied() above) and with SSMMomentsWide(). No sampling: 1e-8.
    Progress(label = "translators")
    k <- 2
    ones <- matrix(data = 1, nrow = time, ncol = time)
    MatPow <- function(x, h) {
      out <- diag(x = nrow(x = x))
      for (j in seq_len(length.out = h)) {
        out <- out %*% x
      }
      out
    }
    # stationary VAR(1) within-person process, wide
    WithinVAR <- function(beta, psi) {
      v <- Lyap(beta = beta, psi = psi)
      out <- matrix(data = 0, nrow = k * time, ncol = k * time)
      for (t in seq_len(length.out = time)) {
        for (s in seq_len(length.out = time)) {
          rows_t <- (t - 1) * k + seq_len(length.out = k)
          rows_s <- (s - 1) * k + seq_len(length.out = k)
          out[rows_t, rows_s] <- if (t >= s) {
            MatPow(x = beta, h = t - s) %*% v
          } else {
            v %*% t(x = MatPow(x = beta, h = s - t))
          }
        }
      }
      out
    }
    # stationary VARMA(1, 1): w_t = beta w_(t-1) + m zeta_(t-1) + zeta_t,
    # from its moving average form (truncated where beta^j is negligible)
    WithinVARMA <- function(beta, m, psi, terms = 400) {
      coefs <- vector(mode = "list", length = terms + time)
      coefs[[1]] <- diag(x = k)
      coefs[[2]] <- beta + m
      for (j in seq_len(length.out = terms + time)[-(1:2)]) {
        coefs[[j]] <- beta %*% coefs[[j - 1]]
      }
      out <- matrix(data = 0, nrow = k * time, ncol = k * time)
      for (h in 0:(time - 1)) {
        acov <- matrix(data = 0, nrow = k, ncol = k)
        for (j in seq_len(length.out = terms)) {
          acov <- acov + coefs[[j + h]] %*% psi %*% t(x = coefs[[j]])
        }
        for (s in seq_len(length.out = time - h)) {
          t_h <- s + h
          rows_t <- (t_h - 1) * k + seq_len(length.out = k)
          rows_s <- (s - 1) * k + seq_len(length.out = k)
          out[rows_t, rows_s] <- acov
          out[rows_s, rows_t] <- t(x = acov)
        }
      }
      out
    }
    # stationary continuous-time process sampled every delta_t
    WithinCT <- function(phi, sigma, delta_t) {
      v <- matrix(
        data = -solve(
          a = kronecker(X = diag(x = k), Y = phi) +
            kronecker(X = phi, Y = diag(x = k)),
          b = as.vector(x = sigma)
        ),
        nrow = k
      )
      out <- matrix(data = 0, nrow = k * time, ncol = k * time)
      for (t in seq_len(length.out = time)) {
        for (s in seq_len(length.out = time)) {
          rows_t <- (t - 1) * k + seq_len(length.out = k)
          rows_s <- (s - 1) * k + seq_len(length.out = k)
          out[rows_t, rows_s] <- if (t >= s) {
            Expm(x = phi * (t - s) * delta_t) %*% v
          } else {
            v %*% t(x = Expm(x = phi * (s - t) * delta_t))
          }
        }
      }
      out
    }
    Panel <- function(mu, trait, within, theta) {
      list(
        mean = rep(x = mu, times = time),
        cov = kronecker(X = ones, Y = trait) + within +
          kronecker(X = diag(x = time), Y = theta)
      )
    }
    # latent change score: L_t = (I + B) L_(t-1) + s + zeta_t, y = L + e
    LCSDirect <- function(mu0, sigma0, b, psi, theta) {
      p_mat <- diag(x = k) + b
      load <- lapply(
        X = seq_len(length.out = time),
        FUN = function(t) {
          slope <- matrix(data = 0, nrow = k, ncol = k)
          for (j in seq_len(length.out = t - 1) - 1) {
            slope <- slope + MatPow(x = p_mat, h = j)
          }
          cbind(MatPow(x = p_mat, h = t - 1), slope)
        }
      )
      out <- matrix(data = 0, nrow = k * time, ncol = k * time)
      for (t in seq_len(length.out = time)) {
        for (s in seq_len(length.out = time)) {
          noise <- matrix(data = 0, nrow = k, ncol = k)
          for (u in seq_len(length.out = min(t, s))[-1]) {
            noise <- noise + MatPow(x = p_mat, h = t - u) %*% psi %*%
              t(x = MatPow(x = p_mat, h = s - u))
          }
          rows_t <- (t - 1) * k + seq_len(length.out = k)
          rows_s <- (s - 1) * k + seq_len(length.out = k)
          out[rows_t, rows_s] <- load[[t]] %*% sigma0 %*% t(x = load[[s]]) +
            noise
        }
      }
      list(
        mean = unlist(
          x = lapply(
            X = load,
            FUN = function(l) {
              as.vector(x = l %*% mu0)
            }
          )
        ),
        cov = out + kronecker(X = diag(x = time), Y = theta)
      )
    }
    # latent curve model with structured residuals:
    # y_t = intercept + (t - 1) slope + r_t + e_t, r a stationary VAR(1)
    LCMSRDirect <- function(mu_growth, sigma_growth, beta, psi, theta) {
      load <- lapply(
        X = seq_len(length.out = time),
        FUN = function(t) {
          cbind(diag(x = k), (t - 1) * diag(x = k))
        }
      )
      growth <- do.call(what = "rbind", args = load)
      list(
        mean = as.vector(x = growth %*% mu_growth),
        cov = growth %*% sigma_growth %*% t(x = growth) +
          WithinVAR(beta = beta, psi = psi) +
          kronecker(X = diag(x = time), Y = theta)
      )
    }
    sigma_lcs <- matrix(
      data = c(
        1.0, 0.3, 0.2, 0.1,
        0.3, 1.0, 0.1, 0.2,
        0.2, 0.1, 0.3, 0.05,
        0.1, 0.2, 0.05, 0.3
      ),
      nrow = 4
    )
    b_lcs <- matrix(data = c(-0.3, 0.1, 0.05, -0.2), nrow = 2)
    m_gclm <- matrix(data = c(0.2, 0, 0.1, 0.15), nrow = 2)
    phi_panel <- matrix(data = c(-0.7, 0.2, 0.1, -0.5), nrow = 2)
    sigma_panel <- matrix(data = c(0.5, 0.1, 0.1, 0.4), nrow = 2)
    translators <- list(
      CLPM2SSM = list(
        ssm = simStateSpace::CLPM2SSM(
          mu = c(3, 2),
          beta = beta_dyn,
          psi_l = chol_l(psi_dyn),
          theta_l = chol_l(theta_panel)
        ),
        direct = Panel(
          mu = c(3, 2),
          trait = matrix(data = 0, nrow = k, ncol = k),
          within = WithinVAR(beta = beta_dyn, psi = psi_dyn),
          theta = theta_panel
        )
      ),
      RICLPM2SSM = list(
        ssm = simStateSpace::RICLPM2SSM(
          mu = c(3, 2),
          sigma_trait_l = chol_l(sigma_trait),
          beta = beta_dyn,
          psi_l = chol_l(psi_dyn),
          theta_l = chol_l(theta_panel)
        ),
        direct = Panel(
          mu = c(3, 2),
          trait = sigma_trait,
          within = WithinVAR(beta = beta_dyn, psi = psi_dyn),
          theta = theta_panel
        )
      ),
      STARTS2SSM = list(
        ssm = simStateSpace::STARTS2SSM(
          mu = c(3, 2),
          sigma_trait_l = chol_l(sigma_trait),
          beta = beta_dyn,
          psi_l = chol_l(psi_dyn),
          theta_l = chol_l(diag(x = c(0.4, 0.3)))
        ),
        direct = Panel(
          mu = c(3, 2),
          trait = sigma_trait,
          within = WithinVAR(beta = beta_dyn, psi = psi_dyn),
          theta = diag(x = c(0.4, 0.3))
        )
      ),
      GCLM2SSM = list(
        ssm = simStateSpace::GCLM2SSM(
          mu = c(3, 2),
          sigma_trait_l = chol_l(sigma_trait),
          beta = beta_dyn,
          m = m_gclm,
          psi_l = chol_l(psi_dyn),
          theta_l = chol_l(theta_panel)
        ),
        direct = Panel(
          mu = c(3, 2),
          trait = sigma_trait,
          within = WithinVARMA(beta = beta_dyn, m = m_gclm, psi = psi_dyn),
          theta = theta_panel
        )
      ),
      CTPanel2SSM = list(
        ssm = simStateSpace::CTPanel2SSM(
          mu = c(3, 2),
          sigma_trait_l = chol_l(sigma_trait),
          phi = phi_panel,
          sigma_l = chol_l(sigma_panel),
          theta_l = chol_l(theta_panel),
          delta_t = 0.7
        ),
        direct = Panel(
          mu = c(3, 2),
          trait = sigma_trait,
          within = WithinCT(
            phi = phi_panel,
            sigma = sigma_panel,
            delta_t = 0.7
          ),
          theta = theta_panel
        )
      ),
      LCS2SSM = list(
        ssm = simStateSpace::LCS2SSM(
          mu0 = c(2, 1, 0.5, 0.3),
          sigma0_l = chol_l(sigma_lcs),
          b = b_lcs,
          psi_l = chol_l(0.2 * diag(x = 2)),
          theta_l = chol_l(theta_panel)
        ),
        direct = LCSDirect(
          mu0 = c(2, 1, 0.5, 0.3),
          sigma0 = sigma_lcs,
          b = b_lcs,
          psi = 0.2 * diag(x = 2),
          theta = theta_panel
        )
      ),
      LCMSR2SSM = list(
        ssm = simStateSpace::LCMSR2SSM(
          mu_growth = c(2, 1, 0.5, 0.3),
          sigma_growth_l = chol_l(sigma_lcs),
          beta = beta_dyn,
          psi_l = chol_l(psi_dyn),
          theta_l = chol_l(theta_panel)
        ),
        direct = LCMSRDirect(
          mu_growth = c(2, 1, 0.5, 0.3),
          sigma_growth = sigma_lcs,
          beta = beta_dyn,
          psi = psi_dyn,
          theta = theta_panel
        )
      )
    )
    MaxDiff <- function(a, b) {
      max(abs(x = a$mean - b$mean), abs(x = a$cov - b$cov))
    }
    exact <- do.call(
      what = "rbind",
      args = lapply(
        X = names(x = translators),
        FUN = function(name) {
          tr <- translators[[name]]
          implied <- ImpliedSSM(ssm = tr$ssm, time = time)
          wide <- simStateSpace::SSMMomentsWide(x = tr$ssm, time = time)
          data.frame(
            label = name,
            direct_vs_ssm = MaxDiff(a = tr$direct, b = implied),
            ssm_moments_wide = MaxDiff(a = wide, b = implied)
          )
        }
      )
    )
    # exact discretization: LinSDE2SSM() against Van Loan
    lin_sde_ssm <- simStateSpace::LinSDE2SSM(
      iota = iota_d,
      phi = phi_d,
      sigma_l = chol_l(sigma_d),
      delta_t = 0.8
    )
    van_loan <- Disc(phi = phi_d, iota = iota_d, sigma = sigma_d, delta_t = 0.8)
    exact <- rbind(
      exact,
      data.frame(
        label = "LinSDE2SSM",
        direct_vs_ssm = max(
          abs(x = lin_sde_ssm$alpha - van_loan$alpha),
          abs(x = lin_sde_ssm$beta - van_loan$beta),
          abs(x = tcrossprod(x = lin_sde_ssm$psi_l) - van_loan$psi)
        ),
        ssm_moments_wide = NA_real_
      )
    )
    # CTVAR2SSM() of order 2 against Van Loan on its companion form:
    # state (y, y'), d y' = (iota + S0 y + S1 y') dt + sigma^(1/2) dW
    s0 <- matrix(data = c(-0.5, 0.1, 0, -0.4), nrow = 2)
    s1 <- matrix(data = c(-0.8, 0, 0.1, -0.6), nrow = 2)
    ctvar <- simStateSpace::CTVAR2SSM(
      iota = c(0.1, -0.1),
      phi = list(s0, s1),
      sigma_l = chol_l(sigma_d),
      delta_t = 0.5
    )
    zero <- matrix(data = 0, nrow = 2, ncol = 2)
    companion <- Disc(
      phi = rbind(cbind(zero, diag(x = 2)), cbind(s0, s1)),
      iota = c(0, 0, 0.1, -0.1),
      sigma = rbind(cbind(zero, zero), cbind(zero, sigma_d)),
      delta_t = 0.5
    )
    exact <- rbind(
      exact,
      data.frame(
        label = "CTVAR2SSM",
        direct_vs_ssm = max(
          abs(x = ctvar$alpha - companion$alpha),
          abs(x = ctvar$beta - companion$beta),
          abs(x = tcrossprod(x = ctvar$psi_l) - companion$psi)
        ),
        ssm_moments_wide = NA_real_
      )
    )
    # ---- summary -------------------------------------------------------------
    results <- do.call(what = "rbind", args = store$results)
    calls <- nrow(x = results) + 2
    z_bound <- stats::qnorm(
      p = 1 - alpha / (2 * (sum(results$n_z) + length(x = z_missing)))
    )
    results$flag <- results$p < alpha / calls | results$max_z > z_bound
    old <- options(width = 150)
    on.exit(expr = options(old))
    print(results, digits = 3, row.names = FALSE)
    print(exact, digits = 3, row.names = FALSE)
    message(
      "negative control: p = ",
      signif(x = control$p, digits = 3),
      ", max |z| = ",
      round(x = control$max_z, digits = 2)
    )
    message(
      "n = ",
      n,
      "; Bonferroni: p < ",
      signif(x = alpha / calls, digits = 3),
      ", |z| > ",
      round(x = z_bound, digits = 2)
    )
    message(
      "ScheduleExp KS p = ",
      signif(x = p_exp, digits = 3),
      "; missing-data z: ",
      paste(round(x = z_missing, digits = 2), collapse = " ")
    )
    testthat::test_that(
      desc = paste(text, "sample moments match the implied moments"),
      code = {
        testthat::expect_equal(
          object = results$label[results$flag],
          expected = character(length = 0)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "the check detects a wrong reference"),
      code = {
        testthat::expect_true(
          object = control$p < alpha / calls || control$max_z > z_bound
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "translators match the documented equations"),
      code = {
        testthat::expect_true(object = all(exact$direct_vs_ssm < 1e-8))
        testthat::expect_true(
          object = all(exact$ssm_moments_wide < 1e-8, na.rm = TRUE)
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "generators keep their constraints"),
      code = {
        testthat::expect_true(object = all(constraint))
        testthat::expect_true(object = burst_ok)
        testthat::expect_gt(object = p_exp, expected = alpha / calls)
      }
    )
    testthat::test_that(
      desc = paste(text, "missing data follow the mechanisms"),
      code = {
        testthat::expect_true(object = all(abs(x = z_missing) < z_bound))
      }
    )
  },
  text = "test-external-simStateSpace-moments",
  n = as.integer(x = Sys.getenv(x = "SIMSTATESPACE_MOMENTS_N", unset = "1e5")),
  alpha = 0.01
)
