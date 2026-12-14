# Models and references for the tests of the fitting syntax.

# One model per translator.
.SyntaxModels <- function() {
  Factor <- function(x) {
    t(x = chol(x = matrix(data = x, nrow = 2)))
  }
  beta <- matrix(data = c(0.5, 0.2, 0.1, 0.4), nrow = 2)
  b <- matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2)
  psi_l <- Factor(x = c(0.5, 0.1, 0.1, 0.5))
  trait_l <- Factor(x = c(1, 0.5, 0.5, 1))
  list(
    clpm = simStateSpace::CLPM2SSM(
      mu = c(1, 2),
      beta = beta,
      psi_l = psi_l
    ),
    riclpm = simStateSpace::RICLPM2SSM(
      mu = c(1, 2),
      sigma_trait_l = trait_l,
      beta = beta,
      psi_l = psi_l
    ),
    starts = simStateSpace::STARTS2SSM(
      mu = c(1, 2),
      sigma_trait_l = trait_l,
      beta = beta,
      psi_l = psi_l,
      theta_l = Factor(x = c(0.3, 0.1, 0.1, 0.3))
    ),
    lcs = simStateSpace::LCS2SSM(
      mu0 = c(2, 1, 0.5, 0.4),
      sigma0_l = t(x = chol(x = diag(x = c(1, 1, 0.25, 0.25)) + 0.05)),
      b = b,
      theta_l = diag(x = sqrt(x = 0.2), nrow = 2)
    ),
    lcs_level = simStateSpace::LCS2SSM(
      mu0 = c(2, 1),
      sigma0_l = trait_l,
      b = b,
      psi_l = psi_l,
      theta_l = diag(x = sqrt(x = 0.2), nrow = 2),
      slope = FALSE
    ),
    lcmsr = simStateSpace::LCMSR2SSM(
      mu_growth = c(2, 1, 0.5, 0.3),
      sigma_growth_l = t(x = chol(x = diag(x = c(1, 1, 0.1, 0.1)) + 0.02)),
      beta = beta,
      psi_l = psi_l
    ),
    gclm = simStateSpace::GCLM2SSM(
      mu = c(1, 2),
      sigma_trait_l = trait_l,
      beta = beta,
      m = matrix(data = c(0.2, 0.1, 0.1, 0.2), nrow = 2),
      psi_l = psi_l
    ),
    ctpanel = simStateSpace::CTPanel2SSM(
      mu = c(1, 2),
      sigma_trait_l = trait_l,
      phi = matrix(data = c(-0.7, 0.2, 0.1, -0.7), nrow = 2),
      sigma_l = psi_l,
      theta_l = diag(x = 0.4, nrow = 2),
      delta_t = 0.5
    )
  )
}

# Long data from a translator's result or a list, in the model's time unit.
.SyntaxData <- function(x,
                        n,
                        time) {
  args <- c(
    "mu0", "sigma0_l", "alpha", "beta", "psi_l", "nu", "lambda", "theta_l"
  )
  data <- as.data.frame(
    x = do.call(
      what = simStateSpace::SimSSMFixed,
      args = c(list(n = n, time = time), unclass(x = x)[args])
    )
  )
  if (!is.null(x = x$delta_t)) {
    data$time <- data$time * x$delta_t
  }
  data
}

# Exact -2 log-likelihood of long data under wide-format moments.
.SyntaxDeviance <- function(moments,
                            data) {
  y <- data[, grep(pattern = "^y", x = names(x = data)), drop = FALSE]
  wide <- vapply(
    X = split(x = y, f = data$id),
    FUN = function(i) {
      as.vector(x = t(x = as.matrix(x = i)))
    },
    FUN.VALUE = numeric(length = length(x = moments$mean))
  )
  res <- wide - moments$mean
  log_det <- as.numeric(x = determinant(x = moments$cov)$modulus)
  ncol(x = wide) * (nrow(x = wide) * log(x = 2 * pi) + log_det) +
    sum(res * solve(a = moments$cov, b = res))
}

# Runs code that needs `data`; `fit = FALSE` leaves out the last call.
.SyntaxRun <- function(code,
                       data,
                       fit = TRUE) {
  out <- new.env(parent = globalenv())
  out$data <- data
  calls <- parse(text = code)
  if (!fit) {
    calls <- calls[-length(x = calls)]
  }
  utils::capture.output(
    suppressMessages(
      expr = suppressWarnings(
        expr = for (i in seq_along(along.with = calls)) {
          eval(expr = calls[[i]], envir = out)
        }
      )
    )
  )
  out
}

# The lavaan model syntax in the code that `SSM2Lavaan()` writes.
.SyntaxLavaan <- function(code) {
  .SyntaxRun(code = code, data = NULL, fit = FALSE)$model
}
