.CheckSimulation <- function(n,
                             time,
                             delta_t,
                             par,
                             type,
                             types = 0:2,
                             x = NULL,
                             gamma = NULL,
                             kappa = NULL,
                             fixed = TRUE,
                             irregular = FALSE) {
  # Input checks shared by every `Sim*` function.
  # `par` is a named list of the model parameters other than `gamma` and
  # `kappa`: one set each with `fixed = TRUE`, lists of sets otherwise.
  # Every element of `par` is required: a model without a parameter (`nu` in
  # the VAR model) leaves it out, and `NULL` is an error.
  # Vectors: `mu0`, `alpha`, `iota`, `mu`, `nu`; matrices: the rest.
  # Only structure is checked (numeric, finite, dimensions),
  # so estimated parameters always pass.
  # With `irregular = TRUE` (continuous-time models), `delta_t` may also
  # hold intervals (`.CheckDeltaT()`).
  Count <- function(x) {
    is.numeric(x = x) && length(x = x) == 1L && is.finite(x = x) &&
      x >= 1 && x == round(x = x)
  }
  stopifnot(
    "`n` must be a positive integer." = Count(n),
    "`time` must be a positive integer." = Count(time),
    "`type` must be one of the types this model supports." =
      length(x = type) == 1L && type %in% types
  )
  if (irregular) {
    .CheckDeltaT(delta_t = delta_t, n = n, time = time)
  } else {
    stopifnot(
      "`delta_t` must be a positive number." = is.numeric(x = delta_t) &&
        length(x = delta_t) == 1L && is.finite(x = delta_t) && delta_t > 0
    )
  }
  if (type > 0) {
    stopifnot(
      "`x` and `gamma` are required when `type` is 1 or 2." =
        !is.null(x = x) && !is.null(x = gamma)
    )
    par$gamma <- gamma
  }
  if (type > 1) {
    stopifnot(
      "`kappa` is required when `type` is 2." = !is.null(x = kappa)
    )
    par$kappa <- kappa
  }
  for (name in names(x = par)) {
    if (is.null(x = par[[name]])) {
      stop(
        "`",
        name,
        "` is required; it cannot be `NULL`.",
        call. = FALSE
      )
    }
  }
  if (fixed) {
    par <- lapply(X = par, FUN = list)
  }
  for (name in names(x = par)) {
    if (!is.list(x = par[[name]]) || length(x = par[[name]]) == 0L) {
      stop(
        "`",
        name,
        "` must be a list with at least one element.",
        call. = FALSE
      )
    }
  }
  for (name in intersect(x = c("mu0", "nu"), y = names(x = par))) {
    if (length(x = par[[name]][[1]]) == 0L) {
      stop(
        "`",
        name,
        "` must have at least one element.",
        call. = FALSE
      )
    }
  }
  p <- length(x = par$mu0[[1]])
  k <- if (is.null(x = par$nu)) {
    p
  } else {
    length(x = par$nu[[1]])
  }
  j <- if (is.null(x = par$gamma)) {
    0L
  } else {
    NCOL(x = par$gamma[[1]])
  }
  dims <- list(
    mu0 = p,
    alpha = p,
    iota = p,
    mu = p,
    nu = k,
    sigma0_l = c(p, p),
    beta = c(p, p),
    psi_l = c(p, p),
    phi = c(p, p),
    sigma_l = c(p, p),
    lambda = c(k, p),
    theta_l = c(k, k),
    gamma = c(p, j),
    kappa = c(k, j)
  )
  for (name in names(x = par)) {
    d <- dims[[name]]
    ok <- vapply(
      X = par[[name]],
      FUN = function(i) {
        is.numeric(x = i) && all(is.finite(x = i)) && if (length(x = d) == 1L) {
          length(x = i) == d
        } else {
          is.matrix(x = i) && identical(x = dim(x = i), y = as.integer(x = d))
        }
      },
      FUN.VALUE = logical(length = 1)
    )
    if (!all(ok)) {
      shape <- if (length(x = d) == 1L) {
        paste("a numeric vector of length", d)
      } else {
        paste0("a numeric ", d[1], " by ", d[2], " matrix")
      }
      stop(
        if (fixed) {
          paste0("`", name, "` must be ", shape, ".")
        } else {
          paste0("Every element of `", name, "` must be ", shape, ".")
        },
        call. = FALSE
      )
    }
  }
  if (type > 0) {
    ok <- is.list(x = x) && length(x = x) > 0L && all(
      vapply(
        X = x,
        FUN = function(i) {
          is.matrix(x = i) && is.numeric(x = i) && all(is.finite(x = i)) &&
            nrow(x = i) == j && ncol(x = i) == time
        },
        FUN.VALUE = logical(length = 1)
      )
    )
    if (!ok) {
      stop(
        "`x` must be a list of numeric matrices with ",
        j,
        " rows (the columns of `gamma`) and `time` columns.",
        call. = FALSE
      )
    }
  }
  invisible(x = TRUE)
}
