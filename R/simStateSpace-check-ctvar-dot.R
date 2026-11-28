.CheckCTVAR <- function(iota, phi, sigma_l, delta_t) {
  tol <- sqrt(x = .Machine$double.eps)
  if (is.matrix(x = iota)) {
    dim(x = iota) <- NULL
  }
  stopifnot(
    "`iota` must be a vector." = is.null(x = dim(x = iota)),
    "`iota` must be numeric." = is.numeric(x = iota),
    "`iota` must contain only finite values." = all(is.finite(x = iota)),
    "`phi` must be a list." = is.list(x = phi),
    "`phi` must have positive length." = length(x = phi) > 0L,
    "`phi` must be a list of matrices." = all(
      vapply(
        X = phi,
        FUN = is.matrix,
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`phi` must be a list of numeric matrices." = all(
      vapply(
        X = phi,
        FUN = is.numeric,
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`phi` must contain only finite values." = all(
      vapply(
        X = phi,
        FUN = function(x) {
          all(is.finite(x = x))
        },
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`sigma_l` must be a matrix." = is.matrix(x = sigma_l),
    "`sigma_l` must be numeric." = is.numeric(x = sigma_l),
    "`sigma_l` must contain only finite values." = all(is.finite(x = sigma_l)),
    "`delta_t` must be numeric." = is.numeric(x = delta_t),
    "`delta_t` must have length 1." = length(x = delta_t) == 1L,
    "`delta_t` must be finite." = is.finite(x = delta_t),
    "`delta_t` must be positive." = delta_t > 0.0
  )
  q <- nrow(x = phi[[1]])
  stopifnot(
    "`phi[[1]]` must have positive dimensions." = q > 0L,
    "`phi[[1]]` must be square." = nrow(x = phi[[1]]) == ncol(x = phi[[1]]),
    "`iota` must have length equal to the number of CTVAR variables." =
      length(x = iota) == q,
    "All matrices in `phi` must have the same square dimensions." = all(
      vapply(
        X = phi,
        FUN = function(x) {
          identical(
            x = dim(x = x),
            y = c(q, q)
          )
        },
        FUN.VALUE = logical(length = 1)
      )
    )
  )
  stopifnot(
    "`sigma_l` must have dimensions compatible with `iota` and `phi`." =
      identical(
        x = dim(x = sigma_l),
        y = c(q, q)
      ),
    "`sigma_l` must be lower triangular." = all(
      abs(x = sigma_l[upper.tri(x = sigma_l)]) <= tol
    ),
    "`sigma_l` must have non-negative diagonal values." = all(
      diag(x = sigma_l) >= -tol
    )
  )
  invisible(x = NULL)
}
