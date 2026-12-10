#' Values and Labels of a Parameter Block
#'
#' Pairs the values of a vector or matrix with the labels
#' of its free elements (`NA` for a fixed element).
#'
#' @param values Numeric vector or matrix.
#' @param name Character string. Prefix of the labels.
#' @param free Logical, recycled over `values`. Free elements.
#' @param cov Logical. If `TRUE`, `values` is a covariance matrix:
#'   the labels are symmetric (lower triangle),
#'   and an element is free only when both variances are positive.
#'
#' @return Returns a list with the matrices `values` and `labels`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .FitPar(values = diag(2), name = "psi", cov = TRUE)
#'
#' @noRd
.FitPar <- function(values,
                    name,
                    free = TRUE,
                    cov = FALSE) {
  vector <- is.null(x = dim(x = values))
  values <- as.matrix(x = values)
  i <- row(x = values)
  j <- col(x = values)
  free <- matrix(
    data = free,
    nrow = nrow(x = values),
    ncol = ncol(x = values)
  )
  if (cov) {
    positive <- diag(x = values) > 0
    free <- free & outer(X = positive, Y = positive, FUN = "&")
    i <- pmax(row(x = values), col(x = values))
    j <- pmin(row(x = values), col(x = values))
  }
  labels <- matrix(
    data = NA_character_,
    nrow = nrow(x = values),
    ncol = ncol(x = values)
  )
  all_labels <- if (vector) {
    paste0(name, "_", i)
  } else {
    paste0(name, "_", i, "_", j)
  }
  labels[free] <- all_labels[free]
  list(
    values = unname(obj = values),
    labels = labels
  )
}
