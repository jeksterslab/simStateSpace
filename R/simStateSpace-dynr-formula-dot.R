#' One Dynamic Equation as a dynr Formula
#'
#' @param spec Result of `.FitSpec()`.
#' @param i Integer. The state.
#'
#' @return Returns a character string.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .DynrFormula(
#'   spec = .FitSpec(x = CLPM2SSM(mu = 1, beta = 0.5, psi_l = 1)),
#'   i = 1
#' )
#'
#' @noRd
.DynrFormula <- function(spec,
                         i) {
  # a label, a nonzero number, or nothing
  Code <- function(par, j) {
    if (is.null(x = par)) {
      character(length = 0)
    } else if (!is.na(x = par$labels[i, j])) {
      par$labels[i, j]
    } else if (par$values[i, j] != 0) {
      .CodeNum(values = par$values[i, j])
    } else {
      character(length = 0)
    }
  }
  terms <- Code(par = spec$alpha, j = 1)
  for (j in seq_along(along.with = spec$states)) {
    coefficient <- c(
      Code(par = spec$beta, j = j),
      Code(par = spec$beta_add, j = j)
    )
    if (length(x = coefficient) == 2) {
      coefficient <- paste0("(", paste(coefficient, collapse = " + "), ")")
    }
    if (identical(x = coefficient, y = "1")) {
      terms <- c(terms, spec$states[j])
    } else if (length(x = coefficient) == 1) {
      terms <- c(terms, paste0(coefficient, " * ", spec$states[j]))
    }
  }
  if (length(x = terms) == 0) {
    terms <- "0"
  }
  paste0(spec$states[i], " ~ ", paste(terms, collapse = " + "))
}
