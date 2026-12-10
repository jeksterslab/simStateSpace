#' An `OpenMx::mxMatrix()` Call as Code
#'
#' @param par Result of `.FitPar()`.
#' @param name Character string. Name of the matrix.
#' @param dimnames Character string or `NULL`. Code of the `dimnames`.
#'
#' @return Returns a character string.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' cat(.MxMatrix(par = .FitPar(diag(2), "beta"), name = "beta"))
#'
#' @noRd
.MxMatrix <- function(par,
                      name,
                      dimnames = NULL) {
  free <- !is.na(x = par$labels)
  values <- par$values
  values[] <- .CodeNum(values = par$values, labels = par$labels)
  labels <- par$labels
  labels[] <- ifelse(
    test = free,
    yes = paste0("\"", par$labels, "\""),
    no = "NA"
  )
  lines <- c(
    "type = \"Full\"",
    paste0("nrow = ", nrow(x = values)),
    paste0("ncol = ", ncol(x = values))
  )
  if (any(free)) {
    flags <- values
    flags[] <- as.character(x = free)
    lines <- c(
      lines,
      paste0("free = ", .CodeMatrix(x = flags, indent = 4)),
      paste0("values = ", .CodeMatrix(x = values, indent = 4)),
      paste0("labels = ", .CodeMatrix(x = labels, indent = 4))
    )
  } else {
    lines <- c(
      lines,
      "free = FALSE",
      paste0("values = ", .CodeMatrix(x = values, indent = 4))
    )
  }
  if (!is.null(x = dimnames)) {
    lines <- c(lines, paste0("dimnames = ", dimnames))
  }
  lines <- c(lines, paste0("name = \"", name, "\""))
  paste0(
    "  OpenMx::mxMatrix(\n",
    paste0("    ", lines, collapse = ",\n"),
    "\n  )"
  )
}
