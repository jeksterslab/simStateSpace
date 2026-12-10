#' @param rproj Object.
#'   Output of `rprojroot::is_rstudio_project`
KnitrOptionsDefault <- function(rproj) {
  path <- dirname(
    path = rproj$find_file(
      "project.Rproj"
    )
  )
  # Detritus() from detritus.R (the value of its last expression)
  detritus <- source(
    file = rproj$find_file(
      ".setup",
      "latex",
      "r-scripts",
      "detritus.R"
    )
  )$value
  list(
    # an error stops make latex; a chunk that shows one sets error = TRUE
    error = FALSE,
    collapse = TRUE,
    comment = "#>",
    fig.width = 6,
    fig.height = 6,
    fig.path = detritus(path = path)$tex_figures_folder,
    out.width = "100%",
    dev = "pdf",
    dev.args = list(
      pdf = list(
        family = "Times"
      )
    )
  )
}
