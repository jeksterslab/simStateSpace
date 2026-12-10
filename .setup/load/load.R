#' Attach the Depends, Load the Compiled Code, and Load R Scripts in `R`,
#' `.setup/r-dependencies`, `.setup/r-miscellaneous`
#'
#' @param rproj Object.
#'   Output of `rprojroot::is_rstudio_project`
Load <- function(rproj) {
  # attaches the packages in the project's Depends, as library() does,
  # then sources the R scripts in the project's R, .setup/r-dependencies,
  # and .setup/r-miscellaneous folders
  description <- rproj$find_file(
    "DESCRIPTION"
  )
  if (file.exists(description)) {
    depends <- read.dcf(
      file = description,
      fields = "Depends"
    )[1, 1]
    if (!is.na(x = depends)) {
      depends <- trimws(
        x = sub(
          pattern = "\\(.*$",
          replacement = "",
          x = strsplit(
            x = depends,
            split = ","
          )[[1]]
        )
      )
      depends <- setdiff(
        x = depends[nzchar(x = depends)],
        y = "R"
      )
      for (i in depends) {
        if (requireNamespace(package = i, quietly = TRUE)) {
          suppressPackageStartupMessages(
            expr = library(
              package = i,
              character.only = TRUE
            )
          )
        }
      }
    }
  }
  # the compiled code: R/RcppExports.R calls the registered routines by
  # symbol, which useDynLib() creates only in an installed package
  if (file.exists(description)) {
    pkg <- read.dcf(
      file = description,
      fields = "Package"
    )[1, 1]
    src <- rproj$find_file(
      "src"
    )
    dll <- file.path(
      src,
      paste0(pkg, .Platform$dynlib.ext)
    )
    if (file.exists(dll)) {
      # the LinkingTo packages (Rcpp) register their C functions when their
      # namespace is loaded
      linking <- read.dcf(
        file = description,
        fields = "LinkingTo"
      )[1, 1]
      if (!is.na(x = linking)) {
        linking <- trimws(
          x = sub(
            pattern = "\\(.*$",
            replacement = "",
            x = strsplit(
              x = linking,
              split = ","
            )[[1]]
          )
        )
        for (i in linking[nzchar(x = linking)]) {
          requireNamespace(package = i, quietly = TRUE)
        }
      }
      routines <- getDLLRegisteredRoutines(
        dll = dyn.load(x = dll)
      )$.Call
      for (i in names(x = routines)) {
        assign(
          x = i,
          value = routines[[i]],
          envir = globalenv()
        )
      }
    } else if (
      length(x = list.files(path = src, pattern = "\\.(c|cpp)$")) > 0
    ) {
      message(
        paste0(
          "Load(): ",
          dll,
          " not found; the compiled code is not loaded."
        )
      )
    }
  }
  x <- list.files(
    path = rproj$find_file(
      "R"
    ),
    pattern = "\\.R$",
    full.names = TRUE,
    all.files = TRUE,
    recursive = TRUE
  )
  x <- c(
    x,
    list.files(
      path = rproj$find_file(
        ".setup",
        "r-dependencies"
      ),
      pattern = "\\.R$",
      full.names = TRUE,
      all.files = TRUE,
      recursive = TRUE
    )
  )
  x <- c(
    x,
    list.files(
      path = rproj$find_file(
        ".setup",
        "r-miscellaneous"
      ),
      pattern = "\\.R$",
      full.names = TRUE,
      all.files = TRUE,
      recursive = TRUE
    )
  )
  if (length(x = x) > 0) {
    invisible(
      x = lapply(
        X = x,
        FUN = source
      )
    )
  }
}
