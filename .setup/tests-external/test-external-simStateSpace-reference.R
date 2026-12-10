## ---- test-external-simStateSpace-reference
# Results check: every exported function, run on the examples frozen in
# `reference/simStateSpace-examples.txt` with fixed seeds, against the
# reference outputs in `reference/simStateSpace-reference.csv`
# (one row per call: a hash and summaries of the numbers it returns).
# The first run, without the CSV, writes it.
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 folder,
                 tol) {
    message(text)
    examples_file <- file.path(folder, "simStateSpace-examples.txt")
    reference_file <- file.path(folder, "simStateSpace-reference.csv")
    lines <- readLines(con = examples_file)
    starts <- grep(pattern = "^## ---- ", x = lines)
    ends <- c(starts[-1] - 1, length(x = lines))
    funs <- sub(pattern = "^## ---- ", replacement = "", x = lines[starts])
    Numbers <- function(object) {
      out <- rapply(
        object = list(object),
        f = function(x) {
          if (is.numeric(x = x) || is.logical(x = x)) {
            as.double(x = x)
          } else {
            NULL
          }
        },
        how = "unlist"
      )
      out <- as.double(x = unname(obj = out))
      out[is.finite(x = out)]
    }
    grDevices::pdf(file = NULL)
    rows <- lapply(
      X = seq_along(along.with = funs),
      FUN = function(k) {
        fun <- funs[k]
        calls <- list()
        env <- new.env(parent = globalenv())
        assign(
          x = fun,
          value = function(...) {
            out <- getExportedValue(ns = "simStateSpace", name = fun)(...)
            calls[length(x = calls) + 1] <<- list(out)
            out
          },
          envir = env
        )
        set.seed(seed = 42)
        exprs <- parse(text = lines[seq(from = starts[k], to = ends[k])])
        for (expr in exprs) {
          eval(expr = expr, envir = env)
        }
        do.call(
          what = rbind,
          args = lapply(
            X = seq_along(along.with = calls),
            FUN = function(j) {
              numbers <- Numbers(object = calls[[j]])
              data.frame(
                fun = fun,
                call = j,
                hash = digest::digest(object = numbers),
                n = length(x = numbers),
                sum = sum(numbers),
                sum_abs = sum(abs(x = numbers)),
                sum_sq = sum(numbers^2)
              )
            }
          )
        )
      }
    )
    grDevices::dev.off()
    current <- do.call(what = rbind, args = rows)
    if (!file.exists(reference_file)) {
      utils::write.csv(
        x = current,
        file = reference_file,
        row.names = FALSE
      )
      message(text, ": reference written: ", reference_file)
    } else {
      reference <- utils::read.csv(file = reference_file)
      message(
        text,
        ": ",
        sum(current$hash == reference$hash),
        " of ",
        nrow(reference),
        " calls identical to the bit"
      )
      testthat::test_that(
        desc = paste(text, "matches the reference outputs"),
        code = {
          testthat::expect_equal(
            object = current[, c("fun", "call", "n")],
            expected = reference[, c("fun", "call", "n")]
          )
          testthat::expect_equal(
            object = current[, c("sum", "sum_abs", "sum_sq")],
            expected = reference[, c("sum", "sum_abs", "sum_sq")],
            tolerance = tol
          )
        }
      )
    }
  },
  text = "test-external-simStateSpace-reference",
  folder = rprojroot::is_rstudio_project$find_file(
    ".setup",
    "tests-external",
    "reference"
  ),
  tol = 1e-08
)
