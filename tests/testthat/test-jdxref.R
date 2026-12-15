# Exercise dev/jdxref.R itself with an independent temporary readJDX stub.

jxref <- function(mode, empty = FALSE) {
  root <- normalizePath(test_path("..", ".."))
  script <- file.path(root, "dev", "jdxref.R")
  if (!file.exists(script)) {
    skip("dev/jdxref.R is not in an installed package")
  }
  tmp <- tempfile("jdxref-")
  dir.create(tmp)
  data <- file.path(tmp, "data")
  dir.create(data)
  if (!empty) {
    file.copy(test_path("fixtures", "ingjdx", "reference-valid.jdx"), data)
  }
  fake <- file.path(tmp, "readJDX")
  dir.create(file.path(fake, "R"), recursive = TRUE)
  writeLines(c("Package: readJDX", "Version: 0.0.0.1", "Title: Reference Stub",
               "Description: Reference stub.", "License: MIT"),
             file.path(fake, "DESCRIPTION"))
  writeLines("export(readJDX)", file.path(fake, "NAMESPACE"))
  writeLines(c("readJDX <- function(file, SOFC = TRUE) {",
               "  mode <- Sys.getenv(\"JDXREF_MODE\")",
               "  d <- data.frame(x = c(1, 2), y = c(10, 20))",
               "  if (mode == \"na\") d$x[1] <- NA_real_",
               "  if (mode == \"nan\") d$x[1] <- NaN",
               "  if (mode == \"none\") d[] <- NA_real_",
               "  list(d)",
               "}"), file.path(fake, "R", "readJDX.R"))
  wrapper <- file.path(tmp, "run.R")
  writeLines(c("a <- commandArgs(TRUE)",
               "lib <- file.path(a[5], \"lib\")",
               "dir.create(lib)",
               "install.packages(a[1], lib = lib, repos = NULL,",
               "                 type = \"source\", quiet = TRUE)",
               ".libPaths(c(lib, .libPaths()))",
               "library(readJDX)",
               "if (nzchar(a[6])) .libPaths(c(a[6], .libPaths()))",
               "Sys.setenv(CRIMLAB_USE_INSTALLED = a[7])",
               "setwd(a[2])",
               "commandArgs <- function(trailingOnly = FALSE) a[4]",
               "source(a[3])"), wrapper)
  installed <- system.file(package = "crimlab")
  lib <- if (nzchar(installed)) dirname(installed) else ""
  use_installed <- if (nzchar(lib) &&
                         normalizePath(installed) != normalizePath(root)) {
    "1"
  } else {
    "0"
  }
  args <- c(shQuote(wrapper), shQuote(fake), shQuote(root),
            shQuote(script), shQuote(data), shQuote(tmp), shQuote(lib),
            shQuote(use_installed))
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), args,
                                  stdout = TRUE, stderr = TRUE,
                                  env = paste0("JDXREF_MODE=", mode)))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else status, output = out)
}

test_that("reference comparisons check missing positions and real values", {
  same <- jxref("same")
  expect_equal(same$status, 0L, info = paste(same$output, collapse = " "))
  for (mode in c("na", "nan", "none")) {
    r <- jxref(mode)
    expect_equal(r$status, 1L, info = paste(mode, r$output, collapse = " "))
    expect_true(any(grepl("differs", r$output, fixed = TRUE)), info = mode)
  }
})

test_that("an empty reference corpus is not a successful comparison", {
  expect_identical(jxref("same", empty = TRUE)$status, 1L)
})
