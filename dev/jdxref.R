# ingjdx() against the readJDX package and the headers of real files.
#   Rscript dev/jdxref.R DIR
# DIR holds JCAMP-DX files (.jdx, .dx), such as the test data of the IUPAC
# working party (http://www.jcamp-dx.org/testdata.html) and the collection in
# https://github.com/nzhagen/jcamp. The files state no licence and are not
# distributed with the package. Values agree when they differ by at most 1e-6 of
# the largest.
if (identical(Sys.getenv("CRIMLAB_USE_INSTALLED"), "1") &&
    requireNamespace("crimlab", quietly = TRUE)) {
  # R CMD check has the package installed: do not drag pkgload into the
  # R-devel sanitizer, whose loadNamespace() internals it cannot extract.
  library(crimlab)
} else {
  pkgload::load_all(".", quiet = TRUE)
}
fs <- list.files(commandArgs(TRUE)[1L], "\\.(jdx|dx)$", recursive = TRUE,
                 full.names = TRUE, ignore.case = TRUE)
fs <- fs[!duplicated(tools::md5sum(fs))]
tally <- c(same = 0, differ = 0, `readJDX cannot` = 0, refused = 0)
for (f in fs) {
  d <- tryCatch(suppressWarnings(tryCatch(ingjdx(f), error = function(e) {
    if (!grepl("holds 2 tables", conditionMessage(e))) stop(e)
    # the real and the imaginary part of an NMR spectrum
    cbind(ingjdx(f, 1), i = ingjdx(f, 2)$y)
  })), error = conditionMessage)
  if (is.character(d)) {
    tally["refused"] <- tally["refused"] + 1
    cat("refused ", d, "\n", sep = "")
    next
  }
  q <- NULL
  utils::capture.output(q <- tryCatch(
    suppressWarnings(suppressMessages(readJDX::readJDX(f, SOFC = TRUE))),
    error = function(e) NULL
  ))
  q <- Filter(function(u) is.data.frame(u) && is.numeric(u[[1L]]), q)
  if (length(q) == 2L && ncol(d) == 3L) q[[1L]]$i <- q[[2L]][[2L]]
  how <- if (!length(q)) {
    "readJDX cannot"
  } else {
    a <- as.matrix(d)
    b <- as.matrix(q[[1L]])
    ok <- FALSE
    if (identical(dim(a), dim(b)) &&
        identical(as.vector(is.na(a)), as.vector(is.na(b))) &&
        !any(is.infinite(a)) && !any(is.infinite(b)) && any(!is.na(a))) {
      use <- !is.na(a)
      top <- vapply(seq_len(ncol(a)), function(j) {
        z <- abs(a[, j])
        if (any(!is.na(z))) max(z, na.rm = TRUE) else 0
      }, numeric(1))
      ok <- all(abs(a - b)[use] <= rep(1e-6 * top, each = nrow(a))[use])
    }
    if (ok) "same" else "differ"
  }
  if (how == "differ") cat("differs ", f, "\n", sep = "")
  tally[how] <- tally[how] + 1
}
print(tally)
if (tally[["same"]] == 0 && tally[["differ"]] == 0) {
  cat("no genuine comparisons\n")
}
quit(status = as.integer(tally[["differ"]] > 0 || tally[["same"]] == 0))
