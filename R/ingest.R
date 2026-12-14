# Reading a table from a file, with the record of what was read. The reader is
# that of odtab() (src/csvrd.cpp, through C_clab_r_csv), which also inflates
# gzip. The bytes are read once: those hashed are those parsed.

#' The bytes of one file, read once: what is hashed is what is parsed
#' @noRd
.ingraw <- function(path, fn) {
  if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !nzchar(path)) {
    .ckstop(fn, "`path` must be one file")
  }
  if (!file.exists(path) || dir.exists(path)) {
    .ckstop(fn, "%s is not a file that exists", path)
  }
  .odraw(path, fn)
}

#' Read a delimited table from a file, with its record
#'
#' `ingcsv()` reads a delimited table (comma separated, RFC 4180, or gzip of
#' one) by the same reader `odtab()` uses, and attaches the provenance record of
#' what was read: the path, the size and SHA-256 of the bytes, the parser and
#' its version, the columns and the rows.
#'
#' The record is the attribute `"prov"`, the same shape the data service's
#' tables carry, so a table from a file and a table from the service are
#' described the same way, and [custseal()] can tie either to a sealed folder.
#'
#' @param path one file: a delimited table, or a gzip of one.
#' @param cols the columns to keep, matched without regard to case or
#'   underscores as `odtab()` matches them. `NULL` keeps all.
#'
#' @return A data frame of the columns asked for, with the attribute `"prov"`.
#'   Its columns are character, integer or double as the values allow, by the
#'   same rule `odtab()` applies: a column becomes numeric only when every value
#'   in it is a plain decimal number a number holds exactly as written.
#'
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' f <- tempfile(fileext = ".csv")
#' writeLines(c("id,score", "1,0.5", "2,0.7"), f)
#' x <- ingcsv(f)
#' attr(x, "prov")$sha256
#'
#' @export
ingcsv <- function(path, cols = NULL) {
  fn <- "ingcsv"
  b <- .ingraw(path, fn)
  # gzip by its first bytes; a plain table handed over as gzip is refused
  gz <- length(b) >= 2L && b[1L] == as.raw(0x1f) && b[2L] == as.raw(0x8b)
  r <- .Call(C_clab_r_csv, b, -1, gz)
  st <- r[[1L]]
  .odbad(st, basename(path), fn)
  have <- r[[2L]]
  i <- if (is.null(cols)) seq_along(have) else .odcol(cols, have, fn)
  nr <- length(r[[3L]][[1L]])
  d <- structure(r[[3L]][i], names = have[i], class = "data.frame",
                 row.names = .set_row_names(nr))
  attr(d, "prov") <- .prov(path, b, d)
  d
}
