# The record of a file that was read: its source, size and SHA-256, the reader,
# and the columns and rows. It is the attribute "prov" of the table, and
# custseal() uses it. It holds no time, so reading a file twice gives identical
# results.

#' Make the record of a table read from the bytes `b`
#' @noRd
.prov <- function(source, b, dat, parser = "clab_csv") {
  structure(
    list(
      source_uri = source,
      bytes = length(b),
      sha256 = .odsum(b),
      parser = parser,
      parser_version = as.character(utils::packageVersion("crimlab")),
      columns = names(dat),
      rows = nrow(dat)
    ),
    class = "crimlab_prov"
  )
}

#' Is `p` such a record, with nothing missing?
#' @noRd
.provok <- function(p) {
  one <- c("source_uri", "bytes", "sha256", "parser", "parser_version", "rows")
  is.list(p) && all(one %in% names(p)) &&
    all(lengths(unclass(p)[one]) == 1L) && !anyNA(unlist(unclass(p)[one])) &&
    grepl("^[0-9a-f]{64}$", p$sha256)
}
