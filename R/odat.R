# The tables of the project's open data service. The service's manifest,
# read at every call, says all there is to know about a table: its key,
# rows, columns, size and the SHA-256 of its gzip file as served. Nothing
# about any table is written here, so a publisher's new file needs no new
# release. A file is used only when its SHA-256 is the manifest's.

#' Tables of the open data service
#'
#' `odls()` lists the tables of the project's open data service and
#' `odtab()` loads one by its key, as the service serves it at the time of
#' the call. Everything about a table (its address, rows, columns and
#' SHA-256) is read from the service's manifest at run time, so a table
#' that its publisher has replaced is loaded as it is now, with no new
#' release of crimlab.
#'
#' A downloaded file is used only when its SHA-256 is the one the
#' manifest lists. When it is not, the manifest is read once more (the
#' table may have been replaced between the two requests) and, if the
#' file still does not match, it is deleted and `odtab()` stops. A table
#' the manifest lists without a SHA-256 cannot be checked and is not loaded.
#'
#' Tables are kept in `tools::R_user_dir("crimlab",` `"cache")`. A kept
#' file is used again only while its SHA-256 is the one the manifest lists
#' now; otherwise, or with `refresh = TRUE`, the table is downloaded again.
#' On POSIX, the cache folder is held open while a table is read or written,
#' so replacing its name does not redirect that work. The bytes kept are the
#' bytes whose SHA-256 was checked. Windows uses the previous path-based
#' handling, without that protection against path swaps.
#'
#' The file is read as CSV (RFC 4180): fields separated by commas, a field
#' in double quotes may hold commas, line breaks and doubled quotes, lines
#' end in LF or CRLF, a byte order mark is skipped. A blank line is a row
#' of a table of one column (its value missing), and is skipped in a wider
#' table, as `read.csv()` skips it. Bytes that
#' are not valid UTF-8 are kept as text, each written `<xx>` (its value in
#' hexadecimal), so no value is lost and none is in an invalid encoding.
#'
#' The columns are those of the file, named as served (an empty or a
#' repeated name too). `cols` picks some
#' of them, matched without regard to case or underscores (`"case_id"`
#' finds `"CaseID"`), so that a publisher's respelling of a name does not
#' break a call; an exact name is preferred.
#'
#' The values are those the file holds. Every column is read as text; an
#' empty field and the text `NA` are missing values. A column becomes
#' numbers only when every value in it is a plain decimal number that a
#' number holds exactly as written: digits with at most a leading minus,
#' a decimal point and an exponent, no leading zero, at most 15
#' significant digits, and not so large or so small that a number cannot
#' hold it (`"1e400"`, `"1e-400"` and `"1e-320"` stay text). So
#' identifiers such as `"007"` (not the same as `"7"`), long identifiers,
#' dates and codes such as `"F"` stay text, and no column becomes logical.
#' A column of whole numbers within R's integer range is integer, any other
#' numeric column double.
#'
#' Errors: a key the manifest does not list; a table listed without a
#' SHA-256; a file that does not match it; a line with more or fewer
#' fields than the header, a quote inside a field that is not in quotes,
#' a quoted field never closed, text after a closing quote or a NUL byte
#' (each naming the line); a table whose number of rows is not the one
#' the manifest lists; a column the table does not have, or a name that
#' matches more than one; a service that cannot be reached, answers with
#' an error or does not answer in time (60 seconds for the manifest, 600
#' for a table, or `getOption("timeout")` if longer).
#'
#' @section Other languages:
#' The function is in the command line (`crimlab odtab ...`) and in the
#' Python, Go, Rust, Java and JavaScript bindings, by the same name and
#' arguments. There the request it makes and the reading of each answer
#' are the package's C++ code (cli/jweb.inc; R keeps its own reading and
#' base R's download functions, and reference cases check that both give
#' the same result from the same answers). The bytes are moved by each
#' language's standard library (Python `urllib`, Go `net/http`, Java
#' `java.net.http`, JavaScript `fetch()`); the command line and the Rust
#' crate fetch over https through noqtis when built with it, else through
#' the system's libcurl, loaded when needed, else refuse with "built
#' without HTTPS support: install noqtis and rebuild, or pass a saved
#' response" (`crimlab -V` names the transport). Each also runs from saved
#' answers (`crimlab -r FILE`, the argument `resp`) and from a fetch
#' function of the caller's. Each sends the User-Agent
#' `crimlab/<version> (+https://crimlab.dev)` and no other header of its
#' own, verifies certificates and host names, follows redirects only to
#' the same host and never from https to http, and keeps nothing but what
#' R keeps. noqtis speaks TLS 1.3 only: until it speaks TLS 1.2 its
#' transport cannot reach the hosts that offer nothing newer (Statistics
#' Canada's www150.statcan.gc.ca and the Socrata portals of New York City,
#' Chicago and Los Angeles, as of November 2026); libcurl and the standard
#' libraries can. R's fetching of a large file in chunks that a later call
#' continues is R's alone: elsewhere a file comes in one request, tried
#' again as R tries it.
#' @section Large files and poor connections:
#' Downloads made by `odtab()`, [srcget()], [ovrget()] and the other
#' functions that fetch data are retried and resumed as follows. A request
#' that times out, loses its connection or meets a busy server (429 or 5xx)
#' is tried again, after a pause that doubles each time, with some
#' randomness, up to a minute (longer if the server asks for it with
#' Retry-After); a request the server refuses outright (400, 401, 403,
#' 404, 410) is not. A file of more than one chunk (8 MiB) from a server
#' that serves byte ranges is fetched in chunks, four at a time, into
#' part files beside the destination (named `.crimlab-*`); each is
#' checked for its length, and the file appears only when all are there
#' and joined. When a download stops (an error, a lost connection,
#' `Ctrl-C`), calling the function again continues it: the chunks
#' already complete are kept, also in a later session, unless the server
#' now serves another version of the file (another ETag or size), which
#' is then fetched from the start. Four options change this:
#' `crimlab.dl.chunk` (bytes in a chunk; `Inf` or `0` for no chunks),
#' `crimlab.dl.pool` (chunks at once, 1 to 8; 1 for one after the
#' other), `crimlab.dl.retries` (tries after the first, default 5) and
#' `crimlab.dl.wait` (the longest pause in seconds, default 60), as in
#' `options(crimlab.dl.chunk = Inf)`.
#'
#' @param key A table's key, as `odls()` lists it.
#' @param cols The names of the columns to keep, or `NULL` (all).
#' @param refresh `TRUE` downloads the table again even when the cache
#'   holds a copy that matches.
#' @param base The address of the service, or of a mirror of it (a folder
#'   holding `manifest.json` and `<db>/<table>.csv.gz`, which may be a
#'   `file://` address). The default is `getOption("crimlab.data")`, or
#'   the project's service when that is not set.
#' @section Requests and licence:
#' `odls()` makes one GET of `<base>/manifest.json`; `odtab()` that one
#' and, unless a matching copy is kept, a GET of
#' `<base>/<db>/<table>.csv.gz` (`db` and `table` from the table's entry
#' in the manifest), written to a part file in the cache folder and kept
#' only when its SHA-256 matches. When the service cannot be reached the
#' call stops with an error and returns nothing; a kept copy is not used
#' without the manifest. The tables are their publishers', mirrored
#' under the licence each publisher states (the manifest's `meta` of a
#' table names it, as [indtabs()] shows); read it before redistributing
#' a table. The package itself holds no table.
#'
#' @return `odls()` a data frame with a row per table: `key` (character),
#'   `rows` (numeric, as the manifest lists it), `bytes` (numeric, of the
#'   gzip file; `NA` where the manifest does not say), `sha256` (character,
#'   64 lower-case hexadecimal digits; `NA` for a table that cannot be
#'   checked) and `columns`, a list of character vectors of the column
#'   names. `odtab()` the table as a data frame, its columns character,
#'   integer or double as described above, in the file's order (or in the
#'   order of `cols`). The table carries the record of what was read as the
#'   attribute `"prov"`: the address, size and SHA-256 of the file, the reader
#'   and its version, the columns and the rows ([custseal()] uses it).
#'   Without the internet, or when the publisher does not answer, a
#'   message saying why and an invisible `NULL` (no error).
#' @references
#'   National Institute of Standards and Technology (2015). *Secure Hash
#'   Standard (SHS)*. Federal Information Processing Standards Publication
#'   180-4, section 6.2 (SHA-256). \doi{10.6028/NIST.FIPS.180-4}
#'
#'   Shafranovich, Y. (2005). *Common Format and MIME Type for
#'   Comma-Separated Values (CSV) Files*. Request for Comments 4180. RFC
#'   Editor. \doi{10.17487/RFC4180}
#'
#'   Yergeau, F. (2003). *UTF-8, a transformation format of ISO 10646*.
#'   Request for Comments 3629. RFC Editor. \doi{10.17487/RFC3629}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # offline: a mirror of one table in a temporary folder, read through a
#' # file:// address, with the cache in the temporary folder too (the
#' # guard: a file:// address of a Windows path is not tried here)
#' if (.Platform$OS.type != "windows") {
#'   m <- file.path(tempdir(), "odmirror")
#'   dir.create(file.path(m, "demo"), recursive = TRUE)
#'   f <- file.path(m, "demo", "cases.csv.gz")
#'   con <- gzfile(f, "w")
#'   writeLines(c("id,n", "007,3", "012,5"), con)
#'   close(con)
#'   sha <- srcget(paste0("file://", f), tempfile())$sha256
#'   writeLines(paste0('{"datasets": [{"key": "demo/cases", "db": "demo", ',
#'                     '"table": "cases", "rows": 2, "sha256": "', sha,
#'                     '", "columns": ["id", "n"]}]}'),
#'              file.path(m, "manifest.json"))
#'   old <- Sys.getenv("R_USER_CACHE_DIR", NA)
#'   Sys.setenv(R_USER_CACHE_DIR = tempdir())
#'   odls(paste0("file://", m))
#'   x <- odtab("demo/cases", base = paste0("file://", m))
#'   str(x) # "007" stays text; n is integer
#'   if (is.na(old)) Sys.unsetenv("R_USER_CACHE_DIR") else
#'     Sys.setenv(R_USER_CACHE_DIR = old)
#' }
#' \donttest{
#' # the project's service: needs the internet (offline: a message, NULL)
#' tabs <- odls()
#' if (!is.null(tabs)) {
#'   print(head(tabs[, c("key", "rows")]))
#'   x <- odtab(tabs$key[!is.na(tabs$sha256)][1L])
#'   str(x)
#' }
#' }
#' @export
odtab <- function(
  key,
  cols = NULL,
  refresh = FALSE,
  base = getOption("crimlab.data", "https://data.crimlab.dev")
) {
  .soft({
    fn <- "odtab"
    refresh <- .ckflag(refresh, "refresh", fn)
    base <- .odbase(base, fn)
    dw <- .odwant(key, base, fn)
    d <- dw$d
    want <- dw$want
    dir <- file.path(tools::R_user_dir("crimlab", "cache"), d[["db"]])
    path <- file.path(dir, paste0(d[["table"]], ".csv.gz"))
    # the kept file is read once: the bytes hashed are the bytes used
    b <- if (!refresh) .odcget(dir, basename(path), fn)
    if (is.null(b) || .odsum(b) != want) {
      b <- .odfetch(d, want, base, dir, path, fn)
    }
    o <- .odread(b, cols, d, fn)
    # beside the table, not in it: the record is no column
    attr(o, "prov") <- .prov(.odurl(d, base), b, o)
    o
  })
}

#' @rdname odtab
#' @export
odls <- function(
  base = getOption("crimlab.data", "https://data.crimlab.dev")
) {
  .soft({
    fn <- "odls"
    base <- .odbase(base, fn)
    ds <- Filter(is.list, .odman(base, fn)[["datasets"]])
    out <- data.frame(
      key = .odfld(ds, "key", NA_character_),
      rows = .odfld(ds, "rows", NA_real_),
      bytes = .odfld(ds, "bytes_gz", NA_real_),
      sha256 = vapply(ds, .odsha, ""),
      stringsAsFactors = FALSE
    )
    out$columns <- lapply(ds, function(d) as.character(unlist(d[["columns"]])))
    out
  })
}

#' The address of a table's file
#' @noRd
.odurl <- function(d, base) {
  sprintf("%s/%s/%s.csv.gz", base, d[["db"]], d[["table"]])
}

#' The manifest's entry for one table key and its SHA-256, refused when
#' the key is not one string or the entry has no SHA-256 to check against.
#' @noRd
.odwant <- function(key, base, fn) {
  if (!is.character(key) || length(key) != 1L || is.na(key)) {
    .ckstop(fn, "`key` must be a single table key, as odls() lists them")
  }
  d <- .odent(.odman(base, fn), key, base, fn)
  want <- .odsha(d)
  if (is.na(want)) {
    .ckstop(
      fn,
      "%s lists `%s` without a SHA-256: it cannot be checked, so is not used",
      base,
      key
    )
  }
  list(d = d, want = want)
}

#' The service's address: one http(s):// or file:// address, without the
#' trailing slashes.
#' @noRd
.odbase <- function(base, fn) {
  ok <- is.character(base) && length(base) == 1L && !is.na(base) &&
    grepl("^(https?|file)://.", base)
  if (!ok) {
    .ckstop(
      fn,
      "`base` must be one http://, https:// or file:// address"
    )
  }
  sub("/+$", "", base)
}

#' The manifest, as lists.
#' @noRd
.odman <- function(base, fn) {
  f <- tempfile(fileext = ".json")
  on.exit(unlink(f), add = TRUE)
  .odget(sprintf("%s/manifest.json", base), f, 60, "the manifest", fn)
  m <- tryCatch(
    .odjson(readBin(f, "raw", file.size(f))),
    error = function(e) NULL
  )
  if (!is.list(m) || !is.list(m[["datasets"]])) {
    .ckstop(fn, "%s/manifest.json is not a manifest of tables", base)
  }
  m
}

#' The manifest's entry for key, with a db and table that are safe as a
#' file name and in an address.
#' @noRd
.odent <- function(m, key, base, fn) {
  for (d in m[["datasets"]]) {
    if (is.list(d) && identical(d[["key"]], key)) {
      ok <- vapply(d[c("db", "table")], function(x) {
        is.character(x) && length(x) == 1L &&
          grepl("^[A-Za-z0-9_.-]+$", x) && !x %in% c(".", "..")
      }, NA)
      if (!all(ok)) {
        .ckstop(fn, "%s lists `%s` without a usable db and table", base, key)
      }
      return(d)
    }
  }
  .ckstop(fn, "`%s` is not a table of %s: odls() lists them", key, base)
}

#' The entry's SHA-256 in lower case, or NA when it lists none.
#' @noRd
.odsha <- function(d) {
  s <- d[["sha256"]]
  if (!is.character(s) || length(s) != 1L || is.na(s)) {
    return(NA_character_)
  }
  s <- sub("^sha256:", "", tolower(s))
  if (grepl("^[0-9a-f]{64}$", s)) s else NA_character_
}

#' One field of every entry, NA where it is missing or not a single value.
#' @noRd
.odfld <- function(ds, f, na) {
  vapply(ds, function(d) {
    v <- d[[f]]
    if (length(v) != 1L || is.list(v)) {
      return(na)
    }
    suppressWarnings(as.vector(v, typeof(na)))
  }, na)
}

#' The SHA-256 of a file, in lower-case hex.
#' note: the whole file is read at once, so up to 2^31 - 1 bytes; hash
#' in chunks if a table's gzip file ever outgrows that.
#' @noRd
.odhash <- function(path, fn) {
  .odsum(.odraw(path, fn))
}

#' The bytes of a file, read at once (up to 2^31 - 1 bytes).
#' @noRd
.odraw <- function(path, fn) {
  n <- file.size(path)
  if (is.na(n) || n > .Machine$integer.max) {
    .ckstop(fn, "%s is too large to check here", basename(path))
  }
  readBin(path, "raw", n)
}

#' The SHA-256 of bytes, in lower-case hex.
#' @noRd
.odsum <- function(b) {
  paste(.Call(C_clab_r_sha256, b), collapse = "")
}

#' A new folder in dir that only this user can open: made by one mkdir,
#' which fails on any name already there (a file, a folder or a link put
#' there first), with mode 0700. A download is written in it, so no
#' other user can put a link where it goes, nor change it before it is
#' hashed.
#' @noRd
.odpriv <- function(dir, fn) {
  for (i in 1:8) {
    p <- tempfile(".crimlab-", tmpdir = dir)
    if (suppressWarnings(dir.create(p, mode = "0700"))) {
      return(p)
    }
  }
  .ckstop(fn, "no folder of the user's own could be made in %s", dir)
}

#' An open cache directory handle, or NULL when a read finds no cache.
#' POSIX walks every component without following links, creates missing
#' directories with mkdirat(), and pins the result. The Windows fallback
#' retains R's old path handling and is not protected against path swaps.
#' @noRd
.odcopen <- function(dir, create, fn) {
  if (.Platform$OS.type != "windows") {
    return(.Call(C_clab_r_odcopen, dirname(dir), basename(dir), create))
  }
  if (!dir.exists(dir)) {
    if (!create) return(NULL)
    if (!dir.create(dir, recursive = TRUE, showWarnings = FALSE)) {
      .ckstop(fn, "the cache folder %s cannot be made", dir)
    }
  }
  .oddir(dir, fn)
  dir
}

#' The bytes of name in an open cache handle, or NULL when there is no file.
#' @noRd
.odcread <- function(h, name, fn) {
  if (.Platform$OS.type != "windows") {
    return(.Call(C_clab_r_odcread, h, name))
  }
  path <- file.path(h, name)
  if (!file.exists(path)) return(NULL)
  .odraw(path, fn)
}

#' The cached table's bytes, or NULL when there is no cached file. The bytes
#' returned are the bytes hashed and read, even if a name is swapped later.
#' @noRd
.odcget <- function(dir, name, fn) {
  h <- .odcopen(dir, FALSE, fn)
  if (is.null(h)) return(NULL)
  on.exit(.odcclose(h), add = TRUE)
  .odcread(h, name, fn)
}

#' The verified bytes, kept as name in an open cache handle. POSIX writes and
#' renames relative to that handle. Windows is not race-safe.
#' @noRd
.odcput <- function(h, bytes, name, fn) {
  if (.Platform$OS.type != "windows") {
    return(.Call(C_clab_r_odcput, h, bytes, name))
  }
  f <- tempfile("crimlab-cache-")
  on.exit(unlink(f), add = TRUE)
  writeBin(bytes, f)
  .odput(f, file.path(h, name), fn)
}

#' Release a cache handle; its native finalizer is also a backstop.
#' @noRd
.odcclose <- function(h) {
  if (.Platform$OS.type != "windows") .Call(C_clab_r_odcend, h)
  invisible(NULL)
}

#' The folder the parts of ranged downloads are kept in between calls:
#' option crimlab.dl.dir, else "dl" in the user's cache folder. It is the
#' user's own and closed to others (0700), checked before every use, so
#' no other user can put parts there for a later call to join.
#' @noRd
.oddl <- function(fn) {
  d <- getOption("crimlab.dl.dir",
                 file.path(tools::R_user_dir("crimlab", "cache"), "dl"))
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE, mode = "0700", showWarnings = FALSE)
  }
  i <- file.info(d, extra_cols = TRUE)
  ok <- isTRUE(i$isdir) && !.odlnk(d)
  if (ok && .Platform$OS.type != "windows") {
    ok <- identical(i$uname, Sys.info()[["effective_user"]]) &&
      bitwAnd(as.integer(i$mode), 63L) == 0L
  }
  if (!ok) {
    .ckstop(fn, paste(
      "the download folder %s is not the user's alone (another owner,",
      "open to others, or a link): not used"
    ), d)
  }
  d
}

#' Whether path is a symbolic link (Sys.readlink() gives NA for a name
#' that is not there, and has no readlink system call on Windows).
#' @noRd
.odlnk <- function(path) {
  if (.Platform$OS.type == "windows") {
    return(identical(.custtyp(path.expand(path)), 3L))
  }
  l <- Sys.readlink(path)
  !is.na(l) && nzchar(l)
}

#' The cache folder dir and the one above it: real folders (no link),
#' the user's own, or a refusal; checked before the cache is read and
#' written, so a link put in place of a folder never takes a table
#' elsewhere.
#' @noRd
.oddir <- function(dir, fn) {
  for (x in c(dirname(dir), dir)) {
    i <- file.info(x, extra_cols = TRUE)
    ok <- isTRUE(i$isdir) && !.odlnk(x)
    if (ok && .Platform$OS.type != "windows") {
      ok <- identical(i$uname, Sys.info()[["effective_user"]])
    }
    if (!ok) {
      .ckstop(fn, "the cache folder %s is a link or not the user's: not used",
              x)
    }
  }
  invisible(dir)
}

#' The file f, in a private folder (.odpriv()), renamed to to's name in
#' the folder that private folder is really in (through its ".."), so a
#' link put at to's folder name meanwhile does not take it elsewhere.
#' @noRd
.odkeep <- function(f, to) {
  suppressWarnings(file.rename(
    f, file.path(dirname(f), "..", basename(to))
  ))
}

#' from moved to to: renamed, or where they are on two file systems
#' copied into a new private folder beside to (.odpriv()) and renamed
#' from there. FALSE when neither works.
#' @noRd
.odput <- function(from, to, fn) {
  if (suppressWarnings(file.rename(from, to))) {
    return(TRUE)
  }
  p <- .odpriv(dirname(to), fn)
  on.exit(unlink(p, recursive = TRUE), add = TRUE)
  f <- file.path(p, "f")
  ok <- file.copy(from, f) && suppressWarnings(file.rename(f, to))
  if (ok) unlink(from)
  ok
}

#' The table downloaded into the cache, and its bytes, as hashed. A file
#' whose SHA-256 is not the manifest's is checked against the manifest
#' read once more, then deleted and refused; only a match replaces the
#' kept copy.
#' @noRd
.odfetch <- function(d, want, base, dir, path, fn) {
  # Download into this call's private R temporary folder. Only verified
  # bytes cross into the persistent cache, through descriptor-relative IO.
  pd <- .odpriv(tempdir(), fn)
  on.exit(unlink(pd, recursive = TRUE), add = TRUE)
  h <- .odcopen(dir, TRUE, fn)
  on.exit(.odcclose(h), add = TRUE)
  tmp <- file.path(pd, "part")
  key <- d[["key"]]
  url <- .odurl(d, base)
  .odget(url, tmp, 600, sprintf("`%s`", key), fn,
         size = .odfld(list(d), "bytes_gz", NA_real_))
  b <- .odraw(tmp, fn)
  have <- .odsum(b)
  if (have != want) {
    want <- .odsha(.odent(.odman(base, fn), key, base, fn))
  }
  if (is.na(want) || have != want) {
    .ckstop(
      fn,
      paste(
        "the file %s served for `%s` does not match the SHA-256 its",
        "manifest lists, also when read again (%s... against %s...): it",
        "was not used; the table may be being replaced, so try again in",
        "ten minutes"
      ),
      base,
      key,
      substr(have, 1L, 12L),
      substr(if (is.na(want)) "none" else want, 1L, 12L)
    )
  }
  if (!.odcput(h, b, basename(path), fn)) {
    .ckstop(fn, "the download could not be kept in %s", dir)
  }
  invisible(b)
}

#' The kept file's bytes b (gzip) as a data frame of the values it holds
#' (column names unchanged), entry d of the manifest; with cols, only
#' those columns.
#' @noRd
.odread <- function(b, cols, d, fn) {
  key <- d[["key"]]
  n <- d[["rows"]]
  ok <- is.numeric(n) && length(n) == 1L && is.finite(n) && n >= 0
  # inflated and read in one pass (src/bod.cpp): the reader stops at the row
  # after the last the manifest lists, and at the memory a table of the
  # file may take (gunz::memcap(), whatever the rows), so a bomb is refused
  # before it is made; each column comes typed as .odnum() would type it
  r <- .Call(C_clab_r_csv, b, if (ok) n else -1, TRUE)
  st <- r[[1L]]
  if (st[1L] > 10) .odgzbad(st[1L] - 10, key, fn)
  if (st[1L] == 7) {
    .ckstop(fn, "`%s` has more rows than the %s its manifest lists: not used",
            key, format(n))
  }
  .odbad(st, key, fn)
  have <- r[[2L]]
  i <- if (is.null(cols)) seq_along(have) else .odcol(cols, have, fn)
  # a file with no column was refused above (.odbad)
  nr <- length(r[[3L]][[1L]])
  if (ok && n != nr) {
    .ckstop(fn, "`%s` has %d rows where its manifest lists %s: not used",
            key, nr, format(n))
  }
  # the names as served, empty and repeated ones too
  structure(r[[3L]][i], names = have[i],
            class = "data.frame", row.names = .set_row_names(nr))
}

#' The refusal of a gzip file by the inflater's code (src/gunz.h): 1 not
#' gzip, 2 damaged, 3 past the cap.
#' @noRd
.odgzbad <- function(code, key, fn) {
  .ckstop(fn, "`%s` could not be read: %s", key, c(
    "it is not a gzip file",
    "it is truncated or damaged (its data do not match its CRC-32 or length)",
    "it inflates to more than a gzip file of its size can hold"
  )[[code]])
}

#' The refusal of a table that is not CSV, from the reader's status: the
#' kind, the line where the record starts, its fields and the header's.
#' @noRd
.odbad <- function(st, key, fn) {
  if (st[1L] == 0) {
    return(invisible())
  }
  if (st[1L] == 8) {
    .ckstop(fn, paste("`%s` could not be read: as a table it takes more",
                      "memory than a gzip file of its size can hold"), key)
  }
  if (st[1L] == 6) .ckstop(fn, "`%s` is empty: it has no header line", key)
  if (st[1L] == 1) {
    .ckstop(fn, "line %d of `%s` has %d fields where its header has %d",
            st[2L], key, st[3L], st[4L])
  }
  why <- c("has a quote inside a field that is not in quotes",
           "opens a quoted field that is never closed",
           "has text after the quote that closes a field",
           "holds a NUL byte")
  .ckstop(fn, paste("line %d of `%s`", why[st[1L] - 1]), st[2L], key)
}

#' The positions of the columns cols among have: an exact name, else the
#' one name equal to it without regard to case or underscores.
#' @noRd
.odcol <- function(cols, have, fn) {
  if (!is.character(cols) || !length(cols) || anyNA(cols)) {
    .ckstop(fn, "`cols` must be column names, or NULL for all")
  }
  norm <- function(x) tolower(gsub("_", "", x, fixed = TRUE))
  vapply(cols, function(cl) {
    i <- match(cl, have)
    if (!is.na(i)) {
      return(i)
    }
    i <- which(norm(have) == norm(cl))
    if (length(i) > 1L) {
      .ckstop(
        fn, "`%s` matches more than one column: %s", cl, toString(have[i])
      )
    }
    if (!length(i)) {
      .ckstop(
        fn,
        "the table has no column `%s`; it has %s",
        cl,
        toString(have, width = 300L)
      )
    }
    i
  }, 1L, USE.NAMES = FALSE)
}

#' url downloaded to dest, sent with a User-Agent the service accepts
#' from a package and any other headers, waiting up to wait seconds (or
#' the session's longer timeout, restored afterwards). With size not NULL
#' (the size the caller expects, or NA) a file of more than one chunk is
#' fetched in ranges where the server serves them (.odparts()), else in
#' one stream (.odone()). A failed request is tried again (.odagain());
#' a final failure deletes dest and refuses in fn's name, saying what the
#' server answered. sleep makes the pauses (tests pass their own).
#' @noRd
.odget <- function(url, dest, wait, what, fn, size = NULL, headers = NULL,
                   sleep = Sys.sleep, lim = NULL) {
  # the most bytes taken from one stream: the size the caller expects, else
  # lim, else what R holds in one vector (the callers read the file whole)
  if (is.null(lim)) {
    lim <- if (isTRUE(is.finite(size))) size else 2^31 - 1
  }
  to <- suppressWarnings(as.numeric(getOption("timeout", 60))[1L])
  old <- options(timeout = max(wait, to, na.rm = TRUE))
  on.exit(options(old), add = TRUE)
  hdr <- c(
    "User-Agent" = paste0(
      "crimlab/", utils::packageVersion("crimlab"),
      " (+https://crimlab.dev)"
    ),
    headers
  )
  o <- .odopt()
  if (.odrng(url, dest, size, hdr, what, fn, o, sleep)) {
    return(invisible(dest))
  }
  .odone(url, dest, hdr, what, fn, o, sleep, lim)
}

#' .odget() in ranges (.odparts()) when url is http(s), size is not
#' NULL and not one chunk or less, and the server serves ranges of more
#' than one chunk: TRUE when it did. A size from the server that is not
#' size (the manifest's) is refused, before a part is asked for.
#' @noRd
.odrng <- function(url, dest, size, hdr, what, fn, o, sleep) {
  web <- grepl("^https?://", url) && isTRUE(capabilities("libcurl")[[1L]])
  if (!web || is.null(size) || isTRUE(size <= o$chunk)) {
    return(FALSE)
  }
  h <- .odhead(url, hdr)
  if (!.odhok(h, o)) {
    return(FALSE)
  }
  if (isTRUE(is.finite(size)) && h$len != size) {
    .ckstop(fn, paste("the server gives %s a size of %.0f bytes where",
                      "the manifest lists %.0f: not used"),
            what, h$len, size)
  }
  .odparts(url, dest, h, hdr, what, fn, o, sleep)
}

#' Whether the answer h of .odhead() offers ranges of a file of more than
#' one chunk, sent as it is (no content encoding).
#' @noRd
.odhok <- function(h, o) {
  !is.null(h) && isTRUE(h$status < 300) && isTRUE(h$ranges) &&
    is.na(h$enc) && isTRUE(h$len > o$chunk)
}

#' The download options (see odtab(), "Large files and poor connections")
#' with their defaults: chunk in bytes (Inf: no chunks), pool the
#' requests at once (1 to 8), tries per request and the longest pause.
#' @noRd
.odopt <- function() {
  get <- function(nm, def) {
    v <- suppressWarnings(as.numeric(getOption(nm, def))[1L])
    if (is.na(v) || v < 0) def else floor(v)
  }
  ch <- get("crimlab.dl.chunk", 8388608)
  list(
    chunk = if (ch > 0) ch else Inf,
    pool = min(max(get("crimlab.dl.pool", 4), 1), 8),
    tries = min(get("crimlab.dl.retries", 5), 100) + 1,
    wait = get("crimlab.dl.wait", 60)
  )
}

#' url in one stream to dest (.odstream()), tried again on a failure
#' .odagain() allows; the last failure refuses in fn's name. A server that
#' sends more than lim bytes is refused at once, with nothing more read.
#' @noRd
.odone <- function(url, dest, hdr, what, fn, o, sleep, lim = 2^31 - 1) {
  for (i in seq_len(o$tries)) {
    rc <- tryCatch(
      .odstream(url, dest, hdr, lim),
      error = .tlerr(identity),
      warning = function(w) w
    )
    if (!inherits(rc, "condition") && identical(as.integer(rc), 0L)) {
      return(invisible(dest))
    }
    unlink(dest)
    if (inherits(rc, "odbig")) {
      .ckstop(fn, "the server sends more than the %.0f bytes of %s: not used",
              lim, what)
    }
    if (inherits(rc, "odslow")) {
      .netstop(fn, "%s sends %s at under 1 kB a second: stopped",
               sub("^(https?://[^/]*).*$", "\\1", url), what)
    }
    m <- if (inherits(rc, "condition")) conditionMessage(rc) else ""
    if (i == o$tries || !.odagain(m, url)) break
    sleep(.odpause(i, m, url, hdr, o))
  }
  .netstop(fn, "%s%s", .odwhy(m, url, what, getOption("timeout")),
          if (i > 1L) sprintf("; stopped after %d attempts", i) else "")
}

#' url read into dest through a connection (libcurl for http(s), with the
#' headers hdr), stopping with a condition of class odbig once more than
#' lim bytes have come (download.file() has no such limit, and a server
#' could fill the disk), and of class odslow when the server sends under
#' 1 kB a second after the first minute. Each read asks for what came in
#' a quarter of a second (.odnext()): readBin() blocks until it has the
#' bytes it asked for, and Ctrl-C is seen between reads, so a server that
#' trickles cannot hold the session. 0 when done.
#' @noRd
.odstream <- function(url, dest, hdr, lim) {
  old <- options(HTTPUserAgent = hdr[["User-Agent"]])
  on.exit(options(old), add = TRUE)
  rest <- hdr[names(hdr) != "User-Agent"]
  con <- if (grepl("^https?://", url)) {
    url(url, "rb", method = "libcurl",
        headers = if (length(rest)) rest)
  } else {
    url(url, "rb")
  }
  on.exit(close(con), add = TRUE)
  out <- file(dest, "wb")
  on.exit(close(out), add = TRUE)
  tot <- 0
  n <- 64L
  t0 <- .odnow()
  repeat {
    t1 <- .odnow()
    b <- readBin(con, "raw", n)
    if (!length(b)) break
    tot <- tot + length(b)
    if (tot > lim) {
      stop(structure(class = c("odbig", "error", "condition"),
                     list(message = "too many bytes", call = NULL)))
    }
    writeBin(b, out)
    if (is.finite(lim)) .odsay(tot, lim)
    t2 <- .odnow()
    n <- .odnext(length(b), t2 - t1)
    .odslow(tot, t2 - t0)
  }
  0L
}

#' The elapsed seconds of the session.
#' @noRd
.odnow <- function() proc.time()[["elapsed"]]

#' The bytes the next read of a stream asks for: what comes in a quarter
#' of a second at the rate of the last read (k bytes in dt seconds), from
#' 64 bytes to 1 MiB. A fast server gets large reads after a few small
#' ones; a slow one small reads, each of which returns soon.
#' @noRd
.odnext <- function(k, dt) {
  as.integer(min(max(k / max(dt, 1e-3) / 4, 64), 1048576))
}

#' A stream that brought tot bytes in t seconds is stopped (class odslow)
#' when, after the first minute, it averages under 1 kB a second: a server
#' that trickles (one byte every 50 ms) would otherwise hold the call for
#' as long as it likes.
#' @noRd
.odslow <- function(tot, t) {
  if (t > 60 && tot / t < 1000) {
    stop(structure(class = c("odslow", "error", "condition"),
                   list(message = "too slow", call = NULL)))
  }
  invisible()
}

#' url fetched in ranges of o$chunk bytes, o$pool at a time, into part
#' files in the user's own download folder (.odplan()), then joined into
#' dest. A part of the
#' right length is kept, also by an earlier call, so a call after an
#' interruption fetches only what is missing; a short part is fetched
#' again whole (a range continuing it would need a second file and a
#' second join for a few MB at most). FALSE when the server sends more
#' than a range (it ignores ranges): the caller then uses one stream.
#' @noRd
.odparts <- function(url, dest, h, hdr, what, fn, o, sleep) {
  p <- .odplan(url, dest, h, o, fn)
  want <- p$to - p$from + 1
  tries <- integer(length(want))
  repeat {
    got <- .odsz(p$part)
    .odsay(sum(got[got == want]), h$len)
    todo <- which(got != want)
    if (!length(todo)) break
    b <- todo[seq_len(min(o$pool, length(todo)))]
    m <- .odpull(url, p$part[b], p$from[b], p$to[b], hdr)
    got <- .odsz(p$part[b])
    if (any(got > want[b])) {
      unlink(c(p$part, p$side))
      return(FALSE)
    }
    m[got != want[b] & !nzchar(m)] <- "the server sent less than asked for"
    bad <- which(nzchar(m))
    if (!length(bad)) next
    unlink(p$part[b[bad]])
    tries[b[bad]] <- tries[b[bad]] + 1L
    done <- sum(want[.odsz(p$part) == want])
    .odstop(m[bad], tries[b[bad]], url, what, fn, o, p, c(done, h$len))
    sleep(.odpause(max(tries[b[bad]]), m[bad][[1L]], url, hdr, o))
  }
  .odjoin(p, dest, h$len, fn)
  TRUE
}

#' The parts of url for dest: their files (a name from the address and
#' dest, in the user's own download folder, .oddl(), never beside dest
#' where another user could put parts first), first and last bytes, and
#' the side file that says which version of the file they hold (address,
#' size, chunk, ETag or Last-Modified). Parts of another version, or kept
#' without a tag to tell, are deleted first: parts of two versions are
#' never joined.
#' @noRd
.odplan <- function(url, dest, h, o, fn) {
  dir <- .oddl(fn)
  id <- .odsum(charToRaw(enc2utf8(paste0(
    url, "\n", normalizePath(dest, winslash = "/", mustWork = FALSE)
  ))))
  pre <- file.path(dir, paste0(".crimlab-", substr(id, 1L, 16L)))
  side <- paste0(pre, ".txt")
  # R reads a file of at most 2^31 - 1 bytes into memory, so a size above
  # that (a broken or hostile server) is refused before it is planned
  if (!isTRUE(h$len <= 2^31 - 1)) {
    .ckstop(fn, paste("the server gives a size of %.0f bytes, more than",
                      "a table can have"), h$len)
  }
  from <- seq(0, by = o$chunk, length.out = ceiling(h$len / o$chunk))
  now <- c(url, sprintf("%.0f", c(h$len, o$chunk)), h$tag)
  was <- tryCatch(readLines(side, warn = FALSE), error = function(e) "",
                  warning = function(w) "")
  if (is.na(h$tag) || !identical(was, now)) {
    old <- list.files(dir, sprintf("^\\.crimlab-%s\\.[0-9]+$",
                                   substr(id, 1L, 16L)), all.files = TRUE)
    unlink(c(side, file.path(dir, old)))
    if (!is.na(h$tag)) writeLines(now, side)
  }
  list(pre = pre, side = side, part = sprintf("%s.%d", pre, seq_along(from)),
       from = from, to = pmin(from + o$chunk, h$len) - 1)
}

#' The sizes of files, -1 for one that does not exist.
#' @noRd
.odsz <- function(f) {
  s <- file.size(f)
  s[is.na(s)] <- -1
  s
}

#' The refusal after failed parts (messages m, tries n so far), or
#' nothing when each may be tried again. A refusal that is final (404,
#' 403, ...) deletes the parts; one after the last try keeps them and
#' says how far the download got (at: bytes done and in all).
#' @noRd
.odstop <- function(m, n, url, what, fn, o, p, at) {
  why <- function(x) .odwhy(x, url, what, getOption("timeout"))
  again <- vapply(m, .odagain, NA, url = url, USE.NAMES = FALSE)
  if (!all(again)) {
    unlink(c(p$part, p$side))
    .netstop(fn, "%s", why(m[!again][[1L]]))
  }
  if (any(n >= o$tries)) {
    .netstop(
      fn,
      "%s; stopped after %d attempts; call again to continue from %s of %s MB",
      why(m[n >= o$tries][[1L]]), max(n), sprintf("%.1f", at[[1L]] / 1e6),
      sprintf("%.1f", at[[2L]] / 1e6)
    )
  }
  invisible()
}

#' The parts joined in order into dest, through a file in their folder
#' that is moved to dest (.odput()) only when its length is the server's
#' n; the parts are then deleted, or kept when the length is wrong.
#' @noRd
.odjoin <- function(p, dest, n, fn) {
  tmp <- paste0(p$pre, ".join")
  on.exit(unlink(tmp), add = TRUE)
  .odcat(p$part, tmp)
  got <- file.size(tmp)
  if (!isTRUE(got == n)) {
    .ckstop(
      fn,
      paste(
        "the parts in %s add up to %s bytes where the server serves %s;",
        "they are kept: call again, or delete %s.* to start over"
      ),
      dirname(p$pre), format(got), format(n), basename(p$pre)
    )
  }
  if (!.odput(tmp, dest, fn)) {
    .ckstop(fn, "the download could not be put in place as %s", dest)
  }
  unlink(c(p$part, p$side))
  .odsay(n, n, TRUE)
}

#' The files parts written one after the other into out, 1 MB at a time.
#' @noRd
.odcat <- function(parts, out) {
  to <- file(out, "wb")
  on.exit(close(to), add = TRUE)
  for (f in parts) {
    from <- file(f, "rb")
    repeat {
      b <- readBin(from, "raw", 1048576L)
      if (!length(b)) break
      writeBin(b, to)
    }
    close(from)
  }
}

#' Whether a request that failed with message m is tried again: over
#' http(s), on a timeout, a connection error, 429 or 5xx; not on another
#' 4xx (400, 401, 403, 404, 410) nor on a failure that gives no reason.
#' @noRd
.odagain <- function(m, url) {
  if (!grepl("^https?://", url) || !nzchar(m)) {
    return(FALSE)
  }
  # a host that cannot be found or reached (no network): not again
  no <- "resolve host|resolve proxy|unreachable|could not connect"
  if (grepl(no, m, ignore.case = TRUE)) {
    return(FALSE)
  }
  st <- .odst(m)
  is.na(st) || st == "429" || startsWith(st, "5")
}

#' The pause before try i + 1 after message m: 1, 2, 4, ... seconds up to
#' o$wait, each times a random 0.5 to 1 (so clients that failed together
#' do not come back together), or the server's Retry-After (up to ten
#' minutes) after 429 or 503 when it is longer.
#' @noRd
.odpause <- function(i, m, url, hdr, o) {
  w <- min(o$wait, 2^(i - 1)) * (0.5 + .odjit() / 2)
  if (.odst(m) %in% c("429", "503")) {
    h <- .odhead(url, hdr)
    a <- if (is.null(h)) NA else h$after
    if (!is.na(a)) w <- max(w, min(a, 600))
  }
  w
}

#' One uniform number from a fresh seed, the session's random numbers
#' left as they were.
#' @noRd
.odjit <- function() {
  e <- globalenv()
  old <- if (exists(".Random.seed", e, inherits = FALSE)) {
    get(".Random.seed", e)
  }
  on.exit(
    if (is.null(old)) {
      rm(".Random.seed", envir = e)
    } else {
      assign(".Random.seed", old, envir = e)
    },
    add = TRUE
  )
  if (!is.null(old)) rm(".Random.seed", envir = e)
  stats::runif(1L)
}

#' A line saying how much of n bytes is done, in interactive sessions;
#' end closes the line.
#' @noRd
.odsay <- function(done, n, end = FALSE) {
  if (interactive()) {
    message(sprintf("\r%.1f of %.1f MB", done / 1e6, n / 1e6),
            appendLF = end)
  }
  invisible()
}

#' The headers of url as a HEAD request gets them (curlGetHeaders(), with
#' the User-Agent of hdr; it sends no other header): status, length,
#' whether it serves byte ranges, ETag (else Last-Modified),
#' Content-Encoding and Retry-After. NULL when there is no answer.
#' @noRd
.odhead <- function(url, hdr) {
  old <- options(HTTPUserAgent = hdr[["User-Agent"]])
  on.exit(options(old), add = TRUE)
  h <- tryCatch(
    suppressWarnings(curlGetHeaders(
      url,
      timeout = as.integer(getOption("timeout"))
    )),
    error = .tlerr(NULL)
  )
  if (is.null(h)) NULL else .odhdr(h)
}

#' The fields of .odhead() from the header lines h of curlGetHeaders()
#' (the last response's, after redirects) and their status.
#' @noRd
.odhdr <- function(h) {
  st <- attr(h, "status")
  h <- h[seq.int(max(c(1L, grep("^HTTP/", h))), length(h))]
  f <- function(k) {
    v <- grep(sprintf("^%s:", k), h, ignore.case = TRUE, value = TRUE)
    if (length(v)) trimws(sub("^[^:]*:", "", v[[1L]])) else NA_character_
  }
  num <- function(k) suppressWarnings(as.numeric(f(k)))
  tag <- f("etag")
  list(status = st, len = num("content-length"),
       ranges = identical(tolower(f("accept-ranges")), "bytes"),
       tag = if (is.na(tag)) f("last-modified") else tag,
       enc = f("content-encoding"), after = num("retry-after"))
}

#' Bytes `from[k]` to `to[k]` of url into `dest[k]`, all k at once: one libcurl
#' connection each, each sending its own Range header (download.file()
#' sends the same headers with every address), read in turn: first a
#' block of 256 KiB, then each read asking for what its connection brought
#' in a quarter of a second (.odnext(), up to 1 MiB), so the transfers run
#' side by side and a slow one holds the others, and Ctrl-C, for little
#' time after its first block. A reply longer than its range is cut one
#' block past it. The message of each failure, "" for none.
#' @noRd
.odpull <- function(url, dest, from, to, hdr) {
  n <- length(dest)
  m <- character(n)
  cs <- fs <- vector("list", n)
  on.exit(for (x in c(cs, fs)) if (!is.null(x)) close(x), add = TRUE)
  for (k in seq_len(n)) {
    r <- .odopen(url, c(hdr, Range = sprintf("bytes=%.0f-%.0f", from[k],
                                             to[k])))
    if (is.character(r)) {
      m[k] <- r
    } else {
      cs[[k]] <- r
      fs[[k]] <- file(dest[k], "wb")
    }
  }
  left <- to - from + 1
  live <- !nzchar(m)
  # the first read of each is one block of 256 KiB: a reply longer than
  # its range is cut one block past it, and .odparts() takes a part longer
  # than its range for a server that ignores ranges; later reads follow
  # the connection's rate (.odnext())
  ask <- rep(262144L, n)
  while (any(live)) {
    for (k in which(live)) {
      t1 <- .odnow()
      b <- tryCatch(readBin(cs[[k]], "raw", ask[k]),
                    error = .tlerr(conditionMessage))
      if (is.character(b)) {
        m[k] <- b
        live[k] <- FALSE
        next
      }
      writeBin(b, fs[[k]])
      ask[k] <- .odnext(length(b), .odnow() - t1)
      left[k] <- left[k] - length(b)
      live[k] <- length(b) > 0L && left[k] >= 0
    }
  }
  m
}

#' A libcurl connection to url sending hdr, opened; or the message of the
#' failure (the warning that names the status, else the error).
#' @noRd
.odopen <- function(url, hdr) {
  st <- new.env()
  st$w <- ""
  tryCatch(
    withCallingHandlers(
      base::url(url, "rb", method = "libcurl", headers = hdr),
      warning = function(x) {
        st$w <- conditionMessage(x)
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) if (nzchar(st$w)) st$w else conditionMessage(e)
  )
}

#' A failed download in words, from download.file()'s message m.
#' @noRd
.odwhy <- function(m, url, what, wait) {
  host <- sub("^(https?://[^/]*).*$", "\\1", url)
  st <- .odst(m)
  if (grepl("timeout|timed out", m, ignore.case = TRUE)) {
    return(sprintf("%s did not answer within %s seconds; try again later",
                   host, format(wait)))
  }
  switch(
    if (is.na(st)) "" else st,
    "404" = sprintf("%s does not serve %s (404) at %s", host, what, url),
    "403" = sprintf("%s refused %s (403); update crimlab or try later",
                    host, what),
    "410" = sprintf(
      "%s does not serve %s (410): its publisher's terms do not allow it",
      host, what
    ),
    "429" = sprintf("%s has had too many requests; wait a minute", host),
    if (!is.na(st) && startsWith(st, "5")) {
      sprintf("%s is unavailable (%s); try again in a few minutes", host, st)
    } else {
      sprintf("%s could not be downloaded from %s (%s)", what, host,
              if (nzchar(m)) m else "no reason given")
    }
  )
}

#' The HTTP status in download.file()'s or url()'s message m, from its
#' number or its words; NA when it names none.
#' @noRd
.odst <- function(m) {
  st <- regmatches(m, regexec("status was '([0-9]{3})", m))[[1L]][2L]
  if (is.na(st)) {
    words <- c("Not Found" = "404", Forbidden = "403", Gone = "410",
               "Too Many" = "429", Unavailable = "503")
    hit <- vapply(names(words), grepl, NA, x = m, fixed = TRUE)
    st <- if (any(hit)) words[[which(hit)[1L]]] else NA_character_
  }
  st
}

#' JSON text (or its bytes) as lists, by the reader of the core (src/json.h,
#' strict RFC 8259, through src/bjsn.cpp): an array a list, an object a
#' named list, a string UTF-8 text, a number a double, true and false
#' logicals, null NULL. Nothing is evaluated; the reader is iterative, 10000
#' levels deep, linear in the text.
#' @noRd
.odjson <- function(txt) {
  if (is.character(txt)) txt <- charToRaw(txt)
  r <- .Call(C_clab_r_json, txt)
  if (!r[[1L]]) {
    stop("not JSON", call. = FALSE)
  }
  r[[2L]]
}
