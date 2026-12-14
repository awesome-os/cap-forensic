# Sealing the folder of a case, and checking it. The signature is made by the
# package noqtis or, where it is not installed, by rmoriebricklayer: each writes
# a signed list of every file in the folder (ML-DSA-65, FIPS 204). This file
# adds the link to the tables that were read and to earlier folders. A seal is
# checked by the package that made it.

#' Seal the folder of a case and check it
#'
#' `custkey()` makes a signing key, `custseal()` signs a list of every file in
#' a folder, `custchk()` checks the folder against its seal, and `custrep()`
#' writes that check as a page for the case file.
#'
#' The signing is done by the package noqtis or, where that is not installed,
#' by rmoriebricklayer: each writes its own seal, with the same algorithm
#' (ML-DSA-65 of FIPS 204), into the folder. `custchk()` uses the package that
#' made the seal it finds, and stops when that one is not installed.
#'
#' `custseal()` first writes `crimlab.csv` into the folder, so that the seal
#' covers it: a line for each of `tables` (tables read by [ingcsv()],
#' [ingjdx()] or [odtab()], which carry the SHA-256 of the bytes they came
#' from), naming the file in the folder that has those bytes, and a line for
#' each of `inputs` (folders sealed before), holding the SHA-256 of its seal.
#' It refuses a table whose file is not in the folder, and a folder that has a
#' seal already. Later work goes into a new folder that names the sealed one
#' in `inputs`.
#'
#' Each recorded input is checked recursively with that same public key. Every
#' generation must be among `inputs`; a missing, ambiguous or cyclic lineage
#' fails the check. A passed check shows that the files are those the holder of
#' the key signed. A seal carries no proof of time; both packages support
#' timestamps from an external authority. Custody of physical items is outside
#' its scope. The HTML report is informational only: it is not itself signed or
#' authenticated unless separately protected.
#'
#' @param tool `NULL` for the first that is installed, or `"noqtis"` or
#'   `"rmoriebricklayer"`.
#' @param dir the folder.
#' @param key the key of `custkey()`, to be kept secret and outside the
#'   folder.
#' @param tables `NULL`, or a list of tables that carry the record of what was
#'   read (the attribute `"prov"`).
#' @param inputs `NULL`, or the paths of the sealed folders this one was made
#'   from. For `custchk()`, the current locations of every folder in the
#'   lineage. Each is matched to a record by basename and seal hash; one
#'   that is not given is reported as not checked, which fails the check.
#' @param pub the public key the seal must be by: `key$pub`, or the key. It
#'   is given to the verifier separately from the folder.
#' @param path the file to write, outside the folder.
#' @param title the title of the page.
#'
#' @return `custkey()` a list of `tool`, `pub` (the public key as text) and the
#'   secret; printing it shows no secret. `custseal()` the paths of the files
#'   written, invisibly. `custchk()` a data frame with a row per check, `check`,
#'   `ok` and `detail`; its attribute `"ok"` is `TRUE` only when every row is.
#'   `custrep()` the same, invisibly. The page holds no time of its own: the
#'   same folder gives the same page.
#'
#' @references
#' National Institute of Standards and Technology (2024).
#' *Module-Lattice-Based Digital Signature Standard*. FIPS 204.
#' \doi{10.6028/NIST.FIPS.204}
#' @seealso [ingcsv()], [ingjdx()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' if (requireNamespace("rmoriebricklayer", quietly = TRUE)) {
#' d <- tempfile("case")
#' dir.create(d)
#' f <- file.path(d, "scores.csv")
#' writeLines(c("id,score", "1,0.5", "2,0.7"), f)
#' x <- ingcsv(f)
#' k <- custkey()
#' custseal(d, k, tables = list(x))
#' attr(custchk(d, k$pub), "ok")
#' # a changed file fails the check
#' writeLines(c("id,score", "1,0.5", "2,0.9"), f)
#' r <- custchk(d, k$pub)
#' r[!r$ok, ]
#' }
#' @export
custkey <- function(tool = NULL) {
  tool <- .custool(tool, "custkey")
  if (tool == "noqtis") {
    k <- noqtis::nqkeygen("ML-DSA-65")
    pub <- paste(as.character(k$pk), collapse = "")
  } else {
    k <- rmoriebricklayer::fipskg("ML-DSA-65")
    pub <- k$public
  }
  structure(list(tool = tool, pub = pub, secret = k), class = "crimlab_key")
}

#' @export
print.crimlab_key <- function(x, ...) {
  cat("signing key for ", x$tool, ", public key ", substr(x$pub, 1L, 16L),
      "... (secret not shown)\n", sep = "")
  invisible(x)
}

#' @rdname custkey
#' @export
custseal <- function(dir, key, tables = NULL, inputs = NULL) {
  fn <- "custseal"
  dir <- .custdir(dir, fn)
  files <- .custtree(dir, fn)
  .custkeyok(key, fn)
  f <- .custnew(dir, fn)
  rec <- .custtabrec(dir, files, tables, fn)
  rec <- c(rec, .custinprec(inputs, fn))
  .custwrite(f, rec, fn)
  .custsign(dir, key)
  out <- c("crimlab.csv", "noqtis.json", unname(.custools))
  out <- file.path(dir, out)
  invisible(out[file.exists(out)])
}

#' @rdname custkey
#' @export
custchk <- function(dir, pub, inputs = NULL) {
  fn <- "custchk"
  dir <- .custdir(dir, fn)
  pub <- .custpub(pub, fn)
  at <- unique(vapply(as.character(inputs), .custdir, "", fn = fn,
                      nm = "inputs"))
  .custwalk(dir, character(), at, pub, fn)
}

#' @rdname custkey
#' @export
custrep <- function(path, dir, pub, inputs = NULL, title = "Record of a case") {
  fn <- "custrep"
  dir <- .custdir(dir, fn)
  .custreppath(path, dir, fn)
  r <- custchk(dir, pub, inputs)
  if (inherits(pub, "crimlab_key")) pub <- pub$pub
  .custwrite(path, .custpage(r, pub, title), fn)
  invisible(r)
}

#' The packages that seal, in order of preference, and the file each leaves
#' @noRd
.custools <- c(noqtis = "noqtis.sig", rmoriebricklayer = "capsule_bundle.json")

#' Is a package installed? On its own so that the tests can say no.
#' @noRd
.custhas <- function(p) requireNamespace(p, quietly = TRUE)

#' The sealing package to use: the one named, or the first installed
#' @noRd
.custool <- function(tool, fn) {
  all <- names(.custools)
  if (is.null(tool)) {
    have <- all[vapply(all, .custhas, NA)]
    if (!length(have)) {
      .ckstop(fn, paste("sealing needs the package noqtis or",
                        "rmoriebricklayer, and neither is installed"))
    }
    return(have[1L])
  }
  if (!is.character(tool) || length(tool) != 1L || !tool %in% all) {
    .ckstop(fn, "`tool` must be \"noqtis\" or \"rmoriebricklayer\"")
  }
  if (!.custhas(tool)) {
    .ckstop(fn, "the package %s is not installed, and this needs it", tool)
  }
  tool
}

#' One existing folder
#' @noRd
.custdir <- function(dir, fn, nm = "dir") {
  if (!is.character(dir) || length(dir) != 1L || is.na(dir)) {
    .ckstop(fn, "`%s` must be one folder that exists", nm)
  }
  if (.odlnk(dir)) {
    .ckstop(fn, "`%s` must not be a symbolic link", nm)
  }
  if (!dir.exists(dir)) {
    .ckstop(fn, "`%s` must be one folder that exists", nm)
  }
  normalizePath(dir, winslash = "/")
}

#' The type of a path without opening it: 1 file, 2 directory, 3 link, 0 other
#' @noRd
.custtyp <- function(path) {
  .Call(C_clab_r_custtyp, path)
}

#' The relative names in a case folder, refusing every symbolic link before
#' a directory is followed or a file is read
#' @noRd
.custtree <- function(dir, fn, rel = "") {
  at <- if (nzchar(rel)) file.path(dir, rel) else dir
  es <- sort(list.files(at, all.files = TRUE, no.. = TRUE,
                        include.dirs = TRUE))
  out <- lapply(es, .custentry, dir = dir, rel = rel, fn = fn)
  as.character(unlist(out, use.names = FALSE))
}

#' Check one case entry, then return its name or descend into it
#' @noRd
.custentry <- function(e, dir, rel, fn) {
  r <- if (nzchar(rel)) file.path(rel, e) else e
  p <- file.path(dir, r)
  if (.odlnk(p)) {
    .ckstop(fn, "the case folder contains a symbolic link: %s", r)
  }
  kind <- .custtyp(p)
  if (is.na(kind)) {
    .ckstop(fn, "the case folder entry cannot be inspected: %s", r)
  }
  if (kind == 3L) {
    .ckstop(fn, "the case folder contains a symbolic link: %s", r)
  }
  if (kind == 2L) {
    if (file.access(p, 5L) != 0L) {
      .ckstop(fn, "the case folder has an unreadable directory: %s", r)
    }
    return(.custtree(dir, fn, r))
  }
  if (kind != 1L) {
    .ckstop(fn, "the case folder entry is not a regular file: %s", r)
  }
  if (!file.exists(p) || file.access(p, 4L) != 0L) {
    .ckstop(fn, "the case folder has an unreadable file: %s", r)
  }
  r
}

#' Rename a completed temporary file beside its destination
#' @noRd
.custrename <- function(from, to) {
  base::file.rename(from, to)
}

#' Write through a new temporary file beside the destination, preserving the
#' destination and closing the connection if writing or replacement fails
#' @noRd
.custwrite <- function(path, lines, fn) {
  tmp <- tempfile(".crimlab-", tmpdir = dirname(path))
  con <- file(tmp, "wb")
  open <- TRUE
  done <- FALSE
  on.exit({
    if (open) try(close(con), silent = TRUE)
    if (!done) unlink(tmp)
  }, add = TRUE)
  writeLines(enc2utf8(lines), con, useBytes = TRUE)
  close(con)
  open <- FALSE
  if (!.custrename(tmp, path)) {
    .ckstop(fn, "could not write or replace %s", path)
  }
  done <- TRUE
  invisible(path)
}

#' A hash for a check, NA rather than an abort when a replacement is unreadable
#' @noRd
.custhash <- function(path, fn) {
  if (!identical(.custtyp(path), 1L)) return(NA_character_)
  tryCatch(.odhash(path, fn), error = function(e) NA_character_)
}

#' A field of the record, quoted as CSV
#' @noRd
.custq <- function(x) paste0("\"", gsub("\"", "\"\"", x, fixed = TRUE), "\"")

#' Whether x is one safe relative file name, with no parent traversal
#' @noRd
.custrel <- function(x) {
  vapply(x, function(p) {
    if (!is.character(p) || length(p) != 1L || is.na(p) || !nzchar(p) ||
          startsWith(p, "/") || endsWith(p, "/") ||
          grepl("^[A-Za-z]:", p) ||
          (.Platform$OS.type == "windows" && grepl("\\", p, fixed = TRUE))) {
      return(FALSE)
    }
    part <- strsplit(p, "/", fixed = TRUE)[[1L]]
    all(nzchar(part)) && !any(part %in% c(".", ".."))
  }, NA)
}

#' Whether a parsed custody record has the fields and scalar values check needs
#' @noRd
.custrecok <- function(rec) {
  fields <- c("kind", "name", "sha256", "bytes", "source", "reader", "rows")
  if (!is.data.frame(rec) || !identical(names(rec), fields)) return(FALSE)
  if (!nrow(rec)) return(TRUE)
  text <- c("kind", "name", "sha256", "source", "reader")
  good <- vapply(rec[text], function(x) {
    is.character(x) && !anyNA(x) && all(nzchar(x))
  }, NA)
  if (!all(good) || !all(rec$kind %in% c("table", "input")) ||
        !all(.custrel(rec$name)) ||
        !all(grepl("^[0-9a-f]{64}$", rec$sha256))) {
    return(FALSE)
  }
  if (any(rec$kind == "input" & !rec$source %in% unname(.custools))) {
    return(FALSE)
  }
  if (!is.numeric(rec$bytes) || anyNA(rec$bytes) ||
        any(!is.finite(rec$bytes) | rec$bytes < 0)) {
    return(FALSE)
  }
  (is.numeric(rec$rows) || all(is.na(rec$rows))) &&
    all(is.na(rec$rows) | (is.finite(rec$rows) & rec$rows >= 0)) &&
    !any(rec$kind == "table" & is.na(rec$rows))
}

#' The seal file of a folder: its package, or NA when there is none
#' @noRd
.custwho <- function(dir) {
  i <- file.exists(file.path(dir, .custools))
  if (sum(i) > 1L) return("both")
  if (any(i)) names(.custools)[i] else NA_character_
}

#' Verify with the package that made the seal, as one result for custchk()
#' @noRd
.custverify <- function(w, dir, pub) {
  if (w == "noqtis") {
    i <- seq(1L, nchar(pub), by = 2L)
    pk <- as.raw(strtoi(substring(pub, i, i + 1L), 16L))
    v <- noqtis::nqcheck(dir, pk)
    list(ok = isTRUE(attr(v, "ok")), rows = v)
  } else {
    v <- rmoriebricklayer::cpsbndlvrf(file.path(dir, .custools[[w]]), dir,
                                      keyexp = pub)
    list(ok = isTRUE(v$ok), rows = v$checks)
  }
}

#' The key and fresh record path needed before a case can be sealed
#' @noRd
.custkeyok <- function(key, fn) {
  if (!inherits(key, "crimlab_key")) {
    .ckstop(fn, "`key` must be a key of custkey()")
  }
  .custool(key$tool, fn)
}

#' Refuse to replace either a seal or a custody record
#' @noRd
.custnew <- function(dir, fn) {
  if (!is.na(.custwho(dir))) {
    .ckstop(fn, paste("the folder has a seal already: put what is new in",
                      "another folder, with this one among its `inputs`"))
  }
  f <- file.path(dir, "crimlab.csv")
  if (file.exists(f) || .odlnk(f)) {
    .ckstop(fn, paste("the folder already has crimlab.csv: keep it, or use",
                      "another folder; an existing record is never replaced"))
  }
  f
}

#' The header and table rows of the custody record
#' @noRd
.custtabrec <- function(dir, files, tables, fn) {
  if (is.data.frame(tables)) tables <- list(tables)
  rec <- "kind,name,sha256,bytes,source,reader,rows"
  if (!length(tables)) return(rec)
  fs <- setdiff(files, "crimlab.csv")
  sha <- vapply(file.path(dir, fs), .odhash, "", fn = fn)
  for (i in seq_along(tables)) {
    p <- attr(tables[[i]], "prov")
    if (!.provok(p)) {
      .ckstop(fn, "table %d carries no record of what it was read from", i)
    }
    j <- match(p$sha256, sha)
    if (is.na(j)) {
      .ckstop(fn, paste("table %d was read from %s, and no file in the",
                        "folder has its bytes: copy the file in first"),
              i, p$source_uri)
    }
    rec <- c(rec, paste(.custq(c(
      "table", fs[j], p$sha256, format(p$bytes, scientific = FALSE),
      p$source_uri, paste(p$parser, p$parser_version), p$rows
    )), collapse = ","))
  }
  rec
}

#' One row for each earlier sealed folder
#' @noRd
.custinprec <- function(inputs, fn) {
  rec <- character()
  for (d in inputs) {
    d <- .custdir(d, fn, "inputs")
    .custtree(d, fn)
    w <- .custwho(d)
    if (is.na(w) || w == "both") {
      .ckstop(fn, "the input %s does not have one seal", basename(d))
    }
    s <- .custools[[w]]
    rec <- c(rec, paste(.custq(c(
      "input", basename(d), .odhash(file.path(d, s), fn),
      file.size(file.path(d, s)), s, w, ""
    )), collapse = ","))
  }
  rec
}

#' Sign a folder with the backend that made the key
#' @noRd
.custsign <- function(dir, key) {
  if (key$tool == "noqtis") {
    noqtis::nqseal(dir, key$secret$sk, key$secret$pk, "ML-DSA-65")
  } else {
    rmoriebricklayer::cpsbndl(
      dir, rmoriebricklayer::mkmnf(list(project = "crimlab"), env = FALSE),
      key$secret
    )
  }
}

#' The public key as text, with the same argument check for every caller
#' @noRd
.custpub <- function(pub, fn) {
  if (inherits(pub, "crimlab_key")) pub <- pub$pub
  if (!is.character(pub) || length(pub) != 1L ||
        !grepl("^([0-9a-f]{2})+$", pub)) {
    .ckstop(fn, "`pub` must be the public key of the seal, as custkey() gives")
  }
  pub
}

#' One row of a custody check
#' @noRd
.custrow <- function(check, ok, detail) {
  data.frame(check = check, ok = ok, detail = as.character(detail))
}

#' A failed structural check, without a backend result
#' @noRd
.custfail <- function(check, detail) {
  structure(.custrow(check, FALSE, detail), ok = FALSE)
}

#' Add a failed record row to the backend rows and stop this branch
#' @noRd
.custaddfail <- function(r, detail) {
  structure(rbind(r, .custrow("record", FALSE, detail)), ok = FALSE)
}

#' Convert a tree error to a failed check rather than an abort
#' @noRd
.custtreebad <- function(dir, fn) {
  bad <- tryCatch({
    .custtree(dir, fn)
    NULL
  }, error = .tlerr(identity))
  if (inherits(bad, "condition")) {
    return(.custfail("tree", conditionMessage(bad)))
  }
  NULL
}

#' Check that the backend for this seal is installed, then call it
#' @noRd
.custbackend <- function(w, dir, pub, fn) {
  .custool(w, fn)
  tryCatch(.custverify(w, dir, pub), error = .tlerr(identity))
}

#' Check a folder and, through its record, every earlier sealed folder
#' @noRd
.custwalk <- function(dir, ancestors, at, pub, fn) {
  if (dir %in% ancestors) {
    return(.custfail("cycle", paste("custody cycle returns to", basename(dir))))
  }
  ancestors <- c(ancestors, dir)
  bad <- .custtreebad(dir, fn)
  if (!is.null(bad)) return(bad)
  w <- .custwho(dir)
  if (is.na(w) || w == "both") {
    detail <- if (is.na(w)) "the folder has no seal" else
      "the folder has the seals of two packages"
    return(.custfail("seal", detail))
  }
  v <- .custbackend(w, dir, pub, fn)
  if (inherits(v, "condition")) {
    detail <- paste("the backend could not check the seal:",
                    conditionMessage(v))
    return(.custfail("seal", detail))
  }
  ok <- v$ok
  v <- v$rows
  r <- .custrow(paste0(w, ":", v$check), v$ok, v$detail)
  f <- file.path(dir, "crimlab.csv")
  if (!file.exists(f)) {
    return(.custaddfail(r, "crimlab.csv is not in the folder"))
  }
  rec <- tryCatch(ingcsv(f), error = function(e) NULL)
  if (!.custrecok(rec)) {
    detail <- "crimlab.csv is invalid or cannot be read"
    return(.custaddfail(r, detail))
  }
  r <- rbind(r, .custrecrows(rec, dir, ancestors, at, pub, fn))
  # the backend verdict counts as well as its rows
  structure(r, ok = ok && all(r$ok), row.names = seq_len(nrow(r)))
}

#' The table and input rows of a valid custody record
#' @noRd
.custrecrows <- function(rec, dir, ancestors, at, pub, fn) {
  out <- NULL
  for (i in seq_len(nrow(rec))) {
    r <- if (rec$kind[i] == "table") {
      .custtabrow(rec, i, dir, fn)
    } else {
      .custinprow(rec, i, ancestors, at, pub, fn)
    }
    out <- rbind(out, r)
  }
  out
}

#' Check that a table's recorded bytes are still in the case folder
#' @noRd
.custtabrow <- function(rec, i, dir, fn) {
  nm <- rec$name[i]
  p <- file.path(dir, nm)
  good <- file.exists(p) && isTRUE(.custhash(p, fn) == rec$sha256[i])
  detail <- if (good) paste("read from", rec$source[i]) else
    "the file is not the one the table was read from"
  .custrow(paste0("table:", nm), good, detail)
}

#' Match an input record to one supplied folder and check its lineage
#' @noRd
.custinprow <- function(rec, i, ancestors, at, pub, fn) {
  nm <- rec$name[i]
  hit <- vapply(at, function(d) {
    basename(d) == nm &&
      isTRUE(.custhash(file.path(d, rec$source[i]), fn) == rec$sha256[i])
  }, NA)
  found <- at[hit]
  good <- FALSE
  detail <- "not checked: no folder in `inputs` has the seal recorded"
  if (length(found) > 1L) {
    detail <- paste("not checked: more than one supplied folder has",
                    "the seal recorded")
  } else if (length(found) == 1L) {
    child <- .custchild(found, ancestors, at, pub, fn)
    good <- child$ok
    detail <- child$detail
  }
  .custrow(paste0("input:", nm), good, detail)
}

#' Check the one matching input folder and summarize a failed child branch
#' @noRd
.custchild <- function(dir, ancestors, at, pub, fn) {
  child <- tryCatch(.custwalk(dir, ancestors, at, pub, fn),
                    error = .tlerr(identity))
  if (inherits(child, "condition")) {
    detail <- paste("input check failed:", conditionMessage(child))
    return(list(ok = FALSE, detail = detail))
  }
  if (isTRUE(attr(child, "ok"))) {
    detail <- "its seal and folder passed the same-key custody check"
    return(list(ok = TRUE, detail = detail))
  }
  failed <- !child$ok
  if (any(failed)) {
    msg <- paste(child$check[failed], child$detail[failed], sep = ": ")
    detail <- paste("input failed:", paste(msg, collapse = "; "))
  } else {
    detail <- "input failed: the backend rejected its seal"
  }
  list(ok = FALSE, detail = detail)
}

#' A report must be a new or ordinary file outside the sealed folder
#' @noRd
.custreppath <- function(path, dir, fn) {
  if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !dir.exists(dirname(path))) {
    .ckstop(fn, "`path` must be one file in a folder that exists")
  }
  if (.odlnk(path)) {
    .ckstop(fn, "`path` must not be a symbolic link")
  }
  in_dir <- paste0(normalizePath(dirname(path), winslash = "/"), "/")
  if (startsWith(in_dir, paste0(dir, "/"))) {
    .ckstop(fn, "`path` is inside the folder, where it would break the seal")
  }
}

#' Escape text for the HTML report
#' @noRd
.custhtml <- function(x) {
  for (p in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"),
                 c("\"", "&quot;"))) {
    x <- gsub(p[1L], p[2L], x, fixed = TRUE)
  }
  x
}

#' The deterministic, informational HTML page for a custody check
#' @noRd
.custpage <- function(r, pub, title) {
  h <- .custhtml
  ok <- isTRUE(attr(r, "ok"))
  c(
    "<!DOCTYPE html>", "<html lang=\"en\">", "<head>",
    "<meta charset=\"utf-8\">", paste0("<title>", h(title), "</title>"),
    "<style>body{font:14px/1.5 sans-serif;margin:2rem;max-width:60rem}",
    "table{border-collapse:collapse}td,th{border:1px solid #bbb;",
    "padding:.3rem .5rem;text-align:left;vertical-align:top;",
    "word-break:break-word}</style>", "</head>", "<body>",
    paste0("<h1>", h(title), "</h1>"),
    paste0("<p><strong>", if (ok) "Every check passed." else
      paste(sum(!r$ok), "of", nrow(r), "checks FAILED."), "</strong></p>"),
    paste0("<p>SHA-256 of the public key: <code>", .odsum(charToRaw(pub)),
           "</code></p>"),
    "<table>", "<tr><th>Check</th><th>Result</th><th>Detail</th></tr>",
    paste0("<tr><td>", h(r$check), "</td><td>", ifelse(r$ok, "pass", "FAIL"),
           "</td><td>", h(r$detail), "</td></tr>"),
    "</table>",
    paste("<p>The checks cover the files of the folder. Custody of physical",
          "items is not covered.</p>"),
    paste("<p>This HTML report is informational only; it is not signed or",
          "authenticated unless separately protected.</p>"),
    "</body>", "</html>"
  )
}
