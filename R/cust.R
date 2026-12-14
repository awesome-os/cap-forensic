# Sealing the folder of a case, and checking it. The signature is made by the
# package noqtis or, where it is not installed, by rmoriebricklayer: each writes
# a signed list of every file in the folder (ML-DSA-65, FIPS 204). This file
# adds the link to the tables that were read and to earlier folders. A seal is
# checked by the package that made it.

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
  if (!is.character(dir) || length(dir) != 1L || is.na(dir) ||
        !dir.exists(dir)) {
    .ckstop(fn, "`%s` must be one folder that exists", nm)
  }
  normalizePath(dir, winslash = "/")
}

#' A field of the record, quoted as CSV
#' @noRd
.custq <- function(x) paste0("\"", gsub("\"", "\"\"", x, fixed = TRUE), "\"")

#' The seal file of a folder: its package, or NA when there is none
#' @noRd
.custwho <- function(dir) {
  i <- file.exists(file.path(dir, .custools))
  if (sum(i) > 1L) return("both")
  if (any(i)) names(.custools)[i] else NA_character_
}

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
#' A passed check shows that the files are those the holder of the key signed.
#' A seal carries no proof of time; both packages support timestamps from an
#' external authority. Custody of physical items is outside its scope.
#'
#' @param tool `NULL` for the first that is installed, or `"noqtis"` or
#'   `"rmoriebricklayer"`.
#' @param dir the folder.
#' @param key the key of `custkey()`, to be kept secret and outside the
#'   folder.
#' @param tables `NULL`, or a list of tables that carry the record of what was
#'   read (the attribute `"prov"`).
#' @param inputs `NULL`, or the paths of the sealed folders this one was made
#'   from. For `custchk()`, where they are now: those named in the record and
#'   not given here are reported as not checked, which fails the check.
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
#' @examplesIf isTRUE(getOption("crimlab.examples")) &&
#'   requireNamespace("rmoriebricklayer", quietly = TRUE)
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
  if (!inherits(key, "crimlab_key")) {
    .ckstop(fn, "`key` must be a key of custkey()")
  }
  .custool(key$tool, fn)
  if (!is.na(.custwho(dir))) {
    .ckstop(fn, paste("the folder has a seal already: put what is new in",
                      "another folder, with this one among its `inputs`"))
  }
  if (is.data.frame(tables)) tables <- list(tables)
  rec <- "kind,name,sha256,bytes,source,reader,rows"
  if (length(tables)) {
    fs <- setdiff(list.files(dir, recursive = TRUE, all.files = TRUE),
                  "crimlab.csv")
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
  }
  for (d in inputs) {
    d <- .custdir(d, fn, "inputs")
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
  f <- file.path(dir, "crimlab.csv")
  done <- FALSE
  on.exit(if (!done) unlink(f), add = TRUE)
  con <- file(f, "wb")
  writeLines(enc2utf8(rec), con, useBytes = TRUE)
  close(con)
  if (key$tool == "noqtis") {
    noqtis::nqseal(dir, key$secret$sk, key$secret$pk, "ML-DSA-65")
  } else {
    rmoriebricklayer::cpsbndl(
      dir, rmoriebricklayer::mkmnf(list(project = "crimlab"), env = FALSE),
      key$secret
    )
  }
  done <- TRUE
  out <- c("crimlab.csv", "noqtis.json", unname(.custools))
  out <- file.path(dir, out)
  invisible(out[file.exists(out)])
}

#' @rdname custkey
#' @export
custchk <- function(dir, pub, inputs = NULL) {
  fn <- "custchk"
  dir <- .custdir(dir, fn)
  if (inherits(pub, "crimlab_key")) pub <- pub$pub
  if (!is.character(pub) || length(pub) != 1L ||
        !grepl("^([0-9a-f]{2})+$", pub)) {
    .ckstop(fn, "`pub` must be the public key of the seal, as custkey() gives")
  }
  row <- function(check, ok, detail) {
    data.frame(check = check, ok = ok, detail = as.character(detail))
  }
  w <- .custwho(dir)
  if (is.na(w) || w == "both") {
    r <- row("seal", FALSE, if (is.na(w)) "the folder has no seal" else
      "the folder has the seals of two packages")
    return(structure(r, ok = FALSE))
  }
  .custool(w, fn)
  if (w == "noqtis") {
    i <- seq(1L, nchar(pub), by = 2L)
    pk <- as.raw(strtoi(substring(pub, i, i + 1L), 16L))
    v <- noqtis::nqcheck(dir, pk)
    ok <- isTRUE(attr(v, "ok"))
  } else {
    v <- rmoriebricklayer::cpsbndlvrf(file.path(dir, .custools[[w]]), dir,
                                      keyexp = pub)
    ok <- isTRUE(v$ok)
    v <- v$checks
  }
  r <- row(paste0(w, ":", v$check), v$ok, v$detail)
  f <- file.path(dir, "crimlab.csv")
  if (!file.exists(f)) {
    r <- rbind(r, row("record", FALSE, "crimlab.csv is not in the folder"))
    return(structure(r, ok = FALSE))
  }
  rec <- tryCatch(ingcsv(f), error = function(e) NULL)
  if (!identical(names(rec)[1:3], c("kind", "name", "sha256"))) {
    r <- rbind(r, row("record", FALSE, "crimlab.csv cannot be read"))
    return(structure(r, ok = FALSE))
  }
  at <- vapply(as.character(inputs), .custdir, "", fn = fn, nm = "inputs")
  for (i in seq_len(nrow(rec))) {
    nm <- rec$name[i]
    if (rec$kind[i] == "table") {
      p <- file.path(dir, nm)
      good <- file.exists(p) && .odhash(p, fn) == rec$sha256[i]
      r <- rbind(r, row(paste0("table:", nm), good, if (good)
        paste("read from", rec$source[i]) else
          "the file is not the one the table was read from"))
    } else {
      s <- file.path(at, rec$source[i])
      s <- s[file.exists(s)]
      good <- any(vapply(s, .odhash, "", fn = fn) == rec$sha256[i])
      r <- rbind(r, row(paste0("input:", nm), good, if (good)
        "its seal is the one recorded; check that folder too" else
          "not checked: no folder in `inputs` has the seal recorded"))
    }
  }
  # the package's own verdict counts as well as its rows
  structure(r, ok = ok && all(r$ok), row.names = seq_len(nrow(r)))
}

#' @rdname custkey
#' @export
custrep <- function(path, dir, pub, inputs = NULL, title = "Record of a case") {
  fn <- "custrep"
  dir <- .custdir(dir, fn)
  if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !dir.exists(dirname(path))) {
    .ckstop(fn, "`path` must be one file in a folder that exists")
  }
  in_dir <- paste0(normalizePath(dirname(path), winslash = "/"), "/")
  if (startsWith(in_dir, paste0(dir, "/"))) {
    .ckstop(fn, "`path` is inside the folder, where it would break the seal")
  }
  r <- custchk(dir, pub, inputs)
  if (inherits(pub, "crimlab_key")) pub <- pub$pub
  h <- function(x) {
    for (p in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"),
                   c("\"", "&quot;"))) {
      x <- gsub(p[1L], p[2L], x, fixed = TRUE)
    }
    x
  }
  ok <- isTRUE(attr(r, "ok"))
  out <- c(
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
          "items is not covered.</p>"), "</body>", "</html>"
  )
  con <- file(path, "wb")
  on.exit(close(con), add = TRUE)
  writeLines(enc2utf8(out), con, useBytes = TRUE)
  invisible(r)
}
