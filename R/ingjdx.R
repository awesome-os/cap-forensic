# Reading a JCAMP-DX spectrum, with the record of what was read.
#
# The format is the one of McDonald and Wilks (1988) and its successors. A
# file is a run of labelled records, "##LABEL= value", each going on until the
# next line that starts with "##"; "$$" starts a comment. ##TITLE= opens a
# block and ##END= closes it, and a block may hold others. The ordinates of an
# evenly spaced table, (X++(Y..Y)), are written as plain numbers (AFFN) or in
# the ASDF forms, which a line may mix:
#   PAC  numbers set apart by their signs alone: +12-3
#   SQZ  the sign and first digit of a value as one letter: @ A-I a-i
#   DIF  the difference from the value before, its first digit as a letter:
#        % J-R j-r
#   DUP  how often the token before stands, itself counted: S-Z s
# A line that follows one ending in DIF form repeats the last ordinate, and
# each line begins with its abscissa. Both are checked, as is ##NPOINTS=.

#' The tokens of a data line: a number, a letter form or a missing value. An
#' exponent needs its sign: "12E3" is 12 and the SQZ value 53.
#' @noRd
.jdxtok <- paste0(
  "[+-]?(?:[0-9]+\\.?[0-9]*|\\.[0-9]+)(?:[Ee][+-][0-9]{1,3}(?![0-9.]))?",
  "|[@A-Ia-i%J-Rj-r][0-9]*\\.?[0-9]*|[S-Zs][0-9]*|\\?"
)

#' The lines of a data table as tokens: `t`, and the line of each, `l`
#' @noRd
.jdxsplit <- function(body, what, fn) {
  m <- gregexpr(.jdxtok, body, perl = TRUE)
  left <- gsub("[[:space:],;]+", "",
               vapply(regmatches(body, m, invert = TRUE), paste, "",
                      collapse = " "))
  if (any(nzchar(left))) {
    .ckstop(fn, "%s: \"%s\" in its data is no number of the format", what,
            substr(left[nzchar(left)][1L], 1L, 20L))
  }
  t <- regmatches(body, m)
  list(t = as.character(unlist(t)), l = rep(seq_along(t), lengths(t)))
}

#' The value of tokens: the letter of SQZ, DIF and DUP forms is the first
#' digit, with its sign
#' @noRd
.jdxval <- function(t, what, fn) {
  t <- sub("^@", "0", sub("^%", "0", t))
  a <- substr(t, 1L, 1L)
  up <- a %in% c(LETTERS[1:18])
  lo <- a %in% c(letters[1:18])
  dp <- a %in% c(LETTERS[19:26], "s")
  d <- chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrs",
              "123456789123456789123456781234567891234567899", a)
  r <- substring(t, 2L)
  z <- ifelse(up | dp, paste0(d, r), ifelse(lo, paste0("-", d, r), t))
  z[t == "?"] <- NA
  v <- suppressWarnings(as.numeric(z))
  if (any(is.nan(v) | is.infinite(v))) {
    .ckstop(fn, "%s: a number in its data is not finite", what)
  }
  v
}

# The place value of the last digit printed in each numeric token
# @noRd
.jdxres <- function(t) {
  e <- rep(0, length(t))
  has <- grepl("[Ee][+-][0-9]+$", t)
  e[has] <- as.integer(sub("^.*[Ee]([+-][0-9]+)$", "\\1", t[has]))
  t <- sub("[Ee][+-][0-9]+$", "", t)
  f <- ifelse(grepl(".", t, fixed = TRUE), nchar(sub("^.*\\.", "", t)), 0L)
  10^(e - f)
}

#' The ordinates of an (X++(Y..Y)) table and, for each line, its abscissa and
#' the index of the ordinate it belongs to
#' @noRd
.jdxasdf <- function(body, what, fn) {
  # SpectraFile ends a DIF table with a line of the last abscissa and "@" (0)
  # where the check value belongs: the count of the points still guards the end
  i <- max(which(grepl("\\S", body)), 1L)
  if (i > 1L && grepl("^\\s*[0-9.+-]+@\\s*$", body[i]) &&
        grepl("[%J-Rj-r][0-9]*[S-Zs]?[0-9]*\\s*$", body[i - 1L])) {
    body <- body[seq_len(i - 1L)]
  }
  s <- .jdxsplit(body, what, fn)
  t <- s$t
  l <- s$l
  if (!length(t)) .ckstop(fn, "%s holds no data", what)
  first <- !duplicated(l)
  kind <- rep("abs", length(t))
  kind[grepl("^[%J-Rj-r]", t)] <- "dif"
  kind[grepl("^[S-Zs]", t)] <- "dup"
  if (any(kind[first] != "abs" | t[first] == "?")) {
    .ckstop(fn, "%s: a line of its data does not begin with an abscissa", what)
  }
  v <- .jdxval(t, what, fn)
  lx <- v[first]
  lr <- .jdxres(t[first])
  ll <- l[first]
  t <- t[!first]
  l <- l[!first]
  kind <- kind[!first]
  v <- v[!first]
  lead <- !duplicated(l)
  if (!length(t) || any(kind[lead] != "abs")) {
    .ckstop(fn, "%s: the first ordinate of a line is not a whole value", what)
  }
  # a DUP token stands for copies of the one before it
  dup <- kind == "dup"
  if (any(dup)) {
    if (any(dup[-1L] & dup[-length(dup)]) || any(v[dup] < 1)) {
      .ckstop(fn, "%s: a repeat count in its data follows no value", what)
    }
    n <- rep(1, length(t))
    n[which(dup) - 1L] <- v[dup]
    i <- rep(which(!dup), n[!dup])
    l <- l[i]
    v <- v[i]
    kind <- kind[i]
    lead <- !duplicated(l)
  }
  # differences add up from the last whole value
  if (any(kind == "dif")) {
    a <- which(kind == "abs")
    g <- cumsum(kind == "abs")
    d <- cumsum(ifelse(kind == "dif", v, 0))
    y <- v[a][g] + d - d[a][g]
  } else {
    y <- v
  }
  if (any(is.nan(y) | is.infinite(y))) {
    .ckstop(fn, "%s: a decoded ordinate is not finite", what)
  }
  # after a line that ends in DIF form the first ordinate is the check value
  n <- length(y)
  chk <- which(lead & c(FALSE, kind[-n] == "dif"))
  if (length(chk)) {
    bad <- is.na(y[chk]) | is.na(y[chk - 1L]) |
      abs(y[chk] - y[chk - 1L]) > 1e-9 * pmax(1, abs(y[chk]))
    if (any(bad)) {
      .ckstop(fn, paste("%s: line %d of its data fails the check of the",
                        "ordinate it repeats (%s, not %s)"), what,
              l[chk[bad][1L]], format(y[chk[bad][1L]]),
              format(y[chk[bad][1L] - 1L]))
    }
  }
  keep <- !(seq_len(n) %in% chk)
  at <- cumsum(keep)[lead]
  list(y = y[keep], lx = lx[ll %in% l], lr = lr[ll %in% l], at = at)
}

#' The pairs of an (XY..XY) table
#' @noRd
.jdxpair <- function(body, what, fn) {
  t <- .jdxsplit(body, what, fn)$t
  if (!length(t)) .ckstop(fn, "%s holds no data", what)
  if (any(grepl("^[@%A-Za-z]", t))) {
    .ckstop(fn, "%s: its pairs hold something that is not a number", what)
  }
  if (length(t) %% 2L) {
    .ckstop(fn, "%s: its pairs hold an odd number of values", what)
  }
  m <- matrix(.jdxval(t, what, fn), 2L)
  list(x = m[1L, ], y = m[2L, ])
}

#' A label as the format compares it
#' @noRd
.jdxlab <- function(x) gsub("[[:space:]_/-]", "", toupper(x))

#' The data tables of a file, in order: each the labels in force before it, the
#' labels of its whole block, its variable list and its lines
#' @noRd
.jdxtabs <- function(lines, base, fn) {
  lines <- sub("\\$\\$.*$", "", lines)
  at <- grep("^\\s*##", lines)
  if (!length(at)) {
    .ckstop(fn, "%s is not JCAMP-DX: it has no labelled record", base)
  }
  # some programs write a label of their own with no equals sign
  eq <- regexpr("=", lines[at], fixed = TRUE)
  eq[eq < 0L] <- nchar(lines[at])[eq < 0L] + 1L
  lab <- .jdxlab(sub("^\\s*##", "", substr(lines[at], 1L, eq - 1L)))
  val <- trimws(substring(lines[at], eq + 1L))
  end <- c(at[-1L] - 1L, length(lines))
  if (lab[1L] != "TITLE") {
    .ckstop(fn, "%s is not JCAMP-DX: it does not begin with ##TITLE=", base)
  }
  tabs <- list()
  blk <- list()
  open <- integer(0)
  for (i in seq_along(at)) {
    if (lab[i] == "TITLE") {
      blk[[length(blk) + 1L]] <- list()
      open <- c(open, length(blk))
    }
    b <- open[length(open)]
    if (!length(b)) {
      .ckstop(fn, "%s has the record ##%s= after its last ##END=", base, lab[i])
    }
    if (lab[i] == "END") {
      open <- open[-length(open)]
      next
    }
    if (lab[i] %in% c("XYDATA", "XYPOINTS", "PEAKTABLE", "DATATABLE")) {
      tabs[[length(tabs) + 1L]] <- list(
        lab = blk[[b]], blk = b, vars = gsub("\\s", "", toupper(val[i])),
        page = lab[i] == "DATATABLE",
        body = lines[seq_len(end[i] - at[i]) + at[i]]
      )
    } else if (lab[i] %in% c("RADATA", "PEAKASSIGNMENTS")) {
      next
    } else {
      blk[[b]][[lab[i]]] <- val[i]
    }
  }
  if (length(open)) {
    .ckstop(fn, "%s ends before its ##END= record: it is cut short", base)
  }
  lapply(tabs, function(t) {
    more <- blk[[t$blk]]
    t$lab <- c(t$lab, more[setdiff(names(more), names(t$lab))])
    t
  })
}

#' One data table as abscissa, ordinate and units
#' @noRd
.jdxread <- function(tab, what, fn) {
  form <- paste0("^\\(([A-Z][A-Z0-9]*)\\+\\+\\(([A-Z][A-Z0-9]*)\\.\\.",
                 "([A-Z0-9]+)\\)\\)?(,.*)?$")
  p <- regmatches(tab$vars, regexec(form, tab$vars))[[1L]]
  pairs <- grepl("^\\(XY\\.\\.XY\\)(,.*)?$", tab$vars)
  if (!pairs && (!length(p) || p[3L] != p[4L])) {
    .ckstop(fn, "%s has the form %s; (X++(Y..Y)) and (XY..XY) are read", what,
            tab$vars)
  }
  sym <- if (pairs) c("X", "Y") else p[2:3]
  # an NTUPLES page has its variables in lists, one place per symbol
  k <- c(NA_integer_, NA_integer_)
  if (tab$page) {
    s <- trimws(strsplit(as.character(tab$lab[["SYMBOL"]]), ",")[[1L]])
    k <- match(sym, toupper(s))
    if (anyNA(k)) .ckstop(fn, "%s: ##SYMBOL= does not name %s", what,
                          paste(sym[is.na(k)], collapse = ", "))
  }
  txt <- function(one, many, j) {
    r <- if (tab$page) {
      trimws(strsplit(paste0(tab$lab[[many]], " "), ",")[[1L]])[k[j]]
    } else {
      tab$lab[[one]]
    }
    if (length(r) == 1L && !is.na(r)) r else ""
  }
  num <- function(one, many, j) {
    suppressWarnings(as.numeric(txt(one, many, j)))
  }
  fac <- function(j) {
    r <- txt(c("XFACTOR", "YFACTOR")[j], "FACTOR", j)
    if (!nzchar(r)) return(1)
    r <- suppressWarnings(as.numeric(r))
    if (!is.finite(r) || r == 0) {
      .ckstop(fn, "%s: a factor is not a number", what)
    }
    r
  }
  xf <- fac(1L)
  yf <- fac(2L)
  nptext <- tab$lab[["NPOINTS"]]
  np <- suppressWarnings(as.numeric(nptext))
  if (length(nptext) && (length(np) != 1L || !is.finite(np) ||
        np < 0 || np != floor(np))) {
    .ckstop(fn, "%s: ##NPOINTS= is not a non-negative whole number", what)
  }
  vd <- NULL
  if (tab$page) {
    vd <- c(num("", "VARDIM", 1L), num("", "VARDIM", 2L))
    if (any(!is.finite(vd)) || any(vd < 0 | vd != floor(vd))) {
      .ckstop(fn, "%s: ##VAR_DIM= is not a non-negative whole number", what)
    }
    if (vd[1L] != vd[2L]) {
      .ckstop(fn, "%s: ##VAR_DIM= must give the same X and ordinate dimensions",
              what)
    }
    if (!length(np)) np <- vd[2L]
  }
  np <- if (length(np) == 1L) np else NA_real_
  if (pairs) {
    d <- .jdxpair(tab$body, what, fn)
    x <- d$x * xf
    y <- d$y * yf
  } else {
    d <- .jdxasdf(tab$body, what, fn)
    y <- d$y * yf
    x <- NULL
  }
  n <- length(y)
  if (is.na(np) && !pairs) {
    .ckstop(fn, "%s has no ##NPOINTS=, so its points cannot be counted", what)
  }
  if (!is.na(np) && np != n) {
    .ckstop(fn, "%s declares %s points and holds %d", what, format(np), n)
  }
  if (tab$page && vd[2L] != n) {
    .ckstop(fn, "%s: ##VAR_DIM= declares %s ordinates and holds %d", what,
            format(vd[2L]), n)
  }
  if (is.null(x)) {
    x0 <- num("FIRSTX", "FIRST", 1L)
    x1 <- num("LASTX", "LAST", 1L)
    dx <- suppressWarnings(as.numeric(tab$lab[["DELTAX"]]))
    deltax <- dx
    # LASTX first: a rounded DELTAX drifts over thousands of points
    dx <- if (n > 1L && !is.na(x1)) (x1 - x0) / (n - 1) else dx
    if (n == 1L) dx <- 0
    if (is.na(x0) || length(dx) != 1L || is.na(dx)) {
      .ckstop(fn, "%s lacks ##FIRSTX= or ##LASTX=, so it has no abscissa", what)
    }
    x <- x0 + (seq_len(n) - 1) * dx
    if (n > 1L && !is.na(x1)) x[n] <- x1
    # account for printed rounding, not a multiple of the abscissa step
    tol <- 0.5 * d$lr * abs(xf) + 16 * .Machine$double.eps *
      pmax(1, abs(d$lx * xf), abs(x[d$at]))
    if (n > 1L && !is.na(x1) && length(deltax) == 1L && is.finite(deltax)) {
      # printed line positions may accumulate rounded steps as well
      drift <- (d$at - 1) * abs(deltax - dx)
      roundoff <- (seq_along(d$at) - 1) * 0.5 * d$lr * abs(xf)
      tol <- tol + drift + pmin(drift, roundoff)
    }
    off <- abs(d$lx * xf - x[d$at])
    bad <- !is.finite(off) | off > tol
    if (any(bad)) {
      i <- which(bad)[1L]
      .ckstop(fn, paste("%s: a line of its data stands at %s, where",
                        "##FIRSTX= and ##LASTX= give %s"), what,
              format(d$lx[i] * xf, digits = 10),
              format(x[d$at[i]], digits = 10))
    }
  }
  if (any(!is.finite(x)) || any(is.nan(y) | is.infinite(y))) {
    .ckstop(fn, "%s: a scaled value is not finite", what)
  }
  y0 <- num("FIRSTY", "FIRST", 2L)
  if (!pairs && is.finite(y0) && !is.na(y[1L]) &&
        abs(y0 - y[1L]) > 0.01 * max(abs(y), na.rm = TRUE)) {
    warning(fn, ": ", what, ": ##FIRSTY= says ", format(y0),
            " and the first ordinate is ", format(y[1L]), call. = FALSE)
  }
  structure(
    data.frame(x = x, y = y),
    units = c(x = txt("XUNITS", "UNITS", 1L), y = txt("YUNITS", "UNITS", 2L)),
    title = as.character(tab$lab[["TITLE"]]),
    type = paste0(tab$lab[["DATATYPE"]], "")
  )
}

#' The tables of a JCAMP-DX file, by number, for a refusal
#' @noRd
.jdxlist <- function(tabs) {
  t <- vapply(tabs, function(t) paste0(t$lab[["TITLE"]], " ", t$vars), "")
  n <- min(length(t), 6L)
  paste0(paste0(seq_len(n), " = ", t[seq_len(n)], collapse = "; "),
         if (length(t) > n) "; ...")
}

#' Read a JCAMP-DX spectrum, with the record of what was read
#'
#' `ingjdx()` reads a spectrum in JCAMP-DX, the format infrared, Raman, mass,
#' ultraviolet and NMR instruments export, as a table of abscissa and ordinate,
#' and attaches the record of the bytes it came from, as [ingcsv()] does.
#'
#' Evenly spaced data, `(X++(Y..Y))`, are read in all the forms the format
#' defines: plain numbers (AFFN) and the packed PAC, SQZ, DIF and DUP. So are
#' pairs, `(XY..XY)`, in `##XYDATA=`, `##XYPOINTS=` or `##PEAK TABLE=`, and the
#' pages of an `##NTUPLES=` record with one abscissa (an NMR spectrum has its
#' real and its imaginary part on two). Stored values are multiplied by
#' their factors. The abscissa runs evenly from `##FIRSTX=` to `##LASTX=`;
#' `##DELTAX=` is used only without `##LASTX=`, because it is often rounded.
#'
#' A file is refused when the number of its points differs from `##NPOINTS=`,
#' when a line fails the check of the ordinate it repeats (DIF form), when the
#' abscissa at the head of a line contradicts `##FIRSTX=` and `##LASTX=`, when
#' its data hold anything that is not a number of the format, or when it has no
#' `##END=`. A first ordinate that differs from `##FIRSTY=` gives a warning.
#'
#' Peak assignments, `##RADATA=` and tables of two dimensions are not read.
#'
#' @param path one file: a JCAMP-DX spectrum.
#' @param block which data table to read, by number, where the file holds more
#'   than one. `NULL` reads the only one, and refuses a file of several with a
#'   list of them.
#'
#' @return A data frame of `x` and `y`, a missing ordinate (`?`) as `NA`, with
#'   the attributes `"units"` (of `x` and `y`, as the file names them),
#'   `"title"`, `"type"` (its `##DATA TYPE=`) and `"prov"`.
#'
#' @references
#' McDonald, R. S. and Wilks, P. A. (1988). JCAMP-DX: A standard form for
#' exchange of infrared spectra in computer readable form. *Applied
#' Spectroscopy*, 42(1), 151-162. \doi{10.1366/0003702884428734}
#'
#' Davies, A. N. and Lampen, P. (1993). JCAMP-DX for NMR. *Applied
#' Spectroscopy*, 47(8), 1093-1099. \doi{10.1366/0003702934067874}
#' @seealso [ingcsv()], [custseal()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' f <- tempfile(fileext = ".jdx")
#' writeLines(c(
#'   "##TITLE= test", "##JCAMP-DX= 4.24", "##DATA TYPE= INFRARED SPECTRUM",
#'   "##XUNITS= 1/CM", "##YUNITS= ABSORBANCE", "##XFACTOR= 1",
#'   "##YFACTOR= 0.001", "##FIRSTX= 4000", "##LASTX= 3994", "##NPOINTS= 7",
#'   "##FIRSTY= 0.1", "##XYDATA= (X++(Y..Y))", "4000A00J0KL", "3997A15J%T",
#'   "3994A16", "##END="
#' ), f)
#' spec <- ingjdx(f)
#' spec
#' attr(spec, "units")
#' @export
ingjdx <- function(path, block = NULL) {
  fn <- "ingjdx"
  b <- .ingraw(path, fn)
  base <- basename(path)
  if (any(b == as.raw(0L))) {
    .ckstop(fn, "%s is not JCAMP-DX: it is not a text file", base)
  }
  txt <- rawToChar(b)
  if (!validUTF8(txt)) txt <- iconv(txt, "latin1", "UTF-8")
  Encoding(txt) <- "UTF-8"
  lines <- strsplit(sub("^\ufeff", "", txt), "\r\n|\n|\r")[[1L]]
  tabs <- .jdxtabs(lines, base, fn)
  n <- length(tabs)
  if (!n) .ckstop(fn, "%s holds no table of data this reader knows", base)
  if (is.null(block)) {
    if (n > 1L) {
      .ckstop(fn, "%s holds %d tables; choose one with `block`: %s", base, n,
              .jdxlist(tabs))
    }
    block <- 1L
  }
  block <- .cknum(block, "block", fn, min = 1, max = n, whole = TRUE)
  at <- if (n > 1L) sprintf(", table %d", as.integer(block)) else ""
  d <- .jdxread(tabs[[block]], paste0(base, at), fn)
  attr(d, "prov") <- .prov(path, b, d, paste0("clab_jdx", at))
  d
}
