# The reference values of the command line, the JSON entry clab_jrun()
# and the Python package for the functions they reach through clab_jrun():
# each case a call of the installed R package, written as a line of
# cli/test.tsv (function, arguments as JSON, the result as JSON, or ! and
# the message of a refusal). From the package root:
#   Rscript dev/clref.R [LIB]
# rewrites the lines of cli/test.tsv after the line that starts with
# "# made by dev/clref.R"; the lines above it are kept. LIB is a library
# holding crimlab.
#
# JSON as clab_jrun() reads and writes it, without a dependency: a data
# frame is an object of columns, a named vector an object of values, a
# list an object (an array when unnamed), an unnamed vector of one value
# outside a data frame that value, a matrix an array of its rows (an
# array of three dimensions nested, first index outermost); a factor is
# its labels, a date-time its seconds, a dist object its matrix. Doubles
# have 17 significant digits, NaN and infinities are strings, NA is null.
a <- commandArgs(TRUE)
if (length(a)) .libPaths(c(a[1L], .libPaths()))
suppressPackageStartupMessages(library(crimlab))

esc <- function(s) {
  s <- gsub('"', '\\\\"', gsub("\\\\", "\\\\\\\\", enc2utf8(s)))
  # control characters as the command line writes them (\u000a), so that a
  # case stays on one line of test.tsv
  for (k in c(1:31, 127)) {
    s <- gsub(intToUtf8(k), sprintf("\\u%04x", k), s, fixed = TRUE)
  }
  paste0('"', s, '"')
}
one <- function(v) {
  if (is.character(v)) return(if (is.na(v)) "null" else esc(v))
  if (is.logical(v)) return(if (is.na(v)) "null" else if (v) "true" else "false")
  if (is.integer(v)) return(if (is.na(v)) "null" else sprintf("%d", v))
  if (is.nan(v)) return('"NaN"')
  if (is.na(v)) return("null")
  if (is.infinite(v)) return(if (v > 0) '"Inf"' else '"-Inf"')
  sprintf("%.17g", v)
}
arr <- function(x) paste0("[", paste(vapply(x, one, ""), collapse = ","), "]")
obj <- function(l) {
  if (!length(l)) return("{}")
  paste0("{", paste(sprintf("%s:%s", esc(names(l)), vapply(l, js, "")), collapse = ","), "}")
}
plain <- function(x) {
  # a clprep() result: its arguments, then its attributes
  if (inherits(x, "clpre")) {
    a <- attributes(x)
    b <- unclass(x)
    attributes(b) <- list(names = names(b))
    return(list(args = b, preset = a$preset, generic = a$generic, source = a$source,
                units = a$units, note = a$note, drop = a$drop))
  }
  # a table with the unit values as its attribute (lrcce()): the columns,
  # then the units
  if (is.data.frame(x) && is.matrix(attr(x, "units"))) {
    u <- attr(x, "units")
    return(c(lapply(as.list(x), function(v) unname(as.vector(v))), list(units = unname(u))))
  }
  if (is.factor(x)) {
    n <- names(x)
    x <- as.character(x)
    names(x) <- n
  }
  if (inherits(x, "POSIXct")) x <- as.numeric(x)
  if (inherits(x, "dist")) x <- as.matrix(x)
  x
}
js <- function(x) {
  x <- plain(x)
  if (is.null(x)) return("null")
  if (is.data.frame(x)) {
    cols <- vapply(x, function(v) arr(unname(as.vector(plain(v)))), "")
    return(paste0("{", paste(sprintf("%s:%s", esc(names(x)), cols), collapse = ","), "}"))
  }
  d <- dim(x)
  if (length(d) == 2L) {
    rows <- vapply(seq_len(d[1L]), function(i) arr(unname(x[i, ])), "")
    return(paste0("[", paste(rows, collapse = ","), "]"))
  }
  if (length(d) == 3L) {
    rows <- vapply(seq_len(d[1L]), function(i) js(matrix(x[i, , ], d[2L], d[3L])), "")
    return(paste0("[", paste(rows, collapse = ","), "]"))
  }
  if (is.list(x)) {
    if (!is.null(names(x))) return(obj(x))
    return(paste0("[", paste(vapply(x, js, ""), collapse = ","), "]"))
  }
  n <- names(x)
  x <- as.vector(x)
  names(x) <- n
  if (!is.null(names(x))) {
    return(paste0("{", paste(sprintf("%s:%s", esc(names(x)), vapply(unname(x), one, "")), collapse = ","), "}"))
  }
  if (length(x) == 1L) one(x) else arr(x)
}

cases <- character(0)
add <- function(fn, args, val) {
  cases[length(cases) + 1L] <<- paste(fn, obj(args), val, sep = "\t")
}
# A warning R gives is part of the result: an array "warnings" of its
# messages after the other elements of a list.
ok <- function(.f, ...) {
  args <- list(...)
  w <- character(0)
  r <- withCallingHandlers(do.call(.f, args), warning = function(m) {
    w <<- c(w, conditionMessage(m))
    invokeRestart("muffleWarning")
  })
  v <- js(r)
  if (length(w)) v <- sub("\\}$", paste0(',"warnings":', arr(w), "}"), v)
  add(.f, args, v)
}
bad <- function(.f, ...) {
  args <- list(...)
  m <- tryCatch({
    do.call(.f, args)
    NULL
  }, error = conditionMessage)
  if (is.null(m)) stop("no error from ", .f, call. = FALSE)
  # a message of several lines stays on the one line of its case: each
  # line break is written as the two characters \n, which the tests turn
  # back
  add(.f, args, paste0("!", gsub("\n", "\\n", m, fixed = TRUE)))
}

# Fairness and the audits of risk tools
g8 <- rep(c("a", "b"), each = 4)
ok("fair", score = c(0.2, 0.7, 0.9, 0.4, 0.6, 0.1, 0.8, 0.3), y = c(0, 1, 1, 0, 1, 0, 0, 1), grp = g8)
ok("fair", score = c(0.2, 0.7, 0.9, 0.4, 0.6, 0.1, 0.8, 0.3), y = c(0, 1, 1, 0, 1, 0, 0, 1), grp = g8,
   cut = 0.35, base = "b", conf = 0.9)
bad("fair", score = c(0.2, 0.7), y = c(0, 2), grp = c("a", "b"))
ok("fairdf", pred = c(1, 0, 1, 1, 0, 0, 1, 0), grp = g8, y = c(1, 0, 1, 0, 0, 1, 1, 0))
bad("fairdf", pred = c(1, 0, 1, 1, 0, 0, 1, 0), grp = g8, y = c(1, 0, 1, 0, 0, 1, 1, 0), nboot = 1e9, seed = 1)
ok("fairdf", pred = c(1, 0, 1, 1, 0, 0, 1, 0), grp = g8, base = "b", nboot = 20, seed = 1)
bad("fairdf", pred = c(1, 0), grp = c("a", "a"))
g12 <- rep(c("a", "b"), 6)
ok("tmpaud", pred = c(1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1), grp = g12, period = rep(1:2, each = 6))
ok("tmpaud", pred = c(1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1), grp = g12, period = rep(1:2, 6),
   city = rep(c("x", "y"), each = 6), base = "b")
ok("lipaud", h = c(0.10, 0.20, 0.60, 0.65), d = dist(c(1, 2, 2.5, 6)), lip = 0.2)
ok("lipaud", h = c(0.1, 0.5, 0.4), pairs = rbind(c(1, 2), c(2, 3)), d = c(1, 2))
bad("lipaud", h = c(0.1, 0.5, 0.4))
ok("nsbnd", pobs = c(x = 0.1, y = 0.3, z = 0.5), a = 0.05, b = 0.1)
ok("nsbnd", pobs = c(0.2, 0.25), a = c(0, 0.1), b = 0.2)
bad("nsbnd", pobs = 0.3, a = 0.6, b = 0.5)
ok("rnkres", est = c(1, 2, 3.5), hw = 0.8)
ok("rnkres", est = c(a = 1, b = 2, c = 2.2, d = 5), hw = c(0.1, 0.5, 0.5, 1))
bad("rnkres", est = 1, hw = 1)
ok("nordet", x = rbind(c(0, 0), c(1, 1), c(3, 3)), off = data.frame(x = c(0, 2.5), y = c(0.5, 3)), radius = 1)
ok("nordet", x = rbind(c(0, 0), c(1, 1), c(3, 3)), off = rbind(c(0, 0.5)), radius = 2, p = 0.5, draw = TRUE, seed = 1)
ok("fairsim", n = 20, nareas = 4, seed = 1)
ok("fairsim", n = 15, groups = c("x", "y", "z"), props = c(1, 2, 1), nareas = 5, base = 0.4, bias = -0.2, seed = 2)
bad("fairsim", n = 10, groups = "A", seed = 1)
set.seed(3)
og <- rep(c("a", "b"), each = 20)
osev <- round(rnorm(40, ifelse(og == "a", 5, 4)), 2)
opri <- rpois(40, ifelse(og == "a", 2, 1))
olen <- round(2 + 0.8 * osev + 0.5 * opri + ifelse(og == "a", 1, 0) + rnorm(40), 2)
ok("oaxbd", y = olen, x = data.frame(sev = osev, pri = opri), grp = og, ref = "b")
ok("oaxbd", y = olen, x = osev, grp = og, conf = 0.9)
bad("oaxbd", y = olen, x = osev, grp = rep(c("a", "b", "c"), length.out = 40))

# Trace evidence
set.seed(1)
th <- matrix(round(rnorm(20, 10, 2), 3), 10, 2)
tx <- round(th[rep(1:10, each = 3), ] + matrix(rnorm(60, 0, 0.2), 30, 2), 3)
ok("tlvc", x = tx, item = rep(1:10, each = 3))
bg <- tlvc(tx, rep(1:10, each = 3))
ok("tlvlr", xa = th[1, ], xb = th[1, ] + 0.05, na = 3, nb = 3, bg = bg)
ok("tlvlr", xa = th[1, ], xb = th[2, ], na = 3, nb = 3, bg = bg)
bad("tlvlr", xa = 1, xb = 1, na = 3, nb = 3, bg = list(1))

# Aoristic weights, Benford, Scott-Knott, reporting panels
ok("aorwt", from = c(79200, 120600), to = c(93600, 124200), bw = 3600, nb = 24, origin = 0)
bad("aorwt", from = c(79200, 120600), to = c(93600, 124200), bw = 3600, nb = 1e9, origin = 0)
ok("aorwt", from = c(0, 3600, 7200, NA), to = c(1800, 10800, 7200, 9000), bw = 3600, nb = 4, origin = 0,
   each = TRUE)
bad("aorwt", from = c(0, 1), to = 1)
ok("bdig", x = c(123, 45.6, 0.29, -7, 0, NA, 9.99), nd = 1)
ok("bdig", x = c(123, 45.6, 0.29, -7, 1234), nd = 2, dp = 2, sgn = "both")
bad("bdig", x = 1, nd = 10)
ok("bnft", dig = c(1, 2, 1, 3, 1, 4, 1, 5, 9, 2, 1, 1, 6))
ok("bnft", dig = c(1, 2, 1, 3, 1, 4, 1, 5, 9, 2, 1, 1, 6), nsim = 49, seed = 1)
bad("bnft", dig = c(12, 1))
set.seed(1)
gx <- round(c(rnorm(5, 1.5180, 4e-5), rnorm(5, 1.5195, 4e-5)), 6)
ok("skp", x = gx, s2 = 4e-5^2, nsim = 99, seed = 1)
bad("skp", x = gx, s2 = 0, seed = 1)
ok("rptc", unit = rep(c("a", "b"), each = 3), year = rep(2001:2003, 2), rep = c(12, 12, 12, 5, 6, 7),
   y0 = 2001, y1 = 2003, minrep = 1)
bad("rptc", unit = "a", year = 2001.5, rep = 1, y0 = 2001, y1 = 2002)
dd <- c(1.2, 0.5, -0.3, 2, 1.1, 0.7, 0.9, -0.1)
ok("rswp", d = dd, gam = c(1, 1.5, 2))
ok("rswp", d = dd, alpha = 0.1)
bad("rswp", d = dd, gam = 0.5)
ok("rshl", d = dd, gam = c(1, 2))
ok("rshl", d = dd)
ok("lwss", x = 1:10, y = c(2, 4, 3, 5, 7, 6, 8, 9, 8, 10))
ok("lwss", x = c(3, 1, 2, 5, 4), y = c(1, 2, 2, 3, 5), f = 0.8, iter = 0, delta = 0)
bad("lwss", x = 1:3, y = 1:2)
set.seed(1)
cm <- cumsum(rnorm(330))
ok("chmb", a = round(cm[1:300] + rnorm(300, sd = 0.2), 4), b = round(cm[31:330] + rnorm(300, sd = 0.2), 4),
   wopt = 60, wval = 20)
bad("chmb", a = 1:10, b = 1:10, wopt = 5, wval = 6)
set.seed(1)
gm <- matrix(rpois(36, 2), 6)
gm[3:4, 3:4] <- 9
ok("gstr", cnt = gm)
ok("gstr", cnt = gm, ex = matrix(2, 6, 6), rad = 1, nsim = 19, seed = 1)
bad("gstr", cnt = gm, ex = matrix(1, 2, 2))
ok("sptst", a = c(5, 3, 8, 0, 2, 6), b = c(4, 6, 7, 1, 0, 9), nboot = 50, seed = 1)
ok("sptst", a = c(x = 5, y = 3, z = 8), b = c(z = 7, x = 4, y = 6), nboot = 20, seed = 2, alpha = 0.1)
bad("sptst", a = c(1, 2), b = 1, seed = 1)
tpar <- c(80, 50, 0.5, 0.05, 0.8, 0.9, 0.1, 0.2, 0.4, 0.6, 0.05, 0.1, 0.5, 0.7, 1, 1, 0.5)
ok("tfrp", par = tpar, ymax = 10, nsim = 100, seed = 1)
bad("tfrp", par = 1:3, seed = 1)
bad("tfrp", par = tpar, ymax = 1e9, nsim = 1, seed = 1)

# Trajectory models
set.seed(1)
zx <- cbind(1, (1:6 - 3.5) / 2.5)
zb <- cbind(c(0.5, -1), c(1.5, 0.5))
zy <- t(sapply(rep(1:2, each = 15), function(k) rpois(6, exp(zx %*% zb[, k]))))
ok("zgll", y = zy, x = zx, par = zb, prob = c(0.5, 0.5))
ok("zgem", y = zy, x = zx, par = zb + 0.2, prob = c(0.5, 0.5))
bad("zgll", y = zy, x = zx, par = zb, prob = c(0.5, 0.6))
set.seed(1)
mx <- cbind(1, 1:5)
my <- array(round(rnorm(12 * 5 * 2), 3), c(12, 5, 2))
my[1:6, , 1] <- my[1:6, , 1] + 3
mb <- array(c(0, 0, 0, 0, 3, 0, 0, 0), c(2, 2, 2))
ms <- array(diag(2), c(2, 2, 2))
ok("mvtll", y = my, x = mx, beta = mb, sig = ms, prob = c(0.5, 0.5))
ok("mvtem", y = my, x = mx, beta = mb, sig = ms, prob = c(0.5, 0.5))
bad("mvtll", y = my, x = mx, beta = mb, sig = ms, prob = c(0.2, 0.3, 0.5))

# Networks
nf <- c("a", "a", "b", "c", "d", "e", "e")
nt <- c("b", "c", "c", "d", "e", "f", "d")
ok("ntdeg", from = nf, to = nt)
ok("ntdeg", from = nf, to = nt, w = c(1, 2, 1, 3, 1, 2, 1), dir = TRUE, nodes = c(letters[1:6], "g"))
bad("ntdeg", from = nf, to = nt[1:3])
ok("ntbtw", from = nf, to = nt)
ok("ntbtw", from = nf, to = nt, dir = TRUE, norm = TRUE)
ok("ntcls", from = nf, to = nt)
ok("ntcls", from = nf, to = nt, dir = TRUE)
ok("ntevc", from = nf, to = nt)
ok("ntevc", from = nf, to = nt, w = c(1, 2, 1, 3, 1, 2, 1))
ok("ntcore", from = nf, to = nt)
ok("ntcmp", from = c(nf, "x"), to = c(nt, "y"), dir = TRUE)
ok("ntlvn", from = nf, to = nt, seed = 1)
ok("ntlvn", from = nf, to = nt, w = c(1, 2, 1, 3, 1, 2, 1), res = 0.5)
ok("ntmod", from = nf, to = nt, memb = c(a = 1, b = 1, c = 1, d = 2, e = 2, f = 2))
ok("ntmod", from = nf, to = nt, memb = c(1, 1, 1, 2, 2, 2), res = 0.5)
bad("ntmod", from = nf, to = nt, memb = c(1, 2))
ok("ntbrk", from = nf, to = nt, grp = c(a = "x", b = "x", c = "y", d = "y", e = "z", f = "z"))
ok("ntbrk", from = nf, to = nt, grp = c("x", "x", "y", "y", "z", "z"), dir = TRUE)
ok("ntchg", from = nf, to = nt)
bad("ntchg", from = c(nf, "x"), to = c(nt, "y"))
ok("coofg", inc = c(1, 1, 2, 2, 2, 3, 3), off = c("p", "q", "p", "r", "s", "q", "r"))
bad("coofg", inc = 1:2, off = "p")

# Checks
ok("relchk", x = data.frame(yes = c(30, 20), no = c(70, 80)), value = 1.71)
ok("relchk", x = list(yes = c(m = 30, f = 20), no = c(m = 70, f = 80)), value = 0.1, type = "rd", group = "m")
ok("relchk", x = rbind(c(30, 70), c(20, 80)), value = 1.5, type = "rr", tol = 0.01)
bad("relchk", x = rbind(c(30, 70), c(20, 80)), value = 1.5, type = "hr")
ok("catchk", x = data.frame(a = c("x", "y", "x", "Y", NA), b = c(0, 1, 1, 0, 1), c = c(1, 2, 3, 4, 5)))
ok("catchk", x = c("u", "v", "v", "w", "w", "w"), ref = "v", nmin = 2)
ok("catchk", x = list(s = c(TRUE, FALSE, TRUE), t = c(1.5, 2, 3)), ref = c(s = "TRUE"))
bad("catchk", x = list(a = 1, a = 2))

# Geography and centrography
ok("hvdist", from = c(-79.38, 43.65), to = rbind(c(-73.57, 45.50), c(-123.12, 49.28)))
bad("hvdist", from = c(-79.38, 43.65), to = c(200, 0))
ll <- data.frame(lon = c(-79.40, -79.38, -79.36, -79.39), lat = c(43.64, 43.66, 43.65, 43.67))
ok("eqproj", x = ll)
ok("eqproj", x = ll$lon, y = ll$lat, lon0 = -79.4, lat0 = 43.6)
ok("eqinv", x = c(0, 1000, -500), y = c(0, 2000, 300), lon0 = -79.4, lat0 = 43.6)
pxy <- data.frame(x = c(0, 1, 2, 3, 4, 2.5), y = c(0, 2, 1, 3, 0.5, 4))
ok("cgstat", x = pxy)
ok("cgstat", x = pxy$x, y = pxy$y, w = c(1, 2, 1, 1, 3, 1), k = 0)
ok("cgstat", x = ll, lonlat = TRUE)
bad("cgstat", x = ll)
ok("cgmedn", x = pxy)
ok("webpt", x = pxy)
ok("webpt", x = pxy, w = c(1, 2, 1, 1, 3, 1), start = c(1, 1), tol = 1e-8, maxit = 50)
ok("sdell", x = pxy)
ok("sdell", x = pxy, k = 2, c = 2)
ok("cvhull", x = pxy)

# Point patterns, hot spots
set.seed(2)
pp <- data.frame(x = round(runif(30, 0, 10), 3), y = round(runif(30, 0, 10), 3))
w10 <- c(0, 10, 0, 10)
ok("nnidx", x = pp, win = w10)
ok("nnidx", x = pp, win = w10, kmax = 2, nsim = 19, seed = 1, dist = TRUE, metric = "manhattan")
bad("nnidx", x = pp, win = c(0, 1, 0, 1))
ok("ripk", x = pp, win = w10, r = c(0.5, 1, 2))
ok("ripk", x = pp, win = w10, r = c(1, 2), corr = "border", metric = "manhattan")
bad("ripk", x = pp, win = w10, r = c(2, 1))
ok("ripenv", x = pp, win = w10, r = c(0.5, 1, 2), nsim = 19, seed = 1)
ok("ripk", x = pp, win = w10, r = c(5e-324, 1e9))
ok("ripenv", x = pp, win = w10, r = c(5e-324, 1e9), nsim = 19, seed = 1)
ok("fzmode", x = pp, r = 2)
ok("fzmode", x = pp, r = 2, count = rep(1:3, 10), metric = "manhattan")
ok("kmpart", x = pp, k = 3, seed = 1)
ok("kmpart", x = pp, k = 2, init = rbind(c(2, 2), c(8, 8)), upd = "weber")
ok("kmpart", x = pp, k = 2, init = "cells", cell = c(5, 5), count = rep(c(1, 2), 15))
set.seed(4)
hp <- data.frame(x = round(c(rnorm(25, 2, 0.3), runif(25, 0, 10)), 3), y = round(c(rnorm(25, 2, 0.3), runif(25, 0, 10)), 3))
ok("nnhclu", x = hp, area = 100, minpts = 5)
ok("nnhclu", x = hp, fixd = 0.5, minpts = 4, maxord = 2, count = rep(1:2, 25))
bad("nnhclu", x = hp)
ok("stacel", x = hp, win = w10, r = 1, top = 5, minpts = 4)
ok("stacel", x = hp, win = w10, nx = 10, ny = 8, r = 1.5, top = 3, minpts = 3, count = rep(1:2, 25))
ok("rnnhcl", x = hp, base = pp, h = 2, minpts = 5)
ok("rnnhcl", x = hp, base = pp, bw = rep(2, 30), h = 1, p = 0.3, minpts = 4, k = 0)

# Space and time
set.seed(5)
st <- data.frame(x = round(runif(20, 0, 5), 3), y = round(runif(20, 0, 5), 3))
stt <- round(sort(runif(20, 0, 30)), 2)
ok("mantst", x = st, t = stt, nsim = 49, seed = 1)
ok("mantst", x = st, t = stt, cs = 1, ct = 1, nsim = 0, metric = "manhattan")
bad("mantst", x = st[1:2, ], t = stt[1:2])
ok("stmavg", x = st, t = stt)
ok("stmavg", x = st, t = stt, span = 3)
bad("stmavg", x = st, t = stt, span = 4)

# Journey to crime
ok("jtdecay", d = c(0, 0.5, 1, 2, 5), type = "negexp", par = c(1, 0.5))
ok("jtdecay", d = c(0, 0.5, 1, 2, 5), type = "table", par = 1, tab = c(1, 0.8, 0.5, 0.2))
bad("jtdecay", d = 1, type = "linear", par = 1)
ok("jtsurf", x = c(2, 4, 3), y = c(3, 1, 4), win = c(0, 6, 0, 6), nx = 4, ny = 3, type = "negexp", par = c(1, 0.4))
ok("jtsurf", x = c(2, 4, 3), y = c(3, 1, 4), win = c(0, 6, 0, 6), nx = 3, ny = 3, type = "linear",
   par = c(1, 0.1), metric = "manhattan", mode = "lik")
ok("jtcal", d = c(0.5, 1, 1.5, 2, 3, 4), t = c(0, 1, 2, 3), h = 0.8)
ok("jtcal", d = c(0.5, 1, 1.5, 2, 3, 4), t = c(-1, 1, 2), h = 0.5, w = c(1, 2, 1, 1, 1, 1), kern = "quartic",
   refl = FALSE)
js1 <- jtsurf(c(2, 4, 3), c(3, 1, 4), c(0, 6, 0, 6), 4, 3, "negexp", c(1, 0.4))
ok("jtacc", prob = js1$prob, win = c(0, 6, 0, 6), base = c(3, 2))
bad("jtacc", prob = js1$prob, win = c(0, 6, 0, 6), base = c(9, 2))
ok("bjtc", pj = c(0.2, 0.5, 0.3), od = rbind(c(2, 1), c(1, 3), c(0, 2)), dest = c(1, 2))
bad("bjtc", pj = c(0.2, 0.5, 0.3), od = rbind(c(2, 1)), dest = 1)

# Spatial weights and autocorrelation
ok("spwt", x = pp[1:8, ], k = 3)
ok("spwt", x = pp[1:8, ], type = "band", d = 4, idw = 1, style = "raw")
ok("spwt", type = "contig", nb = list(2, c(1, 3), c(2, 4, 5), 3, 3))
bad("spwt", type = "knn")
wk <- spwt(pp, k = 4)
xv <- round(pp$x + pp$y / 2, 3)
ok("gearc", x = xv, w = wk)
ok("gearc", x = xv, w = wk, nsim = 19, seed = 1)
ok("gorg", x = xv, w = wk, nsim = 19, seed = 1)
ok("lmorn", x = xv, w = wk)
ok("lmorn", x = xv, w = wk, nsim = 19, seed = 1)
ok("locgi", x = xv, w = wk)
ok("locgi", x = xv, w = wk, star = FALSE)
bad("locgi", x = xv[1:5], w = wk)
ok("dirmn", angle = c(0.1, 0.4, -0.2, 1))
ok("dirmn", x = pxy[-1, ], origin = c(0, 0), w = c(1, 2, 1, 1, 1))
bad("dirmn", x = pxy, angle = 1)
ok("hdbang", x = pp, v = xv, nn = 5)
ok("hdbang", x = pp, v = xv, w = rep(c(1, 2), 15), nn = 4, ang = 120, ntrip = 2, iter = 2)
set.seed(6)
cw <- data.frame(x = round(cumsum(rnorm(12)), 3), y = round(cumsum(rnorm(12)), 3))
ok("crwalk", x = cw, h = 3, nsim = 9, seed = 1)
bad("crwalk", x = cw[1:2, ], seed = 1)

# Forensic toxicology
ok("txcal", conc = c(1, 2, 5, 10, 20), resp = c(0.11, 0.2, 0.52, 0.98, 2.05), unk = c(0.05, 0.4, 1.5, NA))
ok("txcal", conc = c(1, 2, 5, 10, 20), resp = c(0.11, 0.2, 0.52, 0.98, 2.05), w = "none", k = c(3, 9))
bad("txcal", conc = c(1, 2), resp = c(1, 2))
ok("txcal", conc = c(1, 2, 5, 10, 20) * 1000, resp = c(0.11, 0.2, 0.52, 0.98, 2.05), w = "1/x")
ok("lodimp", x = c(0.4, 0.05, NA, 1.2, 0.08), lod = 0.1)
ok("lodimp", x = c(0.4, 0.05, NA, 1.2, 0.08), lod = c(0.5, 0.01, 0.1, 0.1, 0.1), mthd = "sqrt2")
ok("pmrrat", cen = c(0.5, 1, 2, 0.3), per = c(0.4, 0.6, 0.5, 0.3))
ok("pmrrat", cen = c(0.5, 1, 2), per = c(0.4, 0.6, 0.5), cut = c(1.5, 3))
bad("pmrrat", cen = 1, per = 1, cut = c(2, 1))
ok("etohlr", eth = c(0.5, 0.1, 0.8), prop = c(0, 0.02, 0), but = 0, etg = c(1, NA, 0), thr = 0.01)
ok("etohlr", eth = c(0.5, 0.1))
ok("mtxrel", base = c(blood = 0.9, vitreous = 0.8, urine = 0.6), dil = c(TRUE, FALSE, FALSE), days = 3, stage = 2)
bad("mtxrel", base = c(0.9, 0.8), dil = TRUE)

# Deterrence and severity
ok("detrsp", x = c(0, 1, 2, 3), ben = c(0, 1.5, 2.5, 3), sanc = c(0, 1, 3, 6), p = c(0.1, 0.5, 0.9))
bad("detrsp", x = c(0, 1, 1), ben = c(0, 1, 2), sanc = c(0, 1, 2), p = 0.5)
dp <- c(0.1, 0.2, 0.3, 0.4, 0.2, 0.3)
ds <- c(1, 2, 1, 3, 2, 2)
dc <- c(0.5, 1, 1.5, 0.5, 2, 1)
ok("dtrid", p = dp, s = ds, c = dc)
ok("dtrid", p = dp, s = ds, c = dc, y = c(3, 2.5, 2.8, 1.5, 2.1, 2), log = TRUE, rho = 0.1)
ok("inspg", a = 0.5, x = c(0.5, 0.3, 0.2), steps = 5, dt = 0.1)
bad("inspg", a = 0.5, x = c(0.5, 0.3, 0.3))
bad("inspg", a = "a", x = c(0.5, 0.3, 0.2))
bad("dtrid", p = dp, s = ds, c = dc, rho = "a")
ok("insphs", temp = c(0.1, 0.5), cost = c(0.2, 0.8, 1), steps = 20)
ok("insphs", temp = 0.4, cost = 0.85, steps = 20, x0 = c(1, 1, 1), model = "perc", rew = 1, size = 10, seed = 1)
ok("insphs", temp = c(0.2, 0.4), cost = c(0.5, 0.9), steps = 3, model = "perc", size = 4, seed = 2)
ok("insphs", temp = 0.6, cost = 0.3, steps = 3, x0 = c(1, 2, 3), model = "perc", rew = 0.7, noise = 0.25, size = 5, seed = 11)
ok("insphs", temp = 0.6, cost = 0.3, steps = 3, x0 = c(1, 2, 3), model = "perc", rew = 0.7, size = 5, seed = 11, pay = "once")
ok("insphs", temp = 0.4, cost = 0.95, steps = 20, model = "perc", rew = 1, size = 10, seed = 3, pay = "each")
bad("insphs", temp = 0.4, cost = 0.8, model = "perc", seed = 1, pay = "twice")
bad("insphs", temp = 0.4, cost = 0.8, model = "perc", noise = 0, seed = 1)
bad("insphs", temp = 0.4, cost = 0.8, model = "perc", size = 1, seed = 1)
ok("colarr", a = c(0.2, 0.5), e = 0.3, bg = c(0, 0.5))
bad("colarr", a = c(0.2, 0.5), e = c(0.3, 0.2, 0.1), bg = 0)
ok("crsev", x = c(2, 1, 3, 1), off = c("theft", "assault", "theft", "robbery"),
   w = c(assault = 5, robbery = 4, theft = 1))
ok("crsev", x = c(2, 1, 3, 1, 2, 2), off = c("t", "a", "t", "a", "t", "a"), w = c(1, 5),
   unit = rep(c("u", "v"), each = 3), time = c(1, 1, 2, 1, 2, 2), pop = c(100, 100, 200, 50, 60, 60),
   base = 1, sent = c(a = 2, t = 1))
bad("crsev", x = 1, off = "a", w = c(b = 1))
ok("zcomp", x = c(3, 1, 4, 1, 5, 9, 2, 6), unit = rep(c("p", "q", "r", "s"), 2), cat = rep(c("x", "y"), each = 4))
ok("zcomp", x = c(3, 1, 4, 1, 5, 9, 2, 6), unit = rep(c("p", "q", "r", "s"), 2), cat = rep(c("x", "y"), each = 4),
   w = c(y = 2, x = 1))

# Concentration and the dark figure
cx <- c(0, 0, 1, 0, 3, 7, 0, 1, 2, 0, 12, 1)
ok("cconc", x = cx, nsim = 0)
bad("cconc", x = cx, nsim = 1e9, seed = 1)
ok("cconc", x = cx, w = rep(c(1, 2), 6), by = rep(c("n", "s"), each = 6), fracs = c(0.1, 0.5), pop = 1:12 * 100, nsim = 0)
ok("cconc", x = c("a", "b", "a", "c", "a", "b", "d"), by = c(1, 1, 1, 2, 2, 2, 2), nsim = 19, seed = 1)
bad("cconc", x = c(0, 0))
set.seed(7)
hx <- round(1 / runif(80)^(1 / 1.5))
ok("hilltl", x = hx)
ok("hilltl", x = hx, xmin = 3, discrete = FALSE)
ok("hilltl", x = c(1, 2, 3), mintl = 5)
bad("hilltl", x = c(0, 0))
ok("crcap", x = c(n1 = 120, n2 = 90, m = 30))
ok("crcap", x = c("100" = 40, "010" = 30, "001" = 25, "110" = 10, "101" = 8, "011" = 6, "111" = 3),
   kappa = 1.5, int = c(1, 2))
bad("crcap", x = c(1, 2))
ok("dkfig", v = c(0.1, 0.2), r = 0.05, amax = 0.1, bmax = 0.05, thr = 0.3)
ok("dkfig", va = 0.2, ra = 0.05, rb = 0.02, lam = 0.5, k = c(1, 1, 2, 3))
bad("dkfig", amax = 0.1)

# Crosswalks and taphonomy
ok("bndxw", from = c("a", "a", "b", "c"), to = c("X", "Y", "Y", "Y"), x = c(10, 20, 5, 1), unit = c("a", "b", "c", "z"),
   w = c(0.6, 0.4, 1, 1))
ok("bndxw", from = c("a", "b"), to = c("X", "X"), x = c(10, 20), unit = c("a", "b"))
bad("bndxw", from = "a", to = "X", x = 1, unit = c("a", "b"))
set.seed(8)
sx <- data.frame(age = round(runif(40, 15, 60)), male = rbinom(40, 1, 0.5))
sy <- rbinom(40, 1, plogis(-2 + 0.03 * sx$age + 0.5 * sx$male))
ok("synexp", y = sy, x = sx, ax = data.frame(age = c(20, 40), male = c(0.5, 0.5)), pop = c(1000, 2000))
bad("synexp", y = rep(1, 40), x = sx, ax = sx[1:2, ], pop = c(1, 1))
cp <- rbind(c(0.2, 0.3, 0.5), c(0.1, 0.1, 0.8), c(0, 0.5, 0.5))
ok("clrilr", x = cp)
ok("clrilr", x = data.frame(a = c(1, 2), b = c(3, 4), c = c(5, 6)), type = "ilr", ps = 0)
bad("clrilr", x = rbind(c(0, 1)), ps = 0)
ok("preslr", x = c(10, 12, 15), m1 = 11, s1 = 2, m2 = 14, s2 = c(2, 2, 3))
ok("tpdmc", pres = 0.2, decay = 0.4, mum = 0.3)
ok("tpdmc", states = c("fresh", "bloat"), start = "bloat", steps = 10, seed = 1)
bad("tpdmc", states = c("a", "a"))
bad("tpdmc", steps = 2147483647, seed = 1)
set.seed(9)
tby <- round(rnorm(30, 10), 3)
tbx <- data.frame(temp = round(runif(30, 5, 30), 2))
ok("tpbhm", y = tby, x = tbx)
ok("tpbhm", y = tby, x = tbx, grp = rep(c("p", "q", "r"), 10), pm = c(0, 0.1), psd = 5, level = 0.9)
bad("tpbhm", y = tby, x = tbx[1:5, , drop = FALSE])
ok("dirsim", n = 3, alpha = c(30, 15, 5), seed = 1)
ok("dirsim", n = 2, alpha = c(85, 5, 2, 0.5), total = 1e6, seed = 7)
bad("dirsim", n = 2, alpha = c(1, 0), seed = 1)
bad("dirsim", n = 1e10, alpha = c(1, 1), seed = 1)

# Learners
set.seed(10)
lx <- matrix(round(rnorm(60), 3), 20, 3)
ly <- round(lx[, 1] - 0.5 * lx[, 2] + rnorm(20, sd = 0.3), 3)
lb <- rbinom(20, 1, plogis(0.8 * lx[, 1]))
ok("enpath", x = lx, y = ly, nlam = 5)
bad("enpath", x = lx, y = ly, nlam = 1e9)
ok("enpath", x = lx, y = lb, fam = "binomial", alpha = 0.5, lambda = c(0.2, 0.1, 0.05), fold = rep(1:4, 5))
bad("enpath", x = lx, y = rep(1, 20))
ok("lgtreg", x = lx, y = lb)
bad("lgtreg", x = lx[1:3, ], y = c(0, 1, 0))
ok("rfor", x = lx, y = ly, ntree = 20, seed = 2)
ok("rfor", x = lx, y = ly, newx = lx[1:3, ], ntree = 10, mtry = 2, minnode = 3, frac = 0.8, repl = FALSE, hon = TRUE)
bad("rfor", x = lx, y = ly, mtry = 9)

# Profiling, risk terrain and the life course
ok("crchyp", x = c(0, 4, 2, 1), y = c(0, 0, 3, 1), home = c(2, 1))
ok("crchyp", x = c(0, 4, 2, 1), y = c(0, 0, 3, 1), home = rbind(c(2, 1), c(9, 9)))
bad("crchyp", x = 1, y = 1)
ok("hitscr", s = c(0.1, 0.5, 0.5, 0.9, 0.2), home = c(2, 4))
bad("hitscr", s = c(0.1, 0.5), home = 3)
set.seed(11)
ry <- rpois(25, 2)
ok("rtmfit", y = ry, lay = data.frame(bars = round(runif(25), 3), parks = rbinom(25, 1, 0.3)))
rc <- as.matrix(expand.grid(x = 1:5, y = 1:5))
ok("rtmfit", y = ry, lay = list(bars = rbind(c(2, 2), c(4, 4))), cell = rc, rad = 1.5, kind = "dens", level = 0.9)
bad("rtmfit", y = rep(0, 3), lay = 1:3)
ok("agemix", curves = data.frame(early = c(0.1, 0.3, 0.2, 0.1), late = c(0, 0.1, 0.2, 0.3)), shares = c(0.4, 0.6),
   ages = c(15, 20, 25, 30))
ok("agemix", panel = cbind(c(1, 0, 2, 3, 0, 1), c(0, 0, 1, 2, 1, 1)), nperm = 99, seed = 1)
bad("agemix", shares = 1)
ok("cumrsk", age = c(10, 15, 20, 25), ev = c(5, 20, 15, 5), pop = c(1000, 1000, 950, 900))
ok("cumrsk", age = c(10, 15, 20, 25), ev = c(5, 20, 15, 5), pop = c(1000, 1000, 950, 900), atrisk = c(990, 970, 930, 900),
   dth = c(0.001, 0.002, 0.002, 0.003), level = 0.9)
bad("cumrsk", age = c(2, 1), ev = c(1, 1), pop = c(10, 10))
ok("cumrsk", age = 18:19, ev = c(0, 3), pop = c(500, 500))
ok("cumrsk", age = 18:19, ev = c(10, 0), pop = c(10, 10), atrisk = c(10, 5))
ok("jpipe", num = c(5, 6, 7, 8, 6, 5), den = c(10, 12, 11, 15, 12, 10), win = 3)
ok("jpipe", num = c(5, 6, 7, 8, 6, 5), den = c(10, 12, 11, 15, 12, 10), win = 2, lag = 1, grp = c("a", "b", "a", "b", "a", "b"))

# Covariate balance and the E-value
set.seed(12)
bx <- data.frame(age = round(rnorm(30, 40, 10)), prior = rpois(30, 2))
bd <- rbinom(30, 1, plogis(-2 + 0.05 * bx$age))
ok("smdbal", x = bx, d = bd)
ok("smdbal", x = unname(as.matrix(bx)), d = bd, w = rep(c(1, 2), 15), ps = rep(c(0.3, 0.6), 15), thr = 0.2)
bad("smdbal", x = bx, d = rep(0, 30))
ok("evlx", est = 1.8, lo = 1.2, hi = 2.6)
ok("evlx", est = 0.4, type = "smd", sd = 0.1)
ok("evlx", est = 2.2, type = "or", rare = TRUE)
ok("evlx", est = 3.9, lo = 1.8, hi = 8.7, true = 2)
bad("evlx", est = 2, true = 0)
bad("evlx", est = 1.8, lo = 2, hi = 3)

# Courts
set.seed(13)
jz <- rbinom(40, 1, 0.5)
jd <- rbinom(40, 1, 0.3 + 0.3 * jz)
jy <- round(rnorm(40, 1 + jd), 3)
ok("jdgiv", z = jz, d = jd, y = jy)
ok("jdgiv", z = jz, d = jd, y = jy, w = rep(c(1, 2), 20), dsh = c(0, 0.1), deff = c(0, 1))
ok("jdgiv", d = cbind(c(0, 1, 1, 0, 1), c(1, 1, 1, 0, 0)), y = data.frame(a = c(1, 2, 3, 4, 5), b = c(2, 2, 4, 4, 5)))
bad("jdgiv", z = rep(1, 4), d = c(0, 1, 0, 1), y = 1:4)
ok("mmshr", sent = c(12, 24, 36, 12, 60), min = 24)
ok("mmshr", sent = c(12, 24, 36, 12, 60), min = c(12, 24, 24, 12, 48), grp = c("a", "b", "a", "b", "a"))
bad("mmshr", sent = c(1, 2, 3), min = c(1, 2))

# Self-exciting processes and change points
ht <- c(0.5, 1.2, 1.3, 2.8, 3.1, 3.15, 5.6, 7.2, 7.25, 7.3, 9.1)
ok("hwkres", times = ht, hor = 10, par = c(0, 0.4, 2))
ok("hwkres", times = ht, hor = 10, par = c(0, 0.2, 0.1, 0.1, 0.3, 1.5, 2), kernel = "weibull", base = "cycle", per = 5)
bad("hwkres", times = rev(ht), hor = 10, par = c(0, 0.4, 2))
ok("hwksim", par = c(0, 0.4, 2), hor = 20, seed = 1)
ok("hwksim", par = c(0, 0.4, 2), hor = 10, win = c(0, 1, 0, 1), sigma = 0.1, seed = 2)
bad("hwksim", par = c(0, 2, 2), hor = 100, nmax = 5, seed = 1)
bad("hwksim", par = c(0, 0.4, 2), hor = 20, nmax = 1e9, seed = 1)
sy2 <- c(3, 4, 3, 5, 4, 9, 10, 8, 11, 9)
ok("stpcp", y = sy2, nperm = 99, seed = 1)
ok("stpcp", y = sy2, x = 2001:2010, minseg = 3, nperm = 49, seed = 2)
bad("stpcp", y = sy2, x = 1:3, seed = 1)

# Counts, rates and tables
# counts spread well beyond Poisson, so the negative binomial's dispersion is identified and its fit
# stops at the same point on every platform
cr <- data.frame(n = c(12, 60, 3, 25, 40, 141, 2, 22, 11, 95, 7, 8), female = rep(c("no", "yes"), 6),
                 year = rep(c("2021", "2022", "2023"), each = 4), inst = rep(c("A", "B", "C", "D"), each = 2, length.out = 12))
ok("cntreg", y = cr$n, grp = cr$female, adj = cr["year"], clus = cr$inst)
ok("cntreg", y = c(5, 12), grp = c("a", "b"), expo = c(1000, 1500))
ok("cntreg", y = cr$n, grp = cr$female, adj = cbind(seq(0.5, 6, 0.5)), clus = cr$inst, gee = TRUE, cadj = FALSE, ref = "yes",
   level = 0.9)
bad("cntreg", y = c(0, 0, 0), grp = c("a", "b", "a"))
ok("cntreg", y = cr$n, adj = cr[c("female", "year")], clus = cr$inst)
ok("cntreg", y = c(5, 12, 9), expo = c(1000, 1500, 1200), level = 0.9)
bad("cntreg", y = c(5, 12), adj = c(1, 2), ref = "a")
ok("grprr", x = c(white = 120, black = 95, other = 30), n = c(white = 60000, black = 21000, other = 15000), per = 1000)
ok("grprr", x = c(1, 0, 0, 1, 1, 0, 1, 1), grp = c(1, 1, 1, 1, 2, 2, 2, 2), type = "prop", ref = 2, level = 0.9)
bad("grprr", x = c(1, 2), type = "rate")
da <- data.frame(age = rep(c("18-29", "30-49", "50+"), 2), grp = rep(c("A", "B"), each = 3), x = c(30, 22, 5, 41, 30, 12),
                 n = c(5000, 9000, 6000, 3000, 8000, 7000))
ok("dastd", x = da$x, n = da$n, strat = da$age, grp = da$grp, std = c(30, 45, 25), per = 1e4)
ok("dastd", x = da$x, n = da$n, strat = da$age, grp = da$grp, std = c("50+" = 1, "18-29" = 2, "30-49" = 3), ref = "B")
bad("dastd", x = da$x, n = da$n, strat = da$age, grp = da$grp, std = c(1, 2))
si <- data.frame(area = rep(c("N", "S", "E"), each = 2), age = rep(c("young", "old"), 3), x = c(12, 3, 30, 9, 4, 1),
                 n = c(4000, 2000, 8000, 3000, 1500, 900))
ok("sirex", x = si$x, n = si$n, strat = si$age, grp = si$area)
ok("sirex", x = si$x, n = si$n, strat = si$age, grp = si$area, rates = c(old = 0.003, young = 0.002), level = 0.9)
bad("sirex", x = si$x, n = si$n, strat = si$age, grp = si$area, rates = c(old = 0, young = 0))
ok("ctabx", row = c("none", "none", "knife", "gun", "none", "knife", "gun", "none"),
   col = c("hands", "hands", "CEW", "firearm", "CEW", "hands", "firearm", "hands"))
ok("ctabx", row = c("N", "N", "E", "W", "E"), col = c("N", "E", "E", "W", "E"))
ok("ctabx", row = c("A", "A", "B", "B"), col = c("F", "M", "F", "M"), w = c(12, 40, 9, 51), exact = TRUE)
ok("ctabx", row = rbind(c(10, 4), c(3, 12)), correct = TRUE, level = 0.9)
ok("ctabx", row = c("a", "a", "b", "b", "b"), col = c("x", "y", "x", "x", "y"), w = c(3, 1, 4, 1, 5), agg = "mean")
bad("ctabx", row = c("a", "b"), col = c("x", "y"), agg = "max")
bad("ctabx", row = matrix(0, 2, 2))
bad("wrtxtfb", text = "a", path = strrep("x", 5000))

# Audits of risk scores
set.seed(31)
ca <- data.frame(area = rep(paste0("a", 1:6), each = 8), risk = round(runif(48), 3), group = rep(c("g", "h"), 24))
ca$outcome <- rbinom(48, 1, ca$risk)
ok("calaud", area = ca$area, risk = ca$risk, outcome = ca$outcome, group = ca$group, nperm = 49, seed = 1)
ok("calaud", area = ca, nperm = 0)
ok("calaud", area = ca$area, risk = ca$risk, outcome = ca$outcome, group = ca$group, nperm = 0,
   population = setNames(c(100, 200, 150, 120, 90, 300), paste0("a", 1:6)))
bad("calaud", area = c("a", "b"), risk = c(0.1, 0.2), outcome = c(0, 1), group = c("g", "h"), nperm = 0)
set.seed(32)
sg <- rep(c("x", "y", "z"), c(8, 8, 6))
ss <- round(rnorm(22, ifelse(sg == "x", 0, ifelse(sg == "y", 0.5, 1))), 3)
ok("scrdsp", score = ss, group = sg)
ok("scrdsp", score = ss, group = sg, ref = "z", conf = 0.9)
bad("scrdsp", score = c(1, 2), group = c("a", "a"))

# Courts: judges' leniency
set.seed(33)
jj <- sample(paste0("J", 1:4), 80, TRUE)
jd <- rbinom(80, 1, c(J1 = 0.2, J2 = 0.4, J3 = 0.5, J4 = 0.7)[jj])
jy <- round(rnorm(80, jd), 3)
ok("jmono", judge = jj, d = jd)
ok("jmono", judge = jj, d = jd, y = jy, grp = rep(c("adult", "youth"), 40), minn = 5, adj = "BH")
bad("jmono", judge = c("a", "b"), d = c(0, 1), w = c(0, 0))

# Long stays
set.seed(34)
md <- data.frame(id = sample(1:15, 30, TRUE), yr = sample(2021:2022, 30, TRUE), days = rgeom(30, 0.08) + 1)
ok("mndla", days = md$days, id = md$id, by = md$yr)
ok("mndla", days = c(10, 10), id = c(1, 1), excl = c(TRUE, TRUE))
ok("mndla", days = 6, id = "a", w = 3)
ok("mndla", days = c(5, 8, 16, 40), id = c(1, 1, 2, 3), by = c(2023, 2024, 2023, 2023), w = c(2, 2, 1, 0))
ok("mndla", days = c(5, 20, 30), hours = c(1, 1.5, 3), miss = c(100, 100, 40))
ok("mndla", days = c(3, 8, 20, 25), alert = data.frame(a = c(TRUE, FALSE, TRUE, TRUE), b = c("yes", "no", "no", "yes")), amin = 1,
   elig = c(1, 1, 0, 1), thr = 10, level = 0.9)
bad("mndla", days = c(3, 8), hours = c(1, 2))

# Published figures
yd <- data.frame(year = rep(2019:2023, 2), svc = rep(c("A", "B"), each = 5), n = c(120, 131, 98, 105, 140, 30, 28, 41, 25, 33))
ok("yoypx", x = yd$n, prd = yd$year, by = yd$svc, rnd = 5)
ok("yoypx", x = c(10.5, 12, 9, 15), prd = 1:4, units = "percent", minbase = 10)
ok("yoypx", x = c(4, 0, 6, 8), prd = c(1, 2, 3, 4), lag = 2, adj = "holm", alpha = 0.1)
bad("yoypx", x = c(3e50, 5e50), prd = 1:2)
bad("opteffort", poc = c(0.5, 0.5), area = c(1, 1), W = 5e-324, effort = 1)
bad("yoypx", x = c(1, 2), prd = c(1, 2), units = "continuous", rnd = 5)
ok("bandx", x = c("1-5", "6-15", "16-30", "31-60", "Over 60"), cnts = c(4, 2, 1, 1, 2))
ok("bandx", x = c("Under 18", "18 to 24", "25-34", "35 and over"), rule = "geometric", cap = 80, fac = 1.5, floor = 12)
ok("bandx", x = c("0-4", "5-9", "lots", "10+"), cnts = c(3, 2, 0, 1), clsup = FALSE)
ok("bandx", x = c("1 day", "2 days", "3 to 5 days", "6+ days", "7 plus"), cnts = c(10, 5, 3, 1, 0), cap = 30)
bad("bandx", x = c("1-5", "lots"), cnts = c(1, 1))
ok("pbbnd", x = c("1,240", "35", "<5", "x"), rnd = 5, suplim = 10)
ok("pbbnd", x = c(120, 15), rnd = 5, prev = c(100, 20), pop = 5e4)
ok("pbbnd", x = c(120, 15), rnd = 5, prev = c("100", "x"), pop = c(5e4, 6e4), prepop = 4e4, suplim = 5, per = 100)
bad("pbbnd", x = c("12", "abc"))

# Stocks and flows
set.seed(35)
ls <- round(rlnorm(40, 2.3, 1.1)) + 1
ok("lostay", days = ls, breaks = c(0, 5, 15, 31, 61, Inf), thr = 15)
ok("lostay", days = c(3, 8, 20, 25, 40, 2), w = c(2, 1, 1, 3, 1, 1), flag = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE),
   breaks = c(0, 10, 50), thr = c(5, 30), level = 0.9)
bad("lostay", days = c(1, 2), w = c(0.5, 1))
ok("dktflw", recv = c(120, 130, 125, 140), disp = c(110, 135, 120, 150), pend = c(400, 395, 400, 390), win = 2, span = 91)
ok("dktflw", mix = rbind(c(50, 30, 20), c(55, 28, 17), c(60, 25, 15)))
ok("dktflw", recv = c(120, 130, 125), disp = c(110, 135, 120), pend = c(400, 395, 400), prd = c("q1", "q2", "q3"),
   span = c(90, 91, 92), mtime = c(300, 290, 310), shares = rbind(c(0.5, 0.5), c(0.6, 0.4), c(0.4, 0.6)),
   floors = c(0, 90))
bad("dktflw", recv = c(1, 2))
ok("stkflw", people = c(5200, 4800, 4300), days = c(310000, 318000, 330000), prd = 2021:2023)
ok("stkflw", adp = 900, alos = 61)
ok("stkflw", people = c(500, 520), alos = c(30, 28), from = c("2021-01-01", "2022-01-01"), to = c("2021-12-31", "2022-12-31"),
   expo = 1e5, base = "previous", rel = c(100, 90), early = 5)
ok("stkflw", adp = list(c(100, 110, 105), c(120, 118)), days = NULL, people = c(1000, 1100))
bad("stkflw", people = c(1, 2))
ok("bklog", arrive = c(0, 2, 3, 7, 9), dispose = c(5, 4, 12, NA, 15), horizon = 20, target = 2)
ok("bklog", arrive = c(1, 2, 4), dispose = c(3, NA, 6))
bad("bklog", arrive = c(1, 5), dispose = c(3, 2))
ok("trnmat", state = c("N", "N", "E", "N", "W", "W", "E", "E"), id = c(1, 1, 1, 2, 2, 2, 3, 3), time = c(1, 2, 3, 1, 2, 3, 1, 2))
ok("trnmat", state = c("a", "b", "a", "b"), id = c(1, 1, 2, 2))
bad("trnmat", state = c("a", "b"), id = 1)
ok("trnmat", state = c(rbind(rep("N", 9), rep("E", 9)), "W", "W"), id = c(rep(1:9, each = 2), 10, 10))
ok("lftab", breaks = c(0, 3, 6, 12, 24, Inf), events = c(40, 30, 20, 10, 5), cens = c(2, 2, 3, 3, 4))
ok("lftab", breaks = c("0 to 3", "3 to 6", "6 or more"), events = c(10, 8, 4), level = 0.9, ci = "plain")
bad("lftab", breaks = 1, events = 1)
ok("lftab", breaks = c("1 day", "2 days", "3 to 5 days", "6+ days"), events = c(10, 5, 3, 1))
ok("lftab", breaks = c("under 1 year", "1\u20132 years", "3-5 years", "6+ years"), events = c(4, 3, 2, 1), cens = 1)
bad("lftab", breaks = c("0-3", "3-6", "7-9"), events = c(1, 1, 1))
bad("lftab", breaks = c("0-3", "Over 3", "4-6"), events = c(1, 1, 1))

# Events in time
set.seed(36)
h1 <- sort(round(c(runif(15, 0, 100), runif(10, 40, 45)), 2))
ok("hwkfit", times = h1, hor = 100)
ok("hwkfit", times = h1, hor = 100, kernel = c("exp", "lomax"), base = "cycle", per = 50, maxit = 200)
ok("hwkfit", times = sort(c(h1, h1[3])), hor = 100)
ok("hwkfit", times = h1, hor = 100, res = 0.5, seed = 3)
bad("hwkfit", times = c(1, 2), hor = 100)
ok("trndrr", y = c(402, 377, 390, 368, 331, 310, 305), x = 2017:2023)
ok("trndrr", y = c(20, 25, 30, 33), expo = c(1000, 1500, 2500, 2600), alt = "up", level = 0.9)
ok("trndrr", y = c(5, 9, 7, 4, 6, 10, 8, 5), seas = rep(1:4, 2))
ok("trndrr", y = c(5, 9, 7, 4, 6, 10, 8, 5, 7, 6, 9, 11, 4, 8, 6, 5, 7, 9, 10, 6, 8, 7, 5, 9), seas = rep(1:12, 2))
ok("trndrr", y = c(0, 0, 5))
bad("trndrr", y = c(1, 2))
ok("cusrv", y = c(10, 12, 9, 11, 10, 13, 19, 22, 25, 12), start = 6)
ok("cusrv", y = c(10, 12, 9, 11, 10, 13, 19, 22, 25, 12), expd = rep(11, 10), trans = "rossi", reset = TRUE)
bad("cusrv", y = c(1, 2))
xa <- c("2019" = 120, "2020" = 98, "2021" = 105, "2022" = 130, "2023" = 141)
xb <- c("2018" = 50, "2019" = 61, "2020" = 44, "2021" = 52, "2022" = 66, "2023" = 70)
ok("xcser", x = xa, y = xb)
ok("xcser", x = xa, y = xb, dif = TRUE)
ok("xcser", x = c(1, 3, 2, 5, 4, 6, 8, 7), y = c(2, 2, 4, 3, 6, 5, 7, 9), lagmax = 2, level = 0.9)
bad("xcser", x = c(1, 2), y = c(1, 2, 3))
bad("xcser", x = rep(1, 10), y = 1:10)
bad("xcser", x = 1:10, y = rep(0.1, 10))
bad("xcser", x = c("2019" = 1, "2021" = 3, "2022" = 2, "2023" = 5, "2024" = 4), y = xb, dif = TRUE)
ok("kmrec", time = c(3, 8, 8, 12, 20, 24), event = c(1, 1, 0, 1, 0, 1), grp = c("a", "a", "a", "b", "b", "b"))
ok("kmrec", time = c(2, 9, 30, 5, 70, 11, 12, 13), unit = rep(c("p", "q", "r"), c(3, 2, 3)), end = 100)
bad("kmrec", time = c(1, 2), unit = c("a", "b"), event = c(1, 1))
ok("hypq", lam = c(0.4, 0.7, 0.3, 0.6), pref = rbind(c(1, 2, 3), c(2, 1, 3), c(3, 2, 1), c(3, 1, 2)), mu = 1.5,
   tt = matrix(c(2, 5, 8, 6, 3, 7, 9, 6, 2, 7, 8, 3), 3))
ok("hypq", lam = c(0.2, 0.3), pref = list(c(1, 2), c(2, 1)), queue = "wait")
bad("hypq", lam = 1, pref = rbind(c(1, 1)))
ok("sdbsim", n = 6, steps = 5, a0 = 1 / 30, omega = 1 / 15, eta = 0.03, gam = 0.02, theta = 0.5, seed = 1)
ok("sdbsim", n = 5, steps = 4, mode = "pde", eps = 2, dt = 0.05, rho = matrix(0.07, 5, 5), seed = 1)
bad("sdbsim", n = 2, steps = 1, seed = 1)
bad("sdbsim", n = 6, steps = 1e9, seed = 1)
ok("sdbthr", a0 = 1, omega = 1, eps = 2, dif = 1, gam = 1, eta = 0.01)
ok("sdbthr", a0 = 1, omega = 1, eps = 0, dif = 1, gam = 1, eta = 0.01, z = 2, k = c(0.5, 1, 2))
bad("sdbthr", a0 = 0, omega = 1, eps = 0, dif = 1, gam = 1, eta = 0.01)
# a background rate and three bursts, each opened by its largest event: a series the model fits
# (events spread evenly have no aftershocks, and the fit then runs to its last step without settling)
set.seed(37)
et <- sort(round(c(runif(10, 0, 100), 20 + rexp(10, 1.5), 55 + rexp(10, 1.5), 80 + rexp(8, 1.5)), 3))
et <- et[et < 100]
em <- round(2 + (seq_along(et) %% 5) / 10, 1)
em[c(which(et >= 20)[1], which(et >= 55)[1], which(et >= 80)[1])] <- c(3.8, 4, 3.6)
# one BFGS step from a given start: the same arithmetic on every platform. A whole fit of this
# model is not: its likelihood has long flat ridges in k, c and p, and the point where the search
# stops moves with the rounding of each platform (the fits themselves are tested in R)
ok("etasf", times = et, hor = 100, start = c(0.2, 0.5, 0, 1, 1.5), maxit = 1)
ok("etasf", times = et, hor = 100, mag = em, m0 = 2, start = c(0.2, 0.5, 1, 1, 1.5), maxit = 1)
bad("etasf", times = c(1, 2), hor = 10)
mt <- sort(round(runif(30, 0, 100), 3))
ok("mvhwk", times = mt, type = rep(c("a", "b"), 15), hor = 100)
ok("mvhwk", times = mt, type = rep(c("a", "b"), 15), hor = 100, beta = 1, maxit = 100)
bad("mvhwk", times = mt, type = rep("a", 30), hor = 100, start = c(1, 2))
st <- sort(round(runif(30, 0, 100), 3))
sx <- round(runif(30, 0, 10), 3)
sy <- round(runif(30, 0, 10), 3)
ok("sthwk", times = st, x = sx, y = sy, hor = 100, win = c(0, 10, 0, 10))
ok("sthwk", times = st, x = sx, y = sy, hor = 100, par = c(0.02, 0.3, 1, 0.5), at = data.frame(t = c(50, 60), x = 5, y = 5))
bad("sthwk", times = st, x = sx, y = sy, hor = 100, win = c(0, 1, 0, 1))

# Panels: difference in differences and the event study
dd <- expand.grid(year = 2015:2020, town = LETTERS[1:8])
di <- match(dd$town, LETTERS)
dfirst <- c(2018, 2018, 2018, 2019, 2019, NA, NA, NA)
dd$bylaw <- as.integer(!is.na(dfirst[di]) & dd$year >= dfirst[di])
dd$rate <- round(30 + di + 0.5 * (dd$year - 2015) - 4 * dd$bylaw + sin(seq_len(48)), 4)
dd$first <- dfirst[di]
# kept under its own name: dd is reused further down
ddb <- dd
ok("didfe", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw)
ok("didfe", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw, bacon = TRUE, loo = TRUE)
ok("didfe", y = round(dd$rate), unit = dd$town, time = dd$year, trt = dd$bylaw, fam = "pois", clus = rep(c("p", "q", "r", "s"), 12))
ok("didfe", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw, mtch = 1, level = 0.9)
ok("didfe", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw, mtch = 1e9, level = 0.9)
ok("didfe", y = round(0.5 * (rep(1:2, each = 10) == 1 & rep(1:10, 2) > 5) + sin(1:20) / 5, 4), unit = rep(c("a", "b"), each = 10), time = rep(1:10, 2), trt = as.numeric(rep(1:2, each = 10) == 1 & rep(1:10, 2) > 5))
bad("didfe", y = dd$rate, unit = dd$town, time = dd$year, trt = rep(0, 48))
ok("evtst", y = dd$rate, unit = dd$town, time = dd$year, first = dd$first, leads = 2, lags = 2)
bad("evtst", y = dd$rate, unit = dd$town, time = dd$year, first = dd$first, leads = 2, lags = 2, mbar = 0, draws = 1e9,
    seed = 1)
ok("evtst", y = dd$rate, unit = dd$town, time = dd$year, first = dd$first, leads = 2, lags = 2, mbar = c(0, 1), draws = 200,
   seed = 1, bin = FALSE, ma = 2)
bad("evtst", y = dd$rate, unit = dd$town, time = dd$year, first = rep(NA, 48))
bad("evtst", y = dd$rate, unit = dd$town, time = dd$year, first = dd$first, leads = 1e9)
ok("stgdid", y = dd$rate, unit = dd$town, time = dd$year, first = dd$first, reps = 19, seed = 1)
ok("stgdid", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw, mthd = "dcdh", reps = 0)
ok("stgdid", y = dd$rate, unit = dd$town, time = dd$year, first = dd$first, mthd = "wool", ctrl = "never", reps = 0)
bad("stgdid", y = dd$rate, unit = dd$town, time = dd$year)
dd2 <- dd
dd2$first[dd2$town %in% c("G", "H")] <- 2015
dd2$rate[dd2$town %in% c("G", "H")] <- dd2$rate[dd2$town %in% c("G", "H")] * 40
ok("stgdid", y = dd2$rate, unit = dd2$town, time = dd2$year, first = dd2$first, mthd = "wool", reps = 19, seed = 1)
sc <- expand.grid(year = 2010:2017, town = LETTERS[1:6])
si2 <- match(sc$town, LETTERS)
sc$first <- ifelse(sc$town == "A", 2015, NA)
sc$rate <- round(20 + si2 + (sc$year - 2010) * (0.2 + si2 / 20) + sin(seq_len(48)) - 3 * (sc$town == "A" & sc$year >= 2015), 4)
ok("synthc", y = sc$rate, unit = sc$town, time = sc$year, first = sc$first)
ok("synthc", y = sc$rate, unit = sc$town, time = sc$year, first = sc$first, plac = FALSE)
bad("synthc", y = sc$rate, unit = sc$town, time = sc$year, first = ifelse(si2 <= 2, 2015, NA))
ok("sdidx", y = sc$rate, unit = sc$town, time = sc$year, first = sc$first, reps = 20, seed = 1)
ok("sdidx", y = sc$rate, unit = sc$town, time = sc$year, first = ifelse(si2 <= 2, 2015, NA), level = 0.9)
bad("sdidx", y = sc$rate, unit = sc$town, time = sc$year, first = rep(NA, 48))
ok("wcbx", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw)
bad("wcbx", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw, reps = 1e9, seed = 1)
ok("wcbx", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw, mthd = "perm", reps = 99, seed = 1)
ok("wcbx", y = dd$rate, unit = dd$town, time = dd$year, mthd = "power", reps = 20, adopt = 2018, ntrt = 2, eff = c(0, 2, 5),
   seed = 1)
ok("wcbx", y = dd$rate, unit = dd$town, time = dd$year, trt = dd$bylaw, wtype = "webb", reps = 99, seed = 2)
bad("wcbx", y = dd$rate, unit = dd$town, time = dd$year)
set.seed(38)
ok("wystep", obs = c(2.5, 0.4, -2.1), null = matrix(round(rnorm(90), 3), ncol = 3))
bad("wystep", obs = c(1, 2), null = matrix(1, 2, 3))

# Covariate balance: effects
set.seed(39)
cx <- matrix(round(rnorm(80), 3), 40)
cd <- rbinom(40, 1, plogis(cx[, 1]))
cy <- round(2 * cd + cx[, 1] - cx[, 2] + rnorm(40), 3)
ok("cbatt", y = cy, d = cd, x = cx, reps = 19, seed = 1)
ok("cbatt", y = cy, d = cd, x = data.frame(a = cx[, 1], b = cx[, 2]), est = "ebal", tgt = "att", reps = 0)
ok("cbatt", y = cy, d = cd, x = cx, est = "psm", tgt = "att", calip = 0.5)
ok("cbatt", y = cy, d = cd, x = cx, est = "gcomp", reps = 0, level = 0.9)
bad("cbatt", y = cy, d = cd, x = cx, est = "ebal", tgt = "ate")
ok("cbatt", y = cy, d = cd, ps = plogis(cx[, 1] / 2), norm = FALSE, se = "if")
ok("cbatt", y = cy, d = cd, ps = plogis(cx[, 1] / 2), tgt = "att", se = "if")
ok("cbatt", y = cy, d = cd, w = ifelse(cd == 1, 2.5, 1.5), reps = 0)
ok("cbatt", y = cy, d = cd, ps = plogis(cx[, 1] / 2), est = "psm", tgt = "att", repl = TRUE, calsc = "logit", k = 2)
ok("cbatt", y = cy, d = cd, x = cx, est = "psm", tgt = "atc", calsc = "logit", calip = 0.2)
bad("cbatt", y = cy, d = cd, ps = plogis(cx[, 1] / 2), w = rep(2, length(cy)))
bad("cbatt", y = cy, d = cd, ps = plogis(cx[, 1] / 2), est = "gcomp")
bad("cbatt", y = cy, d = cd, ps = plogis(cx[, 1] / 2), est = "sub", se = "if")

# Surveys
set.seed(40)
sv <- data.frame(region = rep(c("north", "south"), each = 20), block = rep(1:8, each = 5),
                 victim = rbinom(40, 1, rep(c(0.2, 0.35), each = 20)), w = round(runif(40, 50, 150)))
ok("svymx", y = sv$victim, w = sv$w, strata = sv$region, psu = sv$block, stat = "prop")
ok("svymx", y = sv$victim, w = sv$w, strata = sv$region, psu = sv$block, stat = "prop", by = sv$region, ref = "south")
ok("svymx", y = sv$w, den = rep(2, 40), stat = "ratio", fpc = rep(1000, 40), level = 0.9)
bad("svymx", y = c(1, 2), stat = "prop")

# Learners: double machine learning and the super learner
set.seed(41)
lx <- matrix(round(rnorm(60 * 3), 3), 60)
ld <- round(lx[, 1] + rnorm(60), 3)
ly <- round(0.5 * ld + lx[, 1] - lx[, 2] + rnorm(60), 3)
lf <- sample(rep(1:3, length.out = 60))
ok("dmlx", y = ly, d = ld, x = lx, fold = lf, lrn = "glm", lrnd = "glm")
bad("dmlx", y = ly, d = ld, x = lx, fold = lf, lrn = "glm", lrnd = "glm", nlam = 1e9)
ok("dmlx", y = ly, d = ld, x = lx, fold = lf, lrn = "glm", lrnd = "lasso", score = "iv", nlam = 10)
ok("dmlx", y = ly, d = ld, x = lx, fold = cbind(lf, rev(lf)), lrn = "lasso", lrnd = "glm", nlam = 10)
bad("dmlx", y = ly, d = ld, x = lx, fold = rep(1, 60))
# given nuisances: no fold, no x, the arm means (no random draws here)
lb <- as.numeric(lx[, 1] > 0)
lp <- cbind(round(lx[, 2], 3), round(1 + lx[, 2], 3), round(plogis(lx[, 3]), 3))
ok("dmlx", y = ly, d = lb, model = "aipw", pred = lp, arm = TRUE)
ok("dmlx", y = ly, d = lb, model = "irm", score = "atte", pred = lp, arm = TRUE)
ok("dmlx", y = ly, d = lb, model = "tmle", pred = lp, arm = TRUE)
ok("dmlx", y = ly, d = lb, x = lx, model = "irm", fold = lf, pred = lp, arm = TRUE)
bad("dmlx", y = ly, d = lb, model = "plr", pred = lp[, 1:2], arm = TRUE)
ok("dmlx", y = ly, d = lb, x = lx, model = "aipw")
bad("dmlx", y = ly, d = lb, model = "aipw", fold = lf)
ok("suplrn", x = lx, y = ly, lrns = c("glm", "lasso"), nfold = 3, nlam = 10)
bad("suplrn", x = lx, y = ly, lrns = c("glm", "lasso"), nfold = 3, nlam = 1e9)
gd <- data.frame(y = rep(1:3, 10), a = round(lx[1:30, 1], 3), b = round(lx[1:30, 2], 3))
gd$s <- c("lo", "mid", "hi")[gd$y]
ok("gocoef", object = gologt(gd, "y", c("a", "b"), par = "b"))
ok("gocoef", object = gologt(gd, "y", c("a", "b")), v = "a")
bad("gocoef", object = gologt(gd, "y", "a"), v = "zz")
bad("gocoef", object = list(a = 1))
ok("gologt", data = gd, y = "y", x = c("a", "b"))
ok("gologt", data = gd, y = "y", x = c("a", "b"), par = "b", level = 0.9)
ok("gologt", data = gd, y = "s", x = "a", lev = c("lo", "mid", "hi"))
bad("gologt", data = gd, y = "s", x = "a")
bad("gologt", data = gd, y = "y", x = "a", par = "b")
ok("gologt", data = gd, y = "y", x = c("a", "b"), fam = "acat")
ok("gologt", data = gd, y = "y", x = c("a", "b"), par = "b", fam = "acat", level = 0.9)
ok("gocoef", object = gologt(gd, "y", c("a", "b"), fam = "acat"), v = "a")
bad("gologt", data = gd, y = "y", x = "a", fam = "probit")
# adjacent-category, ordinal draws and predicted shares (R/lan.R)
ok("acatlg", data = gd, y = "y", x = c("a", "b"))
ok("acatlg", data = gd, y = "y", x = c("a", "b"), par = "b", level = 0.9)
ok("acatlg", data = gd, y = "s", x = "a", lev = c("lo", "mid", "hi"), maxit = 2)
bad("acatlg", data = gd, y = "s", x = "a")
bad("acatlg", data = gd, y = "y", x = "a", maxit = 0)
bad("acatlg", data = data.frame(gd, a2 = 2 * gd$a), y = "y", x = c("a", "a2"))
ok("goprob", fit = acatlg(gd, "y", c("a", "b"), par = "b"), at = data.frame(a = c(0, 1, 0), b = c(0, 0, 1)))
ok("goprob", fit = gologt(gd, "y", c("a", "b")), at = data.frame(a = c(0, 1), b = 0), ref = 2, level = 0.9)
ok("goprob", fit = acatlg(gd, "y", "a"), at = data.frame(a = c(-1, 1)), nsim = 50, seed = 3)
ok("goprob", fit = bayord(gd, "y", "a", chains = 2, iter = 20, warm = 5, seed = 1, keep = TRUE), at = data.frame(a = c(0, 1)))
ok("goprob", fit = lgtreg(lx[1:30, 1:2], as.numeric(gd$y > 1)), at = data.frame(x1 = c(0, 1), x2 = 0), x = lx[1:30, 1:2])
bad("goprob", fit = acatlg(gd, "y", "a"), at = data.frame(b = 1))
bad("goprob", fit = acatlg(gd, "y", "a"), at = data.frame(a = 0:1), nsim = 1)
bad("goprob", fit = lgtreg(lx[1:30, 1:2], as.numeric(gd$y > 1)), at = data.frame(x1 = 0, x2 = 0))
ok("bayord", data = gd, y = "y", x = c("a", "b"), par = "b", chains = 2, iter = 20, warm = 5, seed = 1)
ok("bayord", data = gd, y = "y", x = "a", fam = "cum", psd = Inf, chains = 1, iter = 21, warm = 3, seed = 2, keep = TRUE)
ok("bayord", data = gd, y = "s", x = "a", lev = c("lo", "mid", "hi"), psd = 0.5, chains = 3, iter = 8, warm = 0, seed = 9, level = 0.8)
bad("bayord", data = gd, y = "y", x = "a", fam = "probit", seed = 1)
bad("bayord", data = gd, y = "y", x = "a", psd = 0, seed = 1)
bad("bayord", data = gd, y = "y", x = "a", iter = 3, seed = 1)

ud <- as.numeric(lx[, 1] + lx[, 2] * lx[, 3] > 0)
ok("ulcate", y = ly, d = ud, x = lx, fold = lf, lrn = "glm", lrnd = "glm")
ok("ulcate", y = ly, d = ud, x = lx, fold = lf, lrn = "glm", lrnd = "lasso", lrnt = "lasso", nlam = 10,
   clip = 0.05)
ok("ulcate", y = ly, d = ud, x = lx, fold = lf, pred = cbind(ly / 2, 0.5))
bad("ulcate", y = ly, d = ud, x = lx, fold = lf, clip = 0.5)
ok("xpshap", x = lx, f = "glm", newx = lx[1:2, ], y = ly, nsamp = 3, lctl = list(nfold = 2))
ok("xpshap", x = lx, f = "glm", y = ly, nsamp = 2, seed = 5, lctl = list(nfold = 2))
bad("xpshap", x = lx, f = "glm", y = ly, nsamp = 0)
ok("xpale", x = lx, f = "glm", v = 3, y = ly, nbin = 4, lctl = list(nfold = 2))
ok("xpale", x = round(lx, 1), f = "glm", v = "x2", y = ly, lctl = list(nfold = 2))
bad("xpale", x = lx, f = "glm", v = 1, y = ly, nbin = 0)
ok("xpcp", x = lx, f = "glm", v = 1, newx = lx[2:3, ], y = ly, grid = c(-1, 0, 1), lctl = list(nfold = 2))
ok("xpcp", x = lx, f = "glm", v = 2, y = ly, grid = 3, gtype = "quant", lctl = list(nfold = 2))
bad("xpcp", x = lx, f = "glm", v = 1, newx = lx[, 1:2], y = ly)
ok("xppdp", x = lx, f = "glm", v = 2, y = ly, grid = 3, lctl = list(nfold = 2))
ok("xppdp", x = lx, f = "glm", v = "x1", y = ly, grid = 4, gtype = "quant", lctl = list(nfold = 2))
ok("xppdp", x = lx, f = "glm", v = 3, y = ly, grid = c(1, -1, 0), lctl = list(nfold = 2))
bad("xppdp", x = lx, f = "glm", v = 4, y = ly)
bad("xppdp", x = lx, f = "glm", v = 1, y = ly, grid = 1)
ok("xpimp", x = lx, f = "glm", y = ly, nrep = 2, lctl = list(nfold = 2))
ok("xpimp", x = lx[1:12, ], f = c("glm", "forest"), y = ly[1:12], nrep = 1, loss = "ae", ratio = TRUE,
   seed = 4, lctl = list(nfold = 2, ntree = 5))
bad("xpimp", x = lx, f = "glm", y = ly, nrep = 0)
bad("xpimp", x = lx, f = "zzz", y = ly)
bad("xpimp", x = lx, f = c("glm", "glm"), y = ly)
bad("xpimp", x = lx, f = "glm", y = ly, lctl = list(trees = 5))
ok("suplrn", x = lx, y = as.integer(ly > 0), fam = "binomial", lrns = c("glm", "forest"), fold = lf, ntree = 20, newx = lx[1:3, ],
   seed = 2)
bad("suplrn", x = lx, y = ly, lrns = c("glm", "glm"))

# Spatial methods
set.seed(42)
sp <- cbind(x = round(runif(40, 0, 2000)), y = round(runif(40, 0, 2000)))
ok("knxnr", x = sp, t = round(runif(40, 0, 365)), ds = c(200, 400), dt = c(14, 28), nsim = 19, seed = 2)
ok("knxnr", x = sp, t = round(runif(40, 0, 365)), ds = 300, dt = 30, nsim = 0)
bad("knxnr", x = sp[1:2, ], t = c(1, 2), ds = 1, dt = 1)
ok("knxnr", x = sp, t = 1:40, ds = 5e-324, dt = 30, nsim = 0)
kp <- cbind(x = round(c(rnorm(15, 2, 0.5), runif(10, 0, 6)), 3), y = round(c(rnorm(15, 3, 0.5), runif(10, 0, 6)), 3))
ok("kdsurf", x = kp, win = c(0, 6, 0, 6), nx = 5, edge = "uniform")
ok("kdsurf", x = kp, h = 0.4, at = "points")
ok("kdsurf", x = kp, h = c(0.5, 0.7), at = cbind(c(1, 2), c(3, 4)), w = rep(c(1, 2), length.out = 25))
bad("kdsurf", x = kp, edge = "diggle")
dp <- rbind(cbind(x = round(rnorm(10, 0, 0.2), 3), y = round(rnorm(10, 0, 0.2), 3)),
            cbind(x = round(rnorm(10, 3, 0.2), 3), y = round(rnorm(10, 1, 0.2), 3)), cbind(x = c(-2, 5), y = c(3, -2)))
ok("dbscn", x = dp, eps = 0.3, minpts = 4)
ok("dbscn", x = dp, eps = 0.5, minpts = 3, border = FALSE)
bad("dbscn", x = dp, eps = 0)
ok("dbscn", x = dp, eps = 5e-324, minpts = 2)
hp <- cbind(x = round(c(rnorm(20, 2, 0.3), runif(20, 0, 10)), 3), y = round(c(rnorm(20, 2, 0.3), runif(20, 0, 10)), 3))
ok("hsper", x = hp, prd = rep(2021:2024, length.out = 40), cell = 1, top = 0.1)
ok("hsper", x = hp, prd = rep(1:2, 20), cell = 2, org = c(-1, -1))
bad("hsper", x = hp, prd = rep(1:2, 20), cell = 1, top = 2)
ok("ebshr", y = c(40, 12, 9, 25, 7, 31, 5, 18))
ok("ebshr", y = c(40, 12, 9, 25, 7, 31, 5, 18), v = 10, w = c(1, 2, 1, 2, 1, 2, 1, 2), b = 0.5)
bad("ebshr", y = c(-5, -3))
kt <- c(sample(0:99, 30, TRUE), sample(40:44, 10, TRUE))
kq <- cbind(x = round(c(runif(30, 0, 20), rnorm(10, 5, 0.3)), 3), y = round(c(runif(30, 0, 20), rnorm(10, 15, 0.3)), 3))
ok("kscan", x = kq, t = kt, r = c(1, 3), tw = c(5, 20), top = 2, nsim = 19, seed = 1)
ok("kscan", x = kq, t = kt, r = 2, tw = 10, nsim = 0, minc = 3)
bad("kscan", x = kq[1:2, ], t = c(1, 2), r = 1, tw = 1)
gp <- cbind(x = round(runif(20), 3), y = round(runif(20), 3))
gw <- spwt(gp, k = 3)
ok("gmoran", x = round(gp[, 1] + rnorm(20, sd = 0.2), 3), w = gw, nsim = 19, seed = 1)
ok("gmoran", x = data.frame(y1 = rpois(20, 3), y2 = rpois(20, 3 + 4 * gp[, 1])), w = gw)
bad("gmoran", x = c(1, 2, 3), w = gw)
ok("bvmor", x = round(gp[, 1] + rnorm(20, sd = 0.3), 3), y = round(gp[, 1] + rnorm(20, sd = 0.3), 3), w = gw, nsim = 19, seed = 1)
ok("bvmor", x = round(gp[, 2], 3), y = round(gp[, 1], 3), w = gw, nsim = 0)
bad("bvmor", x = rep(1, 20), y = gp[, 1], w = gw, nsim = 0)
sW <- matrix(0, 20, 20)
sW[cbind(gw$i, gw$j)] <- gw$w
sxv <- round(rnorm(20), 3)
syv <- round(as.vector(solve(diag(20) - 0.4 * sW, 1 + 2 * sxv + rnorm(20))), 3)
ok("sarml", y = syv, x = sxv, w = gw)
ok("sarml", y = syv, x = data.frame(a = sxv, b = round(gp[, 1], 3)), w = gw, model = "sac", durbin = TRUE)
ok("sarml", y = syv, x = sxv, w = sW, method = "2sls")
bad("sarml", y = syv[1:3], x = sxv[1:3], w = gw)
ok("spill", w = gw, rho = 0.4, b = c(gent = 0.1), th = 0.3)
ok("spill", fit = sarml(syv, sxv, gw))
bad("spill", w = gw, rho = 0.4)
# Lagrange multiplier tests of spatial dependence (R/lan.R)
# their own draws, so that the cases after them keep theirs
rsv <- .Random.seed
set.seed(77)
lsy <- round(1 + 2 * gp[, 1] + rnorm(20, sd = 0.3), 3)
lsx <- round(rnorm(20), 3)
assign(".Random.seed", rsv, envir = globalenv())
ok("lmspd", y = lsy, x = lsx, w = gw)
ok("lmspd", y = lsy, x = data.frame(a = lsx, b = round(gp[, 2], 3)), w = gw)
ok("lmspd", y = lsy, x = cbind(1, lsx), w = gw, int = FALSE)
ok("lmspd", y = lsy, x = lsx, w = sW)
bad("lmspd", y = lsy[-1], x = lsx, w = gw)
bad("lmspd", y = lsy, x = cbind(lsx, 2 * lsx), w = gw)
bad("lmspd", y = lsy, x = lsx, w = gw, int = 2)
bad("lmspd", y = 1 + 2 * lsx, x = lsx, w = gw)
ck <- cbind(x = round(runif(30), 3), y = round(runif(30), 3))
cm <- ifelse(ck[, 1] < 0.5, "burglary", "robbery")
ok("crossk", x = ck, marks = cm, i = "burglary", j = "robbery", win = c(0, 1, 0, 1), r = c(0.05, 0.1, 0.2))
ok("crossk", x = ck, marks = cm, i = 1, j = 2, win = c(0, 1, 0, 1), r = c(0.1, 0.2), sigma = 0.1, nsim = 9, seed = 1)
bad("crossk", x = ck, marks = cm, i = "theft", j = "robbery", win = c(0, 1, 0, 1), r = 0.1)
qp <- cbind(x = round(runif(30, 0, 2), 3), y = round(runif(30), 3))
ok("qdrtst", x = qp, win = c(0, 2, 0, 1), nx = 4, ny = 2)
ok("qdrtst", x = qp, win = c(0, 2, 0, 1), nx = 3)
bad("qdrtst", x = qp, win = c(0, 2, 0, 1), nx = 1, ny = 1)
ok("morsta", counts = c(3, 0, 7, 12, 1, 4, 0, 9))
ok("morsta", counts = rbind(c(3, 0), c(7, 12)), crit = 0.1)
bad("morsta", counts = c(1, 0))
dx <- cbind(a = c(90, 80, 10, 5, 50), b = c(10, 20, 85, 95, 50))
ok("dissix", x = unname(dx))
ok("dissix", x = data.frame(dx), delta = 0.2, w = spwt(nb = list(2, c(1, 3), c(2, 4), c(3, 5), 4), type = "contig"))
bad("dissix", x = cbind(c(1, 2)))
sq <- function(x0, id) data.frame(x = x0 + c(0, 1, 1, 0), y = c(0, 0, 1, 1), id = id)
pp2 <- rbind(sq(0, "A"), sq(1, "B"), sq(2, "C"))
ok("pinpl", x = cbind(c(0.5, 1.5, 2.5, 4), c(0.5, 0.5, 0.2, 0.5)), poly = pp2)
ok("pinpl", x = cbind(c(0.5, 1.5, 0.2), c(0.5, 0.5, 0.9)), poly = pp2, pop = c(100, 200, 300))
bad("pinpl", x = cbind(0.5, 0.5), poly = list(a = 1))
ok("arwt", x = c(a = 120, b = 40, c = 60, d = 100), from = c("a", "b", "c", "d", "d"), to = c("N1", "N1", "N2", "N2", "N3"),
   area = c(1, 1, 1, 7, 3), top = 1)
ok("arwt", x = c(5, 6), id = c("p", "q"), from = c("p", "q"), to = c("Z", "Z"))
bad("arwt", x = c(1, 2), from = "a", to = "b")
set.seed(43)
bp <- cbind(x = round(runif(30, 0, 5000)), y = round(runif(30, 0, 5000)))
ok("bufas", x = bp, site = cbind(c(1000, 3500), c(1200, 3000)), comp = cbind(c(2500, 4500), c(500, 4000)), r = 600)
ok("bufas", x = bp, site = cbind(1000, 1200), comp = cbind(2500, 500), r = 900, buf = 1000)
bad("bufas", x = bp, site = cbind(1000, 1200), comp = cbind(2500, 500), r = 0)

# clprep(): one case for every preset, on a table of eight rows made from
# the preset's own rows (the labels its recodes name, numbers where it
# reads numbers, one missing value), then presets of one's own for the
# recipes and recodes the shipped presets do not use, and the refusals
pt <- clprep()
tb <- utils::read.delim(system.file("presets", "presets.tsv", package = "crimlab"),
                        colClasses = "character", na.strings = character(0), quote = "")
made <- list(long = c("count", "with"), acvm = c("ac", "vm", "hiac"), pyr = c("np", "nreg", "ac"),
             acnv = c("acn", "vmany", "hiacn"), pairb = c("tb", "yb"), pairc = c("tc", "yc"),
             gent = "gent", pop = "pop")
otc <- c("UniqueIndividual_ID", "EndFiscalYear", "Region_AtTimeOfPlacement",
         "Region_MostRecentPlacement", "MentalHealth_Alert", "SuicideRisk_Alert", "SuicideWatch_Alert")
cap1 <- function(s) paste0(toupper(substr(s, 1L, 1L)), substring(s, 2L))
fixed <- list(
  UniqueIndividual_ID = c(101, 101, 102, 101, 103, 102, 101, 103),
  EndFiscalYear = c(2020, 2020, 2020, 2021, 2021, 2020, 2020, 2021),
  Region_AtTimeOfPlacement = c("East", "East", "North", "West", "East", "North", "Central", "West"),
  Region_MostRecentPlacement = c("East", "West", "North", "West", "Central", "North", "Central", "East"),
  MentalHealth_Alert = c("Yes", "No", "yes", "No", "Y", "no", "TRUE", "No"),
  SuicideRisk_Alert = c("No", "Yes", "no", "No", "Yes", "no", "1", "No"),
  SuicideWatch_Alert = c("No", "No", "Yes", "No", "yes", "No", "No", "Yes"),
  Gender = c("Female", "Male", "Male", "Female", "Male", "Female", "Male", "Male"),
  gender = c("female", "male", "male", "female", "male", "female", "male", "male"),
  Age_Category = c("18 to 49", "50 and over", "18 to 49", "18 to 49", "50 and over", "18 to 49",
                   "50 and over", "18 to 49"),
  Number_Of_Placements = c(1, 2, 3, 1, 2, 1, 4, 1),
  Measure = c("Median", "Median", "Max", "Median", "Max", "Median", "Median", "Max"),
  alc13a = c(2, 5, 997, 3, 4, 998, 1, 6)
)
num8 <- c(12, 30, 8, 25, 14, 41, 9, 22)
synv <- function(col, rec) {
  if (!is.null(fixed[[col]])) return(fixed[[col]])
  map <- rec[!rec %in% c("", "fac", "num", "pct", "one", "flag", "dum") & !startsWith(rec, "sub:") &
               !startsWith(rec, "const:") & !startsWith(rec, "num:")]
  if (length(map)) {
    rules <- unlist(strsplit(map, ";", fixed = TRUE))
    keys <- vapply(strsplit(rules, "=", fixed = TRUE), `[`, "", 1L)
    other <- all(grepl("(^|;)\\*=", map))
    keys <- keys[keys != "*"]
    labs <- unlist(strsplit(keys, "|", fixed = TRUE))
    labs <- ifelse(startsWith(labs, "has:"), paste("with", substring(labs, 5L)), labs)
    labs <- cap1(unique(c(labs, if (other) "other")))
    return(rep(labs, length.out = 8L))
  }
  if (any(startsWith(rec, "sub:"))) {
    return(rep(c("2019-04-01", "2020-03-15", "2021-11-30"), length.out = 8L))
  }
  if (any(rec == "flag")) return(c("Yes", "no", "TRUE", "0", "y", "No", "t", "no"))
  if (any(rec %in% c("fac", "dum")) && !any(rec %in% c("", "num", "pct"))) {
    return(rep(c("North", "East", "West"), length.out = 8L))
  }
  num8
}
syn <- function(r) {
  rec <- r$arg == "recipe"
  out <- unique(unlist(made[r$column[rec]]))
  need <- character(0)
  for (i in which(rec)) {
    a <- r$recode[i]
    need <- c(need, switch(r$column[i],
      long = strsplit(a, ",", fixed = TRUE)[[1L]],
      keep = strsplit(a, ",", fixed = TRUE)[[1L]],
      acvm = , acnv = c(otc, "Gender", "Age_Category"),
      pyr = otc,
      pairb = c(otc[-(3:4)], "Number_Of_Placements"),
      pairc = c(otc[3:4], "NumberConsecutiveDays_Segregation"),
      pop = strsplit(a, ";", fixed = TRUE)[[1L]][1:2],
      gent = strsplit(a, ",", fixed = TRUE)[[1L]][1:4]))
  }
  fc <- as.character(unlist(strsplit(r$filter[nzchar(r$filter)], ";", fixed = TRUE)))
  fc <- vapply(strsplit(fc, "=", fixed = TRUE), `[`, "", 1L)
  cols <- unique(c(need, setdiff(c(r$column[!rec & nzchar(r$column)], fc), out)))
  d <- as.data.frame(lapply(stats::setNames(cols, cols), function(k) {
    synv(k, r$recode[!rec & r$column == k])
  }), check.names = FALSE)
  d[3L, cols[1L]] <- NA
  d
}
for (p in pt$preset) ok("clprep", data = syn(tb[tb$preset == p, ]), preset = p)
ok("clprep")
g6 <- data.frame(inc = c(10, 30, 12, 50, 9, 20), rent = c(5, 9, 4, 12, 6, 5),
                 colg = c(0.3, 0.1, 0.5, 0.2, 0.6, 0.1), rentg = c(0.2, 0.4, 0.5, 0.1, 0.3, NA),
                 y = c(3, 1, 4, 1, 5, 9))
ok("clprep", data = g6, preset = data.frame(
  preset = "mine", generic = "cntreg", arg = c("recipe", "y", "grp"),
  column = c("gent", "y", "gent"), recode = c("inc,rent,colg,rentg", "", "fac")))
ok("clprep", data = g6, preset = data.frame(
  preset = "mine", generic = "cntreg", arg = c("recipe", "y", "grp"),
  column = c("gent", "y", "gent"), recode = c("inc,rent,colg,rentg,0.4,0.5", "", "")))
ok("clprep", data = data.frame(a = c("x", "1", "2.5"), b = c(4, 5, 6), w = c("2020-01-02", "2021-05-06", NA)),
   preset = data.frame(preset = "mine", generic = "grprr", arg = c("x", "pop", "lv", "k", "yr", "yr"),
                       column = c("a", "b", "", "", "w", "b"),
                       recode = c("num", "pct", "const:TRUE", "const:per", "sub:3,4", "const:2.5"),
                       units = c("", "people", "", "", "", ""), note = c("first", "", "", "", "", "second")))
ok("clprep", data = data.frame(a = c(1, 2), b = c(3, 4), k = c("p", "q")),
   preset = data.frame(preset = "mine", generic = "cntreg", arg = c("recipe", "y", "grp", "adj"),
                       column = c("long", "count", "with", "k"), recode = c("a,b", "", "", "dum")))
ok("clprep", data = data.frame(n = c(100, 30), r = c("50", "x"), z = c(" A ", "b")),
   preset = data.frame(preset = "mine", generic = "grprr", arg = c("recipe", "x", "g", "h"),
                       column = c("pop", "pop", "z", "z"),
                       recode = c("n;r;1000", "", "a=1;has:b=2", "has:=7"), filter = c("", "", "", "")))
bad("clprep", data = data.frame(a = 1))
bad("clprep", data = data.frame(a = 1), preset = c("a", "b"))
bad("clprep", data = data.frame(a = 1), preset = "no-such-preset")
bad("clprep", data = list(1, 2), preset = "otis-c01-cnt")
bad("clprep", data = data.frame(a = 1), preset = "otis-c01-cnt")
bad("clprep", data = data.frame(s = c("x", "y")),
    preset = data.frame(preset = "m", generic = "g", arg = "a", column = "s", recode = "x=1"))
bad("clprep", data = data.frame(s = 1),
    preset = data.frame(preset = "m", generic = "g", arg = "recipe", column = "melt"))
bad("clprep", data = data.frame(s = 1), preset = data.frame(preset = "m", generic = "g"))
bad("clprep", data = data.frame(s = 1), preset = data.frame(preset = c("m", "n"), generic = "g", arg = "a"))
bad("clprep", data = data.frame(s = 1),
    preset = data.frame(preset = "m", generic = "g", arg = "recipe", column = "keep", recode = "s,t"))

# Pedigree likelihood ratios
tri <- data.frame(id = c("AF", "M", "C"), fid = c(NA, NA, "AF"), mid = c(NA, NA, "M"))
tra <- data.frame(id = c("AF", "M", "C", "X"), fid = c(NA, NA, "X", NA), mid = c(NA, NA, "M", NA))
tg <- data.frame(id = rep(c("AF", "M", "C"), 2), locus = rep(c("D3", "vWA"), each = 3),
                 a1 = c(14, 15, 15, 16, 17, 17), a2 = c(16, 17, 16, 18, 17, 19))
tf <- data.frame(locus = rep(c("D3", "vWA"), c(4, 4)), allele = c(14, 15, 16, 17, 16, 17, 18, 19),
                 freq = c(0.1, 0.25, 0.25, 0.2, 0.2, 0.3, 0.2, 0.1))
ok("pedlr", ped = tri, geno = tg, freq = tf, alt = tra)
ok("pedlr", ped = tri, geno = tg, freq = tf, alt = tra, mut = "equal", rate = c(0.001, 0.003))
sb <- data.frame(id = c("f", "m", "a", "b"), fid = c(0, 0, "f", "f"), mid = c(0, 0, "m", "m"))
ok("pedlr", ped = sb, geno = data.frame(id = c("a", "b"), locus = "L", a1 = c(9, 11), a2 = c(12, 13)),
   freq = data.frame(locus = "L", allele = 9:13, freq = c(0.1, 0.2, 0.3, 0.25, 0.15)),
   mut = "step", rate = 0.005, range = 0.4)
bad("pedlr", ped = tri, geno = tg, freq = tf, mut = "stepwise")
bad("pedlr", ped = tri[2:3, ], geno = tg, freq = tf)
bad("pedlr", ped = tri, geno = tg, freq = tf, mut = "step")
# The continuous mixture model of peak heights
gp <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)), allele = c(14, 15, 16, 17, 16, 17, 18),
                 height = c(1210, 380, 1150, 420, 1400, 1960, 610))
gf <- data.frame(locus = rep(c("D3", "vWA"), c(5, 5)), allele = c(13, 14, 15, 16, 17, 15, 16, 17, 18, 19),
                 freq = c(0.05, 0.1, 0.25, 0.25, 0.2, 0.1, 0.2, 0.3, 0.2, 0.1),
                 size = c(110, 114, 118, 122, 126, 160, 164, 168, 172, 176))
gr <- data.frame(id = rep(c("V", "S"), each = 2), locus = rep(c("D3", "vWA"), 2),
                 a1 = c(14, 16, 15, 17), a2 = c(16, 17, 17, 18))
ok("gmixlr", peaks = gp, freq = gf, ref = gr, hp = c("V", "S"), nc = 2, hd = "V",
   par = c(mu = 1800, omega = 0.1, m1 = 0.73, m2 = 0.27))
ok("gmixlr", peaks = gp, freq = gf, ref = gr, hp = c("V", "S"), nc = 2, hd = "V", theta = 0.03,
   stut = TRUE, deg = TRUE, par = c(mu = 1900, omega = 0.12, beta = 0.9, xi = 0.05, m1 = 0.7, m2 = 0.3))
ok("gmixlr", peaks = gp[c(1, 3, 4, 5, 6), ], freq = gf, ref = gr, hp = "S", nc = 2, at = 100,
   pc = 0.1, lambda = 0.02, par = c(mu = 1500, omega = 0.2, m1 = 0.25, m2 = 0.75))
# no case without `par`: a free fit ends after a number of steps that
# differs between machines (9 on x86-64, 13 on arm64 for these data), and
# `iter` is part of the result; the fit is tested in the R package against
# EuroForMix (tests/testthat/test-gmixlr.R)
bad("gmixlr", peaks = gp, freq = gf, ref = gr, hp = "S", nc = 0)
bad("gmixlr", peaks = gp, freq = gf, ref = gr, hp = "W", nc = 2)
bad("gmixlr", peaks = gp, freq = gf[1:3], ref = gr, hp = "S", nc = 1, deg = TRUE)
# The CMPS score of bullet signatures
ca <- round(cumsum(sin(seq_len(400) / 3) + cos(seq_len(400) / 7)) + sin(seq_len(400) * 1.3), 4)
cb <- c(ca[26:400], rep(NA, 5)) + round(0.05 * cos(seq_len(380) * 2.1), 4)
ok("cmpsc", a = c(NA, NA, ca[-(1:2)]), b = cb)
ok("cmpsc", a = ca, b = cb, len = 40, npeaks = c(4, 2), tx = 10)
ok("cmpsc", a = ca, b = rev(cb), npeaks = 3)
ok("cmpsc", a = ca, b = cb, len = 40, full = TRUE)
bad("cmpsc", a = ca, b = cb, npeaks = c(1, 0))
bad("cmpsc", a = ca[1:20], b = cb)


# Discrimination in searches
tsd <- data.frame(
  grp = rep(c("a", "b"), 4), area = rep(1:4, each = 2),
  stops = c(1200, 800, 900, 1100, 1500, 700, 1000, 1000),
  srch = c(60, 70, 50, 95, 80, 66, 52, 90),
  hits = c(24, 18, 19, 25, 30, 17, 21, 24)
)
ok("thrtst", stops = c(100, 100, 80), srch = c(20, 40, 16), hits = c(8, 10, 4), grp = c("a", "b", "c"), ref = "b")
ok("thrtst", stops = tsd$stops, srch = tsd$srch, hits = tsd$hits, grp = tsd$grp, area = tsd$area, maxit = 1)
ok("thrtst", stops = c(100, 100, 100, 100), srch = c(10, 20, 30, 10), hits = c(5, 5, 5, 5), grp = c(1, 1, 2, 2),
   off = c("x", "y", "x", "y"), level = 0.9)
ok("thrtst", stops = rep(600, 9), srch = c(72, 48, 60, 60, 72, 48, 48, 60, 72), hits = rep(c(36, 24, 30), 3),
   grp = rep(1:3, each = 3), off = rep(c("a", "b", "c"), 3), rank = "joint")
bad("thrtst", stops = c(10, 10), srch = c(11, 1), hits = c(1, 1), grp = c(1, 2))
tbd <- expand.grid(g = c("a", "b", "c"), a = 1:5, stringsAsFactors = FALSE)
tbs <- c(60, 50, 40, 55, 45)[tbd$a]
tbk <- c(12, 9, 8, 11, 7)[tbd$a]
tbh <- c(5, 3, 3, 4, 2)[tbd$a]

# Internal benchmarking of officers
set.seed(5)
ibo <- rep(c("a", "b", "c"), each = 10)
ibx <- rbinom(30, 1, ifelse(ibo == "a", 0.7, 0.3))
iby <- c(1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0)
ok("ibench", y = iby, off = ibo, x = data.frame(night = ibx), minn = 5)
ok("ibench", y = iby, off = ibo, x = data.frame(night = ibx), minn = 5, dr = TRUE)
bad("ibench", y = iby, off = ibo, minn = 5, local = TRUE)
ok("ibench", y = c(1, 0, 1, 1, 0, 0, 1, 0, 1), off = c("a", "a", "a", "a", "b", "b", "b", "b", "c"), minn = 2,
   fdr = 0.1)
ok("ibench", y = rep(c(1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0), 6), off = rep(c("a", "b", "c", "d", "e", "f"), each = 12), x = cbind(p2 = rep(c(0, 0, 1, 1, 0, 0), each = 12), p3 = rep(c(0, 0, 0, 0, 1, 1), each = 12)), minn = 5)
bad("ibench", y = c(1, 0), off = c("a", "a"))

# Eyewitness lineups
set.seed(3)
ltp <- rep(0:1, each = 20)
lpr <- rep(c("sim", "seq"), 20)
lpk <- ifelse(ltp == 1, sample(c("suspect", "filler", "none"), 40, TRUE, c(0.5, 0.15, 0.35)),
              sample(c("suspect", "filler", "none"), 40, TRUE, c(0.15, 0.3, 0.55)))
lcf <- ifelse(lpk == "none", NA, sample(1:5, 40, TRUE))
ok("lnroc", tp = ltp, pick = lpk, conf = lcf, proc = lpr)
ok("lnroc", tp = ltp, pick = lpk, conf = lcf, proc = lpr, far = 0.1, nboot = 20, seed = 1, level = 0.9)
ok("lnroc", tp = c(1, 1, 1, 1, 0, 0, 0, 0), pick = c("suspect", "suspect", "filler", "none", "suspect", "filler",
   "none", "none"), conf = c(3, 1, 2, NA, 2, 3, NA, NA), size = 3)
bad("lnroc", tp = c(1, 0), pick = c("suspect", "guess"), conf = c(1, 1))
ok("lnsize", choice = c(rep(3, 15), rep(1, 5), rep(2, 6), rep(4, 4), rep(5, 7), rep(6, 3)), k = 6, susp = 3)
ok("lnsize", choice = c(1, 1, 1, 2, 3, 3), level = 0.9)
bad("lnsize", choice = c(1, 1, 1, 2, 3, 3), k = 1e9)
ok("lnsize", choice = c(0, 2, 2, 2, 3, 3, 4), k = 4, susp = 2)
ok("lnroc", tp = ltp, pick = lpk, conf = lcf, proc = lpr, far = 0.5)
ok("lnroc", tp = ltp, pick = lpk, conf = lcf, proc = lpr, prev = 0.3)
bad("lnroc", tp = ltp, pick = lpk, conf = lcf, prev = 1)
bad("lnsize", choice = c(1, 7), k = 6)

# Repeat victimisation
ok("rptvic", id = c(1, 2, 1, 3, 1, 2), t = c(1, 5, 4, 9, 20, 6), pop = 10, brk = c(0, 7, 30))
ok("rptvic", id = c("a", "b", "a", "c", "c", "c", "d"))
ok("rptvic", id = c("a", "b", "a", "b"), t = c(3, 1, 10, 2))
bad("rptvic", id = c("a", "b"), pop = 1)

# The weighted displacement quotient
ok("wdqx", a = c(100, 60), b = c(50, 40), c = c(200, 180))
ok("wdqx", a = c(10, 10), b = c(5, 9), c = c(10, 10))
ok("wdqx", a = c(207, 110), b = c(178, 157), c = c(308, 318))
bad("wdqx", a = c(1, 2), b = c(1, 2), c = c(0, 2))

# Prospective hot-spotting
set.seed(6)
php <- cbind(x = round(runif(40, 0, 500)), y = round(runif(40, 0, 400)))
phd <- sample(1:60, 40, TRUE)
ok("prohs", x = php, t = phd, at = 45, win = c(0, 500, 0, 400), cell = 100, bw = 250, tw = 30, ahead = 14)
ok("prohs", x = cbind(c(0.5, 0.6, 1.6), c(0.5, 0.4, 0.5)), t = c(0, 8, 9), at = 7, win = c(0, 2, 0, 1), cell = 1,
   bw = 2, top = 0.5)
bad("prohs", x = cbind(c(1, 2), c(1, 2)), t = c(1, 2), at = 2, win = c(0, 5, 0, 5), cell = 1, top = 0)

# Crime linkage
lkx <- cbind(c(20, 20, 49, 7, -8, 26, -1, 4, 25, 55, 14, 29), c(45, 60, 41, 41, 21, 49, 28, 45, 46, 35, 22, 45))
lkt <- c(35, 59, 27, 70, 30, 26, 54, 30, 5, 18, 8, -6)
ok("lnkpr", x = lkx, t = lkt, series = c(1, 1, 1, 1, NA, 2, 2, 2, 3, 3, NA, 3))
ok("lnkpr", x = lkx, t = lkt, series = c("a", "a", "a", "a", NA, "b", "b", "b", "c", "c", NA, "c"),
   mo = cbind(c(1, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 1), c(0, 1, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0)))
bad("lnkpr", x = lkx[1:3, ], t = 1:3, series = c(1, 1, 1))

# The split-population model, from its fixed start (a few steps: the
# stopping point of a converged fit moves with rounding)
set.seed(10)
scx <- rbinom(30, 1, 0.4)
sct <- round(rweibull(30, 1.3, 30), 2)
sce <- as.numeric(sct < 40 & runif(30) < 0.7)
sct[sce == 0] <- pmax(sct[sce == 0], 40)
ok("spcure", time = sct, event = sce, x = data.frame(prior = scx), maxit = 3)
ok("spcure", time = sct, event = sce, dist = "lognormal", maxit = 3, level = 0.9)
ok("spcure", time = c(1, 2, 3, 4, 50, 60, 70, 80), event = c(1, 1, 1, 1, 0, 0, 0, 0), dist = "exp", maxit = 2)
bad("spcure", time = c(1, 2), event = c(1, 1))

# The age-period-cohort model
set.seed(11)
acy <- matrix(rpois(20, 50 * exp(seq(-0.5, 0.5, length.out = 20))), 5)
acp <- matrix(round(runif(20, 800, 1200)), 5)
ok("apcie", y = acy, expo = acp)
ok("apcie", y = matrix(c(5, 8, 3, 9, 12, 6, 4, 10, 7), 3), expo = matrix(100, 3, 3), level = 0.9)
bad("apcie", y = matrix(1, 2, 3), expo = matrix(1, 2, 3))

# The accuracy of a hot-spot map
ok("hsacc", pred = c(9, 8, 7, 6, 5, 4, 3, 2, 1, 0), obs = c(3, 0, 5, 1, 0, 0, 2, 9, 0, 0), top = c(0.2, 0.3),
   prev = c(4, 2, 2, 0, 0, 0, 1, 1, 0, 0))
ok("hsacc", pred = c(FALSE, TRUE, FALSE, FALSE), obs = c(1, 4, 0, 2), area = c(1, 2, 1, 1))
bad("hsacc", pred = c(1, 2), obs = c(0, 0))
ok("hsacc", pred = c(5, 5, 5, 5, 4, 3, 2, 1, 0, 0), obs = c(3, 0, 5, 1, 0, 0, 2, 9, 0, 0), top = 0.2, ties = "frac")
ok("hsacc", pred = c(5, 5, 5, 5, 4, 3, 2, 1, 0, 0), obs = c(3, 0, 5, 1, 0, 0, 2, 9, 0, 0), top = 0.2, ties = "out")
bad("hsacc", pred = c(1, 2), obs = c(1, 0), ties = "all")

# Bounds under monotone response and selection
ok("mtrbnd", y = c(1, 0, 0, 1, 1, 0, 1, 1), z = c(1, 1, 1, 2, 2, 2, 3, 3))
ok("mtrbnd", y = c(2, 5, 3, 9), z = c("a", "a", "b", "b"), ylo = 0, yhi = 10, w = c(1, 3, 1, 1), assume = "mtr")
ok("mtrbnd", y = c(1, 0, 0, 1, 1, 0), z = c(1, 1, 2, 2, 3, 3), assume = "mts")
bad("mtrbnd", y = c(0, 2), z = c(1, 2))

# Search theory for search and rescue
ok("ltrlrng", x = c(-3, -0.7, 0, 0.2, 0.5, 1, 2.5), W = 1.3)
ok("ltrlrng", x = c(-1, 0, 0.3, 2), W = 1, model = "mbeta", m = 0.4, navsd = 0.25)
ok("ltrlrng", x = c(0, 0.5, 1), W = 0.8, navsd = 0.3)
bad("ltrlrng", x = 1, W = -1)
bad("ltrlrng", x = 1, W = 1, model = "bogus")
ok("swpwdth", x = seq(-2, 2, by = 0.5), p = c(0, 0.1, 0.3, 0.8, 1, 0.8, 0.3, 0.1, 0))
bad("swpwdth", x = c(2, 1), p = c(0, 1))
ok("srchpod", coverage = c(0, 0.5, 1, 2), model = "invcube")
ok("srchpod", coverage = c(0.2, 0.9, 1.7), model = "mbeta", m = 0.5)
ok("srchpod", W = 0.5, effort = c(1, 2, 3), area = c(2, 2, 4))
bad("srchpod", coverage = 1, W = 0.6)
ok("pswppod", W = 1, S = 1.3, npts = 101, ntrk = 20)
ok("pswppod", W = 1, S = 0.6, model = "mbeta", m = 0.8, navsd = 0.25, npts = 51, ntrk = 10)
bad("pswppod", W = 1, S = 1, npts = 3.5)
ok("srchscs", poc = c(0.4, 0.3, 0.2, 0.05), pod = rbind(c(0.8, 0.5, 0, 0.3), c(0.2, 0.6, 0.9, 0.1)))
ok("srchscs", poc = 1, pod = 1)
cm <- datumpmap(seq(-2, 2), seq(-2, 2), sigma = 1.5)
ok("srchscs", poc = cm, pod = matrix(0.5, 4, 4))
bad("srchscs", poc = c(0.8, 0.8), pod = c(0.5, 0.5))
ok("datumpmap", xedg = seq(-2, 2), yedg = seq(-1, 2), sigma = 1.5, center = c(0.3, 0.2))
ok("datumpmap", xedg = c(-2, -0.5, 1, 3), yedg = c(-1, 0, 2), datum = "line", center = c(-1, -0.5),
   end = c(2, 1), nodes = 16)
ok("datumpmap", xedg = 0:4, yedg = 0:2, datum = "area", center = c(1, 0.5), end = c(3, 1.5))
ok("datumpmap", xedg = 0:4, yedg = c(-1.5, -0.5, 0.5, 1.5), datum = "corridor", center = c(0.5, 0), end = c(3, 0))
ok("datumpmap", xedg = 0:3, yedg = 0:2, datum = "general", wts = matrix(1:6, 2))
bad("datumpmap", xedg = 1:2, yedg = 1:2, datum = "line")
ok("optcrcsrch", sigma = 2, W = 1.5, effort = 30)
bad("optcrcsrch", sigma = 1, W = 1, effort = -1)
ok("opteffort", poc = c(0.5, 0.2, 0.1), area = c(1, 2, 0.5), W = 1, effort = 3)
ok("opteffort", poc = cm, W = 0.8, effort = 6)
bad("opteffort", poc = c(0.5, 0.5), W = 1, effort = 1)
ok("optsqr", effort = c(4, 4, 8), E = 2)
ok("optsqr", effort = 4, model = "mbeta", m = 0.5)
bad("optsqr", effort = -1)
ok("srchfig")
ok("srchfig", fig = 5, num = 8)
bad("srchfig", fig = "9-9")

# Air pollution
arc <- rbind(c(300, 20, 0), c(1500, -40, 2), c(5000, 0, 10), c(-1, 0, 0))
ok("pgsig", x = c(50, 400, 3000), stab = "F", set = "urban")
bad("pgsig", x = 100, stab = "G")
ok("briggs", x = c(10, 500, 1e5), u = 4, diam = 1, exitvel = 12, stktmp = 420, ambtmp = 285)
ok("briggs", x = c(10, 1e5), u = 4, diam = 1, exitvel = 12, stktmp = 420, ambtmp = 285, stab = "F", dthdz = 0.01)
bad("briggs", x = 10, u = 4, diam = 1, exitvel = 12, stktmp = 155, ambtmp = 20)
ok("gplume", q = 10, u = 3, h = 50, rcpt = arc, stab = "A", set = "urban", mixh = 300, nimg = 2)
ok("gplume", q = 10, u = 3, h = 0, rcpt = c(800, 0, -1, 900, 5, 0))
bad("gplume", q = 10, u = 3, h = 0, rcpt = c(1, 2))
ok("gspuff", mass = 5, u = 2, h = 10, rcpt = arc, t = 300, stab = "B", mixh = 200)
ac0 <- matrix(0, 7, 6)
ac0[3, 3] <- 1
ac0[4, 4] <- 2
asrc <- matrix(0, 7, 6)
asrc[5, 3] <- 0.5
ok("advdif2d", c0 = ac0, u = 0.7, v = -0.4, kx = 0.2, ky = 0.1, dx = 1, dy = 1, dt = 0.5, nsteps = 6, source = asrc)
ok("advdif2d", c0 = ac0, u = 2, v = 1, kx = 0.5, ky = 0.5, dx = 1, dy = 1, dt = 1, nsteps = 3)
bad("advdif2d", c0 = ac0, u = 0, v = 0, kx = 0, ky = 0, dx = 1, dy = 1, dt = 1, nsteps = 1e9)
ok("lagrprt", n = 5, x0 = 1, y0 = 2, u = 0.8, v = 0.1, kx = 0.5, ky = 0.3, dt = 0.7, nsteps = 4, seed = 5,
   grid = c(-2, 6, -2, 6, 4, 4))
ok("lagrprt", n = 3, x0 = 0, y0 = 0, u = 1, v = 1, kx = 1, ky = 1, dt = 1, nsteps = 2, seed = -7)
bad("lagrprt", n = 0, x0 = 0, y0 = 0, u = 1, v = 1, kx = 1, ky = 1, dt = 1, nsteps = 1)
ok("plmfld", q = 100, u = 5, h = 50, x = c(100, 600, 2000), y = c(-100, 0, 100))
bad("plmfld", q = 100, u = 5, h = 50, x = c(3, 1), y = 0)
ok("crfpm25", expo = c(5, 12, 20))
ok("crfpm25", expo = 17, y = "stroke", refconc = 5)
bad("crfpm25", expo = 10, y = "nope")
ok("crfno2", expo = c(15, 40), y = "chiast")
ok("crfno2", expo = 33, betaper10 = -0.02)
bad("crfno2", expo = 20, y = "nope")
ok("attrfrac", rr = 1.08, expoprev = 0.7, rrlo = 1.06, rrup = 1.09)
bad("attrfrac", rr = 1.5, expoprev = 1.2)
ok("mortdisp", expdel = 5, pop = 2.8e6, brate = 0.0075, betaperunit = log(1.08) / 10)
ok("mortdisp", expdel = -3, pop = 1e5, brate = 5e-6, betaperunit = 0.01, rare = TRUE)
bad("mortdisp", expdel = 1, pop = 1, brate = 0.5, betaperunit = 0.001)
ok("polbrdn", expomean = 12, expoprev = 0.9, brate = 0.005, pop = 5e5, poll = "PM2.5", y = "ihd")
ok("polbrdn", expomean = 30, expoprev = 1, brate = 0.012, pop = 5e5, y = "chiast", refconc = 8)
bad("polbrdn", expomean = 4, expoprev = 1, brate = 0.008, pop = 1e6, poll = "O3")
ok("polbrdarea", areatab = data.frame(fsa = c("A", "B", "C"), exposure = c(18, 28, 9),
                                      population = c(60000, 40000, 5000), brate = c(0.008, 0.007, 0.01)))
bad("polbrdarea", areatab = data.frame(fsa = "A", exposure = 20, population = 1, brate = 800))
bad("polbrdarea", areatab = data.frame(fsa = c("A", "B"), exposure = c(NA, 18), population = c(4e4, 6e4),
                                       brate = 0.008))
bad("polbrdn", expomean = 25, expoprev = 1, brate = 0.008, pop = 1e6, poll = "PM2.5", y = "chiast")
ok("expconcidx", data = data.frame(h = c(30, 25, 25, 15, 10, 12), i = c(1, 2, 2, 3, 5, 4)), expo = "h",
   income = "i")
bad("expconcidx", data = data.frame(e = 1:2, i = 1), expo = "e", income = "i")

# One-pass summaries
skx <- c(3.5, -1, 2.25, 8, 1e8 + 0.5, 1e8 - 0.25, NA, 4, 0.125, 7)
ska <- smryupd(onlsmry(skx[1:4]), skx[5:7])
ok("onlsmry", x = skx[1:4])
ok("onlsmry")
bad("onlsmry", x = c("a", "b"))
ok("smryupd", acc = onlsmry(skx[1:4]), x = skx[5:7])
bad("smryupd", acc = list(), x = 1)
ok("smrymrg", a = ska, b = onlsmry(skx[8:10]))
ok("smrystat", acc = smrymrg(ska, onlsmry(skx[8:10])))
ok("smrystat", acc = onlsmry(c(1, 2)))
ok("rsvidx", n = 1000, k = 7, seed = 1)
ok("rsvidx", n = 50, k = 5, seed = 123456789)
bad("rsvidx", n = 10, k = -1)
ok("rsvsmp", x = letters, k = 4, seed = 2)
ok("dstnskch", x = c("a", "b", "c", "a", "1", 1, 2.5, NA), p = 4)
ok("dstnskch", x = c("d", "e"), p = 4, regstr = dstnskch(c("a", "b"), p = 4))
bad("dstnskch", x = 1, p = 3)
ok("dstncnt", regstr = dstnskch(as.character(1:3000), p = 6))
bad("dstncnt", regstr = c(1, 99))
ok("skchmrg", a = dstnskch(1:5, p = 4), b = dstnskch(6:9, p = 4))
bad("skchmrg", a = dstnskch(1:10, p = 4), b = dstnskch(1:10, p = 5))
# First Nations, Metis and Inuit health and wellbeing, published tables,
# the census profile and the Calls to Action (made-up numbers)
igd <- data.frame(g = c("First Nations", "Metis", "Total Indigenous", "Inuit", "Non-Indigenous"),
                  est = c(45.8, 52.8, 49, 47.8, 61.5), lo = c(43.9, 50.6, 47.5, 43.1, 61),
                  hi = c(47.7, 55, 50.5, 52.5, 62), q = c("", "", "", "E", ""))
ok("sctidy", x = data.frame(GEO = "Canada", VALUE = c("45.8", "12", "", "3"), STATUS = c("", "E", "x", "F")))
ok("sctidy", x = data.frame(GEO = "Canada", Coordinate = c("1.1", "1.2"), `Age (2):Total[1]` = c(10, 20),
                           Symbol = c("", "x"), check.names = FALSE))
bad("sctidy", x = data.frame(a = 1))
ok("qltyrcd", x = c("", "np", "*", NA), suppr = "np", caution = "*")
ok("qltyrcd", x = c("E", "Q"))
bad("qltyrcd", x = c(1, 2))
ok("limfrom", est = c(24.1, 31.5), cv = c(8, 12))
ok("limfrom", est = 1520, moe = 210, conflvl = 0.9)
bad("limfrom", est = 1)
ok("indgap", data = igd, grp = "g", est = "est", lower = "lo", upper = "hi", qual = "q")
ok("indgap", data = igd, grp = "g", est = "est", lower = "lo", upper = "hi", pooled = "Total Indigenous",
   ref = "Metis")
bad("indgap", data = igd, grp = "zz", est = "est", lower = "lo", upper = "hi")
ok("genexpo", parent = c(TRUE, FALSE, TRUE, NA), gparent = c(TRUE, FALSE, FALSE, TRUE))
ok("genexpo", parent = c(TRUE, NA), gparent = c(NA, TRUE), partial = "lowerbnd")
bad("genexpo", parent = 1, gparent = TRUE)
ok("exptrnd", cases = c(60, 95, 70), n = c(500, 520, 300))
ok("exptrnd", cases = c(0, 5), n = c(10, 10), dose = c(1, 3), conflvl = 0.9)
bad("exptrnd", cases = 1, n = 10)
ok("trccmpl")
ok("trcprog")
ok("trcprog", done = c(2, 6, 9, 13), yearend = 2016:2019, total = 20)
bad("trcprog", done = 1, yearend = 2010)
iwm <- data.frame(community = rep(c("Lakeside", "Riverbend"), each = 2), item = rep(c("Hopeful", "Meaning"), 2),
                  pct = c(64, 70, 58, 75), lo = c(59, 65, 52, 70), hi = c(69, 75, 64, 80))
ok("mhcont", data = iwm, grp = "community", ind = "item", est = "pct", lower = "lo", upper = "hi",
   hope = "Hopeful", meaning = "Meaning", purp = "Meaning")
bad("mhcont", data = iwm, grp = "community", ind = "item", est = "pct", lower = "lo", upper = "hi")
ok("cwbscr", incpercap = c(18000, 31000), highsch20p = c(58, 81), uni25p = c(6, 19), notcro = c(71, 95),
   nomajrep = c(62, 90), partic = c(55, 68), empl = c(78, 92))
bad("cwbscr", incpercap = -1, highsch20p = 58, uni25p = 6, notcro = 71, nomajrep = 62, partic = 55, empl = 78)
icn <- data.frame(region = c("North", "South", "East", "West", "Coast", "Interior"), language = c(41, 18, 27, 33, 22, 38),
                  wellbeing = c(68, 55, 60, 66, 57, 63))
icn$llo <- icn$language - 3
icn$lhi <- icn$language + 3
icn$wlo <- icn$wellbeing - 2
icn$whi <- icn$wellbeing + 2
ok("connassoc", data = icn, place = "region", x = "language", y = "wellbeing", reps = 200)
ok("connassoc", data = icn, place = "region", x = "language", y = "wellbeing", xlo = "llo", xup = "lhi",
   ylo = "wlo", yup = "whi", reps = 200, seed = 3)
bad("connassoc", data = icn, place = "region", x = "language", y = "wellbeing", xlo = "llo")
ihc <- data.frame(community = "Lakeside", item = rep(c("Good mental health", "Anxiety"), 2),
                  survey = rep(c("2018", "2023"), each = 2), pct = c(55, 14, 61, 11), lo = c(50, 11, 56, 8),
                  hi = c(60, 17, 66, 14))
ok("healchg", data = ihc, grp = "community", ind = "item", prd = "survey", est = "pct", lower = "lo", upper = "hi",
   from = "2018", to = "2023", well = "Good mental health", distress = "Anxiety")
bad("healchg", data = ihc, grp = "community", ind = "item", prd = "survey", est = "pct", lower = "lo",
    upper = "hi", from = "2019", to = "2023")
ici <- data.frame(community = rep(c("Lakeside", "Riverbend"), each = 3),
                  item = rep(c("Speaks the language", "Has a doctor", "Food insecure"), 2),
                  pct = c(38, 72, 21, 25, 64, 30), lo = c(33, 67, 17, 20, 58, 25), hi = c(43, 77, 25, 30, 70, 35))
ok("commidx", data = ici, grp = "community", ind = "item", est = "pct", lower = "lo", upper = "hi",
   w = c("Speaks the language" = 2, "Has a doctor" = 1, "Food insecure" = -1))
bad("commidx", data = ici, grp = "community", ind = "item", est = "pct", lower = "lo", upper = "hi", w = c(1, 2))
iwp <- data.frame(community = rep(c("Lakeside", "Riverbend"), each = 4),
                  item = rep(c("Hopeful", "Satisfied", "Rarely hopeful", "Low satisfaction"), 2),
                  pct = c(64, 71, 12, 18, 58, 66, 16, 22), lo = c(59, 66, 9, 14, 52, 60, 12, 17),
                  hi = c(69, 76, 15, 22, 64, 72, 20, 27))
ok("welprof", data = iwp, grp = "community", ind = "item", est = "pct", lower = "lo", upper = "hi",
   well = c("Hopeful", "Satisfied"), distress = c("Rarely hopeful", "Low satisfaction"),
   domain = c(Hopeful = "spirit"))
bad("welprof", data = iwp, grp = "community", ind = "item", est = "pct", lower = "lo", upper = "hi",
    well = "Hopeful", distress = "Hopeful")
iw <- welprof(iwp, "community", "item", "pct", "lo", "hi", well = c("Hopeful", "Satisfied"),
              distress = c("Rarely hopeful", "Low satisfaction"))
ok("frmaud", x = iw)
bad("frmaud", x = data.frame(a = 1))
ok("dualcont", x = iw, well = "Hopeful", distress = "Rarely hopeful")
bad("dualcont", x = iw, well = "Rarely hopeful", distress = "Hopeful")
ok("scests", x = data.frame(GEO = "Canada", Characteristics = c("Rate", "Coefficient of variation for rate"),
                           VALUE = c(12.5, 8), STATUS = ""))
ok("scests", x = data.frame(GEO = "Canada", g = rep(c("A", "B"), each = 3),
                           Statistics = rep(c("Percent", "Low 95% confidence interval",
                                              "High 95% confidence interval"), 2),
                           VALUE = c(47.1, 45.2, 49, 50.3, 48.1, 52.5), STATUS = ""))
bad("scests", x = data.frame(GEO = "Canada", Statistics = c("Percent", "Percent"), VALUE = c(1, 2)))
ok("scests", x = data.frame(GEO = "Canada", g = rep(c("A", "B"), each = 2), Statistics = c("Percent", "Standard error", "Percent", "Coefficient of variation"), UOM = "Percent", VALUE = c(2, 3, 95, 30), STATUS = ""))
ioc <- data.frame(group = rep(c("Nation A", "Everyone else"), each = 4),
                  rating = rep(c("Poor", "Fair", "Good", "Excellent"), 2), pct = c(10, 25, 40, 25, 6, 20, 44, 30),
                  lo = c(7, 21, 35, 21, 5, 18, 42, 28), hi = c(13, 29, 45, 29, 7, 22, 46, 32))
ok("ordcmp", data = ioc, grp = "group", cat = "rating", est = "pct", lower = "lo", upper = "hi",
   lvls = c("Poor", "Fair", "Good", "Excellent"), ref = "Everyone else")
bad("ordcmp", data = ioc, grp = "group", cat = "rating", est = "pct", lower = "lo", upper = "hi",
    lvls = "Poor", ref = "Everyone else")
ok("stdprev", est = c(12, 9, 6, 8, 6, 4), lower = c(9, 6, 3, 7, 5, 3), upper = c(15, 12, 9, 9, 7, 5),
   std = c(500, 300, 200), grp = rep(c("Nation A", "Everyone else"), each = 3))
bad("stdprev", est = 1, lower = 0, upper = 2, std = 0)
ihb <- data.frame(community = rep(c("Lakeside", "Riverbend"), each = 4),
                  domain = rep(c("body", "mind", "spirit", "family"), 2), pct = c(62, 58, 70, 75, 55, 61, 66, 80),
                  lo = c(57, 53, 65, 70, 49, 55, 60, 75), hi = c(67, 63, 75, 80, 61, 67, 72, 85))
ok("holbal", data = ihb, grp = "community", domain = "domain", est = "pct", lower = "lo", upper = "hi", reps = 200)
ok("holbal", data = ihb, grp = "community", domain = "domain", est = "pct", lower = "lo", upper = "hi", reps = 100,
   seed = 4, w = c(body = 1, mind = 1, spirit = 2, family = 1), conflvl = 0.9)
bad("holbal", data = ihb, grp = "community", domain = "domain", est = "pct", lower = "lo", upper = "hi", reps = 1)
ipp <- data.frame(GEO_NAME = "Lakeside", DGUID = "X0001", GENDER = "Total - Gender",
                  AGE_GROUP = c(rep("Total - Age groups", 3), rep("25 years and over", 3), rep("25 to 64 years", 2)),
                  RESIDENCE = "Total - Residence on or off reserve", CHARACTERISTIC_ID = 1:8,
                  CHARACTERISTIC_NAME = c(
                    "Total - Age groups of the population - 100% data",
                    paste("Number of total income recipients aged 15 years and over in private households in",
                          "2020 - 25% sample data"),
                    "Average total income in 2020 among recipients ($)",
                    paste("Total - Highest certificate, diploma or degree for the population aged 25 years and",
                          "over in private households - 25% sample data"),
                    "  No certificate, diploma or degree", "  Bachelor's degree or higher", "Participation rate",
                    "Unemployment rate"),
                  `IND_IDENT (2)` = c(1200, 900, 38000, 700, 150, 120, 62, 14), SYMBOL_IND_IDENT = c("", "", "", "",
                    "E", "", "", ""),
                  NON_IND = c(5000, 4000, 52000, 3500, 400, 900, 66, 6), SYMBOL_NON_IND = "", check.names = FALSE)
ok("cnsprof", x = ipp)
bad("cnsprof", x = data.frame(a = 1))
ip <- cnsprof(ipp)
ok("profshr", x = ip, num = "No certificate, diploma or degree")
ok("profshr", x = ip, num = 6, den = 4, smpfrac = 0.2, roubase = 10)
bad("profshr", x = ip, num = 99)
ist <- data.frame(GEO_NAME = "Lakeside", DGUID = "X0001", GENDER = "Total - Gender",
                  AGE_GROUP = c("Total - Age groups", "0 to 14 years", "15 to 64 years", "65 years and over"),
                  RESIDENCE = "Total - Residence on or off reserve", CHARACTERISTIC_ID = 1,
                  CHARACTERISTIC_NAME = "Total - Age groups of the population - 100% data",
                  `IND_IDENT (2)` = c(1200, 400, 700, 100), SYMBOL_IND_IDENT = "", NON_IND = c(5000, 800, 3300, 900),
                  SYMBOL_NON_IND = "", check.names = FALSE)
ok("cnsstd", x = cnsprof(ist), geo = "Lakeside", ages = c("0 to 14 years", "15 to 64 years", "65 years and over"))
bad("cnsstd", x = cnsprof(ist), geo = "Riverbend")
ok("cnscwb", x = ip, groups = c("Indigenous identity", "Non-Indigenous"), minpop = 0)
bad("cnscwb", x = data.frame(a = 1))
ok("trcind")
ilt <- data.frame(period = "2017/2019", group = c("First Nations", "Inuit", "Non-Indigenous"),
                  estimate = c(74.2, 70.9, 81.8), lower = c(73.6, 69.1, 81.6), upper = c(74.8, 72.7, 82.0),
                  quality = "ok")
ok("trchlthgap", lifeexp = ilt)
# a numeric period: copied to every row of the result
ok("trchlthgap", lifeexp = transform(ilt, period = 2019))
bad("trchlthgap")
ok("polex", seed = 3)
bad("polex", seed = 1.5)

# Geostatistics
gp <- cbind(x = c(0, 1, 0, 1, 2, 0.5, 1.5, 2.2), y = c(0, 0, 1, 1, 2, 1.7, 0.4, 1.1))
gv <- c(1, 2, 3, 5, 4, 2.5, 3.1, 4.4)
ok("vgemp", x = gp, v = gv)
ok("vgemp", x = gp, v = gv, nbins = 4, cutoff = 2)
bad("vgemp", x = gp, v = gv, nbins = 1e9)
bad("vgemp", x = gp, v = gv[1:3])
ok("vgfit", x = gp, v = gv)
ok("vgfit", x = gp, v = gv, model = "spherical")
bad("vgfit", x = gp, v = gv, model = "linear")
ok("okrge", x = gp, v = gv, at = rbind(c(0.5, 0.5), c(1.8, 1.9)))
ok("okrge", x = gp, v = gv, at = rbind(c(0.5, 0.5)),
   vgm = list(model = "gaussian", nugget = 0.1, psill = 1, range = 1.2))
bad("okrge", x = gp, v = gv, at = rbind(c(0.5, 0.5)),
    vgm = list(model = "exponential", nugget = 0, psill = 1, range = 0))
ok("bkrig", x = gp, v = gv, blocks = list(rbind(c(0, 0), c(1, 1)), rbind(c(1.2, 0.2), c(1.4, 0.3), c(1.6, 0.1))),
   nq = 9, range = 0.8)
bad("bkrig", x = gp, v = gv, blocks = list(1:3))
bad("bkrig", x = gp, v = gv, blocks = list(rbind(c(0, 0), c(1, 1))), nq = 2147483647)
ok("krigcv", x = gp, v = gv, nugget = 0.1, sill = 1.2, range = 0.7)
bad("krigcv", x = gp, v = gv, nugget = 2, sill = 1)
ok("trsurf", x = gp, v = gv)
ok("trsurf", x = gp, v = gv, order = 1)
bad("trsurf", x = gp, v = gv, order = 5)
ok("sglmx", v = gv, z = cbind(1, gp[, 1]), x = gp)
ok("sglmx", v = gv, x = gp)
bad("sglmx", v = gv, z = cbind(1, 1:3), x = gp)
ok("smixm", v = gv, z = cbind(1, gp[, 1]), x = gp)
bad("smixm", v = gv, z = "a", x = gp)
gs <- spobj(data.frame(lon = c(-79.4, -79.3, -79.5), lat = c(43.6, 43.7, 43.65), v = c(1, 2, 3)))
ok("spobj", data = data.frame(lon = c(-79.4, -79.3), lat = c(43.6, 43.7), v = c(1, 2)))
ok("spobj", data = data.frame(e = c(1, 2), n = c(3, 4)), coords = c("e", "n"), crs = 3857)
bad("spobj", data = data.frame(lon = 1, lat = 1), crs = 1.5)
ok("spxy", x = gs)
bad("spxy", x = list(a = 1))
ok("crsof", x = gs)
ok("crsof", x = spobj(data.frame(e = 1, n = 2), c("e", "n"), crs = 2958))
ok("lfspec", x = gs)
ok("lfspec", x = spobj(data.frame(e = c(-8800000, -8810000), n = c(5400000, 5410000)), c("e", "n"), crs = 3857))
bad("lfspec", x = spobj(data.frame(e = 1, n = 2), c("e", "n"), crs = 2958))
ok("spsamp", x = gs, size = 2, seed = 1)
ok("spsamp", x = gs, size = 3, dens = FALSE, seed = 2)
bad("spsamp", x = gs, size = 4, seed = 1)

# Spatial epidemiology
ok("bayout", x = c(3, 5, 2, 4, 6, 3, 4, 12), w = 6, at = 8)
ok("bayout", x = c(4, 5, 3, NA, 6, 2, 7, 5, 9, 4, 3, 15), freq = 4, b = 1, w = 1, acty = FALSE, alpha = 0.1)
bad("bayout", x = c(1, 2, 3), w = 6)
er <- cbind(x = c(0, 1, 5), y = c(0, 1, 5))
es <- cbind(x = c(0.5, 4), y = c(0.5, 4))
ok("bufexp", x = er, src = es, r = 1.5)
ok("bufexp", x = cbind(lon = c(-79.4, -79.38), lat = c(43.65, 43.7)),
   src = cbind(lon = c(-79.39, -79.5), lat = c(43.66, 43.6)), r = 5000, w = c(2, 1), lonlat = TRUE)
bad("bufexp", x = er, src = es, r = -1)
ok("kerexp", x = er, src = es, h = 2)
ok("kerexp", x = er, src = es, h = 2, w = c(1, 3), kern = "quartic")
bad("kerexp", x = er, src = es, h = 2, kern = "epan")
ew <- rbind(c(0, 1, 1, 0), c(1, 0, 1, 0), c(1, 1, 0, 1), c(0, 0, 1, 0))
ok("lerprc", w = ew, rho = 0.5, tau = 2)
bad("lerprc", w = ew, rho = 2)
ok("bym2sc", w = ew, tau = 2, phi = 0.4)
bad("bym2sc", w = rbind(c(0, 1, 0), c(1, 0, 0), c(0, 0, 0)))
ey <- c(2, 0, 5, 3, 0, 7, 1, 4)
ee <- c(2.5, 1, 4, 3, 1.5, 5, 1.2, 3.3)
ex <- c(0.1, -0.3, 0.5, 0.2, -0.6, 0.9, -0.1, 0.4)
ok("ecolrg", y = ey, e = ee, x = ex)
ok("ecolrg", y = ey, e = ee, x = ex, family = "negbin")
ok("ecolrg", y = ey, e = ee, x = ex, family = "zip", maxit = 50, tol = 1e-10)
bad("ecolrg", y = ey, e = ee, family = "gamma")
ok("spbias", d = rbind(c(0, 1, 2), c(1, 0, -1), c(2, -1, 0)), b = c(1, 0.5, 0.25))
bad("spbias", d = rbind(c(0, 1.5)), b = 1)
ok("spsir", i0 = c(10, 0, 0), w = rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0)), pop = c(1000, 800, 1200),
   beta = 0.6, tmax = 4, dt = 1)
ok("spsir", i0 = c(5, 1), tmax = 2, dt = 0.5)
bad("spsir", i0 = c(5, 1), pop = c(3, 3))
fi <- 0:11
ft <- 0.5 + ((fi * 7) %% 11) / 5
fw <- rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0))
ok("sfrail", time = ft, event = as.numeric(fi %% 4 != 0), x = sin(fi), reg = fi %% 3 + 1, w = fw)
ok("sfcure", time = ifelse(fi %% 4 == 0, 5, ft), event = as.numeric(fi %% 4 != 0 & fi %% 5 != 1), reg = fi %% 3 + 1,
   w = fw, tau = 2)
bad("sfrail", time = ft, event = fi, reg = fi %% 3 + 1, w = fw)
ok("evfilt", v = sin(1:8 / 2), w = 1 * (abs(outer(1:8, 1:8, "-")) == 1))
ok("evfilt", v = sin(1:8 / 2), w = 1 * (abs(outer(1:8, 1:8, "-")) == 1), x = cos(1:8), method = "aic", cand = "all")
bad("evfilt", v = 1:2, w = diag(2))
# Summary statistics in compiled form
px <- c(2, 4, 4, 4, 5, 5, 7, 9, 1.5, 3.25)
py <- c(1, 3, 2, 5, 4, 6, 8, 7, 9, 10)
ok("cmn", x = px)
bad("cmn", x = c("a", "b"))
ok("cvari", x = px)
ok("ccorr", x = px, y = py)
bad("ccorr", x = 1:3, y = 1:4)
ok("csdev", x = px, ddof = 0)
bad("csdev", x = px, ddof = -1)
ok("cdistm", a = px, b = py)
ok("cnormpdf", x = c(-1, 0, 2.5), mean = 0.3, sd = 1.7)
bad("cnormpdf", x = 0, sd = 0)
ok("cnormlpdf", x = c(-1, 0, 50), mean = 0.3, sd = 1.7)
ok("cmom", x = px)
ok("cmom", x = c(1, 2))
ok("cqnt", x = px, probs = c(0, 0.1, 0.33, 0.5, 0.9, 1))
ok("cqnt", x = px)
bad("cqnt", x = px, probs = 1.5)
ok("cmed", x = px)
ok("cmad", x = px)
ok("cmad", x = px, const = 1)
bad("cmad", x = px, const = -1)
ok("ciqr", x = px)
ok("ctkyfnc", x = px, k = 2)
ok("ctrmmean", x = c(px, 100), trim = 0.2)
bad("ctrmmean", x = px, trim = 0.7)
ok("cwinsmean", x = c(px, 100), trim = 0.2)
ok("cwtd", x = px, w = py)
bad("cwtd", x = px, w = -py)
ok("cspr", x = px, y = py)
ok("cmidrk", x = c(3, 1, 3, 2))
ok("ccovm", x = cbind(px, py))
ok("ccovm", x = data.frame(a = px, b = py))
bad("ccovm", x = px)
ok("cbootmean", x = px, B = 6, seed = 7)
bad("cbootmean", x = px, B = 0)
ok("cipw", treat = c(1, 0, 1, 0), ps = c(0.5, 0.25, 0.002, 0.995))
ok("cipw", treat = c(TRUE, FALSE), ps = c(0.4, 0.4), trimlo = 0.1, trimhi = 0.9)
bad("cipw", treat = c(1, 2), ps = c(0.5, 0.5))
ok("cgamcdf", shape = 3.5, x = c(0.5, 1, 4, 12, 0, -1))
bad("cgamcdf", shape = 0, x = 1)
ok("cunif", n = 4, seed = 42)
bad("cunif", n = 2, seed = 2^53)

# Text to plain ASCII
ok("toascii", x = c("Prof. \u00c1ngela Zorro Medina", "Stra\u00dfe \u00c6sir \u0152uvre \u00de\u00fe",
                     "\u0141\u00f3d\u017a \u0160koda", NA, "a\tb", "\u00d7\u00ff"))
ok("toascii", x = c(1.5, 2))
ok("asciifb", x = c("\u00c1ngela", NA, "plain"))
ok("asciifb", x = c("\u00c1ngela", NA), force = TRUE)
bad("wrtxtfb", text = "x", path = c("a", "b"))

# Shares with Wilson intervals
ss <- data.frame(division = c("North", "South", "East", "North", "East"), yr = c(1, 1, 1, 2, 2),
                 stops = c(412, 77, 3, 20, NA))
ok("shrs", x = ss, count = "stops", by = c("division", "yr"))
ok("shrs", x = ss, count = "stops", total = 10000)
ok("shrs", x = ss, count = "stops", total = "stops", conflvl = 0.8)
ok("shrs", x = c(a = 0, b = 7, c = 3), conflvl = 0.9)
ok("shrs", x = c(3, 7))
bad("shrs", x = c(5, 2), total = 4)
bad("shrs", x = ss, count = "stops", by = "zz")

# Categorical integrity
cm <- c("1" = "White", "2" = "Black", "3" = "Indigenous")
ok("deccodes", x = c(3, 1, NA, 2, 2), vlabs = cm)
bad("deccodes", x = c(1, 4), vlabs = cm)
bad("deccodes", x = c(1, NA), vlabs = cm, keepna = FALSE)
ok("grdrcd", x = c("M", "F", "F", "X", NA), map = c(M = "Male", F = "Female"), keep = "X")
bad("grdrcd", x = c("M", "U"), map = c(M = "Male"))
ok("relbl", x = c("b", "a", "c", "a"), map = c(c = "C", a = "A", b = "B"))
ok("relbl", x = c(2, 10, 1), map = c("1" = "one", "2" = "two", "10" = "ten"))
bad("relbl", x = c("W", "Q"), map = c(W = "White"))
ok("grdlvls", x = c("b", "a", NA), lvls = c("b", "a"), ref = "b")
bad("grdlvls", x = "c", lvls = c("b", "a"))
bad("grdlvls", x = "a", lvls = c("b", "a"), ref = "a")
ok("declbld", x = c(10, 2, 2, 10), vlabs = c("10" = "Ten", "2" = "Two"))
bad("declbld", x = c(1, 2))
ok("grdbin", x = c(0, 1, NA), col = "d")
bad("grdbin", x = c("treated", "control"), col = "d")
bad("grdbin", x = c(0, 2, 0.5), col = "d")
ok("vrfrcd", orig = c("M", "F", "F", NA, "X"), recd = c("Male", "Female", "Female", NA, "X"),
   decl = c(M = "Male", F = "Female"))
bad("vrfrcd", orig = c("M", "F"), recd = c("Female", "Male"), decl = c(M = "Male", F = "Female"))
bad("vrfrcd", orig = c("M", "M"), recd = c("Male", "Female"), decl = c(M = "Male"))
cx <- rep(c("White", "Black", "Indigenous"), c(5, 3, 2))
ok("vrfmrg", x = cx, pub = c(White = 3, Black = 5, Indigenous = 2), strict = FALSE)
ok("vrfmrg", x = cx, pub = c(White = 5, Black = 3, Indigenous = 2))
ok("vrfmrg", x = c(cx, "Other"), pub = c(White = 5, Black = 3, Indigenous = 2), strict = FALSE)
bad("vrfmrg", x = cx, pub = c(White = 3, Black = 5, Indigenous = 2))
ok("xfrvrf", imported = c(1, 2, 2, 1, 1), soucnts = c(No = 3, Yes = 2), codebook = c("1" = "No", "2" = "Yes"))
ok("xfrvrf", imported = c("No", "Yes", "Yes"), soucnts = c(No = 2, Yes = 1), strict = FALSE)
bad("xfrvrf", imported = c("No", "Yes", "Yes"), soucnts = c(No = 2, Yes = 1))
bad("xfrvrf", imported = c("No", "Yes"), soucnts = c(No = NA, Yes = 1))

# Region-map checks
rcw <- data.frame(inst = c("North Jail", "South Jail", "East Jail", "North Jail", "West Jail"),
                  cd = c("3557", "3520", "2406", "3560", ""))
ok("rgnmapintg", map = rcw, unit = "inst", reg = "cd")
ok("rgnmapintg", map = rcw, unit = "inst", reg = "cd", regs = c("3557", "3520", "3506"))
bad("rgnmapintg", map = rcw, unit = "facility", reg = "cd")
rpub <- data.frame(inst = c("North Jail", "South Jail", "Hill Jail"), cd = c("3557", "3520", "3506"),
                   lat = c(44.39, 43.65, 45))
robs <- data.frame(inst = c("North Jail", "South Jail", "Far Jail"), cd = c("3557", "3521", "3506"),
                   lat = c(44.39 + 1e-12, 43.7, 45))
ok("rgnmapcmp", pub = rpub, obs = robs, unit = "inst")
ok("rgnmapcmp", pub = rpub, obs = robs, unit = "inst", cols = "cd")
bad("rgnmapcmp", pub = rpub, obs = robs, unit = "inst", cols = "x")
ok("rgnmapalt", map = rpub, unit = "inst", reg = "cd",
   route = c("North Jail" = "3557", "South Jail" = "3521", "Hill Jail" = "3519"), known = "Hill Jail")
ok("rgnmapalt", map = rpub, unit = "inst", reg = "cd",
   route = data.frame(inst = c("Hill Jail", "South Jail"), cd = c("3506", "9")))
bad("rgnmapalt", map = rpub, unit = "inst", reg = "cd", route = c("3557", "3520"))

# The drift battery
dx <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5)
dy <- c(2, 7, 1, 8, 2, 8, 1, 8, 2, 8, 4, 5)
ok("drftks", x = dx, y = dy)
ok("drftks", x = 1:300, y = (1:300) + 40)
bad("drftks", x = c(1, Inf), y = 1)
ok("drftpsi", x = dx, y = dy)
ok("drftpsi", x = dx, y = dy, bins = 4, eps = 0.01)
ok("drftpsi", x = c(1, 1, 1), y = c(9, 9, 9))
bad("drftpsi", x = dx, y = dy, bins = 1)
ok("drftchisq", obs = c(a = 40, b = 60, c = 100), expd = c(a = 50, b = 30, c = 20))
ok("drftchisq", obs = c("a", "a", "b", "b"), expd = c("a", "b"))
ok("drftchisq", obs = c(a = 5), expd = c(a = 2))
bad("drftchisq", obs = c(1, 2), expd = c(a = 1))
ok("drfthomog", x = c(a = 30, b = 20), y = c(a = 25, b = 25))
ok("drfthomog", x = c(a = 1, b = 1), y = c(c = 1, d = 1))
bad("drfthomog", x = c(a = 0), y = c(a = 3))

# An empty set of numbers, refused as empty (num() of cli/jrun.cpp)
bad("cllr", same = numeric(0), diff = 1)
bad("cllr", same = 1, diff = numeric(0))
bad("cllrmin", same = numeric(0), diff = 1)
bad("lrcal", same = 1, diff = numeric(0))
bad("lrpost", lr = numeric(0), prior = 0.5)
bad("gtmp", p = numeric(0))
ok("gtmp", p = c(0.1, 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE), theta = 0.03, rel = "sibling")
ok("gtmp", p = c(a = 0.1, b = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE), rel = c(0.5, 0.5, 0))
ok("gtmp", p = c(0.1, 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE), f = 0.05)
ok("gtmp", p = cbind(c(0.1, 0.2, 0.05), c(0.3, 0.1, 0.2)), q = cbind(c(0.2, NA, 0.1), c(0.1, NA, 0.3)), hom = c(FALSE, TRUE, FALSE), w = c(x = 0.7, y = 0.3))
ok("gtmp", p = cbind(c(0.1, 0.2), c(0.3, 0.1)), q = cbind(c(0.2, NA), c(0.1, NA)), hom = c(FALSE, TRUE), w = c(0.4, 0.6), f = 0.1)
ok("gtmp", p = 1e-200, hom = TRUE)
ok("gtmp", p = cbind(a = 1e-200, b = 1e-180), hom = TRUE, w = c(a = 0.5, b = 0.5))
bad("gtmp", p = 0.1, q = 0.3, f = 0.1, theta = 0.01)
bad("gtmp", p = 0.1, q = 0.3, f = 1.5)
bad("gtmp", p = 0.1, q = 0.3, rel = "aunt")
bad("gtmp", p = cbind(0.1, 0.2), q = cbind(0.3, 0.3), w = c(0.5, 0.4))
bad("gtmp", p = cbind(0.1, 0.2), q = cbind(0.3, 0.3), w = c(0.5, 0.5), theta = 0.01)
bad("gtmp", p = cbind(0.1, 0.2), q = cbind(0.3, 0.3), w = c(0.2, 0.3, 0.5))
ok("kinidx", g1 = c(12, 14), g2 = c(12, 15), freq = c(0.1, 0.2), rel = "half", theta = 0.03)
ok("kinidx", g1 = rbind(c(12, 14), c(8, 8)), g2 = rbind(c(14, 14), c(8, 9)), freq = rbind(c(0.1, 0.2), c(0.3, 0.3)), rel = "sibling", theta = 0.02)
bad("kinidx", g1 = c(12, 14), g2 = c(12, 14), freq = c(0.1, 0.2), theta = 1)
ok("patidx", child = c(12, 12), father = c(12, 12), freq = c(0.1, 0.1), mother = c(12, 12), theta = 0.03)
ok("patidx", child = rbind(c(12, 14), c(8, 9)), father = rbind(c(14, 15), c(9, 9)), freq = rbind(c(0.1, 0.2), c(0.3, 0.25)), mother = rbind(c(12, 13), c(8, 10)), theta = 0.01)
ok("patidx", child = c(12, 14), father = c(14, 15), freq = c(0.1, 0.2), theta = 0.02)
ok("patidx", child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2), mother = c(12, 12), mu = 0.002, mum = 0.001)
ok("dbsrch", mp = 1e-6, n = 10000, prior = 1e-5, delta = 0.2)
ok("dbsrch", mp = 1e-9, n = 1e5)
ok("dbsrch", mp = 1e-16, n = 2e7)
ok("dbsrch", mp = 1e-3, n = 10.5)
bad("dbsrch", mp = 1e-6, n = 10000, pop = 1e6, prior = 0.1, delta = 0.2)
bad("dbsrch", mp = 1e-6, n = 10000, prior = 0.3, delta = 0.2)
bad("losbnd", done = numeric(0), open = 1)

# Change tables out
yt <- yoypx(c(812, 845, 790, 120, 131, 98), rep(2021:2023, 2), rep(c("Assault", "Robbery"), each = 3))
ok("fylbl", endyear = c(2023, 2001, NA))
ok("fylbl", endyear = "2023", sep = "-", short = FALSE)
bad("fylbl", endyear = 2023.5)
ok("fylbl", endyear = c(1e300, Inf, NaN, 2023))
ok("fylbl", endyear = "3000000000")
ok("yoylbl", x = yt, labels = c("2021" = "first"))
ok("yoylbl", x = yt, labels = c("a", "b", "c"))
bad("yoylbl", x = yt, labels = c("a", "b"))
ok("yoysmry", x = yt)
ok("yoysmry", x = yt, lag = 2)
ok("yoysmry", x = yoypx(c(100, 200), c(2019, 2023)))
ok("yoysmry", x = yoypx(c(100, 150, 200), c(2019, 2020, 2023)))
ok("yoysmry", x = yoypx(c(100, 200), c(2019, 2023), lag = 2), lag = 2)
ok("yoysmry", x = yoypx(5, 2020))
bad("yoysmry", x = data.frame(a = 1))
ok("yoycsv", x = yt)
ok("yoycsv", x = data.frame(code = c("046", "", "a,b"), n = c(1 / 3, NA, 1e-20)), meta = "simulated", na = "NA")
ok("yoytsv", x = yt, digits = 2)
bad("yoytsv", x = yt, file = strrep("x", 5000))
ok("yoyjs", x = yt)
ok("yoyjs", x = data.frame(code = c("046", "q\"x"), ok = c(TRUE, NA)), pretty = FALSE, meta = "m")
ok("yoyjs", x = yoypx(c(100, 121, 146.41), c(2019, 2021, 2023), lag = 2, units = "continuous"), pretty = FALSE, lag = 2)
bad("yoyjs", x = yt, lag = 0)
bad("yoywr", x = data.frame(n = 1), file = "x.out", format = "nope")
ok("yoymd", x = yt)
ok("yoymd", x = yoypx(c(5, 6.25), 1:2, units = "percent"), digits = 2, align = FALSE, meta = c("a", "b"))
bad("yoymd", x = yt, digits = 20)

# The footprint of a computation (co2fp() evaluates an R expression: R only)
ok("co2int", loc = "CA-ON")
ok("co2int", loc = "CA-XX")
ok("co2int", loc = 120)
bad("co2int", loc = "Atlantis")
ok("co2inttab")
ok("dtctloc", envloc = "", codloc = "", tz = "Europe/Monaco")
ok("dtctloc", envloc = "", codloc = "", tz = "", locale = "en_IN.UTF-8")
ok("dtctloc", envloc = "CA-QC", tz = "Europe/Paris")
ok("dtctloc", envloc = "Atlantis", codloc = "", tz = "Antarctica/Troll")
bad("dtctloc", tz = c("a", "b"))
ok("raplok", rapldir = "/nonexistent/powercap")
ok("fpeqv", co2eg = 1200)
bad("fpeqv", co2eg = -1)

# The exposure-response estimate (simulated areas)
set.seed(1)
exd <- data.frame(x1 = round(rnorm(40), 3), x2 = round(rnorm(40), 3))
exd$exposure <- round(20 + 2 * exd$x1 + rnorm(40), 3)
exd$asthma <- round(5 + 0.3 * exd$exposure + exd$x2 + rnorm(40), 3)
exd2 <- exd
exd2$x2[c(3, 7)] <- NA
exd2$asthma[11] <- NA
ok("exprspplr", data = exd[1:30, ], y = "asthma", expo = "exposure", confs = c("x1", "x2"), nboot = 12)
ok("exprspplr", data = exd2, y = "asthma", expo = "exposure", confs = "x1", nboot = 10, rstate = 2^35 + 1)
bad("exprspplr", data = exd[1:12, ], y = "asthma", expo = "exposure", confs = "x1", nboot = 5)
bad("exprspplr", data = exd[1:8, ], y = "asthma", expo = "exposure", confs = "x1")
bad("exprspplr", data = exd[1:12, ], y = "asthma", expo = "exposure", confs = "zz")

# Data description
ok("inlhist", x = c(1, 2, 2, 3, 3, 3, 7.5, NA), bins = 5)
ok("freqtbl", data = data.frame(grade = c("a", "b", "b", "c", NA, "b")), col = "grade")
ok("freqtbl", data = c("c", "a", "b", "a", "d", "d", "d"), maxlvl = 2)
dsdc <- data.frame(a = c(1.5, 2, NA, 4, 5, 3.25), b = c(2, 1, 4, 3, 6, 5), cc = c(9, 7, 8, 6, 4, 5), g = c("x", "y", "x", "y", "x", "y"))
ok("cortbl", data = dsdc)
ok("cortbl", data = dsdc, mthd = "pearson", minprs = 6)
ok("topcors", data = dsdc, n = 2)
dsde <- data.frame(keep = c(1, 2, NA), allna = c(NA, NA, NA), constant = c(7, 7, 7), s = c("x", NA, "y"))
ok("drpempty", data = dsde, quiet = TRUE)
ok("drpempty", data = data.frame(a = c(1, NA), b = c(2, NA)), which = "rows", quiet = TRUE)
ok("drpconst", data = dsde, quiet = TRUE)
ok("clncolnms", data = c("Total  Population (2021)", "% change", "dup", "dup", "R&D #", "camelCaseName", "2021 count"), quiet = TRUE)
ok("clncolnms", data = c("x", "x", "x_2", "a\tb"), quiet = TRUE)
ok("clncolnms", data = data.frame(`Total Pop` = 1:2, `per capita` = 3:4, check.names = FALSE), case = "upper_camel", quiet = TRUE)
dsmh <- data.frame(h = c(170, 165, 180, 155, 172, 168, 175, 160, 178, 169), w = c(70, 60, 80, 100, 72, 66, 75, 58, NA, 68))
ok("mahaoutl", data = dsmh)
ok("mahaoutl", data = dsmh, robust = FALSE, alpha = 0.05)
dsmr <- data.frame(outage = c(1, 2, NA, NA, NA, NA, 7, 8), scattered = c(1, NA, 3, 4, NA, 6, NA, NA))
ok("missruns", data = dsmr)
ok("missgrid", data = dsmr, height = 4, width = 3)
ok("missgrid", data = data.frame(a = c(1, NA), bb = c(NA, 2)))
dsmc <- data.frame(x = c(0.5, -1.2, 0.3, 1.8, -0.4, 0.9, -2.1, 0.0, 1.1, -0.7, 0.2, 1.4),
                 y = c(1.1, -0.8, NA, 2.2, 0.1, NA, -1.9, 0.4, NA, -0.2, 0.6, 1.9),
                 z = c(0.3, 0.7, -0.5, NA, 1.2, -1.1, 0.4, -0.3, 0.8, NA, -0.6, 0.1))
ok("mcartst", data = dsmc)
ok("misspat", data = data.frame(id = 1:6, a = c(NA, NA, 3:6), b = c(1:4, NA, NA)))
ok("duprows", data = data.frame(id = c(1, 2, 2, 3, 3, 3), value = c("a", "b", "b", "c", "d", "c")), quiet = TRUE)
ok("duprows", data = data.frame(id = c(1, 2, 2, 3, 3, 3), value = c("a", "b", "b", "c", "d", "c")), cols = "id", quiet = TRUE)
ok("misssmry", data = data.frame(a = c(1, NA, 3), b = c(NA, NA, 3), c = 1:3))
ok("profcols", data = data.frame(v = c(1.5, 2, 2, 8, NA, -3, 0), g = c("a", "b", "b", NA, "a", "b", "c")), qnts = c(0.1, 0.5))
dsown <- data.frame(group = c("Aboriginal", "Torres Strait Islander", "Both"), est = c(24.0, 31.0, 24.6), lo = c(22.1, 26.2, 22.8), hi = c(25.9, 35.8, 26.4))
ok("dstntst", data = dsown, grp = "group", est = "est", lower = "lo", upper = "hi", pooled = "Both")
bad("inlhist", x = c("a", "b"))
bad("inlhist", x = c(1, 2, 3), bins = 1e9)
bad("freqtbl", data = data.frame(g = c("a", "b")))
bad("cortbl", data = data.frame(a = 1:5, b = letters[1:5]))
bad("topcors", data = dsdc, minabs = 2)
bad("drpempty", data = c(1, NA))
bad("drpconst", data = dsde, quiet = "no")
bad("clncolnms", data = "a b", case = "kebab")
bad("mahaoutl", data = dsmh, alpha = 1)
bad("missruns", data = dsmr, minrun = 0)
bad("missgrid", data = dsmr, height = 0)
bad("mcartst", data = data.frame(x = 1:3, g = c("a", "b", "c")))
bad("misspat", data = data.frame())
bad("duprows", data = data.frame(id = 1:3), cols = "code", quiet = TRUE)
ok("duprows", data = data.frame(a = c("x\ry", "x", "x\ry"), b = c("z", "y\rz", "z")), quiet = TRUE)
ok("duprows", data = data.frame(a = c(NA, "NA", "", "", NA)), quiet = TRUE)
ok("duprows", data = data.frame(a = c("p\nq", "p\\r", "p\nq", "p\r")), quiet = TRUE)
bad("misssmry", data = c(1, NA, 3))
bad("profcols", data = data.frame(v = 1:3), qnts = 2)
bad("dstntst", data = dsown, grp = "grp", est = "est", lower = "lo", upper = "hi")

# Distributions fitted by maximum likelihood (simulated)
set.seed(1)
dfg <- round(rgamma(60, shape = 2, rate = 0.5), 3)
set.seed(2)
dfc <- ifelse(runif(50) < 0.3, 0, rpois(50, 4))
dfc[c(3, 9)] <- NA
set.seed(3)
dfp <- round(rbeta(40, 2, 5), 4)
ok("dstfit", x = dfg[1:30], nboot = 5, seed = 3, fams = c("gamma", "weibull", "lognormal", "exponential"))
ok("dstfit", x = dfc, nboot = 4, fams = c("poisson", "negbin", "zip"))
ok("dstfit", x = dfp, nboot = 0, fams = c("beta", "normal", "pareto"))
bad("dstfit", x = c(-1, 2, 3, 4, 5), fams = "gamma")
bad("dstfit", x = c(1, 2, 3))
ok("dstfit", x = c(rep(5, 30), 1:3), nboot = 0)

# Scaling and ideal points
set.seed(21)
sv_v <- matrix(rbinom(48, 1, plogis(outer(rnorm(8), rnorm(6), "*") * 3)), 8)
sv_v[2, 3] <- NA
sv_d <- as.matrix(dist(cbind(c(0, 1, 3, 4, 2), c(0, 2, 1, 3, 4))))
sv_z <- rbind(c(1, 3, 5, 6), c(2, 3, 4, 7), c(1, 2, 6, 6), c(3, 4, 5, 7), c(2, 4, 4, 6), c(1, 3, 6, 7))
ok("votagr", x = sv_v)
bad("votagr", x = "a")
ok("amscal", Z = sv_z)
bad("amscal", Z = matrix(1:3, 3))
ok("bbscal", X = cbind(sv_z, sv_z[, 2:1] + c(0.5, -0.5)), ndim = 1, minscale = 4)
bad("bbscal", X = matrix(1:4, 4))
ok("optcls", votes = sv_v, maxit = 5, nstart = 2)
bad("optcls", votes = sv_v, ndim = 0)
bad("optcls", votes = sv_v, ndim = 1e9)
ok("dblctr", D = sv_d)
bad("dblctr", D = matrix(1:6, 2))
ok("cmdsf", D = sv_d)
ok("smacf", D = sv_d, maxit = 20)
bad("smacf", D = sv_d, w = matrix(1, 2, 2))
bad("smacf", D = sv_d, ndim = 1e9)
ok("smacf", D = sv_d, maxit = 20, seed = 7)
ok("nmdsf", D = sv_d, maxit = 10)
bad("nmdsf", D = sv_d, ndim = 1e9)
ok("mdsfit", ev = c(4, 2, -1, 0.5))
ok("unfstr", xr = matrix(c(0, 1, 0, 1), 2), xs = matrix(c(1, 0, 2, 1, 1, 0), 3), D = matrix(c(1, 2, NA, 1, 1, 1), 2))
bad("unfstr", xr = matrix(0, 2, 2), xs = matrix(0, 3, 2), D = matrix(1, 3, 2))
ok("mlsmu", D = sv_z, maxit = 10, nstart = 2)
ok("smunf", D = sv_z, maxit = 10)
bad("mlsmu", D = sv_z, ndim = 1e9)
bad("smunf", D = sv_z, ndim = 1e9)
ok("ipsrec", xr = matrix(1:4, 2))
ok("nomutl", x = matrix(c(0, 0.5, -0.5, 0.2), 2), zy = matrix(c(0.3, 0.1), 1), zn = matrix(c(-0.3, 0), 1))
ok("nompr", x = 0.1, zy = 0.3, zn = -0.3)
bad("nompr", x = 0.1, zy = 0.3, zn = -0.3, beta = "a")
bad("nompr", x = c(0.1, 0), zy = 0.3, zn = -0.3)
ok("nomll", votes = matrix(c(1, 0, NA, 1), 2), x = matrix(c(0.2, -0.4)), zy = matrix(c(0.3, -0.1)), zn = matrix(c(-0.3, 0.4)))
ok("procrs", X = sv_d[, 1:2], target = sv_d[, 2:1])
bad("procrs", X = matrix(1:4, 2), target = matrix(1:6, 3))
ok("irtlik", votes = sv_v[1:3, 1:4], x = matrix(c(-1, 0, 1)), alpha = c(0, 0.5, -0.5, 0), beta = matrix(c(1, 2, -1, 0.5)))
ok("irtpst", chain = array(seq(0.1, 2.4, by = 0.1)^2, c(4, 3, 2)))
bad("irtpst", chain = 1:3)
ok("ordocl", Y = sv_z, ndim = 1, maxit = 5)
bad("ordocl", Y = sv_z, ndim = 1e9)
ok("anchv", y = c(1, 3, 5, NA, 2, 4), V = sv_z[, 1:3], ncat = 6)
bad("anchv", y = 1:3, V = sv_z)
bad("anchv", y = c(1, 3, 5, NA, 2, 4), V = sv_z[, 1:3], ncat = 5)
ok("indscl", D = list(sv_d, sv_d * outer(c(1, 1.2, 0.9, 1.1, 1), c(1, 1.2, 0.9, 1.1, 1))), maxit = 10)
bad("indscl", D = list(sv_d, sv_d[1:3, 1:3]))
bad("indscl", D = list(sv_d, sv_d), ndim = 1e9)
ok("nrmvec", x = sv_d[, 1:2], y = c(1, 2, NA, 4, 3))
ok("cutlns", normals = rbind(c(0.6, 0.8), c(1, 0), c(0, 0)), cuts = c(0.1, -0.2, 0))
bad("cutlns", normals = matrix(1, 2, 3), cuts = 1:2)
ok("dwnom", votes = sv_v, maxit = 5)
bad("dwnom", votes = sv_v, ndim = 1e9)
ok("nombt", votes = sv_v[1:4, 1:3], x = matrix(c(-1, -0.5, 0.5, 1)), normals = matrix(c(1, 1, -1)), cuts = c(0, 0.2, -0.1), nboot = 3)
ok("irtem", votes = sv_v, maxit = 20)
ok("irtem", votes = sv_v, ndim = 2, maxit = 5, conv = "abs")
bad("irtem", votes = sv_v, xprior = 1)
bad("irtem", votes = sv_v, ndim = 1e9)
bad("irtem", votes = replace(sv_v, 1, 7))
bad("optcls", votes = matrix(NA_real_, 6, 4))
bad("dwnom", votes = replace(sv_v, 2, -1))
bad("ordocl", Y = c(1, 2, 3, 2))
bad("ordocl", Y = matrix(NA_real_, 6, 4))
ok("scboot", Z = sv_z, nboot = 3)
bad("scboot", Z = sv_z, method = "x")
bad("scboot", Z = sv_z, nboot = 1e9)
ok("wrdfsh", dtm = matrix(c(5, 3, 0, 2, 4, 1, 6, 2, 3, 1, 0, 7), 4), maxit = 10)
bad("wrdfsh", dtm = matrix(-1, 2, 2))
ok("bamscl", Z = sv_z, nsamp = 5, burn = 3)
bad("bamscl", Z = sv_z, polarity = 9)
bad("bamscl", Z = sv_z, nsamp = 1e9)
bad("bamscl", Z = sv_z, burn = 2147483647)
ok("bmdsf", D = sv_d, nsamp = 3, burn = 2)
bad("bmdsf", D = matrix(0, 3, 3))
bad("bmdsf", D = sv_d, nsamp = 1e9)
ok("bunfld", D = sv_z, nsamp = 3, burn = 2)
bad("bunfld", D = sv_z, nsamp = 1e9)
ok("cjrirt", votes = sv_v, nsamp = 3, burn = 2, chains = FALSE)
bad("cjrirt", votes = sv_v, seed = -1)
bad("cjrirt", votes = sv_v, nsamp = 1e9)
ok("anomin", votes = cbind(sv_v, 1 - sv_v), nsamp = 2, burn = 1, minvotes = 5)
bad("anomin", votes = sv_v * 2)
bad("anomin", votes = sv_v, ndim = 1e9)
ok("ordirt", Y = sv_z, nsamp = 3, burn = 2)
bad("ordirt", Y = cbind(sv_z, 1))
bad("ordirt", Y = sv_z, nsamp = 1e9)
ok("dynirt", votes = sv_v, period = c(1, 1, 2, 2, 3, 3), nsamp = 3, burn = 2)
bad("dynirt", votes = sv_v, period = 1:2)
bad("dynirt", votes = sv_v, period = c(1, 1, 2, 2, 3, 3), burn = 2147483647)

# Counts over time and across categories
sv_y <- c(52, 48, 61, 55, 47, 50, 66, 70, 58, 49, 45, 53, 57, 51, 63, 60, 49, 52, 71, 74, 61, 50, 47, 55,
          59, 54, 66, 62, 51, 55, 73, 77, 63, 54, 49, 58)
ok("arimfc", y = sv_y, h = 3)
bad("arimfc", y = 1:5)
bad("arimfc", y = sv_y, h = 1e9)
bad("arimfc", y = rep(0.1, 30))
ok("sarfc", y = sv_y, h = 3, order = c(0, 1, 1), seasonal = c(0, 0, 0, 12))
bad("sarfc", y = sv_y, order = c(1, 0, 0), seasonal = c(0, 0, 0, 12))
ok("catcor", units = list(theft = c("a", "b", "b", "c", "d"), fraud = c("b", "c", "c", "d"), arson = c("a", "a", "d")))
bad("catcor", units = list(a = "x"))
ok("ousim", y = sv_y, npath = 2, days = 3)
ok("ousim", y = sv_y, npath = 2, days = 2.5, dt = 0.5)
bad("ousim", y = 1:2)
bad("ousim", y = sv_y, npath = 1, days = 1e7, dt = 1e-9)
ok("fpdens", y = sv_y, ngrid = 8, nstep = 4)
bad("fpdens", y = sv_y, ngrid = 1e9)
ok("fpdens", y = sv_y, ngrid = 64, nstep = 20)
bad("fpdens", y = sv_y, ngrid = 1e6, nstep = 1e4)
ok("lvfit", y = c(410, 455, 430, 470, 520, 498, 515), year = 2017:2023)
bad("lvfit", y = 1:3)
# Exposure and crime: counts by place and day against a daily exposure
# (made-up numbers). The bootstrap cases give a seed: outside R there is
# no generator to draw from without one.
axd <- data.frame(area = rep(letters[1:11], each = 12), day = rep(1:12, 11))
axd$wind <- (axd$day * 47 + seq_len(132) * 13) %% 360
axd$w90 <- as.numeric(axd$wind >= 90 & axd$wind < 180)
axd$w270 <- as.numeric(axd$wind >= 270)
axd$temp <- round(15 + 4 * cos(axd$day / 2) + seq_len(132) %% 5, 2)
axd$pm <- round(20 + 4 * axd$w90 - 3 * axd$w270 + 2 * sin(seq_len(132)) + 0.3 * axd$temp, 2)
axd$pop <- rep(seq(1000, 3000, length.out = 11), each = 12)
axd$crimes <- (axd$day * 3 + seq_len(132)) %% 7 + rep(0:10 %% 3, each = 12) + round(axd$pm / 10)
ok("ppmlfe", data = axd, y = "crimes", x = c("pm", "temp"), fe = c("area", "day"), expo = "pop")
ok("ppmlfe", data = axd, y = "crimes", x = "pm", fe = c("area", "day"), se = "twoway", ssc = "nk")
ok("ppmlfe", data = axd, y = "crimes", x = "pm", fe = "area", se = "nw", time = "day", lag = 2)
ok("ppmlfe", data = axd, y = "crimes", x = c("pm", "temp"), fe = "area", se = "hc1", ssc = "none", level = 0.9)
ok("ppmlfe", data = axd, y = "crimes", x = "pm", fe = c("area", "day"), se = "boot", nboot = 20, seed = 1)
bad("ppmlfe", data = axd, y = "crimes", x = "zz", fe = "area")
bad("ppmlfe", data = axd, y = "crimes", x = "pm", fe = "area", se = "twoway")
bad("ppmlfe", data = transform(axd, h = day %% 4), y = "crimes", x = "pm", fe = c("area", "day", "h"),
    se = "twoway")
ok("ivfe", data = axd, y = "crimes", endo = "pm", inst = c("w90", "w270"), x = "temp", fe = c("area", "day"))
ok("ivfe", data = axd, y = "crimes", endo = "pm", inst = c("w90", "w270"), fe = "area", se = "hc1")
ok("ivfe", data = axd, y = "crimes", x = c("pm", "temp"), fe = "area", se = "nw", time = "day")
cmd <- local({
  set.seed(8)
  data.frame(t = rbinom(80, 1, 0.4), age = round(runif(80, 14, 18), 2), pov = sample(c("lo", "hi"), 80, TRUE))
})
ok("cemtch", data = cmd, d = "t", x = c("age", "pov"))
ok("cemtch", data = cmd, d = "t", x = c("age", "pov"), cut = list(age = 3), lcut = list(age = c(14, 15, 16, 17, 18)))
bad("cemtch", data = cmd, d = "t", x = "age", cut = list(age = c(15, 16)))
ok("eofst", z = matrix(c(1, 3, 2, 2), 2))
ok("eofst", z = data.frame(a = c(1, 4, 2, 6), b = c(2, 2, 5, 1), c = c(0, 1, 0, 3)), k = 2)
bad("eofst", z = matrix(1, 3, 2))
bad("eofst", z = matrix(c(1, 2, 3, 4), 2), k = 0)
ok("tpsurf", x = c(0, 1, 0, 1, 0.4), y = c(0, 0, 1, 1, 0.6), z = c(1, 2, 3, 5, 2), nx = 3, ny = 2)
ok("tpsurf", x = c(0, 1, 0, 1, 0.4), y = c(0, 0, 1, 1, 0.6), z = c(1, 2, 3, 5, 2), lam = 0.1, nx = 2)
bad("tpsurf", x = c(0, 1, 2), y = c(0, 1, 2), z = c(1, 2, 3))
bad("tpsurf", x = c(0, 1, 0), y = c(0, 0, 1), z = c(1, 2, 3), lam = -1)
ok("dagcol", from = c("a", "b", "a", "d"), to = c("c", "c", "b", "c"))
ok("dagcol", from = c("a", "b"), to = c("c", "c"), triple = c("b", "c", "a"))
ok("dagcol", from = c("a", "c"), to = c("c", "b"))
bad("dagcol", from = c("a", "b"), to = c("b", "a"))
bad("dagcol", from = c("a", "b"), to = c("c", "c"), triple = c("a", "z", "b"))
ok("dagcol", from = c("A", "A", "Z", "R", "R"), to = c("Z", "Y", "Y", "Z", "Y"), x = "Z", y = "Y", adj = "A", find = TRUE)
ok("dagcol", from = c("A", "A", "Z", "R", "R"), to = c("Z", "Y", "Y", "Z", "Y"), x = "Z", y = "Y", adj = character(0))
ok("dagcol", from = c("A", "A", "B", "B", "C", "X"), to = c("X", "C", "C", "Y", "D", "Y"), x = "X", y = "Y", adj = c("D", "A"), find = TRUE, maxk = 2)
ok("dagcol", from = c("X", "M", "U", "U"), to = c("M", "Y", "X", "Y"), x = "X", y = "Y", adj = c("M", "U"))
ok("dagcol", from = c("Y", "U", "U"), to = c("X", "X", "Y"), x = "X", y = "Y", find = TRUE)
bad("dagcol", from = c("a", "b"), to = c("c", "c"), x = "a", y = "a", adj = "b")
bad("dagcol", from = c("a", "b"), to = c("c", "c"), x = "a", y = "c", adj = "c")
bad("dagcol", from = c("a", "b"), to = c("c", "c"), x = "a", y = "c")
bad("dagcol", from = c("a", "b"), to = c("c", "c"), x = "a", y = "c", find = TRUE, maxk = 11)
ok("lrcce", object = data.frame(L1.y = c(0.3, 0.4, 0.5), L2.y = c(0.1, 0, 0.1), x = c(0.5, 0.6, 0.4),
                                xl = c(0.1, 0, 0.2), z = c(1, 2, 3)), x = list(x = c("x", "xl"), z = "z"))
bad("lrcce", object = data.frame(L1.y = c(0.3, 0.4), x = c(1, 2)), x = "w")
ifd <- local({
  set.seed(9)
  p <- expand.grid(id = 1:16, yr = 1:9)
  p$x <- round(rnorm(nrow(p)), 3)
  p$tr <- as.integer(p$id <= 4 & p$yr >= c(6, 6, 7, 7)[pmin(p$id, 4)])
  p$y <- round(0.4 * p$x + rnorm(16)[p$id] * cumsum(rnorm(9))[p$yr] + p$tr + rnorm(nrow(p), 0, 0.2), 3)
  p
})
ok("ifesc", data = ifd, y = "y", d = "tr", unit = "id", time = "yr", x = "x", r = 1, se = "none")
ok("ifesc", data = ifd, y = "y", d = "tr", unit = "id", time = "yr", rmax = 2, nboot = 10, seed = 5)
bad("ifesc", data = ifd[-1, ], y = "y", d = "tr", unit = "id", time = "yr", r = 0)
ok("ivfe", data = axd, y = "crimes", x = c("pm", "temp"), fe = "area", se = "dk", time = "day")
ok("ivfe", data = axd, y = "crimes", endo = "pm", inst = c("w90", "w270"), fe = "area", se = "dk", time = "day",
   lag = 2, ssc = "nk")
bad("ivfe", data = axd, y = "crimes", x = "pm", fe = "area", se = "dk")
ok("ivfe", data = axd, y = "crimes", endo = "pm", inst = "w90", fe = "area", se = "boot", nboot = 20, seed = 2)
bad("ivfe", data = axd, y = "crimes", inst = "w90", x = "temp", fe = "area")
ok("ppmlcf", data = axd, y = "crimes", endo = "pm", inst = c("w90", "w270"), fe = c("area", "day"), nboot = 20,
   seed = 3)
ok("ppmlcf", data = axd, y = "crimes", endo = "pm", inst = c("w90", "w270"), x = "temp", fe = "area",
   expo = "pop", how = "plug", se = "naive")
# counts with more spread than a Poisson's, which the negative binomial needs
axo <- transform(axd, crimes = crimes * (1 + (seq_len(132) * 7) %% 5))
ok("ppmlcf", data = axo, y = "crimes", endo = "pm", inst = c("w90", "w270"), x = "temp", fe = "area",
   family = "nb", se = "naive")
ok("ppmlcf", data = axo, y = "crimes", endo = "pm", inst = "w90", fe = "area", family = "nb", nboot = 10,
   seed = 3)
bad("ppmlcf", data = axd, y = "crimes", endo = "pm", inst = "w90", fe = "area", family = "nb", se = "naive")
bad("ppmlcf", data = axd, y = "crimes", endo = "pm", inst = "w90", fe = "area", family = "nb", how = "plug")
bad("ppmlcf", data = axd, y = "crimes", endo = c("pm", "temp"), inst = "w90", fe = "area")
ok("windiv", dir = c(10, 100, 200, 300, NA, 90))
bad("windiv", dir = c(10, 100), width = 360 / 2^27)
ok("windiv", dir = c(10, 100, 200, 300), width = 120, start = 30, area = c("x", "y", "x", "y"), base = 2,
   edges = "paper")
ok("windiv", dir = c(10, 350, 200, 300), sect = c(225, 285))
ok("windiv", dir = c(10, 20, 200, 210, 300, 100), by = c(1, 1, 2, 2, 3, 3), spd = c(1, 2, 1, 1, 3, 1))
ok("windiv", dir = c(10, 20, 200, 210, 300, 100), by = c(1, 1, 2, 2, 3, 3), avg = "mode")
ok("windiv", dir = c(0, 180, 100, 120, 10, 20), by = c(1, 1, 2, 2, 3, 3), spd = c(2, 2, 1, 1, 0, 0))
ok("windiv", dir = c(10, 20, 200, 210, 300, 100), by = c(1, 1, 2, 2, 3, 3), share = TRUE,
   area = c("x", "x", "y", "y", "x", "x"))
bad("windiv", dir = c(10, 20), width = 70)
ok("invsn", tlow = c(10, 12, 9, NA), tup = c(12, 11, 9, 8))
ok("invsn", tlow = c(10, 5, 2), tup = c(8, 6, 2), brk = c(-Inf, -1, 0, Inf))
ok("invsn", tlow = c(10, 12, 9), tup = c(12, 11, 9.5), sign = "ground", brk = c(-5, 0, 0.5, 5))
ok("invsn", tlow = c(1, 2, 3, 1, 2, 3, 1, NA), tup = c(4, 5, 6, 4, 1, 6, 2, 5), by = c(1, 1, 1, 2, 2, 2, 3, 3))
ok("invsn", tlow = c(1, 2, 3, 1, 2, 3), tup = c(4, 5, 6, 4, 1, 6), by = c("b", "b", "b", "a", "a", "a"),
   rule = "mean", sign = "ground", brk = c(-10, -2, 0, 10))
bad("invsn", tlow = 1, tup = 2, by = c(1, 2))
dws <- data.frame(x = c(0, 50, 0, 20, -40), y = c(0, 0, 0, 10, 30), day = c(1, 1, 2, 2, 3),
                  dir = c(180, 270, 0, 215.5, 95))
dwp <- data.frame(x = c(0, 100, 0, -80, 35), y = c(100, 10, -60, 0, -20))
ok("dwnexp", sx = dws$x, sy = dws$y, sper = dws$day, sdir = dws$dir, rx = dwp$x, ry = dwp$y)
ok("dwnexp", sx = dws$x, sy = dws$y, sper = dws$day, sdir = dws$dir, rx = dwp$x, ry = dwp$y, half = 45, rad = 90,
   from = FALSE, rid = c("a", "b", "c", "d", "e"))
ok("dwnexp", sx = dws$x / 10, sy = dws$y / 10 + 30, sper = dws$day, sdir = dws$dir, rx = dwp$x / 10, ry = dwp$y / 10 + 30,
   rule = "angle", lonlat = TRUE)
ok("dwnexp", sx = dws$x, sy = dws$y, sper = dws$day, sdir = dws$dir, rx = dwp$x, ry = dwp$y, rule = "angle",
   wrap = FALSE, dwt = "div")
ok("dwnexp", sx = c(0, 20), sy = c(0, -10), sper = c(1, 2), sdir = c(200, 120),
   rx = c(-10, 10, 10, -10, 50, 70, 70, 50, -80, 80, 80, -80), ry = c(40, 40, 60, 60, -5, -5, 5, 5, 95, 95, 99, 99),
   rid = rep(1:3, each = 4), rule = "wedge", rad = 100)
# sper left out (NULL since 0.1.0): one period, labelled 1
ok("dwnexp", sx = dws$x, sy = dws$y, sdir = dws$dir, rx = dwp$x, ry = dwp$y)
bad("dwnexp", sx = 0, sy = 0, sper = NULL, sdir = 0, rx = c(1, 2), ry = c(1, 2), rid = c(1, 1), rule = "wedge")
bad("dwnexp", sx = 0, sy = 0, sper = NULL, sdir = 0, rx = 1, ry = 1, half = 200)
bad("dwnexp", sx = 0, sy = 0, sper = NULL, sdir = 0, rx = 1, ry = 1, rad = 0)
ok("tailwd", dir = c(70, 340, 250, NA, 100), spd = c(4, 4, 4, 2, 3))
ok("tailwd", dir = c(70, 90, 250, 260, NA), spd = c(3, 2, 5, 1, 1), by = c(1, 1, 2, 2, 3), agg = "mean", course = 70)
bad("tailwd", dir = 1, spd = c(1, 2))
iwm <- data.frame(x = c(0, 1, 3, 7, 4, 9), y = c(0, 5, 2, 8, 6, 1), v = c(6, 9, 12, NA, 8, 10))
iwt <- data.frame(x = c(2, 1, 50, 5.5, 8, 3.3), y = c(1, 5, 50, 4, 7, 2.2))
ok("idwint", mx = iwm$x, my = iwm$y, mv = iwm$v, tx = iwt$x, ty = iwt$y)
ok("idwint", mx = iwm$x, my = iwm$y, mv = iwm$v, tx = iwt$x, ty = iwt$y, p = 1, k = 3, rad = 6,
   zone = c("b", "a", "b", "a", "b", "a"))
ok("idwint", mx = iwm$x / 10 - 118, my = iwm$y / 10 + 34, mv = iwm$v, tx = iwt$x / 10 - 118, ty = iwt$y / 10 + 34,
   k = 4, rad = 50, lonlat = TRUE)
bad("idwint", mx = 0, my = 0, mv = 1, tx = 0, ty = 0, rad = -1)
gwd <- expand.grid(u = 1:4, v = 1:3, t = 1:2)
gwd$x <- sin(seq_len(24) * 1.3)
gwd$y <- 1 + (0.5 + 0.2 * gwd$u) * gwd$x + cos(seq_len(24)^2 * 0.7) / 3
ok("gtwreg", y = gwd$y, x = gwd["x"], u = gwd$u, v = gwd$v, t = gwd$t, h = c(1.5, 3), tau = c(0, 0.5))
ok("gtwreg", y = gwd$y, x = gwd["x"], u = gwd$u, v = gwd$v, h = c(2, 5), crit = "aicc")
bad("gtwreg", y = gwd$y, x = gwd["x"], u = gwd$u, v = gwd$v, h = 0)
ok("asrule", x = c("l", "h", "h", "m", "l", "h", "m", "h"), y = c("a", "b", "b", "a", "a", "b", "b", "b"))
ok("asrule", x = c(1, 2, 2, 3, 1, 2, 3, 2), y = c("a", "b", "b", "a", "a", "b", "b", "b"), minsup = 0,
   minconf = 0.5, empty = FALSE, nm = c("pm", "ipv"))
bad("asrule", x = 1:2, y = 1)
bad("tailwd", dir = 10, spd = -2)
bad("dwnexp", sx = 0, sy = 100, sper = NULL, sdir = 180, rx = c(0, 10), ry = c(80, 10), lonlat = TRUE)
bad("invsn", tlow = c(1, 2, 3), tup = c(1, 2))
upd <- data.frame(area = rep(c("w1", "w2", "w3", "e1", "e2", "e3"), 10),
                  ax = rep(c(-100, -300, -600, 150, 350, 700), 10),
                  ay = rep(c(0, 200, -200, 100, -100, 0), 10), day = rep(1:10, each = 6),
                  wind = rep(c(270, 90, 260, 80, 280, 100, 270, 90, 275, 95), each = 6))
upd$y <- (seq_len(60) * 7) %% 11 + (upd$ax > 0) * (upd$wind < 180) * 3
upd$temp <- 10 + upd$day / 2
ups <- data.frame(x0 = 0, y0 = -1000, x1 = 0, y1 = 1000)
ok("updwn", data = upd, y = "y", ax = "ax", ay = "ay", day = "day", wind = "wind", src = ups)
ok("updwn", data = upd, y = "y", ax = "ax", ay = "ay", day = "day", wind = "wind", src = ups, area = "area",
   dist = c(0, 250, 1000), norm = "pois", se = "cluster", clus = "day")
ok("updwn", data = upd, y = "y", ax = "ax", ay = "ay", day = "day", wind = "wind", src = ups, area = "area",
   agg = FALSE, wx = "temp", offs = c(-50, 2000))
bad("updwn", data = upd, y = "y", ax = "ax", ay = "ay", day = "day", wind = "wind", src = data.frame(x0 = 0, y0 = 0))
ok("expjn", expo = data.frame(area = c(1, 1, 2), day = c(1, 2, 1), pm = c(5, 7, 6)),
   outc = data.frame(area = c(1, 2, 2), day = c(1, 1, 3), n = c(2, 4, 1)))
bad("expjn", expo = data.frame(area = 1, day = 1), outc = data.frame(area = 1, day = 1))
skd <- data.frame(place = rep(c("a", "b"), each = 8), day = rep(1:8, 2),
                  plume = c(0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1),
                  pm = c(8, 20, 7, 9, 25, 11, 8, 10, 6, 7, 18, 8, 9, 30, 7, 22),
                  seas = rep(rep(c("s1", "s2"), each = 4), 2), near = rep(c("b", "a"), each = 8),
                  dens = c("", "light", "", "", "heavy", "light", "", "", "", "", "medium", "", "", "heavy", "", NA))
ok("smkiv", data = skd, plume = "plume", unit = "place", day = "day", pm = "pm", adj = "own", seas = "seas",
   dens = "dens")
ok("smkiv", data = skd, plume = "plume", unit = "place", day = "day", pm = "pm", adj = "nbr", nbr = "near",
   seas = "seas", cf = "median", by = "seas")
ok("smkiv", data = skd, plume = "plume", unit = "place", day = "day")
bad("smkiv", data = skd, plume = "plume", unit = "place", day = "day", pm = "pm")
ok("exprun", data = data.frame(area = rep(1:2, each = 6), day = rep(1:6, 2),
                              smoke = c(0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1)),
   var = "smoke", unit = "area", day = "day")
bad("exprun", data = data.frame(area = 1, day = 1:3, smoke = c(0, 1, 1)), var = "smoke", unit = "area", day = "day",
    cap = 1e9)
ok("exprun", data = data.frame(area = 1, day = c(1, 2, 4, 5), pm = c(30, 40, 50, 10)), var = "pm", unit = "area",
   day = "day", thr = 25, cap = 2)
bad("exprun", data = data.frame(area = 1, day = c(1, 1), s = c(1, 0)), var = "s", unit = "area", day = "day")
# Environmental crime and dynamic panels
en <- data.frame(year = rep(2016:2019, 5), unit = rep(paste0("u", 1:5), each = 4),
                 stringsAsFactors = FALSE)
en$P <- (seq_len(20) * 7) %% 9 + 1
en$S <- (seq_len(20) * 5) %% 11 + 5
en$cases <- (seq_len(20) * 3) %% 13 + 1
ok("lmdix", y = en$cases, q = en[c("P", "S")], unit = en$unit, time = en$year)
ok("lmdix", y = en$cases, q = en[c("P", "S")], unit = en$unit, time = en$year, type = "space",
   ref = "gmean", fnm = c("rate", "dens", "area"))
ok("lmdix", y = replace(en$cases, 3, 0), q = en[c("P", "S")], unit = en$unit, time = en$year,
   at = c(2016, 2018, 2019), zero = 1e-8)
ok("lmdix", y = replace(en$cases, 3, 0), q = cbind(en$P), unit = en$unit, time = en$year, type = "space",
   at = 2017)
bad("lmdix", y = en$cases, q = en[c("P", "S")], unit = en$unit, time = en$year, zero = -1)
bad("lmdix", y = en$cases, q = en[c("P", "S")], unit = en$unit, time = en$year, fnm = "a")
ep <- data.frame(year = rep(2016:2023, 12), prov = rep(sprintf("p%02d", 1:12), each = 8),
                 stringsAsFactors = FALSE)
ep$cper <- 0.02 + 0.01 * sin(seq_len(96))
ep$ur <- 0.02 + 0.005 * cos(seq_len(96) * 1.3)
ep$cases <- 50 + 9000 * ep$cper + 1500 * ep$ur - 4e5 * ep$cper * ep$ur + sin(seq_len(96) * 2.1) +
  as.integer(substring(ep$prov, 2)) + (ep$year - 2016)
ok("fepnl", y = ep$cases, x = ep[c("cper", "ur")], unit = ep$prov, time = ep$year, int = c("cper", "ur"))
ok("fepnl", y = ep$cases, x = ep[c("cper", "ur")], unit = ep$prov, time = ep$year, int = c("cper", "ur"),
   at = c(0.01, 0.02), ssc = "none", level = 0.9)
ok("fepnl", y = ep$cases, x = ep$cper, unit = ep$prov, time = ep$year, clus = rep(1:4, each = 24))
bad("fepnl", y = ep$cases, x = ep[c("cper", "ur")], unit = ep$prov, time = ep$year, int = "cper")
bad("fepnl", y = ep$cases, x = ep[c("cper", "ur")], unit = ep$prov, time = ep$year, at = 1)
ok("pcdtst", x = sin(seq_len(54)) + rep(cos(1:9), 6), unit = rep(paste0("p", 1:6), each = 9),
   time = rep(1:9, 6))
bad("pcdtst", x = rep(1, 4), unit = c(1, 1, 2, 2), time = c(1, 2, 1, 2))
ok("olsdx", y = ep$cases, x = ep[c("cper", "ur")])
ok("olsdx", y = ep$cases, x = ep[c("cper", "ur")], at = data.frame(cper = c(0.01, 0.03), ur = c(0.02, 0.025)),
   pred = "new", level = 0.9)
ok("olsdx", y = ep$cases, x = ep$cper, int = FALSE, at = 0.02)
bad("olsdx", y = ep$cases, x = cbind(ep$cper, 2 * ep$cper))
bad("olsdx", y = ep$cases, x = ep[c("cper", "ur")], at = c(ur = 1, cper = 2))
bad("olsdx", y = rep(3, 96), x = ep$cper)
set.seed(41)
gd <- data.frame(t = rep(1:6, 30), u = rep(sprintf("g%02d", 1:30), each = 6), stringsAsFactors = FALSE)
mu <- rnorm(30)
gd$x <- rnorm(180) + mu[match(gd$u, unique(gd$u))]
gd$y <- 0
for (i in seq_len(180)) {
  m <- mu[match(gd$u[i], unique(gd$u))]
  gd$y[i] <- if (gd$t[i] == 1) m / 0.5 + rnorm(1) else 0.5 * gd$y[i - 1] + 0.3 * gd$x[i] + m + rnorm(1)
}
gd <- gd[-c(9, 40), ]
ok("gmmpnl", y = gd$y, unit = gd$u, time = gd$t, lagmax = 3, collapse = TRUE)
ok("gmmpnl", y = gd$y, x = gd["x"], unit = gd$u, time = gd$t, gmm = "x", lagmax = c(3, 2), type = "diff",
   trans = "fod", steps = 2, tdum = FALSE)
ok("gmmpnl", y = gd$y, x = gd["x"], unit = gd$u, time = gd$t, iv = "x", collapse = TRUE, robust = FALSE,
   small = TRUE, hmat = "dpd", ar = 3, level = 0.9)
ok("gmmpnl", y = gd$y, unit = gd$u, time = gd$t, lagmax = 4, steps = 2, robust = FALSE, hmat = "id")
bad("gmmpnl", y = gd$y, unit = gd$u, time = gd$t, steps = 2, wc = TRUE, robust = FALSE)
bad("gmmpnl", y = gd$y, x = gd["x"], unit = gd$u, time = gd$t, gmm = "q")
bad("gmmpnl", y = gd$y, unit = gd$u, time = gd$t, lagmin = 3, lagmax = 2)
ok("gmmpnl", y = gd$y, unit = gd$u, time = gd$t, lagmax = 3, collapse = TRUE, small = TRUE)
ok("gmmpnl", y = gd$y, unit = gd$u, time = gd$t, lagmax = 3, collapse = TRUE, small = TRUE, robust = FALSE)
ok("gmmpnl", y = gd$y, unit = gd$u, time = gd$t, type = "diff", small = TRUE, steps = 2, collapse = TRUE)
bad("gmmpnl", y = c(1, 3, 2, 5, 4, 2), unit = c(1, 1, 1, 1, 1, 2), time = c(1:5, 1), type = "diff",
    tdum = FALSE, small = TRUE)
ok("wsctst", y = gd$y, x = gd["x"], unit = gd$u, time = gd$t)
ok("wsctst", y = gd$y, unit = gd$u, time = gd$t, cons = TRUE, ssc = "none")
bad("wsctst", y = c(1, 3, 2, 4, 5), unit = c(1, 1, 1, 2, 2), time = c(1, 2, 3, 1, 3))
cd <- data.frame(t = rep(1:10, 12), u = rep(sprintf("c%02d", 1:12), each = 10), stringsAsFactors = FALSE)
cf <- sin(cd$t * 1.7)
cg <- (1 + seq_len(12) / 10)[match(cd$u, unique(cd$u))]
cd$x <- cg * cf + cos(seq_len(120) * 0.9)
cd$y <- 1 + 0.7 * cd$x + cg * cf + sin(seq_len(120) * 2.3)
cd$tr <- cd$t
ok("ccepnl", y = cd$y, x = cd["x"], unit = cd$u, time = cd$t)
ok("ccepnl", y = cd$y[-c(5, 33)], x = cd["x"][-c(5, 33), , drop = FALSE], unit = cd$u[-c(5, 33)],
   time = cd$t[-c(5, 33)], w = (1 + match(cd$u, unique(cd$u)) %% 3)[-c(5, 33)], level = 0.9)
ok("ccepnl", y = cd$y, x = cd["x"], unit = cd$u, time = cd$t, fac = cd["tr"], cons = FALSE, avg = "x")
bad("ccepnl", y = cd$y, x = ave(cd$x, cd$t), unit = cd$u, time = cd$t)
bad("ccepnl", y = cd$y, x = cd["x"], unit = cd$u, time = cd$t, avg = "q")
ok("ccepnl", y = cd$y, x = cd["x"], unit = cd$u, time = cd$t, pvar = "bsw")
ok("ccepnl", y = cd$y, x = cd["x"], unit = cd$u, time = cd$t, pool = FALSE)
dd <- data.frame(t = rep(1:24, 10), u = rep(sprintf("d%02d", 1:10), each = 24), stringsAsFactors = FALSE)
df <- sin(dd$t * 1.3)
dg <- (1 + seq_len(10) / 7)[match(dd$u, unique(dd$u))]
dd$x <- dg * df + cos(seq_len(240)^2 * 0.37)
dd$y <- 0
for (r in which(dd$t > 1)) {
  dd$y[r] <- 0.4 * dd$y[r - 1] + 0.7 * dd$x[r] + dg[r] * df[r] + sin(r^2 * 0.11)
}
ok("ccepnl", y = dd$y, x = dd["x"], unit = dd$u, time = dd$t, ylag = 1)
ok("ccepnl", y = dd$y, x = dd["x"], unit = dd$u, time = dd$t, ylag = 1, lags = 1, bias = "jack")
ok("ccepnl", y = dd$y, x = dd["x"], unit = dd$u, time = dd$t, ylag = 1, lags = 1, bias = "rma")
bad("ccepnl", y = dd$y, x = dd["x"], unit = dd$u, time = dd$t, ylag = 1, pool = TRUE)
bad("ccepnl", y = dd$y, x = dd["x"], unit = dd$u, time = dd$t, bias = "jack", pool = TRUE)
bad("ccepnl", y = dd$y, x = dd["x"], unit = dd$u, time = dd$t, ylag = 1, lags = 23)
bad("ccepnl", y = dd$y, x = dd["x"], unit = dd$u, time = dd$t, pvar = "bsw", w = (seq_along(dd$y) - 1) %/% 24 + 1)
# Regression discontinuity
set.seed(20261120)
rdd <- data.frame(r = round(runif(300, -1, 1), 4))
rdd$y <- round(1 + 0.8 * rdd$r + 2 * rdd$r^2 * (rdd$r >= 0) +
                 0.5 * (rdd$r >= 0) + rnorm(300, 0, 0.3), 4)
rdd$t <- as.numeric(runif(300) < 0.2 + 0.6 * (rdd$r >= 0))
rdd$g <- sample(1:30, 300, TRUE)
ok("rdloc", data = rdd, y = "y", run = "r")
ok("rdloc", data = rdd, y = "y", run = "r", trt = "t", bw = "user", h = 0.6,
   kern = "epa", ci = "conventional")
ok("rdloc", data = rdd, y = "y", run = "r", bw = "user", h = 0.5,
   kern = "uni", se = "cluster", clus = "g", ssc = "none",
   plac = c(-0.5, 0.5), level = 0.9)
bad("rdloc", data = rdd, y = "y", run = "r", bw = "user")
bad("rdloc", data = transform(rdd, t = 1), y = "y", run = "r", trt = "t")
bad("rdloc", data = data.frame(r = c(-2, -1, 1, 2, 3), y = 1:5), y = "y", run = "r")
bad("rddens", r = c(-1, 0.5, 1))
bad("rdloc", data = rdd, y = "y", run = "r", bw = "user", h = 0.001)
bad("rdloc", data = rdd, y = "y", run = "r", plac = 0)
bad("rdloc", data = rdd, y = "y", run = "r", cut = 5)
ok("rddens", r = rdd$r, b = 0.05, h = 0.5)
ok("rddens", r = rdd$r, cut = 0.1, level = 0.9)
bad("rddens", r = c(1, NA))
# The exponential-mean GMM and the functions that take an estimator
# function. Outside R `est` names the estimator: these calls give R the
# function of that name.
for (f in c("runfx", "hetfx", "ccross", "jntx", "dosebin", "typefx",
            "plcday")) {
  assign(f, local({
    g <- getExportedValue("crimlab", f)
    function(...) {
      a <- list(...)
      if (is.character(a$est)) a$est <- match.fun(a$est)
      do.call(g, a)
    }
  }))
}
# tol = 1e-7: at the default the last Gauss-Newton steps are of the size of
# the rounding of the moments, so their number differs by compiler
ok("expgmm", data = axd, y = "crimes", endo = "pm", inst = c("w90", "w270"),
   x = "temp", fe = "area", se = "hc1", tol = 1e-7)
ok("expgmm", data = axd, y = "crimes", endo = "pm", inst = c("w90", "w270"),
   fe = c("area", "day"), se = "hc1", step = "one", err = "add", ssc = "none",
   level = 0.9, tol = 1e-7)
ok("expgmm", data = axd, y = "crimes", endo = "pm", inst = "w90",
   expo = "pop", se = "hc1", step = "iter")
bad("expgmm", data = axd, y = "crimes", endo = "pm", inst = "pm")
bad("expgmm", data = axd, y = "crimes", endo = "pm", inst = "w90")
ok("runfx", data = axd, y = "crimes", var = "pm", unit = "area", day = "day",
   thr = 22, fe = c("area", "day"))
ok("runfx", data = axd, y = "crimes", var = "pm", unit = "area", day = "day",
   thr = 21, cap = 2, ctrl = "temp", fe = "area", se = "hc1")
bad("runfx", data = axd, y = "crimes", var = "pm", unit = "area", day = "day",
    est = "sum", fe = "area")
axd$g <- rep(c("n", "s", "s"), 44)
ok("hetfx", data = axd, var = "pm", mod = "g", y = "crimes",
   x = c("pm", "temp"), fe = "area")
ok("hetfx", data = axd, var = "pm", mod = "g", how = "split", y = "crimes",
   x = "pm", fe = "area", se = "hc1")
ok("hetfx", data = axd, var = "pm", mod = "g", est = "ivfe", y = "crimes",
   endo = "pm", inst = "w90", x = "temp", fe = "area", se = "hc1")
bad("hetfx", data = axd, var = "pm", mod = "area", y = "crimes", x = "pm",
    fe = "day", how = "x")
# eight weeks for four areas: a stratum of year, month and weekday then
# holds several days, which twelve days running do not give
axc <- data.frame(area = rep(letters[1:4], each = 56), day = rep(1:56, 4))
axc$date <- as.Date("2024-01-07") + axc$day
ic <- seq_len(nrow(axc))
axc$temp <- round(15 + 4 * cos(axc$day / 2) + ic %% 5, 2)
axc$pm <- round(20 + 3 * sin(ic) + 2 * cos(ic / 3) + 0.3 * axc$temp, 2)
axc$crimes <- (axc$day * 3 + ic) %% 7 + rep(0:3 %% 3, each = 56) +
  round(axc$pm / 10)
ok("ccross", data = axc, y = "crimes", unit = "area", day = "date", x = "pm",
   se = "hc1")
ok("ccross", data = axc, y = "crimes", unit = "area", day = "date",
   strat = "ym", ma = "pm", k = 3, x = "pm", ns = c(temp = 3), se = "hc1")
ok("ccross", data = axc, y = "crimes", unit = "area", day = "date",
   lagv = "temp", lag = 1, x = c("pm", "temp"), k = 1)
bad("ccross", data = axc, y = "crimes", unit = "area", day = "date", k = 0)
ok("ccross", data = transform(axc, date = format(date)), y = "crimes",
   unit = "area", day = "date", ma = "pm", x = "pm", se = "hc1")
ok("ccross", data = transform(axc, date = as.numeric(date)), y = "crimes",
   unit = "area", day = "date", x = "pm", se = "hc1")
bad("ccross", data = transform(axc, date = "2024-02-30"), y = "crimes",
    unit = "area", day = "date", x = "pm")
ok("smkiv", data = transform(skd, day = format(as.Date("2024-05-28") + day)),
   plume = "plume", unit = "place", day = "day", pm = "pm", adj = "own")
ok("jntx", data = axd, y = "crimes", x1 = "pm", x2 = "temp", fe = "area",
   se = "hc1")
ok("jntx", data = axd, y = "crimes", x1 = "pm", x2 = "temp", form = "linear",
   ref = c(20, 15), ngrid = 3, p2 = c(0.25, 0.75), fe = "area")
bad("jntx", data = axd, y = "crimes", x1 = "pm", x2 = "temp", p1 = 0.5,
    fe = "area")
ok("dosebin", data = axd, y = "crimes", var = "pm", fe = "area")
ok("dosebin", data = axd, y = "crimes", var = "pm", brk = c(0, 22, 25, 40),
   ref = 2, ctrl = "temp", fe = "area", se = "hc1")
bad("dosebin", data = axd, y = "crimes", var = "pm", brk = c(1, 2),
    fe = "area")
axd$c2 <- (axd$day * 5 + seq_len(132)) %% 4 + round(axd$temp / 6)
ok("typefx", data = axd, ys = c("crimes", "c2"), term = "pm",
   x = c("pm", "temp"), fe = "area")
ok("typefx", data = axd, ys = c("crimes", "c2"), term = "pm", adj = "BH",
   x = "pm", fe = c("area", "day"), se = "hc1")
bad("typefx", data = axd, ys = "crimes", term = c("a", "b"), x = "pm",
    fe = "area")
bad("typefx", data = axd, ys = "crimes", term = "pm", est = "ivfe",
    x = "pm", fe = "area", maxit = 5)
ok("plcday", data = axd, var = "pm", unit = "area", day = "day",
   shifts = c(-1, 1), y = "crimes", x = c("pm", "temp"), fe = "area")
ok("plcday", data = axd, var = "pm", unit = "area", day = "day", shifts = 2,
   est = "ivfe", with = "w90", y = "crimes", endo = "pm", inst = "w90",
   x = "temp", fe = "area", se = "hc1")
bad("plcday", data = axd, var = "pm", unit = "area", day = "day", shifts = 0,
    y = "crimes", x = "pm", fe = "area")
# The palettes, and the rows the plots draw (drawn on no device here)
grDevices::pdf(NULL)
ok("blpal")
ok("blpal", name = "sequential", n = 7)
ok("blpal", name = "grey", n = 7)
ok("blpal", name = "diverging", n = 1)
bad("blpal", name = "x")
bad("blpal", n = 0)
ok("yoypals")
ok("plotcdfs", x = c(3, 1, 2, NA, 5, 4), grp = c("b", "a", "b", "a", "b", "a"))
bad("plotcdfs", x = "a")
ok("plotlrnz", x = c(5, 1, 3, 0, 8))
ok("plotlrnz", x = data.frame(pop = c(1, 0.5), share = c(1, 0.2)))
bad("plotlrnz", x = c(-1, 2))
# plotsvg() is the bridge's own (no R function): its refusal of a plot it
# does not know lists the plots of the table in cli/jsvg.inc, read here
plotsvg <- function(plot, args) {
  s <- readLines(file.path("cli", "jsvg.inc"))
  a <- grep("^const Plot plots\\[\\] = \\{", s)
  b <- a - 1L + grep("};", s[a:length(s)], fixed = TRUE)[1L]
  nm <- unlist(regmatches(s[a:b], gregexpr('\\{"[a-z0-9]+",', s[a:b])))
  nm <- gsub('[{",]', "", nm)
  if (!plot %in% nm) {
    stop("plotsvg: `plot` must be one of ", paste(nm, collapse = ", "), ".",
         call. = FALSE)
  }
  stop("plotsvg: only the refusal is made here", call. = FALSE)
}
bad("plotsvg", plot = "nope", args = list(x = c(1, 2)))
ok("plotgain", x = c(5, 1, 3, 0, 8, 2), grp = rep(c("u", "v"), 3))
bad("plotgain", x = c(5, -1, 3))
ok("plotmult", y = c(3, 4, 5, 6), prd = c(2, 1, 2, 1), grp = c("a", "a", "b", "b"))
ok("plotmult", y = c(3, 4, NA), prd = c("q2", "q1", "q3"))
ok("plothrz", y = c(3, 4, 5, 6, 9, 1), prd = rep(1:3, 2),
   grp = rep(c("a", "b"), each = 3), bands = 2)
bad("plothrz", y = 1:3, prd = 1:3, bands = 9)
ok("plotbump", y = c(3, 4, 5, 5), prd = c(1, 1, 2, 2), grp = c("a", "b", "a", "b"))
ok("plotbump", y = c(3, 4, 5, 6), prd = c(1, 1, 2, 2), grp = c("a", "b", "a", "b"),
   desc = FALSE)
bad("plotbump", y = 1:2, prd = 1:2, grp = c("a", "b"), desc = "x")
ok("plotfnl", obs = c(5, 20, 3, 12), expd = c(6, 10, 4, 11),
   area = c("p", "q", "r", "s"))
ok("plotfnl", obs = c(5, 20, NA, 12), expd = c(6, 10, 4, 11), lvls = 0.9,
   target = 1.2)
bad("plotfnl", obs = 5, expd = 6, lvls = 1)
ok("plotcal", x = as.Date("2024-02-27") + 0:5, y = c(1, 4, 2, 8, 5, 7))
bad("plotcal", x = as.Date("2024-02-27"), y = "a")
dx <- c(2.1, 3.4, 1.9, 5.2, 4.4, 3.3, 2.8, 6.1, 3.9, 4.7, 1.2, 3.0)
dg <- rep(c("a", "b"), 6)
ok("plotrdg", x = dx, grp = dg)
ok("plotrdg", x = c(dx, 9), grp = c(dg, "lone"), bw = "nrd")
ok("plotrdg", x = dx, bw = "ucv")
ok("plotrdg", x = dx, bw = "bcv")
ok("plotrdg", x = dx, bw = "sj")
ok("plotrdg", x = dx, bw = "sj-dpi")
ok("plotrdg", x = dx, bw = 0.4)
ok("plotrdg", x = sin(1:600) * 3 + cos((1:600) / 7), bw = "sj-ste")
ok("plotrdg", x = c(1, 1, 1, 2))
bad("plotrdg", x = "a")
bad("plotrdg", x = 1:3, grp = 1:2)
bad("plotrdg", x = 1:2, grp = c("a", "b"))
bad("plotrdg", x = 1:3, bw = -1)
bad("plotrdg", x = c(1, 1, 1, 1), bw = "ucv")
ok("plotvln", x = c(dx, 9), grp = c(dg, "c"))
ok("plotvln", x = dx, bw = "sj-dpi")
bad("plotvln", x = 1:3, bw = "x")
bad("plotvln", x = 1:2, grp = c("a", "b"))
# hwpwr(): the readings depend on the machine, only the refusals here
bad("hwpwr", dt = -1)
bad("hwpwr", dt = 1, step = 0)
bad("hwpwr", pid = 1.5)
bad("hwpwr", skip = c("rapl", "x"))
bad("hwpwr", paths = c(x = "a"))
bad("hwpwr", rated = c(cpu = -1))
bad("hwpwr", since = data.frame())
# co2fp(): R times an expression, so only the refusals made before it runs
bad("co2fp", loc = "CA-ON", pue = 0.9)
bad("co2fp", loc = "CA-ON", mthd = "x")
bad("co2fp", loc = "XX-NOWHERE")
bad("co2fp", loc = "CA-ON", cores = 1.5)
bad("co2fp", loc = "CA-ON", usage = 2)
bad("co2fp", loc = "CA-ON", usage = c("process", "machine"))
bad("co2fp", loc = "CA-ON", devices = data.frame(kind = "gpu"))
bad("co2fp", loc = "CA-ON", devices = data.frame(kind = "gpu", vendor = "v",
                                                  name = "n", how = "h"))
bad("co2fp", loc = "CA-ON", devices = data.frame(kind = "gpu", vendor = "v",
                                                  name = "n", how = "h",
                                                  watts = -1))
ok("plothex", x = c(1, 2), y = c(2, 1))
ok("plothex", x = c(dx, NA), y = c(rev(dx), 1), bins = 5)
ok("plothex", x = c(1, 1, 1), y = c(2, 2, 2))
ok("plothex", x = sin(1:300) * 10, y = cos((1:300) / 3) - 4, bins = 12)
bad("plothex", x = 1:3, y = "a")
bad("plothex", x = c(1, NA, 3), y = c(NA, 2, 4))
bad("plothex", x = 1:3, y = 1:3, bins = 1)
bad("plothex", x = 1, y = 1)
mpp <- list(a = cbind(c(0, 1, 1, 0), c(0, 0, 1, 1)), b = cbind(c(1, 2, 2, 1), c(0, 0, 1, 1)),
            c = rbind(cbind(c(0, 1, 1), c(1, 1, 2)), NA, cbind(c(1, 2, 2), c(1, 1, 2))))
ok("chomap", polys = mpp, v = c(3, 8, NA))
ok("chomap", polys = unname(mpp), v = c(3, 8, 5), brk = 2, mthd = "equal")
ok("chomap", polys = mpp, v = c(3, 8, 5), brk = c(0, 4, 10))
bad("chomap", polys = mpp, v = c(3, 8))
bad("chomap", polys = mpp, v = c(3, 8, 5), brk = 10)
bad("chomap", polys = list(cbind(c(0, 1), c(0, 1))), v = 1)
ok("smmap", polys = mpp, v = data.frame(`2023` = c(3, 8, NA), `2024` = c(4, 9, 1), check.names = FALSE), brk = 3)
ok("smmap", polys = mpp, v = data.frame(a = c(3, 8, 2), b = c(4, 9, 1)), mthd = "equal")
bad("smmap", polys = mpp, v = matrix(1, 2, 2))
ok("ptmap", x = c(0, 0.2, 0.1, 5, 5.2, 9), y = c(0, 0.1, 0.2, 5, 5.1, 0), cl = c(1, 1, 1, 3, 3, NA))
ok("ptmap", x = cbind(c(0, 1, 2), c(2, 1, 0)))
ok("ptmap", x = data.frame(a = c(0, 1), b = c(2, 3)), cl = c(1, NA))
bad("ptmap", x = c(1, 2), y = c(1, 2), cl = c(0, 1))
bad("ptmap", x = c(1, NA), y = c(1, 2))
ok("prpmap", x = c(0, 3, 0, 1), y = c(0, 0, 4, 1), v = c(4, 1, NA, 4))
ok("prpmap", x = cbind(c(0, 3), c(0, 1)), v = c(2, 8), rmax = 0.5)
bad("prpmap", x = c(0, 3), y = c(0, 1), v = c(2, -8))
bad("prpmap", x = c(0, 3), y = c(0, 1), v = c(2, 8), rmax = 0)
ok("plotevgrid", x = list(
  Rate = evtst(ddb$rate, ddb$town, ddb$year, ddb$first, leads = 2, lags = 2),
  Did = stgdid(ddb$rate, ddb$town, ddb$year, ddb$first, reps = 0)
))
bad("plotevgrid", x = list(1))
bad("plotevgrid", x = list(a = 1))
ok("plotcoh", y = ddb$rate, unit = ddb$town, time = ddb$year, first = ddb$first)
ok("plotcoh", y = ddb$rate, unit = ddb$town, time = ddb$year, first = ddb$first,
   win = c(-3, 2), ma = 1)
ok("plotcoh", y = ddb$rate, unit = ddb$town, time = ddb$year, first = ddb$first,
   win = c(-2, 3), ma = 2, norm = FALSE)
bad("plotcoh", y = "a", unit = 1, time = 1, first = 1)
bad("plotcoh", y = c(1, 2), unit = 1, time = c(1, 2), first = c(1, 2))
bad("plotcoh", y = c(1, 2), unit = c(1, 2), time = c("a", "b"), first = c(1, 2))
bad("plotcoh", y = c(1, 2), unit = c(1, 2), time = c(1, 2), first = c(1, 2), win = c(0, 2))
bad("plotcoh", y = c(1, 2), unit = c(1, 2), time = c(1, 2), first = c(1, 2), ma = 0)
bad("plotcoh", y = c(1, 2), unit = c(1, 2), time = c(1, 2), first = c(1, 2), norm = "yes")
bad("plotcoh", y = c(1, 2), unit = c(1, 1), time = c(1, 2), first = c(1, 1), win = c(-1, 1), ma = 1)
rvd <- c(12, 40, 75, 90, 130, 150, 64, 20, 61, 200)
rvf <- c(NA, 31, 48, NA, 61, NA, 33, NA, 70, 59)
ok("rvwtim", days = rvd, first = rvf, due = 60)
ok("rvwtim", days = rvd, first = rvf, due = 60, cuts = c(30, 60, 120),
   by = rep(c("men", "women"), 5), level = 0.9)
ok("rvwtim", days = c(5, 8), first = c(2, 9), due = 30.5, by = c(1, 2))
bad("rvwtim", days = c(1, -2), first = c(1, 1), due = 5)
bad("rvwtim", days = c(1, 2), first = c(1, -1), due = 5)
bad("rvwtim", days = c(1, 2), first = 1, due = 5)
bad("rvwtim", days = c(1, 2), first = c(1, 1), due = 0)
bad("rvwtim", days = c(1, 2), first = c(1, 1), due = 5, cuts = c(3, 3))
bad("rvwtim", days = c(1, 2), first = c(1, 1), due = 5, by = "a")
bad("rvwtim", days = c(1, 2), first = c(1, 1), due = 5, level = 1)
enm <- c(100, 100, 80, 45, 10, 0, 100, 60, 20, 50)
ok("entcmp", miss = enm)
ok("entcmp", miss = enm, days = c(20, 35, 16, 40, 18, 5, 62, 30, 17, 44),
   by = rep(c("east", "west"), each = 5),
   hours = c(0.4, 1.5, 2.2, 3, 3.5, NA, 0.8, 1, 0.5, 2),
   ref = c(10, 100, 5, 0, 0, 0, 30, 60, 51, 50), cuts = c(20, 50, 75), level = 0.99)
ok("entcmp", miss = c(0, 100, 33.3), cuts = 33.3)
bad("entcmp", miss = c(10, 101))
bad("entcmp", miss = c(10, 20), days = c(1, 2, 3))
bad("entcmp", miss = c(10, 20), days = c(1, -2))
bad("entcmp", miss = c(10, 20), cuts = c(50, 100))
bad("entcmp", miss = c(10, 20), by = c("a", "b", "c"))
bad("entcmp", miss = c(10, 20), level = 0)
bad("entcmp", miss = c(10, 20), hours = c(1, -1))
bad("entcmp", miss = c(10, 20), ref = c(1, 200))
bad("entcmp", miss = c(10, 20), ref = 5)
dmm <- rep(c("a", "b", "c", "d"), c(30, 28, 25, 4))
dmd <- rep(c("remain", "remove", "remain", "remove", "remain", "remove", "remain"),
           c(24, 6, 10, 18, 15, 10, 4))
ok("dmvar", dec = dmd, dm = dmm, out = "remain")
ok("dmvar", dec = dmd, dm = dmm, out = "remove", nmin = 26, level = 0.9)
ok("dmvar", dec = c("y", "y", "y", "y"), dm = c(1, 1, 2, 2), out = "y")
bad("dmvar", dec = c("y", "n"), dm = "a", out = "y")
bad("dmvar", dec = c("y", "n"), dm = c("a", "b"), out = "maybe")
bad("dmvar", dec = c("y", "n"), dm = c("a", "a"), out = "y")
bad("dmvar", dec = c("y", "n"), dm = c("a", "b"), out = "y", nmin = 0.5)
bad("dmvar", dec = c("y", "n"), dm = c("a", "b"), out = "y", level = 2)
# plotopt() keeps the options in the session: cleared after each case
options(crimlab.plot = NULL)
ok("plotopt")
ok("plotopt", palette = "grey", grid = FALSE)
options(crimlab.plot = NULL)
ok("plotopt", bg = "Light Blue", panel = "#FFF", las = 0, cex = 1.2)
options(crimlab.plot = NULL)
ok("plotopt", bg = 3, panel = "12")
options(crimlab.plot = NULL)
bad("plotopt", palette = "neon")
bad("plotopt", grid = "x")
bad("plotopt", cex = -1)
bad("plotopt", las = 7)
bad("plotopt", bg = "notacolour")
bad("plotopt", panel = 1:2)
options(crimlab.plot = NULL)
# prechk(): a table laid out as the published OTIS b03 table, simulated
pkd <- data.frame(
  EndFiscalYear = rep(2021:2022, each = 4),
  Region_AtTimeOfPlacement = rep(c("Central", "Toronto"), 4),
  Institution_AtTimeOfPlacement = rep(c("Quinte Detention Centre",
                                        "Toronto South Detention Centre"), 4),
  Alert_Type = "Mental Health Alert",
  Alert_Presence = rep(c("Yes", "Yes", "No", "No"), 2),
  Number_SegregationPlacements = c(31, 52, 140, 260, 28, 61, 133, 248)
)
ok("prechk", data = pkd, preset = "otis-b03-cnt")
pkb <- pkd[-6]
pkb$Region_AtTimeOfPlacement[1] <- " southern "
bad("prechk", data = pkb, preset = "otis-b03-cnt")
pkm <- data.frame(preset = "my-cnt", generic = "cntreg", arg = c("y", "grp"),
                  column = c("count", "sex"), recode = c("", "f=1;m|has:fem=0"))
bad("prechk", data = data.frame(count = c(4, 30, 6, 41),
                                sex = c("f", "m", "Female", "x")),
    preset = pkm)
ok("prechk", data = data.frame(count = 1:2, sex = c("f", "m")), preset = pkm,
   codes = data.frame(column = "sex", value = c(" F", "m")))
bad("prechk", data = data.frame(count = 1, sex = "x"), preset = pkm,
    codes = data.frame(column = "sex", value = "f"))
bad("prechk", data = pkd, preset = "no-such")
bad("prechk", data = pkd, preset = 3)
bad("prechk", data = 1:3, preset = "otis-b03-cnt")
bad("prechk", data = pkd, preset = "otis-b03-cnt", codes = data.frame(a = 1))
bad("prechk", data = pkd, preset = data.frame(preset = "p", generic = "g",
                                              arg = "recipe", column = "zap"))
# yoyhtml(): the page R writes, compared byte for byte (without `file` the
# command line returns it)
yh <- function(...) {
  f <- tempfile(fileext = ".html")
  on.exit(unlink(f))
  yoyhtml(file = f, ...)
  txt <- rawToChar(readBin(f, "raw", file.size(f)))
  Encoding(txt) <- "UTF-8"
  add("yoyhtml", list(...), js(txt))
}
yhd <- yoypx(c(812, 845, 790, 120, 131, 98), rep(2021:2023, 2),
             rep(c("Assault", "Robbery"), each = 3))
yh(x = yhd, title = "Reported offences (simulated) & more", better = "lower")
yh(x = yoypx(c(812, 845, 790), 2021:2023), bars = FALSE, pal = "safe",
   better = "higher", notes = c("a <note>", "tab\there"), digits = 2)
yh(x = yoylbl(yoypx(c(4100, 3900, 4400), 2021:2023), fylbl),
   title = "Days in segregation (simulated)", pal = "mono", lag = 2)
yh(x = yoypx(c(4, 0, 6, 8), 1:4), sub = "zero base")
bad("yoyhtml", x = 1, file = "a.html")
bad("yoyhtml", x = yhd, file = "a.html", pal = "neon")
bad("yoyhtml", x = yhd, file = "a.html", better = "up")
bad("yoyhtml", x = yhd, file = "a.html", bars = "x")
bad("yoyhtml", x = yhd, file = "a.html", notes = 1)
bad("yoyhtml", x = yhd, file = "a.html", digits = 16)
bad("yoyhtml", x = yhd, file = "a.html", lag = -1)
# yoypdf(): the PDF R writes, compared byte for byte (without `file` the
# command line returns it)
yp <- function(...) {
  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f))
  yoypdf(file = f, ...)
  add("yoypdf", list(...), js(rawToChar(readBin(f, "raw", file.size(f)))))
}
yp(x = yhd, title = "Reported offences (simulated)", better = "lower")
yp(x = yoypx(c(812, 845, 790), 2021:2023), pal = "safe", better = "higher",
   notes = c("a (note) \\ here", "café — dash"), digits = 2)
yp(x = yoypx(seq_len(80) + 100, seq_len(80)), height = 4, width = 7.5)
yp(x = yoylbl(yoypx(c(4100, 3900, 4400), 2021:2023), fylbl), lag = 2,
   sub = "fiscal years", pal = "mono")
bad("yoypdf", x = yhd, file = "a.pdf", width = 1)
bad("yoypdf", x = yhd, file = "a.pdf", height = 201)
bad("yoypdf", x = yhd, file = "a.pdf", lag = 0)
bad("yoypdf", x = yhd, file = "a.pdf", pal = "neon")
# polrpttxt(): the text of reports of R's vrfpol()
ok("polrpttxt", report = vrfpol("pm25", expomean = 9, expoprev = 1,
                                brate = 750, pop = 2.8e6, reg = "Toronto",
                                years = "2019-2023"))
ok("polrpttxt", report = vrfpol("no2", demo = TRUE))
ok("polrpttxt", report = vrfpol("no2", expomean = 20, expoprev = 1,
                                brate = 0.008))
ok("polrpttxt", report = vrfpol("no2", expomean = 8, expoprev = 0.25,
                                pop = 1234567.89, y = "chiast"))
ok("polrpttxt", report = vrfpol("no2"))
bad("polrpttxt", report = list(1))
bad("polrpttxt", report = list(status = "ok"))
# vrfpol(): the report from the demo data and from numbers; an argument
# the pipeline cannot use is an error report, not an R error
ok("vrfpol", poll = "no2", demo = TRUE)
ok("vrfpol", poll = "PM2.5", demo = TRUE, y = "ihd", reg = "Toronto",
   years = "2019-2023")
ok("vrfpol", poll = "pm25", demo = TRUE, y = "stroke")
ok("vrfpol", poll = "no2", demo = TRUE, y = "chiast", brate = 0.012,
   basrateper = 1)
ok("vrfpol", poll = "O3", demo = TRUE)
ok("vrfpol", poll = "pm25", expomean = 9, expoprev = 1, brate = 750,
   pop = 2.8e6)
ok("vrfpol", poll = "no2", expomean = 8, expoprev = 0.25, pop = 1234567.89,
   y = "chiast")
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 1, brate = 0.008)
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 0.5, brate = 0.5,
   rare = TRUE)
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 0.5, brate = 2e4,
   hirate = TRUE)
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 0.5, brate = 2e4)
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 1, pop = 2e10)
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 1, y = "stroke")
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 1, ref = numeric(0))
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 1, ref = "ten")
ok("vrfpol", poll = "no2")
ok("vrfpol", poll = "no2", expomean = 20)
ok("vrfpol", poll = "no2", demo = TRUE, expomean = 20, expoprev = 1)
ok("vrfpol", poll = "no2", demo = "yes")
ok("vrfpol", poll = "no2", expomean = c(20, 30), expoprev = 1)
ok("vrfpol", poll = "no2", expomean = 20, expoprev = 1, basrateper = 0)
ok("vrfpol", poll = "no2", expcsv = "no/such.csv")
bad("vrfpol", poll = 1)
# vrfpol() on the files of cli/vp, run in cli/: these lines go to
# cli/testf.tsv, which cli/test.sh and the Python tests run in cli/ (the
# WebAssembly build has no files to read)
nf <- length(cases)
owd <- setwd("cli")
ok("vrfpol", poll = "no2", expcsv = "vp/grp.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/grp.csv.gz", reg = "Toronto")
ok("vrfpol", poll = "pm25", expcsv = "vp/drop.csv", y = "ihd")
ok("vrfpol", poll = "no2", expcsv = "vp/naps.csv")
ok("vrfpol", poll = "pm25", expcsv = "vp/naps.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/txt.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/neg.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/ragged.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/dup.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/empty.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/quote.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/inc.csv")
ok("vrfpol", poll = "no2", expcsv = "vp/noexp.csv")
ok("vrfpol", poll = "no2", expcsv = "vp")
ok("vrfpol", poll = "no2", expcsv = "vp/grp.csv", demo = TRUE)
# pngrd(), pnmrd() and wavrd() on the files their help-page examples write
ok("pngrd", file = "vp/img.png")
ok("pnmrd", file = "vp/img.pgm")
ok("wavrd", file = "vp/tone.wav")
setwd(owd)
fcases <- cases[-seq_len(nf)]
cases <- cases[seq_len(nf)]
ok("rndalc", n = 10, seed = 3)
ok("rndalc", arms = c("drug", "placebo"), ratio = c(2, 1), strata = c(a = 6, b = 7), seed = 9)
ok("rndalc", n = 7, block = 0, seed = 4)
bad("rndalc", n = 10, block = 5, seed = 1)
bad("rndalc", n = 10, strata = c(a = 4, b = 5), seed = 1)
bpd <- data.frame(y = c(3.1, 0.4, 2.2, 5.0, 1.7, 2.9, 0.8, 4.4, 1.1, 3.6), t = c(1, 0, 0, 1, 1, 0, 1, 0, 0, 1),
                  b = rep(c("a", "b", "c"), c(4, 4, 2)))
ok("blkprm", data = bpd, y = "y", d = "t", block = "b", exact = TRUE)
ok("blkprm", data = bpd, y = "y", d = "t", block = "b", stat = "strat", alt = "greater", exact = TRUE)
ok("blkprm", data = bpd, y = "y", d = "t", block = "b", nperm = 50, seed = 3)
bad("blkprm", data = bpd, y = "y", d = "y", block = "b", exact = TRUE)
ok("blkprm", data = bpd, y = "y", d = "t", block = "b", exact = TRUE, ci = TRUE)
ok("blkprm", data = bpd, y = "y", d = "t", block = "b", stat = "rank", exact = TRUE, ci = TRUE, level = 0.9)
ok("blkprm", data = bpd, y = "y", d = "t", block = "b", stat = "strat", alt = "less", nperm = 40, seed = 2, ci = TRUE)
ok("blkprm", data = bpd, y = "y", d = "t", block = "b", stat = "rank", nperm = 40, seed = 2)
bad("blkprm", data = bpd, y = "y", d = "t", block = "b", nperm = 1e7, ci = TRUE, seed = 1)
ok("pwranv", k = 3, n = c(20, 40), f = c(0.1, 0.25))
ok("pwranv", k = 4, f = c(0, 0.25, 0.4), power = 0.8, alpha = 0.01)
bad("pwranv", k = 3, f = 0.25)
bad("pwranv", k = 3, n = 1, f = 0.25)
ok("pwrsim", n = c(8, 12), eff = c(0, 1), nsim = 40, seed = 2)
ok("pwrsim", n = 10, eff = 0.3, fam = "binary", p0 = 0.2, ratio = 2, alt = "greater", nsim = 30, seed = 5)
ok("pwrsim", n = 6, eff = 2, fam = "poisson", mu0 = 2, test = "perm", nperm = 39, nsim = 20, seed = 7)
bad("pwrsim", n = 10, eff = 0.6, fam = "binary", p0 = 0.5, seed = 1)
fcd <- local({
  set.seed(14)
  d <- data.frame(age = round(runif(30, 18, 60)), t = rep(0:1, 15))
  d$y <- round(0.5 * d$t + 0.02 * d$age + rnorm(30), 3)
  d$c1 <- round(rnorm(30), 3)
  d$c2 <- round(d$t + rnorm(30, sd = 0.2), 3)
  d
})
ok("falsctl", data = fcd, y = "y", d = "t", nc = c("c1", "c2"), x = "age")
ok("falsctl", data = fcd, d = "t", nc = c("c1", "c2"), se = "iid", adj = "BH", nperm = 30, seed = 2)
bad("falsctl", data = fcd, y = "y", d = "t", nc = "t")
ok("plntfx", data = fcd, y = "y", d = "t", x = "age", eff = c(0, 1), nrep = 15, seed = 4)
ok("plntfx", data = fcd, y = "y", d = "t", eff = 0.5, nrep = 10, se = "iid", tol = 0.1, seed = 8)
bad("plntfx", data = fcd, y = "y", d = "t", eff = 1, nrep = 1, seed = 1)
ok("specrv", data = fcd, y = c("y", "c2"), d = "t", opt = c("age", "c1"), nsim = 20, seed = 3)
ok("specrv", data = fcd, y = "y", d = "t", x = "age", se = "iid", null = "boot", nsim = 15, seed = 6)
bad("specrv", data = fcd, y = "y", d = "t", x = "age", opt = "age")
gwd <- local({
  set.seed(15)
  d <- data.frame(age = round(rnorm(40, 35, 10)), prior = rpois(40, 1.5))
  d$s <- rbinom(40, 1, plogis(-0.3 + 0.04 * (d$age - 35) + 0.3 * d$prior))
  d$t <- ifelse(d$s == 1, rep(0:1, 20), NA)
  d$y <- ifelse(d$s == 1, round(0.6 * d$t + 0.03 * d$age + rnorm(40), 3), NA)
  d
})
ok("gensw", data = gwd, s = "s", x = c("age", "prior"))
ok("gensw", data = gwd, s = "s", x = "age", target = "transport", trim = 0.05, bins = 4)
bad("gensw", data = gwd, s = "s", x = "s")
ok("trnsp", data = gwd, y = "y", d = "t", s = "s", x = c("age", "prior"), nboot = 20, seed = 3)
ok("trnsp", data = gwd, y = "y", d = "t", s = "s", x = "age", target = "generalize", trim = 0.05, nboot = 0)
bad("trnsp", data = gwd, y = "y", d = "t", s = "s", x = "y")
rtd <- local({
  set.seed(16)
  d <- data.frame(prior = rpois(30, 2), t = rep(0:1, 15))
  d$y <- round(10 - 2 * d$t + 1.5 * d$prior + rnorm(30, sd = 2), 3)
  d$b <- c(rep(0:1, 7), 1, 1, rep(1:0, 7))
  d
})
ok("rcttml", data = rtd, y = "y", d = "t", x = "prior")
ok("rcttml", data = rtd, y = "b", d = "t", x = "prior", fam = "binomial", g = 0.5)
ok("rcttml", data = rtd, y = "y", d = "t", x = "prior", inter = TRUE, gx = TRUE, bounds = c(-10, 40))
bad("rcttml", data = rtd, y = "y", d = "t", gx = TRUE)
ok("rcttml", data = rtd, y = "y", d = "t", x = "prior", se = "hc2")
ok("rcttml", data = rtd, y = "y", d = "t", x = "prior", inter = TRUE, se = "hc2")
ok("rcttml", data = rtd, y = "b", d = "t", x = "prior", fam = "binomial", se = "if")
ok("rcttml", data = rtd, y = "y", d = "t", x = "prior", gx = TRUE, se = "if")
bad("rcttml", data = rtd, y = "b", d = "t", x = "prior", fam = "binomial", se = "hc2")
rsd <- local({
  i <- 1:60
  data.frame(x = c("a", "b", "c")[(i * 7 + i %/% 5) %% 3 + 1], y = c("no", "yes")[((i * 5 + i %/% 7) %% 2) + 1],
             w = 1 + (i * 13) %% 9, st = rep(c("s1", "s2", "s3"), each = 20), psu = rep(1:12, each = 5),
             N = rep(c(10, 8, 12), each = 20), stringsAsFactors = FALSE)
})
ok("rscchi", x = rsd$x, y = rsd$y, w = rsd$w, strata = rsd$st, psu = rsd$psu)
ok("rscchi", x = rsd$x, y = rsd$y, w = rsd$w, strata = rsd$st, psu = rsd$psu, fpc = rsd$N)
ok("rscchi", x = rsd$x, y = rsd$y)
bad("rscchi", x = rsd$x, y = rsd$y, strata = rsd$st, psu = rsd$st)
mpd <- data.frame(x = c(1, 2, 4, 7, 11, 16, 22, 29, 37, 46, 3.2, 20, 9, 13),
                  y = c(2, 4, 8, 14, 22, 32, 44, 58, 74, 92, NA, NA, 17, 27),
                  z = c(1, NA, 3, 2, 5, 4, NA, 7, 9, 8, 2, 4, 5, 6))
ok("mipmm", data = mpd, y = "y", x = "x", m = 2, k = 1, ridge = 0, seed = 1)
ok("mipmm", data = mpd, y = c("y", "z"), x = "x", m = 3, k = 2, maxit = 2, fy = "y", fx = c("x", "z"), seed = 5)
bad("mipmm", data = mpd, y = "y", x = "x", fx = "x")
invisible(grDevices::dev.off())
ok("pscred", days = c(10, 30, 45))
ok("pscred", days = c(10, 30, 45), ratio = c(1, 1.5, 1.5), sentence = 60)
bad("pscred", days = 10, ratio = 2)
bad("pscred", days = c(1, 2, 3), sentence = c(1, 2))
ok("synfix", kind = "otis-b02", n = 12, seed = 3)
ok("synfix", kind = "cuof", n = 4)
ok("synfix", kind = list(a = c("x", "y", "z"), b = 5:9), n = 6, seed = 7)
ok("synfix")
bad("synfix", kind = "otis-z99")
bad("synfix", kind = "otis-a01", n = 0)
ok("ovrtxt", x = c("<h2>The Team</h2><p>WO\n#1 Interviewed</p><p>WO&nbsp;#2</p>", NA, "a  b\r\nc"))
ok("ovrtxt", x = "<p>a</p>", html = FALSE)
bad("ovrtxt", x = 1)
ok("ovrdte", x = c("January 5, 2023", "le 1er f\u00e9vrier 2021", "February 30, 2023, then March 2, 2023", NA,
                   "no date"))
bad("ovrdte", x = 20230105)
ok("ovrsch")
bad("ovrsch", preset = "iio")
ovrrep <- paste0("<h1>Report - Case # 23-OFD-001</h1><p>On January 6, 2023, the Barrie Police Service ",
                 "contacted the SIU. A 34-year-old man was injured.</p><p>Number of SIU Investigators assigned: 3</p>",
                 "<p>WO\n#1</p><p>WO #2</p><h2>Analysis and Director's Decision</h2><p>There are no reasonable ",
                 "grounds.</p><p>Date: April 28, 2023</p><p>Joseph Martino</p><p>Director</p>")
ok("ovrpar", x = c(ovrrep, NA, "<p>not a report</p>"))
ok("ovrpar", x = "File: 2024-117\nOfficer #1 and Officer #2", schema = data.frame(name = c("f", "o"),
   rule = c("after", "tag"), cue = c("File:", "Officer"), alt = "", sect = ""))
bad("ovrpar", x = "a", schema = data.frame(name = "f", rule = "regex", cue = "", alt = "", sect = ""))
ok("ovrsoc", x = c("Subject Officials\nSO #1 Interviewed\nSO #2 Declined", "SO #1 and SO #3 were designated.",
                   "The SIU designated three subject officers.", "There was no subject official.",
                   "Witness Officials\nWO #1\nWO #2", "No officers are named here.", NA))
ok("ovrsoc", x = "Agents impliqu\u00e9s\nAI no 1\nAI no 2", tag = "AI", term = "agent impliqu\u00e9", wtag = "AT",
   head = "Agents impliqu\u00e9s")
bad("ovrsoc", x = "a", tag = c("SO", "AI"))
ok("ovrkwd", x = c("The man had a history of schizophrenia; a crisis team came.",
                   "<p>An <b>Indigenous</b> woman, in a mental health crisis.</p>", "Blackburn Road; the EDPs unit", NA))
ok("ovrkwd", x = c("A Taser and a baton.", "none"), vocab = list(force = c("taser", "baton"), dog = "police dog"))
bad("ovrkwd", x = "a", vocab = 3)
ok("ovrchk", data = data.frame(case_number = c("23-OFD-001", "23-OFD-1", NA, "24-TCI-140"),
                              date_of_incident_iso = c("2023-01-05", "2023-02-30", "", "5 Jan 2023"),
                              number_of_subject_officials = c(1, 2.5, NA, 100000),
                              charges_recommended = c("FALSE", "maybe", "yes", NA)),
   shape = c(case_number = "99-AAA-999|99-AA-999"))
bad("ovrchk", data = data.frame(a = 1), shape = c(b = "999"))
tbd <- data.frame(year = rep(2019:2023, 2), svc = rep(c("A", "B"), each = 5),
                  n = c(120, 131, 98, 105, 140, 30, 28, 41, 25, 33), pop = rep(c(50000, 12000), each = 5))
ok("tabrpt", data = tbd, value = "n", prd = "year", by = "svc", pop = "pop", rnd = 5)
ok("tabrpt", data = tbd[1:5, ], value = "n", prd = "year")
bad("tabrpt", data = tbd, value = "m", prd = "year")
bad("tabrpt", data = data.frame(t = rep(1:3, 2), g1 = rep(c("a / b", "a"), each = 3), g2 = rep(c("c", "b / c"), each = 3), n = 1:6), value = "n", prd = "t", by = c("g1", "g2"))
bad("tabrpt", data = transform(tbd, n = -n), value = "n", prd = "year")
bad("tabrpt", data = transform(tbd, year = as.character(year)), value = "n", prd = "year")
bad("tabrpt", data = transform(tbd, pop = 0), value = "n", prd = "year", pop = "pop")
# cramerv(), drfttab(), drftcal() and the rules of valrules() (cli/jval.inc)
tcv <- matrix(c(30, 6, 2, 9, 14, 3, 1, 4, 11), 3)
ok("cramerv", tbl = tcv)
ok("cramerv", tbl = tcv, biascor = FALSE, level = 0.99)
ok("cramerv", tbl = rbind(cbind(tcv, 0), 0))
ok("cramerv", tbl = matrix(c(5, 7), 1))
ok("cramerv", tbl = matrix(c(300, 60, 90, 140), 2))
bad("cramerv", tbl = matrix(c(1, -2, 3, 4), 2))
bad("cramerv", tbl = matrix(c(1, NA, 3, 4), 2))
bad("cramerv", tbl = tcv, biascor = "yes")
bad("cramerv", tbl = 1:4)
bad("cramerv", tbl = tcv, level = 2)
dtr <- data.frame(age = 20 + (1:60 * 7) %% 41, ch = rep(c("a", "b", "c"), 20),
                  ok = rep(c(TRUE, FALSE, TRUE, TRUE), 15), only1 = 1, stringsAsFactors = FALSE)
dtc <- data.frame(age = 26 + (1:60 * 11) %% 41, ch = rep(c("a", "a", "b", "c", "a", "b"), 10),
                  ok = rep(c(TRUE, FALSE), 30), only2 = 1, stringsAsFactors = FALSE)
ok("drfttab", ref = dtr, cur = dtc)
ok("drfttab", ref = dtr, cur = dtc, alpha = 0.2, psithr = 0.1, psiminn = 10, bins = 5)
ok("drfttab", ref = dtr, cur = dtr)
ok("drfttab", ref = dtr[1:30, ], cur = dtc, psiminn = 31)
ok("drfttab",
   ref = data.frame(n = c(NA_real_, NA, NA, NA), l = c("a", "a", "a", "a"), m = c(1, 2, 3, 4),
                    v = c(NA, NA, NA, NA), w = c(NA, NA, NA, NA), stringsAsFactors = FALSE),
   cur = data.frame(n = c(1, 2, 3, 4), l = c("a", "a", "a", "a"), m = c("x", "y", "x", "y"),
                    v = c("p", "q", "p", "q"), w = c(NA, NA, NA, NA), stringsAsFactors = FALSE))
ok("drfttab", ref = data.frame(k = c("a", "b", "c"), stringsAsFactors = FALSE),
   cur = data.frame(k = c("d", "e"), stringsAsFactors = FALSE))
bad("drfttab", ref = dtr, cur = data.frame(other = 1))
bad("drfttab", ref = 1, cur = dtc)
bad("drfttab", ref = dtr, cur = dtc, alpha = 1)
bad("drfttab", ref = dtr, cur = dtc, psithr = 0)
bad("drfttab", ref = dtr, cur = dtc, psiminn = 1.5)
bad("drfttab", ref = dtr, cur = dtc, bins = 1)
dcl <- data.frame(x = (1:40 * 7) %% 23, g = rep(c("a", "b"), 20), stringsAsFactors = FALSE)
ok("drftcal", data = dcl, n = 12, alpha = 0.2)
ok("drftcal", data = dcl, n = 5, alpha = 0.3, seed = 7, psithr = 0.05, psiminn = 5, bins = 4)
ok("drftcal", data = dcl[1:9, ], n = 3)
bad("drftcal", data = dcl[1:3, ])
bad("drftcal", data = dcl, n = 0)
bad("drftcal", data = dcl, seed = -1)
bad("drftcal", data = dcl, n = 2, alpha = 2)
bad("drftcal", data = dcl, n = 2, bins = 1)
ok("ruleinset", col = "div", set = c("11", "14"))
ok("ruleinset", col = "year", set = 2019, napass = FALSE, sev = "fatal")
ok("rulebtw", col = "year", lo = 2000, hi = 2026)
ok("rulebtw", col = "share", lo = 0.25, hi = 1e6, napass = FALSE)
ok("rulenull", col = "age")
ok("ruleuniq", col = "id", sev = "fatal")
ok("rulerx", col = "div", pat = "^[0-9]{2}$")
ok("ruleincr", col = "year")
ok("ruleincr", col = "year", strict = TRUE)
ok("rulemad", col = "n")
ok("rulemad", col = "n", n = 2.5, napass = FALSE)
ok("rulecmpl")
ok("rulecmpl", sev = "fatal")
ok("ruledstn")
ok("ruledstn", cols = c("year", "div"))
ok("ruledstn", cols = "year")
ok("rulecolcnt", n = 3)
bad("rulebtw", col = "year", lo = 2026, hi = 2000)
bad("rulebtw", col = "", lo = 0, hi = 1)
bad("rulebtw", col = "year", lo = "a", hi = 1)
bad("ruleinset", col = "div", set = character(0))
bad("ruleinset", col = "div", set = "a", napass = "no")
bad("rulerx", col = "div", pat = "(")
bad("rulerx", col = "div", pat = strrep("a", 257))
bad("rulemad", col = "n", n = 0)
bad("rulecolcnt", n = 1.5)
bad("ruledstn", cols = character(0))
dvr <- data.frame(year = c(2019, 2020, 2021, 2021), n = c(410, 395, 9000, 402), div = c("11", "14", "14", "5X"),
                  m = c(1, NA, 3, 4), stringsAsFactors = FALSE)
ok("valrules", data = dvr, rules = list(
  rulebtw("year", 2000, 2020), ruleincr("year", strict = TRUE), rulemad("n", 5), rulerx("div", "^[0-9]{2}$"),
  ruledstn(c("year", "div")), rulecolcnt(3), rulecmpl(), rulenull("m"), ruleuniq("year"),
  ruleinset("div", c("11", "14")), rulebtw("div", 0, 1), rulenull("nocol"), ruleuniq("div", sev = "fatal"),
  rulemad("m", 1, napass = FALSE), ruledstn(), ruleinset("year", c(2019, 2020)), ruleincr("div"),
  rulebtw("m", 0, 3, napass = FALSE), ruledstn("year"), ruledstn("nocol")))
ok("valrules", data = dvr, rules = list(list(rule = "btw", col = "year", lo = 2000, hi = 2020), list(rule = "cmpl")))
ok("valrules", data = dvr, rules = rulenull("m"))
ok("valrules", data = dvr, rules = list(rulecolcnt(4), ruleincr("year"), rulemad("n", 1e6)))
ok("valrules", data = dvr[4, ], rules = list(rulerx("div", "^[0-9]{2}$"), ruleincr("year", strict = TRUE), rulecolcnt(2)))
ok("valrules", data = dvr, rules = list())
ok("valrules", data = data.frame(id = c(1, 1, NA, NA, 2), k = c(TRUE, NA, FALSE, TRUE, TRUE)),
   rules = list(ruleuniq("id"), rulemad("id", 1), rulebtw("k", 1, 1), ruleincr("k"), rulenull("k")))
ok("valrules", data = dvr, rules = list(rulenull("m"), rulenull("m", sev = "fatal")))
bad("valrules", data = dvr, rules = list(list(rule = "btw", col = "year")))
bad("valrules", data = dvr, rules = list(list(rule = "zzz")))
bad("valrules", data = dvr, rules = 3)
bad("valrules", data = 1, rules = list())
# alcohol and drug use (R/adx.R, cli/jval.inc)
ok("ebac", drinks = 4, weight = 180, hours = 2, unit = "lb")
ok("ebac", drinks = 4, weight = 81.6, hours = c(0, 1, 2, 3))
ok("ebac", drinks = 4, weight = 81.6, hours = 2, sex = "female")
ok("ebac", drinks = c(2, 5, NA), weight = c(70, 70, 70), hours = 1, sex = c("male", "female", "male"))
ok("ebac", drinks = 5, weight = 62, hours = 3, sex = "female", height = 164, beta = 0.017, grams = 13.6)
ok("ebac", drinks = 4, weight = c(62, 75), hours = 3, sex = c("female", "male"), height = c(164, 178),
   beta = 0.0017, grams = 13.6)
ok("ebac", drinks = 4, weight = 80, hours = 2, r = 0.68, beta = 0.02, grams = 10)
ok("ebac", drinks = 1, weight = 80, hours = 10)
bad("ebac", drinks = 4, weight = 0, hours = 2)
bad("ebac", drinks = -1, weight = 80)
bad("ebac", drinks = 4, weight = 80, hours = -1)
bad("ebac", drinks = 4, weight = 80, sex = "other")
bad("ebac", drinks = 4, weight = 80, height = 0)
bad("ebac", drinks = 4, weight = 400, sex = "female", height = 100)
bad("ebac", drinks = 4, weight = 80, r = 0)
bad("ebac", drinks = 4, weight = 80, beta = -1)
bad("ebac", drinks = 4, weight = 80, grams = 0)
bad("ebac", drinks = c(1, 2), weight = c(60, 70, 80))
ok("ebac", drinks = 4, weight = c(60, 100), hours = 1, sex = "male", height = 170)
ok("ebac", drinks = 4, weight = c(60, 100, 75), hours = 1, sex = "female", height = c(170, 180, 165))
ok("stddrk", vol = c(341, 142, 43), abv = c(5, 12, 40))
ok("stddrk", vol = 750, abv = 13, std = "us")
ok("stddrk", vol = 750, abv = 13, std = "uk")
ok("stddrk", vol = 750, abv = 13, grams = 13.6)
bad("stddrk", vol = 341, abv = 500)
bad("stddrk", vol = -1, abv = 5)
bad("stddrk", vol = 341, abv = 5, grams = 0)
ok("hvydrk", drinks = c(2, 3, 4, 5, NA), sex = "female")
ok("hvydrk", drinks = c(2, 3, 4, 5, NA), sex = "male")
ok("hvydrk", drinks = 6, sex = c("female", "male"), f = 7, m = 6)
ok("lrdg", drinks = c(2, 3, 4, 5, NA), sex = c("female", "male", "male", "female", "male"))
ok("lrdg", drinks = 3, sex = "male", m = 2)
bad("hvydrk", drinks = -1, sex = "male")
bad("hvydrk", drinks = 1, sex = "x")
bad("lrdg", drinks = 1, sex = "male", f = -1)
bad("lrdg", drinks = c(1, 2, 3), sex = c("male", "female"))
adt <- rbind(c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0), c(3, 2, 2, 1, 1, 0, 1, 1, 0, 2), c(4, 4, 4, 3, 3, 2, 3, 3, 4, 4))
ok("auditc", x = adt, sex = c("female", "male", "male"))
ok("auditc", x = adt)
ok("auditc", x = adt[, 1:3], sex = "female")
ok("auditc", x = as.data.frame(adt))
ok("auditc", x = rbind(adt[1, ], c(3, 2, 2, 1, NA, 0, 1, 1, 0, 2)), sex = "male")
bad("auditc", x = cbind(adt[, 1:9], 3))
bad("auditc", x = adt[, 1:9])
bad("auditc", x = adt, sex = c("male", "female"))
ok("dast10", x = rbind(c(1, 0, 1, 0, 0, 0, 0, 0, 0, 0), c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1), c(1, 1, 0, 1, 1, 1, 1, 1, 1, 1)))
bad("dast10", x = rbind(c(0, 0, 0, 2, 0, 0, 0, 0, 0, 0), c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0)))
ok("cudit", x = rbind(c(1, 0, 0, 0, 0, 0, 0, 0), c(4, 3, 2, 1, 2, 1, 2, 4), c(4, 4, 0, 0, 0, 0, 0, 0)))
bad("cudit", x = rbind(c(0, 0, 0, 0, 0, 0, 0, 1), c(0, 0, 0, 0, 0, 0, 0, 0)))
ok("canast", x = rbind(c(1, 0, 0, 0, 0, 0), c(3, 2, 0, 0, 0, 0), c(4, 4, 3, 3, 2, 2), c(1, NA, 0, 0, 0, 0)))
bad("canast", x = rbind(c(1, 0, 0, 0, 3, 0), c(0, 0, 0, 0, 0, 0)))
bad("canast", x = rbind(c(1, 0, 0, 0, 0, 0, 0, 0), c(0, 0, 0, 0, 0, 0, 0, 0)))
# intervals of a survey proportion and the quality of an estimate (R/svyci.R)
ok("svypci", est = 0.87431693989071035, se = 0.02035947724462743, n = 183, df = 14, trunc = FALSE)
ok("svypci", est = 0.87431693989071035, se = 0.02035947724462743, n = 183, df = 14)
ok("svypci", est = 0.87431693989071035, se = 0.02035947724462743, n = 183, df = 14, method = "logit")
ok("svypci", est = 0.12, se = 0.021, n = 400, df = 38, method = "wilson")
ok("svypci", est = 0.12, se = 0.021, n = 400, df = 38, method = "wald", level = 0.9)
ok("svypci", est = c(0, 1, 0.5, NA), se = 0.02, n = 100, df = 20)
ok("svypci", est = c(0, 1, 0.5), se = 0.02, n = 100, df = 20, method = "logit")
ok("svypci", est = c(0, 1, 0.3), se = c(0.02, 0.02, 0), n = c(100, 100, 200), method = "wilson")
bad("svypci", est = 1.2, se = 0.1, n = 400)
bad("svypci", est = 0.2, se = -0.1, n = 400)
bad("svypci", est = 0.2, se = 0.1, n = 1)
bad("svypci", est = 0.2, se = 0.1, n = 100, df = 0)
bad("svypci", est = 0.2, se = 0.1, n = 100, level = 1)
bad("svypci", est = c(0.1, 0.2), se = c(0.1, 0.2, 0.3), n = 100)
ok("svyqual", cv = c(8, 20, 40, 8, 8, 16.6, 16.7, 33.3, 33.4), n = c(120, 60, 30, 6, 40, 10, 10, 10, 10),
   d = c(900, 500, 300, 200, 45, 50, 50, 50, 50))
ok("svyqual", cv = c(12, 12), n = c(35, 9))
ok("svyqual", cv = c(NA, NA, 50, 10), n = c(50, 5, NA, NA))
ok("svyqual", cv = 20, n = 30, d = 60, dmin = 100)
bad("svyqual", cv = -1, n = 10)
bad("svyqual", cv = 10, n = 10, cvlo = 40)
bad("svyqual", cv = c(1, 2), n = c(1, 2, 3))
# scores of financial statements (R/fac.R)
ok("altz", wc = c(120, 40), re = c(300, 180), ebit = c(90, -15), eq = c(800, 150), ta = c(1000, 950),
  tl = c(400, 700), sales = c(1100, 900))
ok("altz", wc = c(120, 40), re = c(300, 180), ebit = c(90, -15), eq = c(800, 150), ta = c(1000, 950),
  tl = c(400, 700), sales = c(1100, 900), model = "private")
ok("altz", wc = 120, re = 300, ebit = 90, eq = 600, ta = 1000, tl = 400, model = "nonmfg")
ok("altz", wc = c(120, NA, 5, 7), re = 300, ebit = 90, eq = 600, ta = c(1000, 1000, 0, 500), tl = c(400, 400, 400, -1),
  sales = 10)
bad("altz", wc = 120, re = 300, ebit = 90, eq = 600, ta = 1000, tl = 400)
bad("altz", wc = c(1, 2), re = c(1, 2, 3), ebit = 90, eq = 600, ta = 1000, tl = 400, sales = 1)
bad("altz", wc = "a", re = 300, ebit = 90, eq = 600, ta = 1000, tl = 400, sales = 1)
bad("altz", wc = 120, re = 300, ebit = 90, eq = 600, ta = 1000, tl = 400, sales = 1, model = "bank")
ok("benm", rec = c(100, 130, 210), sales = c(1000, 1150, 1500), cogs = c(600, 700, 980), ca = c(400, 450, 620),
  ppe = c(300, 320, 330), ta = c(900, 1000, 1300), dep = c(30, 31, 28), sga = c(150, 170, 200),
  debt = c(350, 400, 600), ni = c(80, 95, 160), cfo = c(85, 80, 40))
ok("benm", rec = c(100, 130, 210), sales = c(1000, 0, 1500), cogs = c(600, 700, 980), ca = c(400, 450, 620),
  ppe = c(300, 320, 330), ta = c(900, 1000, 1300), dep = c(30, NA, 28), sga = c(150, 170, 200),
  debt = c(350, 400, 600), ni = c(80, 95, 160), cfo = c(85, 80, 40), cut = -2.22)
bad("benm", rec = 1, sales = 1, cogs = 1, ca = 1, ppe = 1, ta = 1, dep = 1, sga = 1, debt = 1, ni = 1, cfo = 1)
bad("benm", rec = c(1, 2), sales = 1, cogs = 1, ca = 1, ppe = 1, ta = 1, dep = 1, sga = 1, debt = 1, ni = 1, cfo = 1)
# the estimator, sampling, trial, forensic, panel and ordinal families
# ---- esta
ok("smlci", x = 2, n = 40)
ok("smlci", x = c(0, 2, 5, 20, NA), n = c(20, 40, 20, 20, 10), method = "cp")
ok("smlci", x = c(0, 2, 5, 20), n = 20, method = "ac", level = 0.9)
ok("smlci", x = c(0, 5, 20), n = 20, method = "jeffreys")
ok("smlci", x = c(0, 5, 20), n = 20, method = "midp")
ok("smlci", x = c(0, 1, 4, 30))
ok("smlci", x = 4, expo = 18250, per = 1e5, method = "byar")
ok("smlci", x = NA, n = 10)
ok("smlci", x = c(0, 3, 10), n = 10)
bad("smlci", x = numeric(0), n = 10)
bad("smlci", x = 5, n = 4)
bad("smlci", x = 1, method = "cp")
bad("smlci", x = 1, n = 4, method = "garwood")
bad("smlci", x = 1, n = 4, expo = 2)
ok("mnarsn", y = c(40, 55, NA, 62, 38, NA, 70, 51, 45, NA, 30, 35, 41, NA, 28, 33, NA, 39, 36, 31),
   d = rep(c(1, 0), each = 10))
ok("mnarsn", y = c(40, 55, NA, 62, 38, NA, 70, 51, 45, NA, 30, 35, 41, NA, 28, 33, NA, 39, 36, 31),
   d = rep(c(1, 0), each = 10), delta = c(-10, 0, 10), arm = "both", lim = c(0, 100))
ok("mnarsn", y = c(1, 0, 0, NA, 1, NA, 0, 0), lim = c(0, 1), null = 0.5, level = 0.9)
bad("mnarsn", y = c(1, NA, NA))
bad("mnarsn", y = c(1, 2, NA, 4), d = c(1, 1, 0, 0))
bad("mnarsn", y = c(1, 2, 3), lim = c(0, 2))
ok("hjkipw", y = c(1, 2, 3, 4, 5, 6), d = c(1, 1, 0, 0, 1, 0), ps = c(0.5, 0.5, 0.5, 0.5, 0.3, 0.7))
ok("hjkipw", y = c(1, 2, 3, 4, 5, 6), d = c(1, 1, 0, 0, 1, 0), ps = c(0.001, 0.5, 0.999, 0.5, 0.3, 0.7),
   tgt = "att", trim = 0.1)
ok("hjkipw", y = c(1, 2, 3, 4, 5, 6), d = c(1, 1, 0, 0, 1, 0), w = c(2, 2, 2, 2, 3, 3), level = 0.9)
bad("hjkipw", y = c(1, 2, 3, 4), d = c(1, 1, 0, 0))
bad("hjkipw", y = c(1, 2, 3, 4), d = c(1, 1, 0, 0), w = c(0.5, 1, 1, 1))
bad("hjkipw", y = c(1, 2, 3, 4), d = c(1, 0, 0, 0), ps = c(0.5, 0.5, 0.5, 0.5))
bad("hjkipw", y = c(1, 2, 3, 4), d = c(1, 1, 0, 0), ps = c(0, 0, 0, 0))
ok("aipwx", y = c(1, 2, 3, 4, 5, 6), d = c(1, 1, 0, 0, 1, 0), ps = c(0.5, 0.5, 0.5, 0.5, 0.3, 0.7),
   m1 = c(2, 2, 3, 3, 4, 4), m0 = c(1, 1, 3, 3, 4, 5))
ok("aipwx", y = c(1.2, 2.5, 3.1, 4.8, 5.0, 6.6, 2.2, 3.9, 4.1, 5.5), d = c(1, 1, 0, 0, 1, 0, 1, 0, 0, 1),
   x = c(0.1, 0.4, 0.3, 0.9, 0.5, 1.2, 0.2, 0.8, 0.6, 1.0), ps = c(0.6, 0.6, 0.4, 0.4, 0.6, 0.4, 0.6, 0.4, 0.4, 0.6))
bad("aipwx", y = c(1, 2, 3, 4), d = c(1, 1, 0, 0))
bad("aipwx", y = c(1, 2, 3, 4), d = c(1, 1, 0, 0), x = c(1, 2, 3, 4), fam = "binomial")
ok("psmtch", d = c(1, 0, 1, 0, 0, 0), ps = c(0.6, 0.5, 0.3, 0.35, 0.2, 0.7), y = c(5, 3, 4, 2, 1, 6))
ok("psmtch", d = c(1, 0, 1, 0, 0, 0), ps = c(0.6, 0.5, 0.3, 0.35, 0.2, 0.7), y = c(5, 3, 4, 2, 1, 6),
   k = 2, calip = 1)
ok("psmtch", d = c(1, 0, 1, 0, 0, 0), ps = c(0.6, 0.5, 0.3, 0.35, 0.2, 0.7))
bad("psmtch", d = c(1, 0, 1, 0, 0, 0), ps = c(0.6, 0.5, 0.3, 0.35, 0.2, 1))
bad("psmtch", d = c(1, 0, 1, 0, 0, 0), ps = c(0.6, 0.5, 0.3, 0.35, 0.2, 0.7), k = 5)
bad("psmtch", d = c(1, 0, 0), ps = c(0.9, 0.1, 0.2), calip = 1e-6)
ok("nbreg", y = c(0, 15, 1, 22, 0, 2, 12, 1, 0, 5, 9, 2, 0, 7, 4, 1, 6, 0, 3, 3))
ok("nbreg", y = c(0, 15, 1, 22, 0, 2, 12, 1, 0, 5, 9, 2, 0, 7, 4, 1, 6, 0, 3, 3),
   x = data.frame(x2 = rep(c(0, 1), 10), x1 = c(2, 5, 1, 9, 3, 4, 12, 2, 1, 8, 7, 6, 3, 11, 5, 4, 9, 2, 13, 6) / 30),
   expo = c(1.2, 0.8, 1, 1.5, 0.9, 1.1, 2, 0.7, 1, 1.3, 1.4, 0.9, 0.6, 1.8, 1, 0.8, 1.2, 0.5, 2.2, 1))
ok("nbreg", y = c(1, 2, 1, 2, 1, 2, 1, 2), x = c(0, 0, 0, 0, 1, 1, 1, 1))
# the case of stress round 3 L10: R and the command line called the kernel
# with different starts (29 against 30 iterations); one kernel now
ok("nbreg", y = c(0, 15, 1, 22, 0, 2, 12, 1, 0, 5, 9, 2, 0, 7, 4, 1, 6, 0, 3, 3),
   x = data.frame(x2 = c(0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1),
                  x1 = c(0.06722508469875901, 0.16830396218923852, 0.03328163142859315, 0.29877146475669, 0.09918012453988195, 0.13403667476462822, 0.3960403373092413, 0.0667636584341526, 0.03352539006620646, 0.268375085114191, 0.23426658180744078, 0.19965585373342037, 0.09944932826235892, 0.3653125761449337, 0.1660143045646449, 0.13429803466175994, 0.2980260002799332, 0.06634995416924357, 0.4343204373833724, 0.2004068957613781)),
   expo = c(1.2115527389310299, 0.80737958631292, 1, 1.510688889082521, 0.8915754173132592, 1.0924560889583081, 2, 0.6981701905978843, 1, 1.310205259864684, 1.392118855827488, 0.9059075106927195, 0.5951178443413228, 1.7976352426931264, 1, 0.799426965687424, 1.1960726359281688, 0.5006055909395218, 2.1945184788601475, 1))
bad("nbreg", y = c(0, 0, 0))
bad("nbreg", y = c(1, 1.5, 2))
bad("nbreg", y = c(1, 2, 3, 4), x = cbind(c(1, 2, 3, 4), c(1, 2, 3, 4)))
bad("nbreg", y = c(0, 0, 0, 0, 9, 0, 0), x = c(0, 0, 0, 0, 1, 0, 0))
# ---- estb
ok("strsmp", strata = rep(c("a", "b", "c"), c(50, 30, 20)), n = 10, seed = 1)
ok("strsmp", strata = rep(c("a", "b", "c"), c(50, 30, 20)), n = 12, alloc = "neyman", sd = c(1, 2, 4), seed = 5)
ok("strsmp", strata = rep(c("a", "b", "c"), c(50, 30, 20)), n = 12, alloc = "optimal", sd = c(c = 4, a = 1, b = 2), cost = c(1, 4, 1), nmin = 3, seed = 5)
ok("strsmp", strata = rep(c("a", "b", "c"), c(50, 30, 2)), n = 79, alloc = "equal", seed = 2)
bad("strsmp", strata = rep(c("a", "b"), 5), n = 20, seed = 1)
bad("strsmp", strata = rep(c("a", "b"), 5), n = 4, alloc = "neyman", seed = 1)
bad("strsmp", strata = rep(c("a", "b"), 5), n = 4, alloc = "neyman", sd = c(a = 1, a = 2), seed = 1)
bad("strsmp", strata = rep(c("a", "b"), 5), n = 4, alloc = "best", seed = 1)
ok("clssmp", cluster = rep(c("a", "b", "c", "d"), c(5, 10, 15, 20)), nclus = 2, m = 2, seed = 1)
ok("clssmp", cluster = rep(c("a", "b", "c", "d"), c(5, 10, 15, 20)), nclus = 2, frac = 0.3, size = "pps", rho = 0.1, seed = 7)
ok("clssmp", cluster = rep(c("a", "b", "c", "d"), c(5, 10, 15, 20)), nclus = 3, size = "pps", msize = c(d = 1, c = 1, b = 1, a = 1), seed = 7)
bad("clssmp", cluster = rep(c("a", "b", "c", "d"), c(5, 10, 15, 20)), nclus = 2, m = 2, frac = 0.5, seed = 1)
bad("clssmp", cluster = rep(c("a", "b", "c", "d"), c(5, 10, 15, 20)), nclus = 3, size = "pps", seed = 1)
bad("clssmp", cluster = rep(c("a", "b"), 3), nclus = 3, seed = 1)
ok("kalfl", y = c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80), h = 3)
ok("kalfl", y = c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80), model = "trend", var = c(9, 1, 0.1), h = 3, level = 0.8)
ok("kalfl", y = c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80), model = "trend", h = 2)
ok("kalfl", y = c(1, 3, 2), var = c(1, 1), h = 0)
ok("kalfl", y = c(NA, 48, NA, NA, 61, NA, 58, 63, NA, 66), model = "trend", var = c(9, 1, 0.1), h = 0)
bad("kalfl", y = c(1, 1, 1, 1))
bad("kalfl", y = c(1, 2))
bad("kalfl", y = c(1, 2, 3, 4), var = c(0, 1))
bad("kalfl", y = c(1, 2, 3), model = "trend")
ok("kalfl", y = c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80), h = 3, init = "approx")
ok("kalfl", y = c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80), model = "trend", var = c(9, 1, 0.1), h = 3, level = 0.8, init = "approx")
ok("kalfl", y = c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80), model = "trend", h = 2, init = "approx")
ok("kalfl", y = c(1, 3, 2), var = c(1, 1), h = 0, init = "approx")
ok("kalfl", y = c(NA, 48, NA, NA, 61, NA, 58, 63, NA, 66), model = "trend", var = c(9, 1, 0.1), h = 0, init = "approx")
bad("kalfl", y = c(1, 2, 3, 4, 5, 6), model = "trend")
bad("kalfl", y = c(1, 2, 3, 4), init = "kappa")
ok("kalfl", y = c(NA, NA, 5, 7, 6, 9, 8), h = 2)
bad("kalfl", y = c(1, 2, 4, 3) * 1e-200)
ok("splfit", y = sin((1:30) / 4) + ((1:30) %% 3) / 10, x = 1:30, newx = c(0, 12.5, 35))
ok("splfit", y = sin((1:30) / 4) + ((1:30) %% 3) / 10, x = 1:30, k = 3, level = 0.9)
ok("splfit", y = sin((1:30) / 4) + ((1:30) %% 3) / 10, x = 1:30, type = "ps", nseg = 6)
ok("splfit", y = sin((1:30) / 4) + ((1:30) %% 3) / 10, x = 1:30, type = "ps", nseg = 8, lambda = 3, newx = c(1, 15.5, 30))
bad("splfit", y = 1:5, x = 1:5)
bad("splfit", y = 1:30, x = 1:30, type = "ps", nseg = 4, newx = 31)
bad("splfit", y = 1:30, x = 1:29)
ok("jdgdsp", judge = rep(c("J1", "J2", "J3", "J4"), 30), d = rep(c(1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 1, 1), 10), strata = rep(c("a", "b", "c"), each = 40))
ok("jdgdsp", judge = rep(c("J1", "J2", "J3", "J4"), 30), d = rep(c(1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 1, 1), 10), grp = rep(c("x", "y", "y"), 40), nperm = 49, seed = 4)
ok("jdgdsp", judge = c("a", "a", "a", "b", "b", "b"), d = c(1, 1, 0, 0, 0, 1), level = 0.9)
bad("jdgdsp", judge = c("a", "b"), d = c(1, 2))
bad("jdgdsp", judge = c("a", "b"), d = c(1, 0), grp = c("x", "x"))
bad("jdgdsp", judge = c("a", "b"), d = c(1, 0), strata = "s")
# ---- trl
ok("rndtst", y = c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6), tr = rep(c(1, 0), each = 5))
ok("rndtst", y = c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6), tr = rep(c(1, 0), each = 5), stat = "rank", alt = "greater")
ok("rndtst", y = c(5, 3, 6, 4, 9, 6, 4, 4, 7, 5, 8, 5), tr = rep(c(1, 0), 6), block = rep(1:6, each = 2), stat = "rank")
ok("rndtst", y = c(5, 3, 6, 4, 9, 6, 4, 4, 7, 5, 8, 5), tr = c(1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0), block = c(1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3), alt = "less")
ok("rndtst", y = c(0.3, 1.2, -0.4, 2.1, 0.8, 1.5, -0.2, 0.9, 1.7, 0.1, 2.4, 1.1, 0.6, -0.8, 1.9, 0.4), tr = rep(c(1, 0), 8), nperm = 999, seed = 3)
bad("rndtst", y = 1:4, tr = c(1, 1, 1, 1))
bad("rndtst", y = 1:4, tr = c(1, 0, 1, 1), block = c(1, 1, 2, 2))
bad("rndtst", y = 1:20, tr = rep(0:1, 10), nperm = 1e6)
ok("rndtst", y = c(rep(c(1, 1), 10), rep(c(1, 0), 20), rep(c(0, 1), 8), rep(c(0, 0), 2)), tr = rep(c(1, 0), 40), block = rep(1:40, each = 2), stat = "ratio")
ok("rndtst", y = c(1, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1, 0), tr = c(1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1), block = rep(1:8, each = 2), stat = "ratio", alt = "greater", level = 0.9)
ok("rndtst", y = rep(1, 6), tr = rep(c(1, 0), 3), block = rep(1:3, each = 2), stat = "ratio", alt = "less")
bad("rndtst", y = c(0.5, 1, 0, 1), tr = c(1, 0, 1, 0), block = c(1, 1, 2, 2), stat = "ratio")
bad("rndtst", y = c(1, 0, 1, 0), tr = c(1, 0, 1, 0), stat = "ratio")
ok("ltnsq", k = 5, seed = 1)
ok("ltnsq", k = 12, graeco = TRUE, seed = 4)
ok("ltnsq", y = c(10, 12, 15, 11, 16, 9, 14, 10, 12), row = rep(1:3, 3), col = rep(1:3, each = 3), trt = c("A", "B", "C", "B", "C", "A", "C", "A", "B"))
ok("ltnsq", y = c(8, 11, 9, 14, 10, 12, 7, 13, 9, 15, 11, 10, 12, 9, 14, 8), row = rep(1:4, 4), col = rep(1:4, each = 4), trt = c("A","B","C","D","B","A","D","C","C","D","A","B","D","C","B","A"), greek = c("a","c","d","b","b","d","c","a","c","a","b","d","d","b","a","c"), level = 0.9)
bad("ltnsq", k = 6, graeco = TRUE, seed = 1)
bad("ltnsq", k = 10, graeco = TRUE, seed = 1)
bad("ltnsq", y = 1:9, row = rep(1:3, 3), col = rep(1:3, each = 3), trt = rep(1:3, 3))
ok("fct2k", k = 3)
ok("fct2k", k = 7, gen = c("ABC", "-BCD", "G=ACD"))
ok("fct2k", k = 4, y = c(45, 71, 48, 65, 68, 60, 80, 65, 43, 100, 45, 104, 75, 86, 70, 96))
ok("fct2k", k = 3, y = c(1, 4, 2, 6, 3, 8, 2, 9, 2, 5, 1, 7, 3, 9, 3, 8), level = 0.9)
ok("fct2k", k = 5, y = c(0.31, -1.2, 2.5, 0.07, 1.9, -0.44, 3.1, 0.6, -2.2, 1.05, 0.9, -0.3, 1.7, 2.2, -0.8, 0.01,
                         1.4, -0.65, 0.2, 2.8, -1.5, 0.33, 1.1, -0.9, 0.45, 2.05, -0.15, 1.3, 0.77, -1.1, 0.5, 1.6))
bad("fct2k", k = 4, gen = "AE")
bad("fct2k", k = 4, gen = "E = ABC")
bad("fct2k", k = 3, y = 1:7)
ok("blndix", x = matrix(c(82, 29, 170, 27, 25, 83), 2, byrow = TRUE))
ok("blndix", x = matrix(c(0, 0, 5, 0, 0, 4), 2, byrow = TRUE))
ok("blndix", x = matrix(c(3, 1, 0, 0, 0, 0), 2, byrow = TRUE), level = 0.9)
bad("blndix", x = matrix(1, 2, 2))
bad("blndix", x = matrix(c(1, 2, 3, 4, 5, -1), 2))
ok("rctanc", y = c(5.1, 6.3, 4.8, 7.2, 5.5, 6.9, 4.9, 7.5), tr = c(0, 1, 0, 1, 0, 1, 0, 1), x = c(1, 2, 1.5, 3, 2, 2.5, 1, 3.5))
ok("rctanc", y = c(5.1, 6.3, 4.8, 7.2, 5.5, 6.9, 4.9, 7.5), tr = c(0, 1, 0, 1, 0, 1, 0, 1))
ok("rctanc", y = c(0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 1), tr = rep(0:1, 6), x = c(1, 2, 2, 3, 1, 3, 1, 2, 2, 1, 3, 2), fam = "binomial")
bad("rctanc", y = 1:6, tr = c(1, 1, 0, 0, 0, 0), x = 1:6)
bad("rctanc", y = 1:8, tr = rep(0:1, 4), x = cbind(1:8, 2 * (1:8)))
ok("pkconc", t = 0:12, dose = 100, sub = "lsd", thr = 0.5)
ok("pkconc", t = c(1, 2, 3, 6), dose = c(70, 35), weight = 70, sub = "mdma", tabs = 0.5, tdose = c(0, 2))
ok("pkconc", t = 0:4, dose = 10, weight = 80, route = "iv", vd = 3, thalf = 3, thr = 0.01)
ok("pkconc", t = 2, dose = 50, weight = 154, unit = "lb", f = 1, vd = 2, tabs = 3, thalf = 3)
ok("pkconc", t = c(1, 2), dose = 10, weight = 70, vd = 1, f = 1, tabs = 2, thalf = 2 * (1 + 1e-14))
bad("pkconc", t = 1, dose = 25, sub = "psilocin")
bad("pkconc", t = 1, dose = 25, sub = "mdma", tabs = 1)
bad("pkconc", t = 1, dose = 25, sub = "lsd", f = 1.5)
ok("psydose")
ok("psydose", weight = 85, dose = c(25, 30), mush = c(1, 3.5))
ok("psydose", weight = 180, unit = "lb")
bad("psydose", dose = 25)
bad("psydose", weight = 0)
# ---- fbi
ok("nigtst", x = c(10, 11, 11, 25, 99, 150, 0, NA, -5, 3))
ok("nigtst", x = c(20, 20, 30, 30, 30, 40, 40, 50, 50, 60), top = 2)
ok("nigtst", x = c(1, 2, 5), lo = 0)
ok("nigtst", x = 1e30)
bad("nigtst", x = c(1, 2, 3))
bad("nigtst", x = 20, lo = -1)
bad("nigtst", x = 20, top = 1.5)
ok("rsfac", x = c(120, 135, 110, 1250, 300, 310, 290, 95, 2000), by = c("a", "a", "a", "a", "b", "b", "b", "c", "c"), cut = 5)
ok("rsfac", x = c(5, 5, 1, -3, NA, 7, 8), by = c(1, 1, 2, 2, 2, NA, "z"))
ok("rsfac", x = c(4, 2, 4, 2), by = c("b", "b", "B", "B"))
bad("rsfac", x = 1:3, by = 1:2)
bad("rsfac", x = c(-1, 0), by = 1:2)
bad("rsfac", x = 1:2, by = 1:2, cut = 0.5)
ok("rndnum", x = c(100, 250, 999.99, 30, 12.5, -10, NA), lim = 1000)
ok("rndnum", x = c(100, 250, 999.99, 30, 7), by = c("b", "a", "a", "b", NA), lim = 1000, mult = 100)
ok("rndnum", x = c(10, 15, 20), dp = 0, mult = 10)
ok("rndnum", x = c(round(exp(seq(log(100), log(50000), length.out = 400)), 2), seq(9500, 9990, by = 10)), lim = 10000, w = 500)
bad("rndnum", x = 1, dp = 7)
bad("rndnum", x = 1, mult = 2.5)
bad("rndnum", x = 1, lim = 0)
bad("rndnum", x = c(1e15, 2e15, 1e300))
ok("ssdup", data = data.frame(inv = c("A1", "A1", "A2", "B7", "B7", "C3", "B7"), amt = c(500, 500, 120, 980, 980, 75, 980), vendor = c("v1", "v1", "v1", "v2", "v3", "v2", "v2")), same = c("inv", "amt"), diff = "vendor")
ok("ssdup", data = data.frame(a = c(10, 10, NA, NA, 3), b = c("x", "y", "z", "z", "x")), same = "a", diff = "b")
ok("ssdup", data = data.frame(a = 1:3, b = 1:3), same = "a", diff = "b")
bad("ssdup", data = data.frame(a = 1:2, b = 1:2), same = "zz")
bad("ssdup", data = data.frame(a = 1:2, b = 1:2), same = "a", diff = "a")
bad("ssdup", data = data.frame(a = 1:2, b = 1:2), same = 1)
# ---- pnl
pw <- data.frame(PUBID = 1:3, SEX = c("(1) Male", "(2) Female", "(1) Male"),
                 DESTROY_CY14 = c("(0) No", "(1) Yes", ""),
                 DESTROY_CY15 = c("(1) Yes", "(0) No", "(0) No"),
                 ASSAULT_CY15 = c("(0) No", "", "(1) Yes"), BDATE_Y = c(1981, 1982, 1983))
ok("wdlng", d = pw, id = "PUBID", keep = "SEX")
ok("wdlng", d = pw, id = "PUBID", codes = FALSE)
ok("wdlng", d = data.frame(id = 1:2, CY1_a = 1:2, CY12_a = 3:4), id = "id", prefix = "CY", pos = "start")
ok("wdlng", d = data.frame(id = 1, x2001 = 5, x2002 = 6), id = "id", sep = "", prefix = "")
ok("wdlng", d = data.frame(pid = 1:3, A_CY14 = c("(0) No", "(1) Yes", ""), A_CY15 = c(1, 0, NA)), id = "pid")
ok("wdlng", d = data.frame(id = c(1, 1, 2), time = c(1, 2, 1), v = 1:3), id = "id", long = FALSE)
bad("wdlng", d = pw, id = "ID")
bad("wdlng", d = pw, id = "PUBID", prefix = "Z")
bad("wdlng", d = data.frame(i = 1, a_CY1 = 1, a_CY01 = 2), id = "i")
cc <- data.frame(id = rep(1:4, each = 6), age = rep(14:19, 4),
                 n = c(0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 2, 4, 1, 2, 0, NA, 1, 0, NA, NA))
ok("crcar", d = cc, id = "id", y = "n", time = "age", k = 2)
ok("crcar", d = cc, id = "id", y = "n", time = "age", chr = 3, top = c(0.25, 0.5))
ok("crcar", d = data.frame(i = 1:2, t = 1, y = 0), id = "i", y = "y", time = "t")
bad("crcar", d = cc, id = "id", y = "n", time = "age", k = 0)
bad("crcar", d = cc, id = "id", y = "n", time = "age", top = 2)
bad("crcar", d = rbind(cc, cc[1, ]), id = "id", y = "n", time = "age")
bad("crcar", d = data.frame(i = c(1, 1), t = 1:2, y = c(0.5, 1)), id = "i", y = "y", time = "t")
np <- data.frame(IDPER = paste0("p", 1:16), IDHH = paste0("h", 1:16),
                 YEARQ = rep(c(2021.1, 2022.1), each = 8),
                 WGTPERCY = c(900, 1100, 1000, 1200, 800, 1000, 1300, 700), WGTHHCY = 2000 + 1:16,
                 V2117 = rep(rep(1:2, each = 4), 2), V2118 = rep(c(1, 1, 2, 2), 4), V3018 = rep(1:2, 8))
ni <- data.frame(IDPER = c("p1", "p4", "p6", "p9", "p12", "p14"),
                 IDHH = c("h1", "h4", "h6", "h9", "h12", "h14"),
                 YEARQ = c(2021.1, 2021.1, 2021.1, 2022.1, 2022.1, 2022.1),
                 WGTVICCY = c(1800, 2400, 2000, 1900, 2500, 2100),
                 V4016 = c(1, 14, 1, 998, 1, 1), V4017 = c(1, 2, 1, 2, 1, 1), V4018 = NA,
                 V4019 = c(NA, 2, NA, 2, NA, NA), V4529 = c(17, 11, 56, 20, 1, 40),
                 V4022 = c(3, 3, 3, 3, 1, 3))
ok("ncvrt", inc = ni, pop = np)
ok("ncvrt", inc = ni, pop = np, type = "violent", by = "V3018", abroad = TRUE, level = 0.9)
ok("ncvrt", inc = ni, pop = np, type = "property")
ok("ncvrt", inc = ni, pop = np, type = c(17, 20), year = 2021, cap = 12)
bad("ncvrt", inc = ni, pop = np, type = "arson")
bad("ncvrt", inc = ni, pop = np, type = c(1, 31))
bad("ncvrt", inc = ni, pop = np, year = 1999)
ok("ncvrt", inc = ni, pop = np, ci = "wald")
ok("ncvrt", inc = ni, pop = np, ci = "bjs")
ok("ncvrt", inc = ni, pop = np, est = "prev", ci = "bjs", level = 0.9)
ok("ncvrt", inc = ni, pop = np, est = "total", var = "brr", fay = 0.5, by = "V3018")
ok("ncvrt", inc = ni, pop = np, pool = list(a = 2021, b = c(2021, 2022)), ygrp = c(2016, 2026), cvmax = 50)
ok("ncvrt", inc = ni, pop = np, type = "property", pool = c(2021, 2022), ygrp = c(2016, 2022, 2026), var = "brr")
ok("ncvrt", inc = ni, pop = np, type = "rsa", est = "total")
bad("ncvrt", inc = ni, pop = np, pool = c(2021, 2022), ygrp = c(1993, 1997, 2006, 2016))
bad("ncvrt", inc = ni, pop = np, fay = 1)
bad("ncvrt", inc = ni, pop = np, year = 2021, pool = 2021)
bad("ncvrt", inc = ni, pop = transform(np, V2118 = c(1, 2, 3, 3, 1, 1, 2, 2)), var = "brr")
ni2 <- transform(ni, V4399 = c("(1) Yes", "(2) No", "(1) Yes", "(1) Yes", "(2) No", "(1) Yes"))
ok("ncvpc", inc = ni2, pop = np, chr = "V4399")
ok("ncvpc", inc = ni2, pop = np, chr = "V4399", val = 2, by = "V3018", abroad = TRUE, level = 0.9)
ok("ncvpc", inc = ni2, pop = np, chr = "V4399", var = "brr", fay = 0.3, pool = list(c(2021, 2022)),
   ygrp = c(2016, 2026))
ok("ncvpc", inc = ni2, pop = np, chr = "V4399", type = "aggasl", by = "V3018")
ok("ncvpc", inc = ni2, pop = np, chr = "V4399", type = "rsa", year = 2022)
bad("ncvpc", inc = ni2, pop = np, chr = "V9")
bad("ncvpc", inc = ni2, pop = np, chr = "")
bad("ncvpc", inc = ni2, pop = np, chr = "V4399", cvmax = 0)
ok("ncvdf", inc = ni, pop = np, a = 2021, b = 2022, ygrp = c(2016, 2026))
ok("ncvdf", inc = ni, pop = np, a = 2021, b = 2022, by = "V3018", est = "total", ygrp = c(2016, 2022, 2026))
ok("ncvdf", inc = ni, pop = np, a = 2022, b = 2022, by = "V3018", grp = c(2, 1))
bad("ncvdf", inc = ni, pop = np, a = 2021, b = 2022, ygrp = c(2016, 2022))
bad("ncvdf", inc = ni, pop = np, a = 2021, b = 2021)
bad("ncvdf", inc = ni, pop = np, a = 2021, b = 2021, by = "V3018", grp = 7)
ok("ncvgvf", x = 6842593, a = -0.00025343, b = 6439, c = 3.704)
ok("ncvgvf", x = c(5812523, 6842593), a = c(-0.00060211, -0.00025343), b = c(2439, 6439), c = c(9.511, 3.704),
   test = TRUE, rho = 0.11)
ok("ncvgvf", x = 10554559, a = list(c(-0.00020353, -0.00028723, -0.00020722)), b = list(c(2450, 4182, 2345)),
   c = list(c(2.035, 2.809, 2.116)), rhoy = 0.14)
ok("ncvgvf", x = c(0, 25.5, 100), n = 19751046, b = 2810, c = 2.057, est = "pc", level = 0.9)
ok("ncvgvf", x = c(36.0, 53.1), n = c(68462070, 85397321), b = list(c(3297, 2981, 2810)),
   c = list(c(1.687, 3.852, 2.057)), rhoy = 0.47, est = "rate", ci = "wald")
ok("ncvgvf", x = 4e9, a = -1, b = 1, c = 1)
bad("ncvgvf", x = 1, b = 1)
bad("ncvgvf", x = 101, n = 10, b = 1, c = 1, est = "pc")
bad("ncvgvf", x = 1, b = list(1:2), c = list(1:3))
bad("ncvgvf", x = 1:3, b = 1, c = 1, test = TRUE)
np2 <- transform(np, IDPER = paste0("p", rep(1:8, 2)), YEARQ = rep(c(2021.1, 2021.3), each = 8),
                 TIS = rep(1:4, 4))[-10, ]
ni3 <- transform(ni, IDPER = paste0("p", c(1, 4, 6, 1, 4, 6)), YEARQ = rep(c(2021.1, 2021.3), each = 3),
                 SERIES_IWEIGHT = c(900, 2400, 2000, 950, 2500, 2100))
ok("ncvrt", inc = ni, pop = np, est = "prev")
ok("ncvrt", inc = ni, pop = np, est = "prev", prev = "old", by = "V3018", ci = "wald")
ok("ncvrt", inc = ni3, pop = np2, est = "prev")
ok("ncvrt", inc = ni3, pop = np2, est = "prev", var = "brr", fay = 0.5, by = "V3018")
ok("ncvrt", inc = ni3, pop = np2, est = "prev", prev = "oiam", tis = "TIS", abroad = TRUE)
ok("ncvrt", inc = ni3, pop = np2, est = "prev", type = "property", cvmax = 50)
ok("ncvrt", inc = ni, pop = np, est = "prev", pool = c(2021, 2022), ygrp = c(2016, 2026), var = "brr")
bad("ncvrt", inc = ni3, pop = np2, est = "prev", prev = "oiam")
bad("ncvrt", inc = ni3, pop = rbind(np2, np2[1, ]), est = "prev")
bad("ncvrt", inc = ni, pop = np, est = "prev", prev = "new")
ok("ncvrt", inc = ni3, pop = np2, est = "incident", by = "V3018")
ok("ncvrt", inc = ni, pop = np, est = "incident", type = "property")
bad("ncvrt", inc = ni, pop = np, est = "incident")
ok("ncvpc", inc = transform(ni3, V4399 = c(1, 2, 1, 1, 2, 1)), pop = np2, chr = "V4399", est = "incident")
ok("ncvdf", inc = ni, pop = np, a = 2021, b = 2022, est = "prev", ygrp = c(2016, 2026))
ok("ncvdf", inc = ni3, pop = np2, a = 2021, b = 2021, est = "prev", prev = "oiam", tis = "TIS", by = "V3018",
   grp = c(1, 2))
ok("ncvdf", inc = ni3, pop = np2, a = 2021, b = 2021, est = "incident", by = "V3018", grp = c(1, 2))
ok("ncvgvf", table = TRUE)
ok("ncvgvf", x = 6842593, year = 2012, set = "person")
ok("ncvgvf", x = c(5812523, 6842593), year = c(2011, 2012), set = "person", crime = "violent", test = TRUE)
ok("ncvgvf", x = c(10554559, 10453699), year = list(2010:2012, 2007:2009), set = "property", crime = "burglary")
ok("ncvgvf", x = c(10554559, 10453699), year = list(2010:2012, 2007:2009), set = "property", crime = "burglary",
   test = TRUE)
ok("ncvgvf", x = c(36, 53.1), n = 1e8, year = c(2012, 2014), set = c("pdom", "propdom"), crime = "theft",
   est = "pc", test = TRUE, b = 3000)
ok("ncvgvf", x = c(5.4e6, 5e6), a = c(-0.00050049, -0.000482), b = c(4230, 4840), c = c(7.914, 7.618),
   year = c(2014, 2015), crime = "violent", test = TRUE)
bad("ncvgvf", x = 1, year = 2016, set = "person")
bad("ncvgvf", x = 1, year = 2012)
bad("ncvgvf", x = 1, year = 2012, set = "person", crime = "arson")
bad("ncvgvf", x = 1:2, year = c(2011, 2012), set = "person", test = TRUE)
bad("ncvgvf", x = 1:2, year = c(2015, 2016), b = 1, c = 1, a = 0, crime = "violent", test = TRUE)
ns <- transform(np, AREA = rep(c("A", "B", "A", "B", "B", "A", NA, "A"), 2))
sc <- data.frame(area = c("A", "A", "B"), sub = c("m", "f", "m"), wt = c(89, 110, 151), ctl = 100)
sr <- data.frame(area = c("A", "A", "B", "B"), var = "sex", lvl = c("m", "f", "m", "f"), elig = 50,
                 resp = c(30, 40, 48, 50))
ok("ncvst", inc = ni, pop = ns, by = "AREA")
ok("ncvst", inc = ni, pop = ns, by = "AREA", est = "total", pool = list(a = 2021, b = c(2021, 2022)), test = TRUE)
ok("ncvst", inc = ni2, pop = ns, by = "AREA", est = "pc", chr = "V4399", val = 1, abroad = TRUE, test = TRUE)
ok("ncvst", inc = ni, pop = ns, by = "AREA", cov = sc, rsp = sr, rbmax = 5, nmin = 1, cvmax = 30, rrmin = 65)
ok("ncvst", inc = ni, pop = ns, by = "AREA", rsp = sr, cap = 12)
ok("ncvst", inc = ni, pop = ns, by = "AREA", type = "property", ygrp = c(2016, 2022, 2026), ci = "wald",
   level = 0.9, test = TRUE)
ok("ncvst", inc = ni, pop = ns, by = "AREA", type = 1, pool = list(c(2021, 2022), 2022), test = TRUE)
ok("ncvst", inc = ni2, pop = ns, by = "AREA", est = "pc", chr = "V4399", type = 11, test = TRUE)
bad("ncvst", inc = ni, pop = ns, by = "AREA", est = "pc")
bad("ncvst", inc = ni, pop = ns, by = "AREA", cvmax = 0)
bad("ncvst", inc = ni, pop = ns, by = "AREA", nmin = -1)
bad("ncvst", inc = ni, pop = ns, by = "AREA", rsp = data.frame(area = "A", var = "v", lvl = "l", elig = 5, resp = 6))
bad("ncvst", inc = ni, pop = ns, by = "AREA", cov = data.frame(area = "A", sub = "s", wt = 1))
bad("ncvst", inc = ni, pop = ns, by = "AREA", cov = data.frame(area = "A", sub = "s", wt = 1, ctl = 0))
bad("ncvst", inc = ni, pop = transform(ns, AREA = NA), by = "AREA")
bad("ncvst", inc = ni, pop = ns, by = "AREA", pool = 2019)
bad("ncvst", inc = ni, pop = ns, by = "ZONE")
ni4 <- transform(ni, V4399 = c(1, 3, 3, 2, 3, 2))
ok("ncvpc", inc = ni4, pop = np, chr = "V4399", val = c(1, 2))
ok("ncvst", inc = ni4, pop = ns, by = "AREA", est = "pc", chr = "V4399", val = c(1, 2))
bad("ncvrt", inc = ni, pop = np[0, ])
bad("ncvpc", inc = ni2, pop = transform(np, WGTPERCY = NA_real_), chr = "V4399")
bad("ncvst", inc = ni, pop = ns[0, ], by = "AREA")
bad("ncvrt", inc = transform(ni, WGTVICCY = c(NA, 2400, 2000, 1900, 2500, 2100)), pop = np)
bad("ncvrt", inc = ni, pop = np[1, ])
bad("ncvrt", inc = ni, pop = rbind(np, np[3, ]))
bad("ncvst", inc = ni, pop = rbind(ns, ns[16, ]), by = "AREA", type = "property")
np5 <- rbind(np2, transform(np2[c(1, 2), ], YEARQ = 2021.2), transform(np[9:16, ], TIS = 2))
ni5 <- rbind(ni3, transform(ni[4, ], SERIES_IWEIGHT = 1))
ok("ncvrt", inc = ni5, pop = np5, est = "prev", year = 2022)
ok("ncvrt", inc = ni5, pop = np5, est = "prev", year = 2022, prev = "old", by = "V3018")
ok("ncvrt", inc = ni5, pop = np5, year = 2021)
bad("ncvrt", inc = ni5, pop = np5, est = "prev")
bad("ncvdf", inc = ni5, pop = np5[-17, ], a = 2021, b = 2022, est = "prev", ygrp = c(2016, 2026))
bad("ncvrt", inc = ni3, pop = transform(np2, TIS = c(0, 8, NA)), est = "prev", prev = "oiam", tis = "TIS")
bad("ncvrt", inc = ni3, pop = np2, est = "prev", prev = "oiam", tis = "WGTPERCY")
ok("ncvrt", inc = rbind(transform(ni3[1, ], WGTVICCY = 1500), ni3), pop = np2, est = "prev")
ok("ncvrt", inc = rbind(ni3, transform(ni3[1, ], WGTVICCY = 1500)), pop = np2, est = "prev", by = "V3018")
np6 <- transform(np, V2117 = ifelse(YEARQ < 2022, NA, V2117))
ok("ncvrt", inc = ni, pop = np6)
ok("ncvrt", inc = ni, pop = np6, by = "V3018", est = "total", year = 2021)
ok("ncvpc", inc = ni2, pop = np6, chr = "V4399", by = "V3018")
ok("ncvrt", inc = ni, pop = np6, est = "prev", prev = "old")
ok("ncvrt", inc = ni, pop = transform(np, V2118 = c(NA, V2118[-1])), pool = c(2021, 2022), ygrp = c(2016, 2026),
   var = "brr")
bad("ncvdf", inc = ni, pop = np6, a = 2021, b = 2022, ygrp = c(2016, 2026))
bad("ncvst", inc = ni, pop = transform(ns, V2118 = c(V2118[-1], NA)), by = "AREA")
np7 <- transform(np, V2118 = c(1, 2, 3, 3, 1, 1, 2, 2))
ok("ncvrt", inc = ni, pop = np7, var = "jkn")
ok("ncvrt", inc = ni, pop = np7, var = "jkn", est = "total", by = "V3018", pool = c(2021, 2022), ygrp = c(2016, 2026))
ok("ncvpc", inc = ni2, pop = np7, chr = "V4399", var = "jkn", by = "V3018", abroad = TRUE)
ok("ncvrt", inc = ni3, pop = np2, est = "prev", var = "jkn", by = "V3018")
ok("ncvrt", inc = ni3, pop = np2, est = "prev", prev = "oiam", tis = "TIS", var = "jkn")
ok("ncvdf", inc = ni, pop = np7, a = 2021, b = 2022, ygrp = c(2016, 2026), var = "jkn")
ok("ncvdf", inc = ni, pop = np7, a = 2022, b = 2022, by = "V3018", grp = c(2, 1), est = "total", var = "jkn")
ok("ncvdf", inc = ni, pop = np, a = 2021, b = 2022, est = "prev", ygrp = c(2016, 2026), var = "jkn")
ok("ncvst", inc = ni, pop = transform(ns, V2118 = c(1, 2, 3, 3, 1, 1, 2, 2)), by = "AREA", var = "jkn",
   pool = list(c(2021, 2022), 2022), test = TRUE)
ok("ncvst", inc = ni2, pop = ns, by = "AREA", est = "pc", chr = "V4399", abroad = TRUE, var = "jkn", test = TRUE)
ok("ncvst", inc = ni, pop = ns, by = "AREA", est = "total", var = "jkn", test = TRUE)
bad("ncvdf", inc = ni, pop = np, a = 2021, b = 2022, var = "brr")
ni6 <- transform(ni, V4399 = c(1, NA, 1, 2, 1, 2), V4529 = c(17, 11, 14, 20, 1, 13),
                 IDPER = c("p1", "p4", "p6", "p9", "p12", "p15"))
ok("ncvpc", inc = ni6, pop = np, chr = "V4399", abroad = TRUE)
ok("ncvpc", inc = ni6, pop = np, chr = "V4399", abroad = TRUE, na = "drop")
ok("ncvpc", inc = ni6, pop = np, chr = "V4399", abroad = TRUE, na = "drop", by = "V3018", var = "jkn")
bad("ncvpc", inc = ni6, pop = np, chr = "V4399", na = "keep")
ok("ncvpc", inc = ni6, pop = np, chr = "V4399", abroad = TRUE, val = "all")
ok("ncvpc", inc = ni6, pop = np, chr = "V4399", abroad = TRUE, val = "all", na = "drop", by = "V3018",
   pool = c(2021, 2022), ygrp = c(2016, 2026))
ok("ncvpc", inc = ni6, pop = np6, chr = "V4399", abroad = TRUE, val = "all")
bad("ncvpc", inc = transform(ni6, V4399 = NA), pop = np, chr = "V4399", val = "all")
ok("ncvdf", inc = ni6, pop = np, a = 2021, b = 2022, est = "pc", chr = "V4399", abroad = TRUE,
   ygrp = c(2016, 2026))
ok("ncvdf", inc = ni6, pop = np, a = 2021, b = 2022, est = "pc", chr = "V4399", abroad = TRUE, val = c(1, 2),
   na = "drop", var = "jkn", ygrp = c(2016, 2022, 2026))
ok("ncvdf", inc = ni6, pop = np, a = c(2021, 2022), b = c(2021, 2022), est = "pc", chr = "V4399", abroad = TRUE,
   by = "V3018", grp = c(1, 2), ygrp = c(2016, 2026))
ok("ncvdf", inc = ni6, pop = np, a = 2022, b = 2022, est = "pc", chr = "V4399", by = "V3018", grp = c(1, 2))
bad("ncvdf", inc = ni6, pop = np, a = 2021, b = 2022, est = "pc", ygrp = c(2016, 2026))
ok("ncvrt", inc = ni, pop = np, pool = c(2021, 2022))
ok("ncvdf", inc = ni, pop = np, a = 2021, b = 2022)
ok("ncvdf", inc = ni, pop = np, a = 2021, b = 2022, ygrp = c(2016, 2022, Inf))
bad("ncvpc", inc = ni2, pop = np, chr = "V4399", pool = c(2021, 2022), ygrp = c(2022, Inf))
bad("ncvrt", inc = ni[1, ], pop = transform(np[1:4, ], WGTPERCY = 100), est = "prev")
p4 <- data.frame(id = rep(1:4, each = 3), t = rep(1:3, 4), y = c(0, 0, 1, 0, 1, 0, 2, 3, 4, 5, 3, 4))
ok("gbtrj", d = p4, id = "id", y = "y", time = "t", k = 2, deg = 0)
ok("gbtrj", d = p4, id = "id", y = "y", time = "t", k = 2, deg = 1, model = "zip", starts = 2)
ok("gbtrj", d = p4, id = "id", y = "y", time = "t", k = 1, deg = 1, model = "zip")
ok("gbtrj", d = transform(p4, y = as.numeric(y > 1)), id = "id", y = "y", time = "t", k = 2, deg = 1,
   model = "logit")
ok("gbtrj", d = p4, id = "id", y = "y", time = "t", k = 2, deg = 1, model = "cnorm", lo = 0, hi = 5)
ok("gbtrj", d = p4, id = "id", y = "y", time = "t", k = 1, deg = 0, maxit = 1)
bad("gbtrj", d = p4, id = "id", y = "y", time = "t", deg = 3)
bad("gbtrj", d = p4, id = "id", y = "y", time = "", deg = 3)
bad("gbtrj", d = p4, id = "id", y = "y", time = "t", model = "logit")
ok("gbtrj", d = transform(p4, y = as.numeric(y > 1)), id = "id", y = "y", time = "t", k = 2, deg = 1,
   model = "logit", maxit = 2)
bad("gbtrj", d = p4, id = "id", y = "y", time = "t", k = 5, deg = 0)
# The reference cases of svyrep(), svyglr(), svystd() and panatt() for
# cli/test.tsv, in the form of dev/clref.R (ok(): a call and its result;
# bad(): a call and its refusal): to be read by dev/clref.R after its own
# cases, or pasted into it.

# Replicate weights
y8 <- c(1, 0, 1, 1, 0, 1, 0, 0)
w8 <- c(10, 12, 8, 15, 11, 9, 14, 13)
gr8 <- rep(c("a", "b"), each = 4)
x8 <- c(2, 3, 1, 4, 2, 5, 3, 2)
z8 <- c(3.1, 4.7, 1.2, 8.8, 5.5, 2.4, 9.1, 6.3)
R8 <- cbind(c(12, 0, 9, 20, 13, 0, 15, 14), c(0, 14, 10, 16, 0, 11, 17, 15),
            c(11, 13, 0, 0, 12, 10, 16, 0), c(13, 12, 9, 17, 12, 10, 0, 16))
R8z <- R8
R8z[1:4, 2] <- 0
ok("svyrep", y = y8, w = w8, rep = R8)
ok("svyrep", y = y8, w = w8, rep = R8, stat = "total", type = "jk1")
ok("svyrep", y = y8, w = w8, rep = R8, mean = 12)
ok("svyrep", y = y8, w = w8, rep = R8, type = "fay", fay = 0.5, by = gr8, ctr = "mean")
ok("svyrep", y = y8, w = w8, rep = R8, stat = "prop", by = gr8, ci = "logit", ref = "b", df = 7,
   level = 0.9)
ok("svyrep", y = y8, w = w8, rep = R8, stat = "ratio", den = x8, type = "brr")
ok("svyrep", y = z8, w = w8, rep = R8, stat = "quantile", q = 0.25)
ok("svyrep", y = z8, w = w8, rep = R8, type = "jkn", rscales = c(0.5, 0.5, 0.75, 0.25), by = gr8,
   ref = 2)
ok("svyrep", y = z8, w = w8, rep = R8, type = "other", scale = 1 / 3, rscales = c(1, 2, 1, 0),
   ctr = "mean")
ok("svyrep", y = y8, w = w8, rep = as.data.frame(R8), stat = "prop")
ok("svyrep", y = y8, w = w8, rep = R8z, by = gr8, type = "jk1")
ok("svyrep", y = c(NA, z8[-1]), w = w8, rep = R8, by = c(gr8[-8], NA), narm = TRUE)
T8 <- data.frame(pid = c("h", "g", "zz", "f", "e", "d", "c", "b", "a"), R8[c(8:7, 1, 6:1), ],
                 stringsAsFactors = FALSE)
ok("svyrep", y = y8, w = w8, rep = T8, id = letters[1:8], by = gr8, stat = "prop", mean = 12,
   nmin = 2, dmin = 4, cvhi = 60)
ok("svyrep", y = y8, w = w8, rep = T8[c(2:5, 1)], id = letters[1:8], key = "pid", stat = "total",
   type = "jk1")
bad("svyrep", y = y8, w = w8, rep = T8[-1, ], id = letters[1:8])
bad("svyrep", y = y8, w = w8, rep = T8, id = c("a", "a", letters[3:8]))
bad("svyrep", y = y8, w = w8, rep = R8, key = "pid")
bad("svyrep", y = y8, w = w8, rep = R8, cvlo = 50)
st10 <- c(1, 1, 1, 1, 2, 2, 2, 2, 2, 2)
ps10 <- c(1, 1, 2, 2, 1, 1, 2, 2, 3, 3)
w10 <- c(3, 4, 5, 2, 6, 3, 4, 5, 2, 4)
y10 <- c(1, 0, 1, 1, 0, 1, 0, 0, 1, 1)
ok("svyrep", y = y10, w = w10, strata = st10, psu = ps10)
ok("svyrep", y = y10, w = w10, strata = st10, psu = ps10, stat = "total", by = rep(c("u", "v"), 5))
ok("svyrep", y = y10, w = w10, psu = ps10 + 10 * st10, stat = "prop")
bad("svyrep", y = y8, w = w8)
bad("svyrep", y = y8, w = w8, rep = R8[, 1, drop = FALSE])
bad("svyrep", y = y8, w = w8, rep = cbind(R8, 0))
bad("svyrep", y = y8, w = w8, rep = R8[-1, ])
bad("svyrep", y = z8, w = w8, rep = R8, stat = "prop")
bad("svyrep", y = y8, w = w8, rep = R8, stat = "ratio")
bad("svyrep", y = y8, w = w8, rep = R8, type = "jkn")
bad("svyrep", y = y8, w = w8, rep = R8, scale = 2)
bad("svyrep", y = y8, w = w8, rep = R8, type = "fay", fay = 1)
bad("svyrep", y = c(NA, y8[-1]), w = w8, rep = R8)
bad("svyrep", y = y10, w = w10, strata = st10, psu = st10)
bad("svyrep", y = y8, w = w8, rep = R8, by = gr8, ref = "z")
bad("svyrep", y = y8, w = w8, rep = R8, ci = "logit")
bad("svyrep", y = y8, w = w8, rep = R8, level = 1)

# Regression under a design
s12 <- data.frame(st = rep(1:2, each = 6), psu = rep(1:6, each = 2),
                  w = c(2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6), x = rep(1:6, 2),
                  y = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
                  z = c(2.1, 2.9, 4.2, 4.8, 6.1, 7.2, 1.8, 3.5, 3.9, 5.5, 6.0, 6.6),
                  f = rep(c("k", "u", "v", "u"), 3), n = c(1, 0, 2, 3, 2, 4, 0, 2, 1, 3, 5, 2),
                  e = c(1, 2, 1.5, 2, 1, 2.5, 1, 1.5, 2, 1, 3, 1.5), stringsAsFactors = FALSE)
# delete-one-unit replicates of the six units, as one group
J12 <- sapply(1:6, function(k) s12$w * ifelse(s12$psu == k, 0, 6 / 5))
ok("svyglr", y = s12$z, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu)
ok("svyglr", y = s12$y, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu, fam = "binomial")
ok("svyglr", y = s12$n, x = s12[c("x", "f")], w = s12$w, strata = s12$st, psu = s12$psu,
   fam = "poisson", expo = s12$e, level = 0.9)
ok("svyglr", y = s12$z, x = s12[c("x", "f")], w = s12$w, strata = s12$st, psu = s12$psu,
   fpc = rep(c(10, 20), each = 6))
ok("svyglr", y = s12$z, x = s12[c("f", "x")], w = s12$w)
ok("svyglr", y = s12$z, w = s12$w, strata = s12$st, psu = s12$psu)
ok("svyglr", y = s12$y, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu, fam = "binomial",
   type = "jkn")
ok("svyglr", y = s12$n, x = s12["x"], w = s12$w, rep = J12, fam = "poisson", type = "jk1", df = 4)
ok("svyglr", y = c(NA, s12$z[-1]), x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu,
   narm = TRUE)
ok("svyglr", y = s12$z, x = s12["x"], w = c(0, s12$w[-1]), strata = s12$st, psu = s12$psu)
ok("svyglr", y = s12$y, x = s12["x"], w = s12$w, fam = "binomial", maxit = 2)
st3 <- c(rep(1, 6), rep(2, 4), 3, 3)
ok("svyglr", y = s12$z, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu, lonely = "certainty")
ok("svyglr", y = s12$y, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu, fam = "binomial",
   lonely = "adjust", fpc = c(rep(9, 6), rep(8, 4), 5, 5))
ok("svyglr", y = s12$z, x = s12["x"], w = s12$w, rep = J12, mean = 12)
bad("svyglr", y = s12$z, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu)
bad("svyglr", y = s12$z, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu, lonely = "adjust",
    type = "jkn")
bad("svyglr", y = c(0, 0, 0, 1, 1, 1), x = data.frame(x = 1:6), fam = "binomial")
bad("svyglr", y = s12$z, x = data.frame(a = s12$x, b = 2 * s12$x))
bad("svyglr", y = s12$z, x = s12["x"], expo = s12$e)
bad("svyglr", y = s12$z, x = s12["x"], strata = s12$st, psu = s12$st)
bad("svyglr", y = s12$z, x = s12["x"], fam = "binomial")
bad("svyglr", y = s12$z, x = s12[1:5, "x", drop = FALSE])
bad("svyglr", y = s12$z, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu, fpc = rep(2, 12))
bad("svyglr", y = s12$z, x = s12["x"], w = s12$w, rep = J12, fpc = rep(9, 12))

# Standardised rates
age12 <- rep(c("y", "o"), 6)
sh2 <- c(o = 0.4, y = 0.6)
ok("svystd", y = s12$y, w = s12$w, strat = age12, std = sh2, strata = s12$st, psu = s12$psu)
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = sh2, strata = s12$st,
   psu = s12$psu)
ok("svystd", y = s12$n, w = s12$w, strat = age12, grp = s12$f, strata = s12$st, psu = s12$psu,
   den = s12$e, per = 1000, ref = "u", empty = "renorm")
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = c(y = 3, o = 1),
   strata = s12$st, psu = s12$psu, type = "jkn", ref = 2, level = 0.9)
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = sh2, rep = J12,
   type = "jk1", df = 3)
ok("svystd", y = c(s12$y[-12], NA), w = s12$w, strat = age12, grp = s12$st, std = sh2,
   strata = s12$st, psu = s12$psu, narm = TRUE)
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = sh2, strata = st3,
   psu = s12$psu, lonely = "adjust")
ok("svystd", y = s12$y, w = s12$w, strat = age12, std = sh2, rep = J12, mean = 12)
bad("svystd", y = s12$y, w = s12$w, strat = age12, std = c(o = 1, z = 1))
bad("svystd", y = s12$y, w = s12$w, strat = age12, std = c(1, 1))
bad("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$f, std = sh2)
bad("svystd", y = s12$y, w = s12$w)
bad("svystd", y = s12$y, w = s12$w, strat = age12, std = sh2, per = 0)

# Panel attrition: 24 persons, three waves
pa <- data.frame(id = rep(1:24, 3), wave = rep(1:3, each = 24),
                 age = rep(18 + (seq_len(24) * 7) %% 40, 3),
                 sex = rep(rep(c("f", "m", "m", "f", "m", "f"), 4), 3),
                 bw = rep(1 + (seq_len(24) %% 5) / 4, 3), stringsAsFactors = FALSE)
pa$y <- as.numeric((pa$id * pa$wave) %% 3 == 1)
pa$y[pa$wave == 2 & pa$id %in% c(2, 5, 9, 14, 16, 19, 24)] <- NA
pa$y[pa$wave == 3 & pa$id %in% c(2, 5, 9, 14, 16, 19, 24, 1, 7, 12, 22, 3, 17)] <- NA
pa$r <- !is.na(pa$y)
pa$s <- 1 + 2 * pa$y
ok("panatt", d = pa, id = "id", time = "wave", x = c("age", "sex"), y = "y", base = "bw")
ok("panatt", d = pa, id = "id", time = "wave", x = "sex", y = "y", meth = "class", stab = FALSE,
   trim = c(0, 1))
ok("panatt", d = pa, id = "id", time = "wave", x = c("age", "sex"), y = "y", mono = FALSE,
   trim = c(0.1, 0.9), level = 0.9)
ok("panatt", d = pa, id = "id", time = "wave", y = "y")
ok("panatt", d = pa, id = "id", time = "wave", resp = "r", x = "age")
ok("panatt", d = pa, id = "id", time = "wave", y = "s", x = "sex", rng = c(1, 3), base = "bw")
ok("panatt", d = transform(pa[-(60:62), ], wave = c("a", "b", "c")[wave]), id = "id",
   time = "wave", y = "y", x = "sex", meth = "class")
bad("panatt", d = pa, id = "id", time = "wave")
bad("panatt", d = rbind(pa, pa[1, ]), id = "id", time = "wave", y = "y")
bad("panatt", d = pa[pa$wave == 1, ], id = "id", time = "wave", y = "y")
bad("panatt", d = transform(pa, age = replace(age, 3, NA)), id = "id", time = "wave", y = "y",
    x = "age")
bad("panatt", d = pa, id = "id", time = "wave", y = "y", trim = c(0.9, 0.1))
bad("panatt", d = pa, id = "id", time = "wave", y = "y", x = "zip")
# Reference cases of mnlogt(), mlvlgt() and qntreg() for cli/test.tsv, in
# the format of dev/clref.R: paste after its last case (the helpers ok()
# and bad() are defined there). The data are written out or built from
# formulas, no generator.

# Multinomial logit
mnd <- data.frame(
  y = c("a", "a", "a", "b", "b", "c", "a", "b", "b", "c", "c", "c", "a", "b", "c", "c", "a", "b"),
  x = c(1, 2, 1, 3, 2, 4, 1, 3, 4, 5, 4, 6, 2, 2, 5, 3, 3, 5),
  z = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1),
  k = rep(c("p", "q", "r", "s", "t", "u"), 3),
  f = rep(c("lo", "mid", "hi"), length.out = 18),
  w = rep(c(1, 2, 1.5), 6),
  n = rep(c(3, 1, 2), each = 6)
)
ok("mnlogt", data = mnd, y = "y", x = c("x", "z"))
ok("mnlogt", data = mnd, y = "y", x = c("x", "z"), ref = "b", level = 0.9,
   at = data.frame(x = c(2, 4), z = c(0, 1)))
ok("mnlogt", data = mnd, y = "y", x = "x", clus = "k", w = "w")
ok("mnlogt", data = mnd, y = "n", x = c("x", "f"), ref = 2, at = data.frame(x = 3, f = "mid"))
ok("mnlogt", data = mnd, y = "z", x = "x")
ok("mnlogt", data = mnd, y = "y", x = c("x", "z"), maxit = 2)
ok("mnlogt", data = data.frame(mnd, s = as.numeric(mnd$y == "c")), y = "y", x = c("x", "s"))
bad("mnlogt", data = mnd, y = "y", x = "x", ref = "d")
bad("mnlogt", data = data.frame(mnd, x2 = 2 * mnd$x), y = "y", x = c("x", "x2"))
bad("mnlogt", data = mnd, y = "y", x = "q")
bad("mnlogt", data = mnd, y = "y", x = "x", w = "y")
bad("mnlogt", data = mnd, y = "y", x = "x", maxit = 0)
bad("mnlogt", data = mnd, y = "y", x = c("x", "f"), at = data.frame(x = 1, f = "top"))
bad("mnlogt", data = mnd, y = "y", x = "x", level = 1)

# Random-intercept logistic regression
mli <- 1:48
mlg <- rep(c("g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8"), each = 6)
mlx <- round(((mli * 37) %% 23) / 10 - 1, 1)
mly <- as.numeric(sin(mli * 1.7) + 0.6 * mlx + c(-0.9, 0.2, 0.8, -0.3, 1.1, -0.6, 0.4, 0)[rep(1:8, each = 6)] > 0)
mlb <- as.numeric(cos(mli * 2.3) + 0.5 * mlx > 0)
ok("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg)
ok("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg, nq = 1, level = 0.9)
ok("mlvlgt", y = mly, x = data.frame(x = mlx, h = rep(c("u", "v"), 24)), grp = rep(1:8, each = 6), nq = 5,
   w = rep(c(1, 2, 1), 16), at = data.frame(x = c(0, 1), h = c("u", "v")))
ok("mlvlgt", y = mly, x = matrix(mlx, ncol = 1), grp = mlg, nq = 3)
ok("mlvlgt", y = mlb, x = data.frame(x = mlx), grp = mlg, nq = 4, at = data.frame(x = 0.5))
bad("mlvlgt", y = mly + 1, x = data.frame(x = mlx), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(x = mlx), grp = rep("a", 48))
bad("mlvlgt", y = mly, x = data.frame(x = mlx, x2 = 1 - mlx), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg, nq = 0)
bad("mlvlgt", y = mly, x = data.frame(x = mlx[-1]), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(s = mly), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg, at = data.frame(q = 1))

# Quantile regression
qny <- c(12, 24, 18, 36, 60, 30, 48, 120, 6, 72, 24, 96)
qnx <- data.frame(x = c(1, 2, 1, 3, 4, 2, 3, 5, 1, 4, 2, 5), g = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1))
qni <- 1:31
qnz <- data.frame(x1 = round((qni * sqrt(2)) %% 3, 4), x2 = as.numeric(qni %% 4 == 0))
qnv <- round(2 + 1.5 * qnz$x1 - qnz$x2 + (1 + 0.3 * qnz$x1) * qt(((qni * 17) %% 31 + 0.5) / 31, 5) +
               sin(qni^2) / 50, 5)
ok("qntreg", y = qny, x = qnx, tau = c(0.25, 0.75), se = "iid")
ok("qntreg", y = qnv, x = qnz, tau = c(0.3, 0.7), se = "nid")
ok("qntreg", y = qnv, x = qnz, tau = 0.4, se = "iid", w = 1 + (qni %% 4) / 3, level = 0.9)
ok("qntreg", y = qnv, x = qnz, tau = c(0.3, 0.7), nboot = 20, seed = 7)
ok("qntreg", y = qnv, x = data.frame(x1 = qnz$x1), tau = 0.5, nboot = 15, seed = 3, clus = rep(1:8, length.out = 31))
ok("qntreg", y = qnv, x = data.frame(x1 = qnz$x1, f = rep(c("a", "b", "c"), length.out = 31)), tau = 0.6, se = "nid")
ok("qntreg", y = 1 + 2 * qnz$x1, x = data.frame(x1 = qnz$x1), tau = 0.5, se = "iid")
bad("qntreg", y = qny, x = qnx, tau = 1, se = "iid")
bad("qntreg", y = qny, x = qnx, se = "rank")
bad("qntreg", y = qny, x = data.frame(qnx, x3 = qnx$x - qnx$g), se = "iid")
bad("qntreg", y = qny, x = qnx, se = "iid", clus = rep(1:2, 6))
bad("qntreg", y = qny, x = qnx, nboot = 1, seed = 1)
bad("qntreg", y = qny[1:3], x = qnx[1:3, ], se = "iid")
bad("qntreg", y = qny, x = qnx, se = "iid", w = rep(0, 12))
# The reference cases of coxphr(), cmprk(), rskval() and dynprb() for
# cli/test.tsv, in the form of dev/clref.R (ok(): a call and its result;
# bad(): a call and its refusal): to be read by dev/clref.R after its own
# cases, or pasted into it.

# Competing risks
crt <- c(1, 2, 2, 3, 4, 5, 5, 6, 7, 8)
crc <- c("A", "B", "cens", "A", "A", "cens", "B", "A", "cens", "B")
crg <- c("x", "y", "x", "y", "x", "y", "x", "y", "x", "y")
ok("cmprk", time = crt, cause = crc, cens = "cens")
ok("cmprk", time = crt, cause = crc, cens = "cens", grp = crg, level = 0.9)
ok("cmprk", time = crt, cause = c(1, 2, 0, 1, 1, 0, 2, 1, 0, 2))
ok("cmprk", time = c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8),
   cause = c("p", "t", "p", "o", "w", "p", "t", "o", "p", "w", "o", "t"),
   grp = rep(c("a", "b", "c"), 4), cens = "o", w = c(1, 2, 1, 3, 1, 1, 2, 1, 1, 2, 1, 1))
ok("cmprk", time = c(0, 2, 2, 2, 4, 4), cause = c("d", "d", "e", "c", "d", "e"), cens = "c",
   grp = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))
ok("cmprk", time = c(5, 3, 3, 1), cause = c("k", "k", "k", "z"), cens = "z")
bad("cmprk", time = c(1, 2), cause = c("o", "o"), cens = "o")
bad("cmprk", time = c(1, -2), cause = c("a", "b"))
bad("cmprk", time = c(1, 2), cause = c("a", NA))
bad("cmprk", time = c(1, 2), cause = c("a", "b", "c"))
bad("cmprk", time = c(1, 2), cause = c("a", "b"), cens = c("a", "b"))
bad("cmprk", time = c(1, 2), cause = c("a", "b"), w = c(1, 0))
bad("cmprk", time = c(1, 2), cause = c("a", "b"), level = 1)

# Validation of a risk score
sc <- c(0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9)
yy <- c(0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1)
gg <- rep(c("u", "v", "w"), 4)
ok("rskval", score = sc, y = yy)
ok("rskval", score = sc, y = yy, bins = 3)
ok("rskval", score = sc, y = yy, grp = gg, bins = 2, level = 0.9)
ok("rskval", score = sc, y = yy, score2 = rev(sc), cut = c(0.3, 0.5), cost = 3)
ok("rskval", score = sc, y = yy, cuts = c(0.25, 0.5, 0.75))
ok("rskval", score = c(0, 0, 0, 1, 1, 2, 2, 2, 3, 3), y = c(0, 0, 1, 0, 1, 1, 0, 1, 1, 1))
ok("rskval", score = plogis(-2 + c(0, 0, 0, 1, 1, 2, 2, 2, 3, 3)),
   y = c(0, 0, 1, 0, 1, 1, 0, 1, 1, 1))
ok("rskval", score = c(0.1, 0.2, 0.7, 0.3, 0.6), y = c(0, 0, 1, 0, 1))
ok("rskval", score = c(0.2, 0.5, 0.8, 0.2, 0.5, 0.8), y = c(0, 0, 0, 1, 1, 1),
   w = c(40, 25, 10, 5, 15, 30), grp = c("a", "a", "b", "b", "a", "b"))
ok("rskval", score = c(0.2, 0.5, 0.8, 0.2, 0.5, 0.8), y = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE),
   prob = FALSE)
tm8 <- c(2, 6, 3, 8, 1, 9, 4, 7, 5, 10, 3, 6)
ev8 <- c(1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1)
ok("rskval", score = sc, time = tm8, event = ev8, at = 5)
ok("rskval", score = sc, time = tm8, event = ev8, at = 5, cens = "drop", cut = 0.5)
bad("rskval", score = c(0.1, 0.2), y = c(1, 1))
bad("rskval", score = c(0.1, 0.2), y = c(1, 2))
bad("rskval", score = c(0.1, 0.2), y = c(1, 0), prob = TRUE, w = c(1, 1), score2 = 1)
bad("rskval", score = c(1.1, 0.2), y = c(1, 0), prob = TRUE)
bad("rskval", score = sc, y = yy, cuts = c(0.5, 0.2))
bad("rskval", score = sc, y = yy, bins = 1)
bad("rskval", score = sc, y = yy, cost = 0)
bad("rskval", score = sc, y = yy, time = tm8, event = ev8, at = 5)
bad("rskval", score = sc, time = tm8, event = ev8)
bad("rskval", score = sc, y = yy, cens = "km")

# Cox regression
cxt <- c(2, 3, 3, 5, 6, 7, 8, 8, 9, 12)
cxe <- c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1)
cxx <- data.frame(x = c(1, 0, 1, 1, 0, 0, 1, 0, 0, 1), a = c(30, 25, 41, 22, 35, 50, 28, 33, 45, 38))
ok("coxphr", time = cxt, event = cxe, x = cxx)
ok("coxphr", time = cxt, event = cxe, x = cxx, ties = "breslow", level = 0.9)
ok("coxphr", time = cxt, event = cxe, x = cxx, strata = rep(c("s", "t"), 5))
ok("coxphr", time = cxt, event = cxe, x = cxx, clus = c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5),
   w = c(1, 2, 1, 1, 3, 1, 2, 1, 1, 1))
ok("coxphr", time = cxt, event = cxe, x = cxx["a"], start = c(0, 1, 0, 2, 0, 1, 3, 0, 4, 2))
ok("coxphr", time = cxt, event = cxe, x = cxx, at = c(5, 8))
ok("coxphr", time = cxt, event = cxe, x = cxx, at = c(4, 10),
   newx = data.frame(x = c(1, 0), a = c(30, 40)))
ok("coxphr", time = cxt, event = c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1) == 1,
   x = data.frame(g = c("lo", "hi", "mid", "hi", "lo", "mid", "lo", "mid", "hi", "lo"),
                  b = c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE),
                  stringsAsFactors = FALSE))
ok("coxphr", time = cxt, event = cxe, x = cxx$a)
ok("coxphr", time = cxt, event = cxe, x = cxx, coef = c(x = -1, a = -0.2))
ok("coxphr", time = cxt, event = cxe, x = cxx, coef = c(a = -0.2, x = -1), at = c(3, 9),
   base = data.frame(time = c(2, 5, 9), haz = c(0.1, 0.5, 2)))
ok("coxphr", time = cxt, event = cxe, x = cxx, maxit = 2)
ok("coxphr", time = c(4, 4, 4, 2, 2, 7, 7, 7, 7, 1), event = c(1, 1, 0, 1, 1, 1, 1, 0, 1, 0),
   x = data.frame(u = c(0.5, -1, 2, 0, 1.5, -0.5, 1, 0, 0.25, 3)))
bad("coxphr", time = cxt, event = rep(0, 10), x = cxx)
bad("coxphr", time = cxt, event = cxe, x = data.frame(x = cxx$x, y = 2 * cxx$x))
bad("coxphr", time = cxt, event = cxe, x = data.frame(k = rep(1, 10)))
bad("coxphr", time = cxt, event = cxe, x = cxx, strata = rep(1:2, each = 5),
    clus = rep(1, 10))
bad("coxphr", time = cxt, event = cxe, x = cxx, start = cxt)
bad("coxphr", time = cxt, event = cxe, x = cxx, ties = "exact")
bad("coxphr", time = cxt, event = cxe, x = cxx, coef = c(-1, 2))
bad("coxphr", time = cxt, event = cxe, x = cxx, coef = c(x = -1, q = 2))
bad("coxphr", time = cxt, event = cxe, x = cxx, base = data.frame(time = 1, haz = 1))
bad("coxphr", time = cxt, event = cxe, x = cxx, coef = c(x = -1, a = -0.2),
    base = data.frame(time = c(1, 2), haz = c(1, 0.5)))
bad("coxphr", time = cxt, event = cxe, x = data.frame(x = c(NA, cxx$x[-1])))
bad("coxphr", time = cxt[-1], event = cxe, x = cxx)
bad("coxphr", time = 1:11, event = c(1, 1, 1, 1, rep(0, 7)), x = c(0, 1, 0, 1, rep(0, 7)), w = rep(1e306, 11))

# Dynamic random-effects probit
set.seed(5)
dpn <- 40
dpd <- do.call(rbind, lapply(seq_len(dpn), function(i) {
  ci <- rnorm(1, 0, 0.8)
  z <- round(rnorm(5), 3)
  y <- numeric(5)
  y[1] <- as.numeric(rnorm(1) < -0.3 + ci)
  for (t in 2:5) y[t] <- as.numeric(rnorm(1) < -0.8 + 0.7 * y[t - 1] + 0.4 * z[t] + ci)
  data.frame(id = paste0("p", i), wave = 2 * (1:5), y = y, z = z)
}))
ok("dynprb", d = dpd, id = "id", y = "y", time = "wave", nq = 8)
ok("dynprb", d = dpd, id = "id", y = "y", time = "wave", x = "z", nq = 6, level = 0.9)
dpg <- dpd[-c(3, 17, 40), ]
dpg$y[c(5, 50)] <- NA
dpg$z[60] <- NA
ok("dynprb", d = dpg, id = "id", y = "y", time = "wave", x = "z", nq = 6)
ok("dynprb", d = dpd, id = "id", y = "y", time = "wave", nq = 4, maxit = 1)
bad("dynprb", d = dpd, id = "id", y = "y", time = "z")
bad("dynprb", d = dpd, id = "id", y = "z", time = "wave")
bad("dynprb", d = dpd, id = "id", y = "y", time = "wave", x = "wave")
bad("dynprb", d = dpd, id = "id", y = "y", time = "wave", x = "q")
bad("dynprb", d = dpd[dpd$wave == 2, ], id = "id", y = "y", time = "wave")
bad("dynprb", d = rbind(dpd, dpd[1, ]), id = "id", y = "y", time = "wave")
bad("dynprb", d = dpd, id = "id", y = "y", time = "wave", nq = 1)
bad("dynprb", d = dpd, id = 1, y = "y", time = "wave")

# rskval: the other measure by bin and group (label choice)
ok("rskval", score = c(0.1, 0.2, 0.2, 0.4, 0.5, 0.5, 0.7, 0.8, 0.9, 0.9),
   y = c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1), grp = rep(c("a", "b"), 5), bins = 3,
   alt = c(2, 5, 1, 4, 3, 7, 2, 6, 4, 8), w = c(1, 2, 1, 1, 3, 1, 1, 2, 1, 1))
ok("rskval", score = sc, y = yy, grp = gg, bins = 2, alt = seq_along(sc)^2)
ok("rskval", score = sc, time = tm8, event = ev8, at = 5, alt = tm8)
bad("rskval", score = sc, y = yy, alt = 1:3)
# Reference cases of vodprp(), itsreg(), sndcmp(), locqt() and snapln()
# for the command line, the JSON entry and the Python package, in the
# format of dev/clref.R: source this file after the helpers of dev/clref.R
# (js(), ok(), bad()) are defined, before the cases are written. Dates are
# given as text (a Date reaches JSON as its day count, which the bridge
# also reads); `tz` as offsets (an Olson name is for R only).

# vodprp()
vd <- rep(c("2018-06-21", "2018-12-21", "2018-03-20", "2018-09-15"), 6)
set.seed(42)
vt <- round(runif(24, 16.5, 21.5), 4)
vg <- rep(c("a", "b", "c"), 8)
vz <- rep(c(-5, -6, -5, -5), 6)
ok("vodprp", date = c("2018-06-21", "2018-12-21"), time = c(12, 12),
   grp = c("a", "a"), lat = 36.1627, lon = -86.7816, tz = c(-5, -6))
ok("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627, lon = -86.7816,
   tz = vz, k = 3)
ok("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627, lon = -86.7816,
   tz = vz, k = 3, ref = "b", drop = FALSE, level = 0.9)
ok("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627, lon = -86.7816,
   tz = vz, k = 3, win = "morning")
ok("vodprp", date = c("2018-06-21", "2018-12-21", NA), time = c("19:00",
   "19:00", "20:00"), grp = c("a", "b", "a"), lat = c(36, 37, 36),
   lon = -86.8, tz = c(-5, -6, -5))
ok("vodprp", date = "2018-06-21", time = 12, grp = "a", lat = 69.65,
   lon = 18.96, tz = 2)
bad("vodprp", date = "June", time = 1, grp = "a", lat = 0, lon = 0)
bad("vodprp", date = "2018-06-21", time = "25:00", grp = "a", lat = 0,
    lon = 0)
bad("vodprp", date = "2018-06-21", time = "7 pm", grp = "a", lat = 0,
    lon = 0)
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 91, lon = 0)
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 0, lon = 0,
    zen = 90)
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 0, lon = 0,
    k = 8)
bad("vodprp", date = vd, time = vt, grp = vg, lat = 36.1627,
    lon = -86.7816, tz = vz, ref = "q")
bad("vodprp", date = "2018-06-21", time = 1, grp = "a", lat = 0, lon = 0,
    level = 1)

# itsreg()
iy <- c(52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
        48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42)
ok("itsreg", y = iy, at = 12, lag = 2)
ok("itsreg", y = iy, at = 12)
ok("itsreg", y = iy, at = 12, mthd = "pw")
ok("itsreg", y = iy, at = 12, mthd = "poisson", expo = rep(c(1000, 1100),
   each = 12), lag = 1, k = c(0, 3))
ok("itsreg", y = iy, at = 12, mthd = "quasi", level = 0.9)
ok("itsreg", y = iy, t = 2001:2024, at = c(2008, 2016), lag = 1,
   seas = rep(c("a", "b", "c", "d"), 6))
ok("itsreg", y = iy, at = 12, harm = 1, per = 6, lag = 0)
ok("itsreg", y = iy, at = 12, lag = 2,
   ctl = round(40 + 0.5 * (1:24) + 3 * sin(1:24), 2))
ok("itsreg", y = c(2:7, seq(20, 30, 2)), at = 6, lag = 1)
bad("itsreg", y = iy)
bad("itsreg", y = iy, at = 30)
bad("itsreg", y = iy, at = 2)
bad("itsreg", y = iy, at = 12, mthd = "pw", ctl = iy)
bad("itsreg", y = iy, at = 12, expo = rep(1, 24))
bad("itsreg", y = iy, at = 12, lag = 24)
bad("itsreg", y = iy, at = 12, harm = 1)
bad("itsreg", y = iy, at = 12, harm = 1, per = 1)

# sndcmp()
sx <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)
sy <- as.vector(nottem)[1:60]
ok("sndcmp", y = sx, per = 4)
ok("sndcmp", y = sx, per = 4, type = "mult", start = 3)
ok("sndcmp", y = replace(sy, c(20, 33), NA), per = 12)
ok("sndcmp", y = sy, per = 12, mthd = "stl")
ok("sndcmp", y = sy, per = 12, mthd = "stl", ns = 7, robust = TRUE)
ok("sndcmp", y = sy, per = 12, mthd = "stl", ns = 9, sdeg = 1, tdeg = 0,
   nt = 21, sjump = 1, tjump = 3, ljump = 2)
ok("sndcmp", y = c(sx, 18), per = 4, mthd = "stl", type = "mult", ns = 7,
   ni = 3, no = 4)
bad("sndcmp", y = sx)
bad("sndcmp", y = sx, per = 1)
bad("sndcmp", y = sx[1:8], per = 4, mthd = "stl")
bad("sndcmp", y = c(0, sx), per = 4, type = "mult")
bad("sndcmp", y = c(NA, sx), per = 4, mthd = "stl")
bad("sndcmp", y = sx, per = 4, mthd = "stl", ns = "weekly")
bad("sndcmp", y = sx, per = 4, mthd = "stl", ns = 7, sdeg = 2)
bad("sndcmp", y = sx, per = 4, start = 5)

# locqt()
lm3 <- matrix(c(30, 10, 5, 20, 40, 15, 10, 10, 60), 3, byrow = TRUE)
ok("locqt", area = lm3)
ok("locqt", area = replace(lm3, 3, 0), ci = "exact", level = 0.9)
ok("locqt", area = lm3, ref = c(500, 300, 200))
ok("locqt", area = lm3, ref = c(0.5, 0.3, 0.2))
ok("locqt", area = lm3, pop = c(1000, 3000, 2500), ci = "exact")
ok("locqt", area = c("A", "A", "B", "B", "B", NA), type = c("x", "y",
   "x", "x", "y", "y"), w = c(3, 1, 2, 5, 4, 9))
ok("locqt", area = c("A", "B", "A"), type = c("x", "x", "y"),
   pop = c(B = 10, A = 30))
bad("locqt", area = 1:3)
bad("locqt", area = c("a", "b"), type = "x")
bad("locqt", area = lm3, w = 1)
bad("locqt", area = -lm3)
bad("locqt", area = lm3 * 0)
bad("locqt", area = lm3, ref = 1:3, pop = 1:3)
bad("locqt", area = lm3, ref = 1:2)
bad("locqt", area = c("A", "B"), type = c("x", "y"), pop = c(A = 1, C = 2))

# snapln()
sseg <- data.frame(id = c("s1", "s1", "s2", "s2"), x = c(0, 10, 10, 10),
                   y = c(0, 0, 0, 8))
ok("snapln", x = c(3, 9, 12, 5), y = c(2, 1, 4, -1), seg = sseg)
ok("snapln", x = c(3, 30, NA), y = c(2, 2, 1),
   seg = list(s1 = cbind(c(0, 10), c(0, 0)), s2 = cbind(c(10, 10), c(0, 8))),
   maxd = 5)
ok("snapln", x = cbind(c(5, 1, 4), c(3, 1, 7)),
   seg = list(cbind(c(0, 4, 4), c(0, 0, 6)), cbind(c(0, 0), c(0, 10))))
ok("snapln", x = data.frame(lon = -79.39, lat = 43.651),
   seg = data.frame(id = c(1, 1), lon = c(-79.40, -79.38),
                    lat = c(43.65, 43.65)), lonlat = TRUE)
set.seed(7)
ok("snapln", x = round(runif(30, 0, 100), 2), y = round(runif(30, 0, 100), 2),
   seg = data.frame(id = rep(1:12, each = 3),
                    x = round(runif(36, 0, 100), 2),
                    y = round(runif(36, 0, 100), 2)))
bad("snapln", x = 1:3, seg = sseg)
bad("snapln", x = 1:3, y = 1:2, seg = sseg)
bad("snapln", x = 1, y = 1)
bad("snapln", x = 1, y = 1, seg = list(a = cbind(1, 1)))
bad("snapln", x = 1, y = 1, seg = sseg, maxd = -1)
bad("snapln", x = data.frame(lon = 1, lat = 1), seg = sseg)
# Reference cases of the learners cartr(), rfcls(), sgbst(), svmfit(),
# mlpfit() and bartfx() for cli/test.tsv, in the form of dev/clref.R (its
# ok(), bad(), js(), arr() and add(); to append after the learners
# there). The JSON entry takes numeric predictors and returns no stored
# model, so okl() writes only the components it returns: those named in
# `.keep` (the model `mdl` in its portable form, as lrprd() reads it), and for cartr() the columns of `tree` without `left`, `cmpl` and
# `gain`.
okl <- function(.f, .keep, ...) {
  args <- list(...)
  w <- character(0)
  r <- withCallingHandlers(do.call(.f, args), warning = function(m) {
    w <<- c(w, conditionMessage(m))
    invokeRestart("muffleWarning")
  })
  r <- unclass(r)[.keep]
  if (!is.null(r$tree)) {
    r$tree <- r$tree[setdiff(names(r$tree), c("left", "cmpl", "gain"))]
  }
  v <- js(r)
  if (length(w)) v <- sub("\\}$", paste0(',"warnings":', arr(w), "}"), v)
  add(.f, args, v)
}
kc <- c("tree", "cptab", "cp", "pred", "type", "mdl")
kr <- c("vote", "class", "margin", "noob", "conf", "err", "imp", "pred", "pvote", "lev", "nbag")
kg <- c("f0", "fit", "pred", "dev", "cvtab", "cvpath", "ntree", "shr", "nsplit", "fam", "lev", "infl", "mdl")
ks <- c("dec", "class", "pred", "sv", "coef", "rho", "obj", "iter", "conv", "conf", "mdl")
km <- c("fit", "pred", "wts", "value", "iter", "conv", "finish", "notes", "mdl")
kb <- c("fit", "pred", "sigma", "acc", "off", "moves", "varcount", "vip")
set.seed(41)
tx <- matrix(round(rnorm(80 * 3), 3), 80)
tc <- ifelse(tx[, 1] - tx[, 2] + rnorm(80, sd = 0.5) > 0, "fail", "none")
ty <- round(tx[, 1] + 2 * (tx[, 3] > 0) + rnorm(80, sd = 0.3), 3)
tb <- as.integer(tc == "fail")
tw <- round(runif(80, 0.5, 2), 2)
tf <- rep(1:4, 20)
tp <- rpois(80, 2)
okl("cartr", kc, x = tx, y = tc, minsplit = 10, cp = 0.001)
okl("cartr", kc, x = tx, y = tc, w = tw, loss = matrix(c(0, 1, 4, 0), 2), crit = "entropy", fold = tf, rule = "1se")
okl("cartr", kc, x = tx, y = ty, minsplit = 8, fold = 5, seed = 3, newx = tx[1:4, ])
okl("cartr", kc, x = tx, y = tc, minsplit = 10, cp = 0.001, sur = 2)
bad("cartr", x = tx, y = tc, prior = c(0.5, 0.6))
bad("cartr", x = tx, y = ty, loss = diag(2))
okl("rfcls", kr, x = tx, y = tc, ntree = 25, seed = 2)
okl("rfcls", kr, x = tx, y = tc, nbag = c(20, 10), repl = FALSE, ntree = 15, mtry = 2, imp = TRUE, newx = tx[1:3, ])
okl("rfcls", kr, x = tx, y = tc, w = tw, nbag = c(30, 30), ntree = 10, minnode = 3)
bad("rfcls", x = tx, y = tc, nbag = c(500, 5), repl = FALSE)
bad("rfcls", x = tx, y = tc, mtry = 4)
okl("sgbst", kg, x = tx, y = tb, ntree = 30, nsplit = 2, bag = 1, minnode = 3)
okl("sgbst", kg, x = tx, y = ty, fam = "gaussian", w = tw, ntree = 20, shr = c(0.1, 0.3), nsplit = c(1, 3), fold = tf, seed = 4)
okl("sgbst", kg, x = tx, y = ty, fam = "quantile", alpha = 0.3, ntree = 15, bag = 0.6, newx = tx[1:5, ])
okl("sgbst", kg, x = tx, y = tp, fam = "poisson", ntree = 10, minnode = 5)
okl("sgbst", kg, x = tx, y = tc, fam = "adaboost", ntree = 10)
bad("sgbst", x = tx, y = ty, fam = "gaussian", shr = c(0.1, 0.2))
bad("sgbst", x = tx, y = tb, bag = 0.001)
okl("svmfit", ks, x = tx, y = tc, cost = 2, gamma = 0.5, eps = 1e-6)
okl("svmfit", ks, x = tx, y = tc, cw = c(3, 1), w = tw, newx = tx[1:4, ])
okl("svmfit", ks, x = tx, y = tc, maxit = 3)
bad("svmfit", x = tx, y = ty)
bad("svmfit", x = tx, y = tc, cost = 0)
okl("mlpfit", km, x = tx, y = ty, size = 3, decay = 0.01, maxit = 200)
okl("mlpfit", km, x = tx, y = tc, size = 2, fam = "binomial", decay = 0.1, w = tw, newx = tx[1:4, ], seed = 7)
okl("mlpfit", km, x = tx, y = ty, size = 2, wts = seq(-0.5, 0.5, length.out = 11), maxit = 5)
bad("mlpfit", x = tx, y = ty, wts = 1:3)
okl("mlpfit", km, x = tx, y = ty, size = 3, decay = 0.01, maxit = 200, finish = "newton")
okl("mlpfit", km, x = tx, y = tc, size = 2, fam = "binomial", decay = 0.1, w = tw, newx = tx[1:4, ], seed = 7, finish = "newton")
okl("mlpfit", km, x = tx, y = ty, size = 2, wts = seq(-0.5, 0.5, length.out = 11), maxit = 5, finish = "newton")
bad("mlpfit", x = tx, y = ty, finish = "lbfgs")
okl("bartfx", kb, x = tx, y = ty, ntree = 10, ndpost = 50, nskip = 20, newx = tx[1:3, ])
okl("bartfx", kb, x = tx, y = ty, ntree = 10, ndpost = 50, nskip = 20, moves = "all")
okl("bartfx", kb, x = tx, y = tc, fam = "binomial", w = tw, ntree = 10, ndpost = 40, nskip = 10, level = 0.8, seed = 5)
bad("bartfx", x = tx, y = ty, base = 1)
bad("knnfit", x = tx, y = tb, task = "count")
# no case of R's knnfit() result here: the command line's knnfit is the
# kernel (its cases are those of the help-page example above, with the
# kernel's arguments), and test.sh checks its labels (L11 of stress round 2)
ok("detcrv", same = c(0, 2), diff = 1)
# suplrn() with the learners "cart" and "boost" (the tree of cartr() and
# the boosting of sgbst())
set.seed(5)
sx <- matrix(round(rnorm(60 * 2), 3), 60)
sy <- round(sx[, 1] + (sx[, 2] > 0) + rnorm(60, sd = 0.3), 3)
ok("suplrn", x = sx, y = sy, lrns = c("glm", "cart", "boost"), fold = rep(1:3, 20), ntree = 20)
bad("suplrn", x = sx, y = sy, lrns = c("glm", "lasso", "ridge", "enet", "forest", "cart", "boost", "glm"))
# Reference cases of the risk-assessment family (R/rsk*.R) for the
# command line, the JSON entry and the Python package, in the format of
# dev/clref.R: source this file after the helpers of dev/clref.R (js(),
# ok(), bad()) are defined, before the cases are written. Bootstrap cases
# are left out: the command line draws from its own stream.

# cnftab()
ry <- c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1)
rp <- c(0, 0, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0)
rg <- rep(c("a", "b"), each = 6)
ok("cnftab", y = ry, pred = rp)
ok("cnftab", y = ry, pred = rp, grp = rg, base = "b", level = 0.9)
ok("cnftab", y = c("lo", "mid", "hi", "hi", "lo", "mid", "lo"),
   pred = c("lo", "hi", "hi", "mid", "lo", "mid", "mid"),
   loss = matrix(c(0, 2, 5, 1, 0, 2, 1, 1, 0), 3))
ok("cnftab", y = c(1, 1), pred = c(1, 1))
ok("cnftab", y = ry, pred = rp, grp = rep("z", 12))
bad("cnftab", y = c(0, NA), pred = c(0, 1))
bad("cnftab", y = c(0, 1), pred = 1)
bad("cnftab", y = ry, pred = rp, level = 1)
bad("cnftab", y = ry, pred = rp, grp = rg, base = "c")
bad("cnftab", y = ry, pred = rp, loss = diag(2))
bad("cnftab", y = ry, pred = rp, nboot = 2.5)

# cstcut()
rs <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
rz <- c(0, 0, 0, 1, 0, 0, 1, 0, 1, 1)
rh <- rep(c("u", "v"), 5)
ok("cstcut", score = rs, y = rz, ratio = 3)
ok("cstcut", score = rs, y = rz, ratio = 3, cap = 0.3, grp = rh)
ok("cstcut", score = rs, y = rz, cap = 0.3)
ok("cstcut", score = rs, y = rz, cap = 1)
ok("cstcut", score = rs, y = rz, ratio = 3, mthd = "cost", level = 0.9)
ok("cstcut", score = rs, y = rz, ratio = 3, mthd = "bayes")
ok("cstcut", score = rs, y = rz, ratio = 3, mthd = "bayes", cap = 0.5, grp = rh)
ok("cstcut", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), ratio = 1)
bad("cstcut", score = rs, y = rz)
bad("cstcut", score = 1:6, y = c(0, 0, 0, 1, 1, 1), ratio = 1)
bad("cstcut", score = rs, y = rep(1, 10), cap = 0.5)
bad("cstcut", score = rs, y = rz, ratio = 0)
bad("cstcut", score = rs, y = rz, cap = 1.5)
bad("cstcut", score = rs * 10, y = rz, ratio = 2, mthd = "bayes")
bad("cstcut", score = c(rs[-1], NA), y = rz, cap = 0.5)

# eqbase()
ey <- c(1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1)
eg <- rep(c("a", "b", "c"), each = 4)
ok("eqbase", y = ey, grp = eg)
ok("eqbase", y = ey, grp = eg, target = 0.2)
ok("eqbase", y = ey, grp = eg, ref = "b", w = c(1, 2, 1, 1, 3, 1, 1, 1, 2, 2, 1, 1),
   pred = c(1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 1), pred2 = c(1, 0, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0))
ok("eqbase", y = c(0, 1, 1, 0), grp = rep("a", 4))
bad("eqbase", y = c(0, 1, 0, 0), grp = c("a", "a", "b", "b"))
bad("eqbase", y = ey, grp = eg, target = 0.3, ref = "a")
bad("eqbase", y = ey, grp = eg, ref = "d")
bad("eqbase", y = ey, grp = eg, target = 1)
bad("eqbase", y = c(0, 2), grp = c("a", "b"))

# eqthr()
ts <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
ty <- c(1, 0, 1, 0, 1, 1, 0, 0)
tg <- rep(c("a", "b"), each = 4)
ok("eqthr", score = ts, grp = tg, crit = "use", target = c(0.25, 0.5))
ok("eqthr", score = ts, y = ty, grp = tg, crit = "fpr", target = 0.5)
ok("eqthr", score = ts, y = ty, grp = tg, crit = "tpr", target = 0.5)
ok("eqthr", score = ts, y = ty, grp = tg, cut = 0.35)
ok("eqthr", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), grp = rep("a", 6),
   target = 0.5)
ok("eqthr", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), grp = rep("a", 6),
   target = 1)
ok("eqthr", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), grp = rep("a", 6),
   crit = "use", target = 0.3)
bad("eqthr", score = ts, grp = tg)
bad("eqthr", score = ts, y = c(0, 1, 1, 1, 1, 1, 1, 1), grp = tg)
bad("eqthr", score = ts, y = ty, grp = tg, target = 1.5)
bad("eqthr", score = ts, y = ty, grp = tg, target = c(0.1, 0.2, 0.3))
bad("eqthr", score = ts, y = ty)

# fairfr()
fs <- rep(4:1, 2)
fy <- c(1, 1, 0, 0, 1, 0, 0, 0)
fg <- rep(c("a", "b"), each = 4)
ok("fairfr", score = fs, y = fy, grp = fg, crit = "use")
ok("fairfr", score = c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7, 0.5, 0.5, 0.1, 0.9),
   y = c(0, 1, 1, 1, 0, 1, 0, 1, 0, 1), grp = c("x", "y", "z", "x", "y", "z", "x", "y", "z", "x"),
   crit = "tpr", ratio = 2, grid = c(0, 0.25, 0.5))
ok("fairfr", score = c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7, 0.5, 0.5, 0.1, 0.9),
   y = c(0, 1, 1, 1, 0, 1, 0, 1, 0, 1), grp = rep(c("u", "v"), each = 5))
ok("fairfr", score = fs, y = fy, grp = rep("a", 8))
bad("fairfr", score = fs, grp = fg)
bad("fairfr", score = fs, y = fy, grp = fg, ratio = 0)
bad("fairfr", score = fs, y = fy, grp = fg, grid = c(0, 2))
bad("fairfr", score = fs, y = c(1, 1, 1, 1, 1, 0, 0, 0), grp = fg)

# rskslm()
kx <- cbind(c(1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0), c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1))
ky <- c(1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1)
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01)
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01, loss = "01")
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01, wpos = 3)
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01, exact = FALSE)
ok("rskslm", x = kx, y = ky, size = 1, cmax = 2, imax = 3, c0 = 0.01, exact = FALSE, loss = "01")
ok("rskslm", x = data.frame(a = kx[, 1], b = kx[, 2]), y = ky, size = 1, cmax = 3, imax = 2,
   fold = rep(1:3, 4))
ok("rskslm", x = cbind(kx, c(0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0), rep(1, 12)), y = ky, size = 2,
   cmax = 3, imax = 4, c0 = 0.001, maxenum = 100, fold = rep(1:2, 6))
bad("rskslm", x = kx, y = rep(1, 12))
bad("rskslm", x = kx, y = ky, size = -1)
bad("rskslm", x = kx, y = ky, cmax = 0)
bad("rskslm", x = kx, y = ky, wpos = 0)
bad("rskslm", x = kx, y = ky, fold = rep(c(1, 3), 6))
bad("rskslm", x = data.frame(a = letters[1:12]), y = ky)

# eqthr() at least cost under equal opportunity and equalised odds
hs <- c(rep(3:1, c(15, 9, 6)), rep(3:1, c(7, 14, 49)), rep(3:1, c(20, 20, 10)), rep(3:1, c(10, 15, 25)))
hy <- c(rep(1, 30), rep(0, 70), rep(1, 50), rep(0, 50))
hg <- rep(c("a", "b"), each = 100)
ok("eqthr", score = hs, y = hy, grp = hg, crit = "odds")
ok("eqthr", score = hs, y = hy, grp = hg, crit = "opp")
ok("eqthr", score = hs, y = hy, grp = hg, crit = "opp", ratio = 4)
ok("eqthr", score = c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7, 0.5, 0.5, 0.1, 0.9, 0.6, 0.2),
   y = c(0, 1, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0), grp = rep(c("x", "y", "z"), 4), crit = "odds",
   ratio = 2)
ok("eqthr", score = ts, y = ty, grp = tg, crit = "use", target = 0.5)
bad("eqthr", score = hs, y = hy, grp = hg, crit = "odds", ratio = -1)
bad("eqthr", score = ts, y = c(1, 1, 1, 1, 1, 1, 0, 0), grp = tg, crit = "odds")

# fairfr() policies
pl <- c(0.2, 0.4, 0.6, 0.8)
pe <- function(n) c(rep(pl, n * pl), rep(pl, n - n * pl))
pz <- function(n) rep(c(1, 0), c(sum(n * pl), sum(n - n * pl)))
ok("fairfr", score = c(pe(c(40, 30, 20, 10)), pe(c(10, 20, 30, 40))),
   y = c(pz(c(40, 30, 20, 10)), pz(c(10, 20, 30, 40))), grp = rep(c("a", "b"), each = 100), ratio = 2,
   grid = c(0, 0.1))
ok("fairfr", score = hs, y = hy, grp = hg, crit = "tpr", grid = 0)

# tripod()
ok("tripod")
ok("tripod", ans = list("1" = "title", "10B" = "sec. 2.3", "16" = TRUE, "17" = "Table 4", "2" = "",
                        "3a" = FALSE), type = "DV")
ok("tripod", ans = c("12" = "p. 4"), type = "V")
bad("tripod", ans = c("23" = "x"))
bad("tripod", ans = c("1" = "a", "1" = "b"))
# Reference cases of polval(), blproj(), cateq(), catcal(), ratetc(),
# poltr(), cstcrv(), cfrst(), ctrhon() and mcnnm() for cli/test.tsv, in
# the format of dev/clref.R: paste after its last case (the helpers ok()
# and bad() are defined there). The data are written out or built from
# formulas, no generator; the draws of the cases with nboot, nrep, a
# random split or folds are R's after set.seed(seed), which the C++ entry
# reproduces.

pqn <- 40
pqi <- seq_len(pqn)
pqx <- cbind(sin(pqi), cos(pqi / 3), (pqi %% 5) / 4)
pqd <- as.numeric((pqi * 7) %% 3 == 0)
pqm1 <- 1 + pqx[, 1] / 2
pqm0 <- pqx[, 2] / 3
pqps <- 0.3 + 0.4 * (pqi %% 2)
pqy <- ifelse(pqd == 1, pqm1, pqm0) + sin(pqi * 1.7) / 2
pqg <- cbind(pqm0 + (1 - pqd) * (pqy - pqm0) / (1 - pqps),
             pqm1 + pqd * (pqy - pqm1) / pqps)
pqt <- pqx[, 1] / 2 + cos(pqi) / 5
pqf <- rep(1:2, length.out = pqn)

# polval
ok("polval", y = pqy, d = pqd, pol = pqx[, 1] > 0)
ok("polval", y = pqy, d = pqd, pol = pqx[, 1] > 0, pol2 = 0.5, cost = 0.1,
   level = 0.9)
ok("polval", y = pqy, d = pqd, pol = pqx[, 1] > 0, pol2 = pqx[, 2] > 0,
   m1 = pqm1, m0 = pqm0, ps = pqps)
ok("polval", score = pqg, pol = (pqi %% 3) / 2, pol2 = 1, cost = pqi / 100)
ok("polval", score = cbind(pqg, pqg[, 2] + 0.2), pol = 1 + pqi %% 3,
   pol2 = 1, cost = c(0, 0.1, 0.3))
bad("polval", y = pqy, d = pqd + 1, pol = 1)
bad("polval", y = pqy[1:4], d = c(1, 1, 0, 0), pol = c(1, 1, 1, 0))
bad("polval", score = pqg, pol = 2)
bad("polval", y = pqy, d = pqd, pol = 1, m1 = pqm1)
bad("polval", score = pqg[, 1], pol = 1)
bad("polval", y = pqy, d = pqd, pol = 1, level = 1)

# blproj
ok("blproj", x = pqx, score = pqg)
ok("blproj", x = pqx[, 1:2], y = pqy, d = pqd, m1 = pqm1, m0 = pqm0,
   ps = pqps, level = 0.9)
ok("blproj", score = pqg[, 2] - pqg[, 1])
bad("blproj", x = cbind(pqx, 2 * pqx[, 1]), score = pqg)
bad("blproj", x = pqx[1:5, ], score = pqg)
bad("blproj", score = pqg[1:2, ], x = pqx[1:2, ])

# cateq
ok("cateq", tau = pqt, fold = pqf, score = pqg, q = 4, nrep = 0)
ok("cateq", tau = pqt, y = pqy, d = pqd, m1 = pqm1, m0 = pqm0, ps = pqps,
   q = 3, nrep = 500, seed = 7, level = 0.9)
ok("cateq", tau = pqt, fold = c("a", "b")[pqf], score = pqg[, 2] - pqg[, 1],
   q = 2, nrep = 0)
bad("cateq", tau = rep(1, pqn), score = pqg, q = 5)
bad("cateq", tau = pqt, score = pqg, q = 1)
bad("cateq", tau = pqt, score = pqg, fold = 1:3)

# catcal
ok("catcal", y = pqy, d = pqd, tau = pqt, m = (pqm1 + pqm0) / 2, ps = pqps)
ok("catcal", y = pqy, d = pqd, tau = pqt, ps = pqps, m1 = pqm1, m0 = pqm0,
   level = 0.8)
ok("catcal", tau = pqt, score = pqg)
bad("catcal", y = pqy, d = pqd, tau = pqt)
bad("catcal", y = pqy, d = pqd, tau = pqt, ps = pqps)
bad("catcal", tau = rep(2, pqn), score = pqg)

# ratetc
ok("ratetc", pri = c(6, 5, 4, 3, 2, 1), score = c(4, 3, -1, 2, -2, 0),
   nboot = 0)
ok("ratetc", pri = pqt, score = pqg, q = c(0.25, 0.5, 1), nboot = 50,
   seed = 3)
ok("ratetc", pri = round(pqt, 1), y = pqy, d = pqd, m1 = pqm1, m0 = pqm0,
   ps = pqps, nboot = 0, level = 0.9)
bad("ratetc", pri = 1:3, score = c(1, 2, 3))
bad("ratetc", pri = pqt, score = pqg, q = 1.5)

# poltr
ok("poltr", x = 1:8, score = cbind(0, c(-1, -2, -1, 3, 2, -1, 4, 1)),
   depth = 1)
ok("poltr", x = pqx, score = pqg, depth = 2, minnode = 3)
ok("poltr", x = pqx, score = pqg, depth = 2, bins = 8, cost = 0.2)
ok("poltr", x = pqx[, 1:2], score = cbind(pqg, pqg[, 2] - 0.3), depth = 1,
   cost = c(0, 0, -0.1))
bad("poltr", x = pqx, score = pqg, depth = 3)
bad("poltr", x = pqx[1:3, ], score = pqg)

# cstcrv
ok("cstcrv", pri = pqt, score = pqg, cost = 1 + (pqi %% 4), nboot = 0)
ok("cstcrv", pri = pqt, score = pqg, q = c(0.2, 0.6, 1), nboot = 40,
   seed = 11, level = 0.8)
bad("cstcrv", pri = pqt, score = pqg, cost = -1)
bad("cstcrv", pri = pqt, score = pqg, cost = 0)

# cfrst
pqcx <- cbind(sin(pqi * 0.37), cos(pqi * 0.71), ((pqi * 13) %% 17) / 17)
pqcx <- rbind(pqcx, pqcx * 0.9 + 0.05, pqcx * 1.1 - 0.05)
pqcn <- nrow(pqcx)
pqcd <- as.numeric(((seq_len(pqcn) * 5) %% 7) < 3)
pqcy <- pqcx[, 1] + pqcd * (1 + pqcx[, 2]) + sin(seq_len(pqcn) * 2.3) / 3
pqcf <- rep(1:3, length.out = pqcn)
ok("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, ntree = 20,
   minnode = 3, m = pqcx[, 1], ps = 3 / 7)
ok("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, ntree = 10,
   minnode = 3, seed = 4, newx = pqcx[1:3, ])
ok("cfrst", x = pqcx, fold = pqcf, score = cbind(0, 1 + pqcx[, 2]),
   ntree = 10, minnode = 3, hon = FALSE)
ok("cfrst", x = pqcx, fold = pqcf, score = 1 + pqcx[, 2], ntree = 10,
   minnode = 3, frac = 0.3)
bad("cfrst", y = pqcy, d = pqcd + 1, x = pqcx, fold = pqcf)
bad("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, m = 0)
bad("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = rep(1, pqcn))
bad("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, frac = 0.6)
bad("cfrst", x = pqcx, fold = pqcf, score = pqcy, ps = 0.5)

# ctrhon
pqs <- (pqi %% 2) == 0
ok("ctrhon", x = pqx, score = pqg, split = pqs, depth = 2, minnode = 3)
ok("ctrhon", x = pqx, y = pqy, d = pqd, m1 = 0, m0 = 0, ps = pqps,
   split = pqs, depth = 1, minnode = 4, level = 0.9)
ok("ctrhon", x = pqx, score = pqg[, 2] - pqg[, 1], frac = 0.6, seed = 5,
   depth = 3, minnode = 2)
bad("ctrhon", x = pqx, score = pqg, split = rep(TRUE, pqn))
bad("ctrhon", x = pqx, score = pqg, minnode = 1)
bad("ctrhon", x = pqx, score = pqg, split = pqs[-1])

# mcnnm
pqp <- expand.grid(unit = 1:8, time = 1:6)
pqp$trt <- as.numeric(pqp$unit <= 2 & pqp$time >= 5)
pqp$y <- sin(pqp$unit) * cos(pqp$time) + pqp$unit / 4 + pqp$time / 10 +
  pqp$trt
ok("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = pqp$trt,
   lam = 0.05, tol = 1e-12, maxit = 50000)
ok("mcnnm", y = pqp$y, unit = letters[pqp$unit],
   time = pqp$time, trt = pqp$trt == 1, nlam = 4, nfold = 2, seed = 9,
   tol = 1e-10, maxit = 50000)
ok("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = pqp$trt,
   lam = 0.01, maxit = 2)
bad("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = 0)
bad("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time,
    trt = as.numeric(pqp$unit == 1))
bad("mcnnm", y = c(pqp$y, 1), unit = c(pqp$unit, 1), time = c(pqp$time, 1),
    trt = c(pqp$trt, 0))
bad("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = pqp$trt,
    lam = 0)
# The reference cases of flgcmp(), lckbox(), jdgbal(), cntrct(), rernkr(),
# jdgdm() and prxaud() for cli/test.tsv, in the form of dev/clref.R (ok():
# a call and its result; bad(): a call and its refusal): to be read by
# dev/clref.R after its own cases, or pasted into it. Every case that
# draws gives its seed (outside R a seed is needed).

# flgcmp: the hand example, weights, unknown outcomes, three systems
fa <- c(10, 9, 8, 1, 0.5, 0.4, 0.3, 0.2, 0.1, 0)
fb <- c(1, 9, 8, 10, 0.5, 0.4, 0.3, 0.2, 0.1, 0)
fy <- c(1, 1, 0, 1, 0, 0, 0, 0, 0, 0)
ok("flgcmp", a = fa, b = fb, y = fy, top = 0.3)
ok("flgcmp", a = fa, b = fb, y = c(1, 1, NA, 1, 0, 0, NA, 0, 0, 0),
   top = c(0.2, 0.5, 1), w = c(1, 2, 1, 1, 3, 1, 1, 2, 1, 1))
ok("flgcmp", a = fa, b = fb, y = fy, top = 0.5,
   obs = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE))
m1 <- c(1, 1, 0, 0, 0, 1, 0, 0, 0, 0)
m2 <- c(1, 0, 1, 0, 0, 1, 0, 0, 0, 0)
m3 <- c(1, 1, 0, 1, 0, 0, 0, 0, 0, 0)
ok("flgcmp", a = m1, b = m2, y = rep(0, 10), top = 0.3, more = m3,
   grp = rep(c("u", "v"), 5))
ok("flgcmp", a = fa, b = fb, y = fy, top = 0.3, more = cbind(rev(fa), fa),
   strata = rep(c("s", "t"), each = 5), nperm = 19, seed = 4)
ok("flgcmp", a = c(NA, fa[-1]), b = fb, y = fy, top = 0.5, narm = TRUE)
bad("flgcmp", a = c(NA, fa[-1]), b = fb, y = fy)
bad("flgcmp", a = fa, b = fb, y = fy, top = 0)
bad("flgcmp", a = fa, b = fb, y = c(1, 1, NA, 1, 0, 0, NA, 0, 0, 0),
    obs = rep(TRUE, 10))

# lckbox
lj <- rep(paste0("j", 1:10), each = 4)
ok("lckbox", clus = lj, hold = c(clus = 0.2, case = 0), seed = 3)
ok("lckbox", clus = lj, time = rep(1:4, 10), after = 3, seed = 3)
ok("lckbox", n = 11, hold = c(case = 0), parts = c(a = 1, b = 1), seed = 0)
ok("lckbox", clus = c(NA, "a", "a", "b"), hold = c(clus = 0.5, case = 0),
   seed = 2)
bad("lckbox")
bad("lckbox", time = 1:5)
bad("lckbox", n = 5, parts = c(lock = 1))

# jdgbal
ok("jdgbal", idx = c(1, 2, 3, 4), len = c("a", "a", "b", "b"), seed = 1)
ok("jdgbal", idx = c(1, 1, 2, 2), len = c(1, 1, 2, 2), seed = 1)
bx <- c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1, 2.2, -0.9, 0.6, -0.3, 1.1, 0.05)
ok("jdgbal", idx = bx, len = rep(c("L1", "L2", "L3"), 4),
   strata = rep(c("c1", "c2"), each = 6), nperm = 50, seed = 8)
ok("jdgbal", idx = bx, len = rep(c("L1", "L2", "L3"), 4), nperm = 30,
   seed = 2)
ok("jdgbal", idx = bx, dm = rep(c("d1", "d2", "d3", "d4"), 3),
   rel = c(1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0), q = 2, nperm = 1000,
   seed = 1)
bad("jdgbal", idx = 1:4)
bad("jdgbal", idx = c(1, NA, 3, 4), len = c(1, 1, 2, 2), seed = 1)

# cntrct: the hand example, a followed group, groups formed, intervals
cy <- c(1, 1, 0, 1, 0, 0, 0, 0, NA, NA, 1, 1, 0, 0, 0, 0, NA, NA, NA, NA)
crel <- c(rep(TRUE, 8), FALSE, FALSE, rep(TRUE, 6), rep(FALSE, 4))
cpri <- c(0.9, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.95, 0.7,
          0.9, 0.2, 0.3, 0.4, 0.5, 0.6, 0.1, 0.2, 0.3, 0.4)
clen <- rep(c("a", "b"), each = 10)
cgr <- rep("x", 20)
cgr[c(1, 3, 9, 17, 18)] <- "y"
ok("cntrct", y = cy, rel = crel, pri = cpri, len = clen)
ok("cntrct", y = cy, rel = crel, pri = cpri, len = clen, grp = cgr, bins = 2)
ok("cntrct", y = cy, rel = crel, pri = cpri, len = clen, ref = "b")
cdm <- rep(paste0("d", 1:5), 4)
ok("cntrct", y = cy, rel = crel, pri = cpri, dm = cdm, q = 2, bins = 3,
   w = rep(c(1, 2), 10))
ok("cntrct", y = cy, rel = crel, pri = cpri, dm = cdm, q = 2, nboot = 20,
   seed = 5, level = 0.9)
bad("cntrct", y = cy, rel = crel, pri = cpri)
bad("cntrct", y = cy, rel = crel, pri = cpri, len = clen, nboot = 5,
    seed = 1)
bad("cntrct", y = cy, rel = crel, pri = cpri, len = clen, ref = "z")

# rernkr: the hand example, sellab's bound, budgets, outcomes, by
ry <- c(1, 0, 0, 0, 0, 1, 0, NA, NA, NA)
rrel <- c(rep(TRUE, 7), FALSE, FALSE, FALSE)
rrisk <- c(0.1, 0.11, 0.12, 0.13, 0.14, 0.8, 0.9, 0.3, 0.5, 0.95)
ok("rernkr", y = ry, rel = rrel, risk = rrisk, alpha = c(1, 2, Inf))
ok("rernkr", y = ry, rel = rrel, risk = rrisk, rule = rrisk < 0.6,
   alpha = Inf)
by <- c(0, 1, NA, NA, NA, 0, NA, NA, NA, NA)
brel <- c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
bimp <- c(0.1, 0.1, 0.2, 0.3, 0.4, 0.6, 0.6, 0.7, 0.8, 0.9)
ok("rernkr", y = by, rel = brel, risk = (1:10) / 10, imp = bimp,
   rule = c(rep(TRUE, 7), rep(FALSE, 3)), alpha = c(1, 3), bins = 2,
   rmax = c(0.6, 0.2))
ok("rernkr", y = by, rel = brel, risk = (1:10) / 10, imp = bimp,
   alpha = 3, bins = 2, len = c("a", "a", "b", "b", "b", "a", "b", "a",
                                "b", "b"))
ok("rernkr", y = data.frame(fta = ry, arr = c(0, 0, 1, 0, 0, 0, 1, NA, NA,
                                            NA)),
   rel = rrel, risk = rrisk, imp = cbind(rrisk, rrisk / 2), alpha = c(1, 2),
   by = rep(c("j1", "j2"), 5))
ok("rernkr", y = ry, rel = rrel, risk = rrisk, alpha = c(1, Inf),
   dm = rep(c("d1", "d2", "d3"), length.out = 10), nboot = 15, seed = 7)
bad("rernkr", y = ry, rel = rrel, risk = rrisk, alpha = 0.5)
bad("rernkr", y = ry, rel = rrel, risk = rrisk, rmax = 0.5)
bad("rernkr", y = ry, rel = rrel, risk = rrisk, imp = rrisk * 2)

# jdgdm: the hand example
dy <- c(1, 0, 0, NA, NA, NA)
drel <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
drisk <- c(0.6, 0.1, 0.2, 0.3, 0.4, 0.5)
djh <- c(0.8, 0.3, 0.6, 0.5, 0.4, 0.7)
ok("jdgdm", y = dy, rel = drel, risk = drisk, jhat = djh, cells = 2,
   bins = 1, nq = 2)
ok("jdgdm", y = dy, rel = drel, risk = drisk, jhat = djh, cells = 3,
   alpha = 2, bins = 2, w = c(1, 2, 1, 1, 2, 1))
bad("jdgdm", y = dy, rel = drel, risk = drisk, jhat = djh, alpha = 0.5)

# prxaud (logit; forest only through the same kernel and seed)
pi40 <- 1:40
px <- data.frame(p = round(sin(pi40), 3), q = round(cos(1.7 * pi40), 3))
pa <- rep(c(0, 1), 20)
py <- as.numeric(sin(3 * pi40) + 0.5 * px$p + 0.3 * pa > 0)
ok("prxaud", x = px, y = py, grp = pa, lrn = "logit", nfold = 4, seed = 3)
ok("prxaud", x = px, y = py, grp = pa, lrn = "logit", nfold = 4, seed = 3,
   nperm = 9, strata = rep(c("s", "t"), 20))
ok("prxaud", x = px, y = py, grp = pa, ntree = 20, nfold = 2,
   drop = list(c("p", "q")))
ok("prxaud", x = px, y = py, grp = pa, ntree = 10, nfold = 3, seed = 2,
   cut = 0.5)
bad("prxaud", x = px, y = py, grp = rep(1, 40))
bad("prxaud", x = cbind(px, d = 2 * px$q), y = py, grp = pa, lrn = "logit")
# The reference cases of the forensic functions of 0.1.0 (lrfpp, hapmp,
# lrverb, lrdec, sslr, scrlr, lrperf, bbxerr, hwex, betaw, ncpost, ncntst,
# semilr, alfreq, dviscr) for cli/test.tsv, in the form of dev/clref.R (ok(): a
# call and its result; bad(): a call and its refusal): to be read by
# dev/clref.R after its own cases, or pasted into it. Draws need `seed`.

# lrfpp, hapmp, lrverb, lrdec
ok("lrfpp", m = 1e-9, f = c(0, 1e-4, 1e-3))
ok("lrfpp", m = c(0.01, 0.2), f = 0.02, fn = 0.1)
bad("lrfpp", m = 0, f = 0.1)
bad("lrfpp", m = 0.1, f = 1)
bad("lrfpp", m = c(0.1, 0.2), f = c(0.1, 0.2, 0.3))
ok("hapmp", x = 0, n = 2e5, theta = 1e-5, mthd = "cp")
ok("hapmp", x = c(0, 3, 9), n = c(100, 1000, 9))
ok("hapmp", x = c(3, 7), n = 1000, mthd = "count", theta = 0.001)
ok("hapmp", x = 3, n = 1000, mthd = "cp", level = 0.99)
bad("hapmp", x = 0, n = 10, mthd = "count")
bad("hapmp", x = 11, n = 10)
bad("hapmp", x = 1, n = 10, mthd = "x")
ok("lrverb", lr = c(1, 10, 10.0001, 100, 1e3, 1e4, 1e6, 1.1e6, 0.1, 1e-7, 0))
ok("lrverb", lr = c(1e6, 6000, 5999, 100, 6, 1 / 6, 0.16, 0.01, 1 / 6000,
                    1e-6, 0), scale = "nordgaard")
ok("lrverb", lr = c(0.5, 1, 1.0001, sqrt(10), 3.2, 31, 32, 101),
   scale = "jeffreys")
ok("lrverb", lr = c(NA, 5))
bad("lrverb", lr = -1)
ok("lrdec", lr = 0.9989 / 0.0011, prior = 0.5)
ok("lrdec", lr = c(0.25, 1 / 3, 1, 19, 24), prior = 0.5, alpha = 0.05,
   astar = 0.2)
ok("lrdec", lr = c(99.9, 100.1), prior = 0.1 / 1.1, rl = 10)
ok("lrdec", lr = c(0.5, 2), prior = c(0.5, 0.3), alpha = 0.3, astar = 0.35)
bad("lrdec", lr = 10, prior = 0)
bad("lrdec", lr = 10, prior = 0.5, alpha = 0.1, astar = 0.05)
bad("lrdec", lr = -1, prior = 0.5)

# sslr, scrlr, lrperf
ok("sslr", eu = 9.5, es = c(9.2, 8.8, 9.1), mu = 10, cb = 10, cu = 2, cs = 1)
ok("sslr", eu = c(1.1, 2.4), es = rbind(c(1, 2), c(1.4, 1.8), c(0.9, 2.3)),
   mu = c(0, 0), cb = matrix(c(4, 1, 1, 3), 2),
   cu = matrix(c(1, 0.3, 0.3, 0.5), 2))
bad("sslr", eu = 1, es = 1, mu = 1, cb = -1, cu = 1)
bad("sslr", eu = c(1, 2), es = 1, mu = c(0, 0), cb = diag(2), cu = diag(2))
s6 <- c(0.3, 1.2, 0.8, 2.1, 1.7, -0.4)
d8 <- c(-1.1, -0.2, -1.9, 0.4, 0.9, -0.7, -1.3, 0.1)
ok("scrlr", x = c(-1, 0.5, 2), same = s6, diff = d8)
ok("scrlr", x = c(-1, 0.7, 3), same = s6, diff = d8, mthd = "gauss",
   level = 0.9)
ok("scrlr", x = 0.5, same = c(-0.5, 0.5, 1.5), diff = c(-2.5, -1.5, -0.5),
   mthd = "gauss")
ok("scrlr", x = c(0, 1), same = s6, diff = d8, mthd = "kde")
ok("scrlr", x = c(0, 1), same = s6, diff = d8, mthd = "kde", bw = c(0.5, 0.7))
bad("scrlr", x = 0, same = c(1, 2), diff = c(-1, 0))
bad("scrlr", x = 0, same = 1, diff = c(-1, 0))
bad("scrlr", x = 0, same = c(1, 1), diff = c(0, 0), mthd = "gauss")
ok("lrperf", same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
ok("lrperf", same = c(5, 0.5, 30, 2, 0.9, 9, 1.2),
   diff = c(0.1, 2, 0.4, 0.05, 3, 0.7, 0.2, 1.1), p0 = 0.2, k = c(2, 10),
   level = 0.9)
bad("lrperf", same = 1, diff = 0)
bad("lrperf", same = 1, diff = 1, p0 = 1)

# bbxerr, hwex, betaw
ul <- rep(c("id", "inc", "excl", "id", "inc", "excl"),
          c(3663, 1856, 450, 6, 455, 3622))
ut <- rep(c(TRUE, FALSE), c(5969, 4083))
ok("bbxerr", truth = ut, call = ul)
ok("bbxerr", truth = ut, call = ul, inc = "include", level = 0.9)
ok("bbxerr", truth = as.numeric(ut), call = ul, inc = "error")
bt <- rep(c(TRUE, FALSE), 60)
bc <- rep(c("id", "excl", "id", "id", "inc", "excl", "excl", "id"), 15)
ok("bbxerr", truth = bt, call = bc, examiner = rep(sprintf("e%02d", 1:12),
                                                    each = 10),
   nboot = 200, seed = 4)
ok("bbxerr", truth = c(rep(TRUE, 20), rep(FALSE, 30)),
   call = c(rep("id", 18), "excl", "inc", rep("excl", 30)))
ok("bbxerr", truth = c(TRUE, NA, FALSE, TRUE), call = c("id", "id", "excl",
                                                        "excl"),
   narm = TRUE)
bad("bbxerr", truth = c(TRUE, NA, FALSE), call = c("id", "id", "excl"))
bad("bbxerr", truth = c(TRUE, TRUE), call = c("id", "id"))
bad("bbxerr", truth = c(TRUE, FALSE), call = c("id", "x"), nboot = 5)
g10 <- data.frame(locus = "A", a1 = c("a", rep("a", 8), "b"),
                  a2 = c("a", rep("b", 8), "b"))
ok("hwex", geno = g10, seed = 1)
ok("hwex", geno = data.frame(locus = rep(c("M", "N"), c(6, 3)),
                             a1 = c("a", "a", "b", "b", "c", "a", 1, 1, 1),
                             a2 = c("a", "a", "b", "b", "c", "b", 1, 1, 1)),
   nsim = 500, seed = 3)
bad("hwex", geno = data.frame(locus = "A", a1 = c("a", NA), a2 = "a"),
    seed = 1)
ok("betaw", cnt = data.frame(pop = rep(c("P1", "P2"), each = 2), locus = "L",
                             allele = c("a", "b", "a", "b"),
                             n = c(50, 50, 90, 10)))
ok("betaw", cnt = data.frame(
  pop = c("A", "A", "B", "B", "C", "C", "A", "A", "B", "B", "B"),
  locus = rep(c("L1", "L2"), c(6, 5)),
  allele = c(1, 2, 1, 2, 1, 2, 7, 8, 7, 8, 9),
  n = c(30, 10, 12, 28, 20, 20, 5, 15, 6, 6, 8)
))
ok("betaw", dose = rbind(c(0, 1, 2, 1, 0), c(0, 1, 2, 2, 0), c(2, 1, 0, 0, 1),
                         c(1, 1, 1, 0, 2)))
bad("betaw")
bad("betaw", dose = matrix(c(0, 3), 2))

# ncpost, ncntst, semilr, alfreq, dviscr
mx <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                 allele = c(14, 15, 16, 17, 16, 17, 18))
fq <- data.frame(locus = rep(c("D3", "vWA"), c(5, 4)),
                 allele = c(13, 14, 15, 16, 17, 15, 16, 17, 18),
                 freq = c(0.05, 0.1, 0.25, 0.25, 0.2, 0.1, 0.2, 0.3, 0.2))
rf <- data.frame(id = rep(c("V", "S"), each = 2), locus = c("D3", "vWA"),
                 a1 = c(14, 16, 15, 17), a2 = c(16, 16, 17, 18))
ok("ncpost", mix = mx, freq = fq)
ok("ncpost", mix = mx, freq = fq, ref = rf, known = "V", xmax = 3,
   prior = c(1, 2, 2, 1))
bad("ncpost", mix = data.frame(locus = "L", allele = c("a", "z")),
    freq = data.frame(locus = "L", allele = "a", freq = 0.1))
ok("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xp = 0,
   xd = 1)
ok("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xp = 1,
   xd = 2)
ok("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xp = 1,
   xd = 2, emax = 1, nsim = 2000, seed = 5)
bad("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xd = 0)
ok("semilr", alle = data.frame(locus = "L", allele = "a"),
   freq = data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.2)),
   ref = data.frame(id = "S", locus = "L", a1 = "a", a2 = "b"), hp = "S",
   nc = 1, d = 0.3, pc = 0.05)
ok("semilr", alle = mx[1:4, ], freq = fq, ref = rf, hp = c("V", "S"), nc = 2,
   hd = "V", d = 0.1, pc = 0.02, theta = 0.02)
ok("semilr", alle = mx[-7, ], freq = fq, ref = rf, hp = c("V", "S"), nc = 3,
   hd = "V", d = 0.2)
bad("semilr", alle = data.frame(locus = "K", allele = "a"), freq = fq, ref = rf,
    hp = "S", nc = 1)
ok("alfreq", prof = data.frame(locus = "L", a1 = "a", a2 = "b"),
   cnt = data.frame(locus = "L", allele = c("a", "b", "c"),
                    n = c(20, 40, 140)), nsim = 2000, seed = 7)
ok("alfreq", prof = data.frame(locus = c("L", "M"), a1 = c("a", "x"),
                               a2 = c("z", "x")),
   cnt = data.frame(locus = c("L", "L", "M", "M"),
                    allele = c("a", "b", "x", "y"), n = c(10, 90, 30, 70)),
   theta = 0.02, a = 1, q = 0.95, nsim = 1000, seed = 1)
bad("alfreq", prof = data.frame(locus = "L", a1 = "a", a2 = "b"),
    cnt = data.frame(locus = "M", allele = "a", n = 1), seed = 1)
fd <- data.frame(locus = rep(c("L", "M"), each = 3),
                 allele = c("a", "b", "c", "x", "y", "z"),
                 freq = c(0.1, 0.3, 0.6, 0.2, 0.3, 0.5))
rm2 <- data.frame(id = c("R1", "R1", "R2"), locus = c("L", "M", "L"),
                  a1 = c("a", "x", "b"), a2 = c("b", "y", "c"))
rf2 <- data.frame(id = rep(c("F1", "F2"), each = 2), locus = c("L", "M"),
                  a1 = c("a", "x", "c", "y"), a2 = c("c", "x", "c", "z"))
ok("dviscr", rem = rm2, refs = rf2, freq = fd,
   rel = c(F1 = "parent", F2 = "sibling"))
ok("dviscr", rem = rm2, refs = rf2, freq = fd, rel = "half")
bad("dviscr", rem = rm2, refs = rf2, freq = fd, rel = "aunt")
# The reference cases of cnsamp(), ewacc(), glsmch(), adhpmi(), blfeat(),
# gmmubm() and dtamet() for cli/test.tsv, in the form of dev/clref.R (ok():
# a call and its result; bad(): a call and its refusal): to be read by
# dev/clref.R after its own cases, or pasted into it. bnet() and abcbf()
# have no cases (not reached through clab_jrun()); nor have glsmch(sim = ),
# gmmubm() from k-means and dtamet(method = "ml"), which R alone computes.

# Consignment inspection (Taroni, Bozza and Biedermann 2020, sec. 5.3.2.3)
ok("cnsamp", z = 0, n = 0, loss = c(1e5, 1e5))
ok("cnsamp", z = 0, n = 0, a = 3, b = 0.3, loss = c(1e5, 1e5))
ok("cnsamp", z = 18, n = 20, thr = 0.8, a = 2, b = 1, loss = c(3, 1))
ok("cnsamp", z = 9, n = 10, thr = 0.7, a = 1.5, b = 0.7, nc = 40)
ok("cnsamp", z = 95, n = 100, nc = 100)
ok("cnsamp", z = 0, n = 0, thr = 0.9, nc = 60, prob = 0.9)
bad("cnsamp", z = 3, n = 2)
bad("cnsamp", z = 1, n = 2, thr = 1)
bad("cnsamp", z = 1, n = 2, loss = 1)
bad("cnsamp", z = 1, n = 5, nc = 4)

# Eyewitness accuracy (Liu et al. 2020, sec. 21.7)
ok("ewacc", x = rep(c(TRUE, FALSE), 50), p1 = 0.6, p2 = 0.1, a1 = 0.7)
ok("ewacc", x = c(1, 0, 0, 1, 0), p1 = 0.6, p2 = 0.1, a1 = 0.7, level = 0.9)
ok("ewacc", x = c(1, 1, 1, 0), p1 = 0.6, p2 = 0.1, a1 = 0.7)
ok("ewacc", x = rep(0, 10), p1 = 0.6, p2 = 0.1, a1 = 0.7)
ok("ewacc", x = c(1, 0, 1, 1, 0, 0, 1, 0), p1 = c(0.5, 0.6, 0.7, 0.4, 0.55, 0.65, 0.45, 0.6),
   p2 = 0.1, a1 = c(0.6, 0.7, 0.8, 0.7, 0.6, 0.75, 0.65, 0.7))
ok("ewacc", x = c(1, NA, 0, 1), p1 = 0.6, p2 = 0.1, a1 = 0.7, narm = TRUE)
bad("ewacc", x = c(1, NA), p1 = 0.6, p2 = 0.1, a1 = 0.7)
bad("ewacc", x = 1, p1 = 0.9, p2 = 0.2, a1 = 0.7)
bad("ewacc", x = c(1, 0), p1 = 0.5, p2 = 0.2, a1 = 0.3)
bad("ewacc", x = 2, p1 = 0.6, p2 = 0.1, a1 = 0.7)

# Glass (Pan, Chen and Kafadar 2020, Table 18.1)
K181 <- rbind(c(30500, 2217, 4169, 206, 112, 2.994, 5.728, 2.54, 0.542, 1.086),
              c(30110, 2150, 4213, 194, 111, 3.034, 5.648, 2.81, 0.68, 1.056),
              c(30580, 2226, 4155, 208, 115, 2.954, 5.69, 2.58, 0.89, 1.13))
R181 <- c(30400, 2321, 4590, 240, 112, 2.4, 5.8, 3, 0.7, 1.3)
ok("glsmch", k = K181, r = R181)
ok("glsmch", k = K181, r = R181, log = TRUE, nsd = 3)
ok("glsmch", k = as.data.frame(K181[, 1:3]), r = R181[1:3])
Kg <- cbind(c(5.1, 4.8, 5.3, 5.0, 4.9, 5.2, 5.05, 4.95), c(2.0, 2.2, 1.9, 2.1, 2.05, 1.95, 2.15, 2.0),
            c(7.1, 6.9, 7.3, 7.0, 7.2, 6.8, 7.05, 7.15))
Rg <- cbind(c(5.4, 5.6, 5.3, 5.5, 5.45, 5.35), c(2.1, 2.0, 2.2, 2.05, 2.15, 1.95),
            c(7.0, 7.2, 6.9, 7.1, 7.05, 6.95))
ok("glsmch", k = Kg, r = Rg, mthd = "t", level = 0.998)
ok("glsmch", k = Kg, r = Rg, mthd = "t2")
bad("glsmch", k = Kg[1:2, ], r = Rg[1:2, ], mthd = "t2")
bad("glsmch", k = Kg, r = Rg[1, ], mthd = "t")
bad("glsmch", k = Kg[1, ], r = Rg)
bad("glsmch", k = -Kg, r = Rg, log = TRUE)

# Insect age (Pigoli, Hall and Aston 2020, sec. 19.3, 19.6)
ok("adhpmi", temp = rep(16, 240), ldt = 1, req = c(3600, 1800))
ok("adhpmi", temp = c(5, 10, 20), dt = 2, ldt = 4, req = c(40, 50, 32))
ok("adhpmi", temp = rep(30, 3), ldt = 1, udt = 25)
tg20 <- seq(0, 200, by = 10)
ok("adhpmi", temp = c(rep(12, 30), rep(18, 20)), method = "curve",
   curv = cbind(0.1 * tg20, 0.2 * tg20), tc = c(10, 20), tg = tg20, y = c(4, 4.2))
c20 <- ifelse(tg20 <= 100, 0.1 * tg20, pmax(8, 10 - 0.04 * (tg20 - 100)))
ok("adhpmi", temp = rep(15, 180), method = "curve", curv = cbind(c20, c20), tc = c(10, 20),
   tg = tg20, y = c(8.9, 9.1), post = TRUE)
ok("adhpmi", temp = rep(c(12, 18), each = 40), method = "curve",
   curv = cbind(pmin(tg20 / 10, 15), pmin(tg20 / 5, 15)), tc = c(10, 20), tg = tg20,
   y = c(8.4, 9.2, 9.6, 8.8), nmax = 60)
bad("adhpmi", temp = 1:3)
bad("adhpmi", temp = 1:3, ldt = 5, udt = 5)
bad("adhpmi", temp = c(5, 12), method = "curve", curv = cbind(0.1 * tg20, 0.2 * tg20),
    tc = c(10, 20), tg = tg20, y = 1)

# Bullets (VanderPlas et al. 2020, sec. 16.5.1)
s40 <- c(0.3, -1.2, 0.8, 2.1, -0.4, 0.9, -1.7, 0.2, 1.4, -0.6, 0.5, -0.9, 1.8, 0.1, -1.1, 0.7,
         -0.3, 1.2, -1.5, 0.4, 0.95, -0.25, 1.6, -0.8, 0.05, -1.35, 0.65, 1.1, -0.45, 0.85)
ok("blfeat", a = s40[1:24], b = c(NA, s40[4:27], NA), maxlag = 5)
ok("blfeat", a = s40, b = s40[c(8:30, 1:7)])
ok("blfeat", scr = matrix(1:16, 4, 4))
ok("blfeat", a = s40[1:20], b = s40[3:22], scr = diag(3) * 0.8 + 0.1, maxlag = 4)
bad("blfeat")
bad("blfeat", a = c(1, 1, 1, 1), b = 1:4)

# GMM-UBM (Morrison et al. 2020, sec. 20.4)
bg2 <- cbind(c(-0.6, 0.4, -1.1, 0.2, 0.9, -0.3, 2.4, 3.1, 2.7, 3.6, 2.2, 2.9),
             c(0.5, -0.2, 0.1, -0.8, 0.3, 0.7, 2.6, 2.1, 3.3, 2.8, 2.4, 3.0))
kn2 <- cbind(c(0.1, 0.6, -0.2, 0.4, 0.9), c(0.3, 0.0, 0.5, -0.1, 0.4))
q2 <- cbind(c(0.2, 0.5, -0.1, 1.2), c(0.1, 0.4, 0.2, 1.0))
ok("gmmubm", bg = bg2, kn = kn2, q = q2, g = 2, init = rbind(c(0, 0), c(3, 3)), tau = 4)
ok("gmmubm", bg = bg2, kn = kn2, q = q2, g = 1)
ok("gmmubm", bg = bg2, kn = kn2, q = q2, g = 2, init = rbind(c(0, 0), c(3, 3)), maxit = 2)
ok("gmmubm", bg = bg2, kn = kn2, q = q2, g = 2, init = rbind(c(0, 0), c(3, 3)), tau = 4, seed = 3)
ok("mtord", text = readLines(file.path("cli", "vp", "mtosamp.csv")))
bad("gmmubm", bg = bg2, kn = kn2[, 1, drop = FALSE], q = q2)
bad("gmmubm", bg = bg2[c(1, 2, 1, 2), ], kn = kn2, q = q2, g = 3)

# Meta-analysis (Liu et al. 2020, sec. 21.4.2)
ok("dtamet", tp = c(46, 23, 73, 59, 67), fn = c(16, 9, 13, 12, 9), tn = c(79, 66, 82, 85, 79),
   fp = c(32, 11, 19, 20, 27), method = "np")
ok("dtamet", tp = c(10, 0, 5), fn = c(0, 6, 2), tn = c(20, 15, 9), fp = c(1, 0, 3), method = "np",
   level = 0.9)
ok("dtamet", tp = c(10, 0, 5), fn = c(0, 6, 2), tn = c(20, 15, 9), fp = c(1, 0, 3), method = "np", nq = 5)
bad("dtamet", tp = c(1, 0, 2), fn = c(1, 0, 2), tn = c(3, 3, 3), fp = c(1, 1, 1), method = "np")
bad("dtamet", tp = 1, fn = 1, tn = 1, fp = 1, method = "np")
# The reference cases of gelbd(), medpth(), cfair(), ldasrc(), fbloop(),
# rcours(), roemer(), fdrep() and ladrbd() for cli/test.tsv, in the form
# of dev/clref.R (ok(): a call and its result; bad(): a call and its
# refusal): to be read by dev/clref.R after its own cases, or pasted into
# it. Labels are given sorted (the command line sorts text byte by byte);
# no case uses nboot above 0 or an R function as cfair()'s score, which
# the command line does not take; fbloop() is left out (its draws differ
# from R's by design).

# gelbd: the worked example of the fairness map, three groups, factors,
# blocks, keep, weights and clusters
gy <- c(1, 0, 1, 1, 0, 1, 1, 1, 0, 1)
ga <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
gx <- data.frame(x1 = c(0, 0, 1, 1, 0, 1, 2, 2, 1, 2),
                 x2 = c(1, 0, 0, 1, 0, 0, 1, 1, 0, 1))
ok("gelbd", y = gy, grp = ga, x = gx)
ok("gelbd", y = gy, grp = ga, x = gx, level = 0.9, base = 2)
g3 <- c("a", "b", "c", "a", "b", "c", "a", "b", "c", "a", "b", "c")
y3 <- c(3.1, 2.2, 4.5, 3.3, 1.9, 5.2, 2.8, 2.5, 4.9, 3.6, 2.1, 4.4)
x3 <- data.frame(p = c(1, 0, 2, 2, 1, 3, 0, 1, 2, 1, 0, 3),
                 s = c("lo", "hi", "hi", "lo", "mid", "hi", "mid", "lo",
                       "hi", "mid", "lo", "mid"),
                 t = c(0.5, 1.2, -0.3, 0.8, 1.1, 0.2, -0.6, 0.4, 0.9, 1.5,
                       -0.2, 0.7))
k3 <- c(1, 2, 1, 3, 2, 2, 1, 3, 3, 1, 2, 2)
w3 <- c(1, 2, 1, 1.5, 1, 2, 0.5, 1, 1, 2, 1, 1)
ok("gelbd", y = y3, grp = g3, x = x3, keep = k3, w = w3,
   blocks = list(one = c("p", "t"), two = "s"), base = "b")
ok("gelbd", y = y3, grp = g3, x = x3[c("p", "t")],
   clus = rep(1:6, each = 2))
ok("gelbd", y = c(gy, NA), grp = c(ga, 1), x = rbind(gx, gx[1, ]),
   narm = TRUE)
bad("gelbd", y = gy, grp = rep(1, 10), x = gx)
bad("gelbd", y = gy, grp = ga, x = cbind(gx, x3 = gx$x1 * 2))
bad("gelbd", y = gy, grp = ga, x = gx, blocks = list(a = "x1"))
bad("gelbd", y = gy, grp = ga, x = gx, base = "z")
bad("gelbd", y = c(gy[-1], NA), grp = ga, x = gx)
bad("gelbd", y = gy, grp = ga, x = gx, w = -gy)

# medpth: Berkeley 1973 (Barocas, Hardt and Narayanan 2023, Table 5.1),
# a covariate, the regression forms, an empty cell
app <- c(825, 520, 325, 417, 191, 373, 108, 25, 593, 375, 393, 341)
rate <- c(62, 60, 37, 33, 28, 6, 82, 68, 34, 35, 24, 7) / 100
sex <- rep(c("men", "women"), each = 6)
dep <- rep(LETTERS[1:6], 2)
ok("medpth", y = app * rate, a = sex, m = dep, n = app)
ok("medpth", y = app * rate, a = sex, m = dep, n = app, ref = "women",
   mval = c("A", "F"), level = 0.9)
ma <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1)
mm <- c(0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 0)
mx <- c("p", "p", "q", "q", "p", "q", "q", "p", "p", "q", "q", "p", "q",
        "p", "p", "q")
my <- c(1, 0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1, 1)
ok("medpth", y = my, a = ma, m = mm, x = mx)
mz <- c(1.2, 0.4, 2.2, 1.1, 2.9, 3.1, 1.7, 2.4, 0.3, 0.9, 2.6, 3.3, 1.4,
        2.8, 0.7, 1.9)
yz <- c(2.1, 0.9, 3.3, 2.0, 4.8, 4.1, 2.9, 3.9, 0.8, 1.6, 4.4, 5.0, 2.3,
        4.2, 1.2, 3.0)
cz <- c(0.1, -0.4, 0.8, 0.2, 0.5, 1.1, -0.3, 0.6, -0.9, 0.0, 0.7, 1.0, 0.3,
        0.4, -0.5, 0.2)
ok("medpth", y = yz, a = ma, m = mz, x = cz, est = "reg", mval = c(0, 2))
ok("medpth", y = yz, a = ma, m = mz, est = "re")
ok("medpth", y = c(1, 0, 1, 1, 0, 1, 0, 1), a = c(0, 0, 0, 0, 1, 1, 1, 1),
   m = c("u", "u", "v", "v", "u", "u", "u", "u"))
bad("medpth", y = my, a = rep(1, 16), m = mm)
bad("medpth", y = my, a = ma, m = mm, est = "ipw")
bad("medpth", y = my, a = ma, m = mm, mval = "w")
bad("medpth", y = my, a = ma, m = mm, n = rep(0, 16))
bad("medpth", y = c(my[-1], NA), a = ma, m = mm)

# cfair: the worked example, paths, three groups
cd <- data.frame(g = c(0, 0, 0, 1, 1, 1), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
ok("cfair", data = cd, dag = list(x = "g"), a = "g",
   f = c("(const)" = -2, x = 1), link = "logit")
ch <- data.frame(
  g = c("p", "q", "p", "q", "p", "q", "p", "q", "p", "q"),
  z = c(0.3, -1.1, 0.8, 0.1, -0.4, 1.2, 0.6, -0.2, 1.4, 0.9),
  v1 = c(1.4, 1.2, 2.1, 2.3, 0.6, 3.1, 1.9, 1.8, 2.5, 2.9),
  v2 = c(1.9, 3.8, 2.4, 4.6, 0.9, 6.2, 2.2, 3.9, 3.1, 5.4)
)
dg <- list(v1 = c("g", "z"), v2 = c("v1", "g"))
ok("cfair", data = ch, dag = dg, a = "g", f = c(v2 = 1, v1 = 0.5))
ok("cfair", data = ch, dag = dg, a = "g", f = c(v2 = 1), paths = "v2",
   tol = 1)
ok("cfair", data = ch, dag = dg, a = "g", f = c(v2 = 1), paths = "v1",
   to = "p")
bad("cfair", data = cd, dag = list(g = "x", x = "g"), a = "g", f = c(x = 1))
bad("cfair", data = cd, dag = list(x = "h"), a = "g", f = c(x = 1))
bad("cfair", data = cd, dag = list(x = "g"), a = "g", f = c(w = 1))
bad("cfair", data = data.frame(g = cd$g, x = cd$g), dag = list(x = "g"),
    a = "g", f = c(x = 1))
bad("cfair", data = cd, dag = list(x = "g"), a = "g", f = c(x = 1),
    paths = "q")

# ldasrc: the worked example, Brier, cost, ratios
ly <- c(1, 1, 0, 0, 1, 0, 1, 0)
lg <- rep(c("a", "b"), each = 4)
lp <- data.frame(m1 = c(1, 1, 1, 0, 1, 1, 1, 0),
                 m2 = c(1, 1, 0, 0, 1, 1, 0, 0),
                 m3 = c(1, 0, 0, 0, 1, 1, 1, 1))
ok("ldasrc", pred = lp, y = ly, grp = lg, eps = 0, loss = "err")
pp <- data.frame(s1 = c(0.8, 0.7, 0.4, 0.2, 0.9, 0.6, 0.55, 0.3),
                 s2 = c(0.6, 0.65, 0.5, 0.3, 0.7, 0.45, 0.6, 0.35))
ok("ldasrc", pred = pp, y = ly, grp = lg, eps = 0.05, disp = "dp")
ok("ldasrc", pred = pp, y = ly, grp = lg, loss = "cost",
   cost = c(fn = 3, fp = 1), disp = "di", cut = 0.5, eps = 1)
ok("ldasrc", pred = lp, y = c(1, 1, 0, 0, 1, 1, 1, 1), grp = lg,
   loss = "err")
bad("ldasrc", pred = lp, y = ly + 1, grp = lg)
bad("ldasrc", pred = lp, y = ly, grp = rep("a", 8))
bad("ldasrc", pred = lp, y = ly, grp = lg, cost = 1)

# rcours: the worked example, steps, bounds, groups
ok("rcours", x = c(prior = 4, prog = 0), w = c(prior = 0.3, prog = -0.8),
   b = -1, act = "prog")
ok("rcours", x = c(prior = 4, prog = 0), w = c(prior = 0.3, prog = -0.8),
   b = -1, act = "prog", step = c(0, 1))
rx <- data.frame(f1 = c(5, 1, 9, 2), f2 = c(1, 0, 3, 2), f3 = c(0, 2, 1, 4))
ok("rcours", x = rx, w = c(1, -2, 0.5), t = 0.5, hi = c(Inf, 2, Inf),
   cost = c(2, 1, 1), lo = c(0, -Inf, -10), grp = c("u", "v", "u", "v"))
ok("rcours", x = rx, w = c(1, -2, 0.5), b = 1, step = c(1, 0, 0.5),
   lo = c(0, -1, -1), hi = c(9, 5, 5))
bad("rcours", x = rx, w = c(1, 2))
bad("rcours", x = rx, w = c(1, -2, 0.5), act = "z")
bad("rcours", x = rx, w = c(1, -2, 0.5), lo = c(1, 1, 1), hi = c(0, 2, 2))

# roemer: the worked example, effort, weights
ry <- c(10, 12, 15, 20, 5, 8, 9, 14)
rt <- rep(c("t1", "t2"), each = 4)
ok("roemer", y = ry, type = rt, probs = c(0.25, 0.5, 0.75, 1))
ok("roemer", y = ry, type = rt)
ok("roemer", y = ry, type = rt, effort = c(2, 1, 3, 3, 1, 1, 2, 4),
   probs = c(0.25, 0.5, 1))
ok("roemer", y = ry, type = rt, w = c(1, 1, 1, 3, 2, 1, 1, 1),
   probs = c(0.3, 0.5, 0.7))
bad("roemer", y = ry, type = rep("t", 8))
bad("roemer", y = ry, type = rt, probs = 0)

# fdrep: the worked example, partial, three groups, a data frame
fx <- c(1, 2, 3, 4, 3, 4, 5, 6)
fg <- rep(c("a", "b"), each = 4)
ok("fdrep", x = fx, grp = fg)
ok("fdrep", x = fx, grp = fg, lambda = 0.5)
ok("fdrep", x = c(3, 7, 7, 1, 4, 9, 2, 2, 8, 5, 6), grp = c("p", "q", "r",
   "p", "q", "r", "p", "q", "r", "p", "q"))
ok("fdrep", x = data.frame(u = fx, v = rev(fx), s = letters[1:8]), grp = fg)
bad("fdrep", x = fx, grp = fg, lambda = 2)

# ladrbd
ok("ladrbd", loss = c(0.30, 0.29, 0.295, 0.25, 0.249, 0.20), eta = 0.01)
ok("ladrbd", loss = c(0.5, 0.48, 0.47, 0.44, 0.445, 0.3), eta = 0.02)
bad("ladrbd", loss = 0.1, eta = 0)
# fbloop(): refusals only (outside R it draws from its own generator)
bad("fbloop", lambda = c(0.1, 1.5))
bad("fbloop", lambda = c(0.1, 0.2), days = 0)
# vodtst(level = ): Woolf's interval and the Wald test
ok("vodtst", day = c(w = 600, b = 400, a = 90), night = c(w = 700, b = 300, a = 100), level = 0.9)
ok("vodtst", day = c(w = 600, b = 400, a = 0), night = c(w = 700, b = 300, a = 100), shift = c(w = 1, b = 1.2, a = 1), ref = "b", level = 0.95)
bad("vodtst", day = c(1, 2), night = c(1, 1), level = 1)
# kmrec(w = ), rptvic(w = ): the rows repeated by their counts
ok("kmrec", time = c(3, 8, 12, 5, 9), event = c(1, 0, 1, 1, 1), grp = c("a", "a", "a", "b", "b"), w = c(4, 2, 5, 1, 3))
bad("kmrec", time = c(3, 8), w = c(1, 0.5))
bad("kmrec", time = c(3, 8, 9), unit = c("p", "p", "q"), w = c(1, 1, 1))
ok("rptvic", id = c("a", "b", "c", "a"), t = c(1, 4, 6, 20), pop = 30, brk = c(0, 5, 30), w = c(2, 1, 3, 1))
bad("rptvic", id = c("a", "b"), w = c(1, 2, 3))
# lftab(q = ): from published conditional probabilities
ok("lftab", breaks = c("0 to 3", "3 to 6", "6 to 12", "Over 12"), q = c(0.4, 0.3, 0.25, 1))
ok("lftab", breaks = c(0, 3, 6, 12), q = c(0.1, 0.2, 0.3), level = 0.9, ci = "plain")
bad("lftab", breaks = c(0, 1, 2), events = c(1, 1), q = c(0.5, 0.5))
bad("lftab", breaks = c(0, 1, 2), q = c(2, 0))
# svymx(lonely = ), rscchi(lonely = ): a stratum of one first-stage unit
lw <- c(1.34, 2.62, 1.77, 1.66, 2.2, 2.21, 1.25, 1.59, 2.16, 2.26, 2.02, 2.01, 2.07, 2.11)
ly2 <- c(8.84, 8.12, 9.59, 6.67, 9.03, 8.52, 12.32, 12.02, 9.86, 7.73, 11.8, 11.7, 11.46, 11.47)
lst2 <- rep(c("a", "b", "c"), c(6, 6, 2))
lps <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7)
ok("svymx", y = ly2, w = lw, strata = lst2, psu = lps, lonely = "certainty")
ok("svymx", y = ly2, w = lw, strata = lst2, psu = lps, stat = "total", by = rep(c("u", "v"), 7), lonely = "adjust")
bad("svymx", y = ly2, w = lw, strata = lst2, psu = lps)
ok("rscchi", x = rep(c("x", "y"), 7), y = rep(c("p", "q", "q", "p", "q", "p", "q"), 2), w = lw, strata = lst2, psu = lps, lonely = "adjust")
ok("rscchi", x = rep(c("x", "y"), 7), y = rep(c("p", "q", "q", "p", "q", "p", "q"), 2), w = lw, strata = lst2, psu = lps, lonely = "certainty")
# lgtreg(w = ): case weights
gx <- matrix(c(0.2, -1.1, 0.5, 1.7, -0.3, 0.9, -1.4, 0.1, 1.2, -0.6, 0.8, -0.2), 12)
gy <- c(0, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0)
ok("lgtreg", x = gx, y = gy, w = ifelse(gy == 1, 2.5, 1))
bad("lgtreg", x = gx, y = gy, w = rep(0, 12))
# jdgdsp(q = ): leniency groups within strata
jq <- rep(paste0("j", 1:8), each = 5)
dq <- c(1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1)
ok("jdgdsp", judge = jq, d = dq, strata = rep(c("a", "b"), each = 20), q = 2)
ok("jdgdsp", judge = jq, d = dq, q = 3)
bad("jdgdsp", judge = jq, d = dq, q = 1)
# sellab(per = "all"): rates per defendant heard
ok("sellab", y = c(1, 0, NA, 0, 1, NA), rel = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE), rule = c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE), per = "all")
ok("sellab", y = c(1, 0, NA, 0, 1, NA), rel = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE), rule = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE), w = c(1, 2, 1, 1, 3, 2), per = "all")
bad("sellab", y = c(1, 0), rel = c(TRUE, TRUE), rule = c(TRUE, TRUE), per = "each")
# enpath(w = ), rfor(w = ), suplrn(w = ): case weights
fw <- rep(c(1, 2.5, 0.5, 2), 15)
fy <- round(lx[, 1] - lx[, 2] + 0.3 * lx[, 3], 3)
ok("enpath", x = lx, y = fy, nlam = 5, fold = lf, w = fw)
ok("enpath", x = lx, y = lb, fam = "binomial", alpha = 0.5, lambda = c(0.2, 0.1, 0.05), fold = lf, w = ifelse(lb == 1, 2, 1))
bad("enpath", x = lx, y = fy, w = rep(0, 60))
ok("rfor", x = lx, y = fy, ntree = 20, seed = 2, w = fw)
ok("rfor", x = lx, y = fy, newx = lx[1:3, ], ntree = 10, frac = 1, repl = FALSE, minnode = 3, w = fw)
bad("rfor", x = lx, y = fy, w = fw[1:5])
ok("suplrn", x = lx, y = fy, lrns = c("glm", "lasso", "forest"), fold = lf, nlam = 10, ntree = 20, w = fw)
ok("suplrn", x = lx, y = lb, fam = "binomial", lrns = c("cart", "boost"), fold = lf, ntree = 20, w = ifelse(lb == 1, 2, 1))
bad("suplrn", x = lx, y = fy, lrns = c("glm", "lasso"), w = -fw)
# dmlx(arm = TRUE)$score, the policy functions given the dmlx() result,
# ulcate(oof = TRUE)
fb <- as.numeric(lx[, 1] > 0)
fu <- as.numeric(lx[, 1] + lx[, 2] * lx[, 3] > 0)
fp <- cbind(round(lx[, 2], 3), round(1 + lx[, 2], 3), round(plogis(lx[, 3]), 3))
dma <- dmlx(fy, fb, model = "aipw", pred = fp, arm = TRUE)
ok("ulcate", y = fy, d = fu, x = lx, fold = lf, pred = cbind(fy / 2, 0.5), oof = TRUE)
ok("ulcate", y = fy, d = fu, x = lx, fold = lf, lrn = "glm", lrnd = "glm", lrnt = "lasso", nlam = 10, oof = TRUE)
bad("ulcate", y = fy, d = fu, x = lx, fold = lf, oof = "yes")
ok("polval", pol = lx[, 2] > 0, score = dma)
ok("blproj", x = lx[, 1:2], score = dma)
ok("ratetc", pri = lx[, 3], score = dma, nboot = 0)
ok("cateq", tau = lx[, 3], fold = lf, score = dma, nrep = 0)
ok("catcal", tau = lx[, 3], score = dma)
ok("poltr", x = lx[, 1:2], score = dma, depth = 1)
ok("cstcrv", pri = lx[, 3], score = dma, nboot = 0)
bad("polval", pol = lx[, 2] > 0, score = dmlx(fy, fb, model = "aipw", pred = fp))
# rfor(keep = ): checked on the command line, the trees for R only
ok("rfor", x = lx, y = fy, ntree = 5, seed = 2, keep = FALSE)
bad("rfor", x = lx, y = fy, keep = "yes")
# fair(cut = one per group, nboot =), synthc(x =, v =), xpimp(loss = "ce",
# by =), xppdp(scale = "clogit")
scx <- expand.grid(year = 2010:2017, town = LETTERS[1:6])
scx$first <- ifelse(scx$town == "A", 2015, NA)
scx$rate <- round(20 + match(scx$town, LETTERS) * (1 + (scx$year - 2010) / 20) + sin(seq_len(48)), 4)
fs8 <- c(0.2, 0.7, 0.9, 0.4, 0.6, 0.1, 0.8, 0.3)
ok("fair", score = fs8, y = c(0, 1, 1, 0, 1, 0, 0, 1), grp = g8, cut = c(0.5, 0.65), nboot = 20, seed = 1)
bad("fair", score = fs8, y = c(0, 1, 1, 0, 1, 0, 0, 1), grp = g8, cut = c(0.1, 0.2, 0.3))
ok("synthc", y = scx$rate, unit = scx$town, time = scx$year, first = scx$first, x = round(cos(seq_along(scx$rate)), 3), v = 2, plac = FALSE)
bad("synthc", y = scx$rate, unit = scx$town, time = scx$year, first = scx$first, x = round(cos(seq_along(scx$rate)), 3), v = -1)
lb3 <- as.numeric(lx[, 1] * lx[, 2] > 0)
ok("xpimp", x = lx, f = "glm", y = lb3, nrep = 2, loss = "ce", by = lb3, lctl = list(nfold = 2, fam = "binomial"))
bad("xpimp", x = lx, f = "glm", y = fy, loss = "ce", lctl = list(nfold = 2))
ok("xppdp", x = lx, f = "glm", v = 2, y = lb3, grid = 3, scale = "clogit", lctl = list(nfold = 2, fam = "binomial"))
# The reference cases of the functions F3e brings to the JSON entry:
# plcvol(), alrtcx(), otpyr(), cxyoy(), bnet(), nibjn(), ncvjn().
# (Read after the helpers of dev/clref.R: ok(), bad(), add(), js().)

# A case whose JSON arguments differ from its R arguments (arrays with
# dimension names, which JSON does not carry): R gets rargs, the line
# jargs.
okj <- function(.f, rargs, jargs) {
  w <- character(0)
  r <- withCallingHandlers(do.call(.f, rargs), warning = function(m) {
    w <<- c(w, conditionMessage(m))
    invokeRestart("muffleWarning")
  })
  v <- js(r)
  if (length(w)) v <- sub("\\}$", paste0(',"warnings":', arr(w), "}"), v)
  add(.f, jargs, v)
}
badj <- function(.f, rargs, jargs) {
  m <- tryCatch({
    do.call(.f, rargs)
    NULL
  }, error = conditionMessage)
  if (is.null(m)) stop("no error from ", .f, call. = FALSE)
  add(.f, jargs, paste0("!", gsub("\n", "\\n", m, fixed = TRUE)))
}

# Placement volatility and alert complexity (OTIS person-years)
pid <- c(1, 1, 1, 2, 2, 3, 3, 3, 3, 4)
pra <- c("East", "East", "Ont", "Pac", "Pac", "Que", "Ont", "Que", NA, "East")
prb <- c("East", "Ont", "Ont", "Pac", "Pra", "Que", "Que", "Ont", "Ont", "East")
ok("plcvol", ra = pra, rb = prb, id = pid)
ok("plcvol", ra = pra, rb = prb, id = pid, ord = "given")
ok("plcvol", ra = pra, rb = prb, id = list(person = pid, fy = rep(c(2019, 2020), 5)))
ok("plcvol", ra = c(1, 2, 2, 1), rb = c(1, 1, 2, 2), id = c("a", "a", "b", NA))
bad("plcvol", ra = pra, rb = prb[-1], id = pid)
bad("plcvol", ra = pra, rb = prb, id = pid[-1])
bad("plcvol", ra = c(NA, "a"), rb = c("x", NA), id = 1:2)
bad("plcvol", ra = pra, rb = prb, id = pid, ord = "x")
pfl <- data.frame(mh = c("Yes", "No", "yes ", "N", "1", "0", "TRUE", NA, "no", "Y"),
                  sr = c(0, 0, 1, 0, 1, 1, 0, 0, 2, 1),
                  sw = c(FALSE, FALSE, TRUE, FALSE, NA, FALSE, FALSE, TRUE, FALSE, TRUE))
ok("alrtcx", flags = pfl, id = pid)
ok("alrtcx", flags = pfl, id = pid, keep = c("100", "011", "101"))
ok("alrtcx", flags = cbind(c(1, 0, 1, 1), c(0, 0, 1, 0)), id = c("p", "p", "q", "q"))
ok("alrtcx", flags = pfl, id = pid, keep = character(0))
bad("alrtcx", flags = pfl, id = pid, keep = c("10", "011"))
bad("alrtcx", flags = 1:2, id = 1:2)
bad("alrtcx", flags = data.frame(a = NA, b = 1), id = 1)
otx <- data.frame(
  EndFiscalYear = rep(c(2019, 2020), each = 6),
  UniqueIndividual_ID = c(1, 1, 2, 2, 3, 3, 1, 2, 2, 3, 3, 4),
  Region_AtTimeOfPlacement = c("Ont", "Que", "Pac", "Pac", "East", "Ont", "Ont", "Que", "Pac",
                               "East", "East", NA),
  Region_MostRecentPlacement = c("Ont", "Ont", "Pac", "Pra", "East", "Que", "Que", "Que", "Pac",
                                 "Ont", "East", "Pac"),
  Gender = c("Male", "Male", "Female", "Female", "Male", "Male", "Male", "Female", "Female",
             "Male", "Male", "Male"),
  Age_Category = c("25 to 49", "25 to 49", "50+", "50+", "18 to 24", "18 to 24", "25 to 49",
                   "50+", "50+", "18 to 24", "18 to 24", "25 to 49"),
  MentalHealth_Alert = c("Yes", "No", "No", "No", "Yes", "Yes", "Yes", "No", "Yes", "No", "No", "Yes"),
  SuicideRisk_Alert = c("No", "No", "No", "Yes", "No", "Yes", "No", "No", "No", "No", "Yes", "No"),
  SuicideWatch_Alert = c("No", "No", "No", "No", "No", "No", "No", "No", "No", "No", "No", "Yes"),
  Number_Of_Placements = c(2, 2, 1, 1, 3, 3, 1, 2, 2, 1, 1, 1)
)
ok("otpyr", x = otx)
ok("otpyr", x = otx, years = 2020, ord = "given")
ok("otpyr", x = otx, keep = NULL)
ok("otpyr", x = setNames(otx, tolower(names(otx))))
otx2 <- otx
names(otx2)[1] <- "FY"
ok("otpyr", x = otx2, cols = c(year = "FY"))
bad("otpyr", x = otx2)
bad("otpyr", x = otx, cols = c(when = "FY"))
bad("otpyr", x = otx, years = 2031)
bad("otpyr", x = 1)
ok("cxyoy", x = otx)
ok("cxyoy", x = data.frame(year = c(2018, 2018, 2019, 2019, 2020), vm = c(0, 0, 3, 1, 2),
                           np = c(2, 3, 1, 1, 4)), level = 0.9)
ok("cxyoy", x = data.frame(year = c("2019-20", "2018-19", "2019-20"), vm = c(1, 2, 0), np = 1))
bad("cxyoy", x = data.frame(year = c(2018, 2019), vm = c(1, 2), np = c(0, 3)))
bad("cxyoy", x = data.frame(year = 2018, vm = 1.5, np = 2))
bad("cxyoy", x = otx, level = 1)

# Bayesian networks by enumeration
bnj <- function(cpt) {
  lapply(cpt, function(a) {
    if (is.null(dim(a))) return(a)
    list(dim = dimnames(a), p = as.vector(a))
  })
}
bnc <- list(
  burg = c(yes = 0.01, no = 0.99),
  alarm = array(c(0.95, 0.05, 0.02, 0.98), c(2, 2),
                list(alarm = c("on", "off"), burg = c("yes", "no"))),
  call = array(c(0.9, 0.1, 0.05, 0.95), c(2, 2),
               list(call = c("yes", "no"), alarm = c("on", "off")))
)
okj("bnet", list(cpt = bnc), list(cpt = bnj(bnc)))
okj("bnet", list(cpt = bnc, ev = c(call = "yes")), list(cpt = bnj(bnc), ev = c(call = "yes")))
okj("bnet", list(cpt = bnc, ev = list(call = "yes", alarm = "off")),
    list(cpt = bnj(bnc), ev = list(call = "yes", alarm = "off")))
bnc2 <- bnc
bnc2$alarm <- array(c(0.95, 0.05, 0.02, 0.98, 0.3, 0.7, 0.01, 0.99), c(2, 2, 2),
                    list(alarm = c("on", "off"), quake = c("y", "n"), burg = c("no", "yes")))
bnc2$quake <- c(n = 0.98, y = 0.02)
okj("bnet", list(cpt = bnc2, ev = c(call = "yes")), list(cpt = bnj(bnc2), ev = c(call = "yes")))
badj("bnet", list(cpt = bnc, ev = c(call = "maybe")), list(cpt = bnj(bnc), ev = c(call = "maybe")))
badj("bnet", list(cpt = bnc, ev = c(dog = "yes")), list(cpt = bnj(bnc), ev = c(dog = "yes")))
bnc3 <- bnc
bnc3$burg <- array(c(0.5, 0.5, 0.5, 0.5), c(2, 2), list(burg = c("yes", "no"), call = c("yes", "no")))
badj("bnet", list(cpt = bnc3), list(cpt = bnj(bnc3)))
bnc4 <- bnc
bnc4$burg <- c(yes = 0.2, no = 0.7)
badj("bnet", list(cpt = bnc4), list(cpt = bnj(bnc4)))
badj("bnet", list(cpt = list(a = c(0.5, 0.5))), list(cpt = list(a = c(0.5, 0.5))))
badj("bnet", list(cpt = list(a = c(x = 1.5, y = -0.5))), list(cpt = list(a = c(x = 1.5, y = -0.5))))
bnc5 <- list(a = c(x = 1, y = 0), b = array(c(0, 1, 1, 0), c(2, 2), list(b = c("u", "v"), a = c("x", "y"))))
badj("bnet", list(cpt = bnc5, ev = c(a = "y")), list(cpt = bnj(bnc5), ev = c(a = "y")))

# NIBRS tables joined
nbt <- list(
  NIBRS_incident = data.frame(INCIDENT_ID = c(10, 11, 12), agency_id = c(7, 7, 8),
                              incident_hour = c(3, NA, 22)),
  nibrs_offense.csv = data.frame(offense_id = c(100, 101, 102, 103), incident_id = c(10, 10, 11, 99),
                                 offense_code = c("13A", "23H", "13B", "90Z")),
  offense_type = data.frame(offense_code = c("13A", "13B", "23H"),
                            offense_name = c("Aggravated Assault", "Simple Assault", "All Other Larceny"),
                            crime_against = c("Person", "Person", "Property")),
  victim = data.frame(victim_id = c(1000, 1001, 1002), incident_id = c(10, 11, 13),
                      age_num = c(34, 19, NA)),
  victim_offense = data.frame(victim_id = c(1000, 1000, 1001, 1003), offense_id = c(100, 101, 102, 102)),
  offender = data.frame(offender_id = 1:3, incident_id = c(10, 10, 12)),
  arrestee = data.frame(arrestee_id = 1, incident_id = 11)
)
ok("nibjn", tabs = nbt)
ok("nibjn", tabs = nbt, unit = "incident")
ok("nibjn", tabs = nbt, unit = "victim")
ok("nibjn", tabs = nbt[-5])
nbt2 <- nbt
nbt2$nibrs_offense.csv <- data.frame(offense_id = 1:2, incident_id = c(10, 12), offense_type_id = c(2, 1))
nbt2$offense_type <- data.frame(offense_type_id = 1:2, offense_code = c("13B", "13A"),
                                offense_category_name = c("Assault", "Assault"))
ok("nibjn", tabs = nbt2[-5])
bad("nibjn", tabs = nbt[-2])
bad("nibjn", tabs = nbt, unit = "arrest")
nbt3 <- nbt
nbt3$NIBRS_incident$INCIDENT_ID <- c(10, 10, 12)
bad("nibjn", tabs = nbt3)
bad("nibjn", tabs = list(1))
nbt4 <- nbt
nbt4$offender <- data.frame(offender_id = 1)
bad("nibjn", tabs = nbt4)

# NCVS files joined
ncinc <- data.frame(
  IDHH = c("h1", "h1", "h2", "h3"), IDPER = c("p1", "p2", "p3", "p9"),
  YEARQ = c("2016.1", "2016.1", "2016.2", "2017.1"), WGTVICCY = c(1000, 1200.5, 800, 950),
  V4016 = c(1, 12, 997, 3), V4017 = c("(2) No", "(2) No", "(2) No", "(1) Yes"),
  V4018 = c(1, 1, 1, 1), V4019 = c(2, 2, 8, 2), SERIES_IWEIGHT = c(500, 600, 400, 475)
)
ncper <- data.frame(IDHH = c("h1", "h1", "h2", "h4"), IDPER = c("p1", "p2", "p3", "p4"),
                    YEARQ = c(2016.1, 2016.1, 2016.2, 2016.2), WGTPERCY = c(1500, 1600, 1100, 900),
                    sex = c("(1) Male", "(2) Female", "(1) Male", "(2) Female"))
nchh <- data.frame(IDHH = c("h1", "h2", "h4"), YEARQ = c("(2016.1)", "2016.2", "2016.2"),
                   WGTHHCY = c(2000, 1800, 1700), V2026 = c(14, 5, NA))
ok("ncvjn", inc = ncinc)
ok("ncvjn", inc = ncinc, per = ncper, hh = nchh)
ok("ncvjn", inc = ncinc, per = ncper, hh = nchh, unit = "person", cap = 6)
ok("ncvjn", inc = ncinc, hh = nchh, unit = "household")
bad("ncvjn", inc = ncinc, unit = "person")
bad("ncvjn", inc = ncinc[-4], per = ncper)
bad("ncvjn", inc = ncinc, cap = 5)
bad("ncvjn", inc = 1)

# Counts with a random intercept per cluster, and the OTIS analyses
set.seed(7)
cmg <- rep(letters[1:6], each = 8)
cmx <- data.frame(t = rbinom(48, 1, 0.4), age = sample(c("18 to 24", "25 to 49", "50+"), 48, TRUE),
                  male = sample(c(TRUE, FALSE), 48, TRUE))
cmu <- rnorm(6, 0, 0.5)[match(cmg, letters[1:6])]
cmy <- rnbinom(48, size = 2, mu = exp(0.2 + 0.5 * cmx$t + cmu))
ok("cntmix", y = cmy, x = cmx, grp = cmg)
ok("cntmix", y = cmy, x = cmx, grp = cmg, fam = "poisson", level = 0.9)
ok("cntmix", y = cmy, x = cmx[c("t")], grp = cmg, w = rep(c(1, 2), 24), expo = rep(c(1, 1.5, 2), 16))
ok("cntmix", y = cmy, x = cbind(cmx$t, 1 - cmx$t), grp = cmg)
ok("cntmix", y = cmy * cmx$t, x = cmx["t"], grp = cmg, fam = "poisson")
ok("cntmix", y = cmy + 6 * (cmg %in% c("a", "c")), x = cmx["t"], grp = cmg, fam = "poisson")
bad("cntmix", y = cmy, x = cmx, grp = rep(1, 48))
bad("cntmix", y = 0 * cmy, x = cmx, grp = cmg)
bad("cntmix", y = cmy + 0.5, x = cmx, grp = cmg)
bad("cntmix", y = cmy, x = cmx[-1, ], grp = cmg)
set.seed(11)
cxn <- 160
cxd <- data.frame(year = rep(c(2019, 2020), each = cxn / 2),
                  gender = sample(c("Male", "Female"), cxn, TRUE, c(0.8, 0.2)),
                  age = sample(c("18 to 24", "25 to 49", "50+"), cxn, TRUE),
                  rc = sample(c("Ont", "Que", "Pac", "Ont + Que"), cxn, TRUE))
cxd$cx <- rbinom(cxn, 1, plogis(-1 + 0.5 * (cxd$age == "18 to 24")))
cxre <- c(Ont = -0.8, Que = 0.5, Pac = 1, "Ont + Que" = 0)
cxd$vm <- rnbinom(cxn, size = 3, mu = exp(-0.3 + 0.4 * cxd$cx + cxre[cxd$rc]))
cxd$np <- 1 + rpois(cxn, 1)
ok("cxvol", x = cxd)
ok("cxvol", x = cxd, by = "year", fam = "poisson")
ok("cxvol", x = cxd, yterm = FALSE)
bad("cxvol", x = cxd[cxd$year == 2019, ])
bad("cxvol", x = transform(cxd, cx = 1))
ok("cxyoy", x = cxd)
ok("cxdml", x = cxd, ntree = 50, seed = 3)
ok("cxdml", x = cxd, by = "year", lrn = "lasso", nfold = 2)
bad("cxdml", x = cxd, nfold = 100)

# Learners compared on held-out cases
set.seed(5)
lcx <- data.frame(a = round(rnorm(60), 3), b = round(rnorm(60), 3), c = rbinom(60, 1, 0.5))
lcy <- rbinom(60, 1, plogis(-0.3 + 1.2 * lcx$a - 0.8 * lcx$c))
ok("lrncmp", x = lcx, y = lcy, lrns = "glm")
ok("lrncmp", x = as.matrix(lcx), y = lcy, lrns = c("glm", "lasso"), cw = c(1, 2), seed = 9, cut = 0.4)
ok("lrncmp", x = lcx, y = lcy, lrns = c(f = "forest"), test = rep(c(TRUE, FALSE, FALSE), 20),
   fold = rep(1:4, 10))
bad("lrncmp", x = lcx, y = lcy, lrns = "tree")
bad("lrncmp", x = lcx, y = rep(1, 60))
bad("lrncmp", x = lcx, y = lcy, cut = 1)
bad("lrncmp", x = lcx, y = lcy, test = 0.99)
bad("lrncmp", x = lcx, y = lcy, lrns = "glm", test = rep(c(TRUE, FALSE, FALSE), 20), fold = rep(2:3, 20))
# The reference cases of cxsim(), abcbf(), optbs(), rul() (through
# valrules()) and ncvplt() on the JSON bridge. Where R takes a function,
# the line gives the built-in choice that draws or computes the same
# (cli/jcbk.inc, cli/jval.inc): rnorm(n, m) is {"norm": {"mean": m}},
# glm(y ~ x, binomial) {"logit": ...}, function(v) is.na(v) | v >= 0
# {"cmp": ">=", "val": 0}. (Read after the helpers of dev/clref.R and
# the okj() and badj() of dev/clref-f3e.R.)
grDevices::pdf(NULL)

ok("cxsim", reps = 2, n = 200, ncl = 5, seed = 1)
ok("cxsim", reps = 1, n = 300, ncl = 6, beta = -0.3, sdcl = 0, theta = 5, b0 = -1, conf = 0.5, seed = 2^40)
bad("cxsim", reps = 0)
bad("cxsim", n = 20)
bad("cxsim", n = 100, ncl = 11)
# the default ncl (24) above n / 10
bad("cxsim", n = 50)
bad("cxsim", theta = 0)
bad("cxsim", seed = 0.5)

okj("abcbf", list(obs = 0.8, sim0 = function(n) rnorm(n, 1), sim1 = function(n) rnorm(n, 0),
                  n = 2000, q = 0.05, seed = 3),
    list(obs = 0.8, sim0 = list(norm = list(mean = 1)), sim1 = list(norm = list(mean = 0)),
         n = 2000, q = 0.05, seed = 3))
okj("abcbf", list(obs = c(0.5, -0.2),
                  sim0 = function(n) matrix(rnorm(2 * n, c(1, 0), c(1, 2)), n, 2, byrow = TRUE),
                  sim1 = function(n) matrix(rnorm(2 * n, 0, 1), n, 2, byrow = TRUE),
                  n = 1500, tol = 0.4, prior = c(1, 3), seed = 2^35,
                  dist = function(o, x) rowSums(abs(x - rep(o, each = nrow(x))))),
    list(obs = c(0.5, -0.2), sim0 = list(norm = list(mean = c(1, 0), sd = c(1, 2))),
         sim1 = list(norm = list(mean = 0, sd = 1)), n = 1500, tol = 0.4, prior = c(1, 3),
         seed = 2^35, dist = "manhattan"))
okj("abcbf", list(obs = 4, sim0 = function(n) rpois(n, 3), sim1 = function(n) rbinom(n, 10, 0.6),
                  n = 3000, q = 0.2, seed = 11),
    list(obs = 4, sim0 = list(pois = list(mean = 3)), sim1 = list(binom = list(size = 10, prob = 0.6)),
         n = 3000, q = 0.2, seed = 11))
badj("abcbf", list(obs = 0.8, sim0 = 1, sim1 = 1), list(obs = 0.8, sim0 = 1, sim1 = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, n = 1),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), n = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, prior = 1),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), prior = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, q = 1),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), q = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, dist = 2),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), dist = 2))

set.seed(4)
obd <- data.frame(x = round(rnorm(60), 3))
obd$y <- as.numeric(runif(60) < plogis(0.5 + obd$x))
obf <- function(d) stats::glm(y ~ x, stats::binomial, d)
obp <- function(m, d) {
  p <- stats::predict(m, d, type = "response")
  eta <- stats::predict(m, d)
  auc <- mean(outer(eta[d$y == 1], eta[d$y == 0], function(a, b) (a > b) + 0.5 * (a == b)))
  c(auc = auc, brier = mean((d$y - p)^2))
}
okj("optbs", list(fit = obf, perf = function(m, d) obp(m, d)["brier"], data = obd, nboot = 20, seed = 2),
    list(fit = list(logit = list(y = "y", x = "x")), perf = "brier", data = obd, nboot = 20, seed = 2))
okj("optbs", list(fit = obf, perf = obp, data = obd, nboot = 15, seed = 2^40),
    list(fit = list(logit = list(y = "y", x = "x")), perf = c("auc", "brier"), data = obd, nboot = 15,
         seed = 2^40))
badj("optbs", list(fit = 1, perf = obp, data = obd), list(fit = 1, perf = "brier", data = obd))
badj("optbs", list(fit = obf, perf = 1, data = obd),
     list(fit = list(logit = list(y = "y", x = "x")), perf = 1, data = obd))
badj("optbs", list(fit = obf, perf = obp, data = "x"),
     list(fit = list(logit = list(y = "y", x = "x")), perf = "brier", data = "x"))
badj("optbs", list(fit = obf, perf = obp, data = obd, nboot = 0),
     list(fit = list(logit = list(y = "y", x = "x")), perf = "brier", data = obd, nboot = 0))

vrd <- data.frame(id = c(1, 2, 2, 4), age = c(34, -1, 51, NA), sc = c(3, 7, 9, 1))
okj("valrules",
    list(data = vrd, rules = list(rul("age_ok", function(v) is.na(v) | v >= 0, col = "age",
                                      msg = "an age is negative"), ruleuniq("id"))),
    list(data = vrd, rules = list(list(rule = "fn", name = "age_ok", col = "age", sev = "warning",
                                       msg = "an age is negative",
                                       expr = list(cmp = ">=", val = 0, napass = TRUE)),
                                  unclass(ruleuniq("id")))))
okj("valrules",
    list(data = vrd, rules = list(rul("sc_small", function(v) v < 8, col = "sc", sev = "fatal"),
                                  rul("no_col", function(v) v < 8, col = "none"))),
    list(data = vrd, rules = list(list(rule = "fn", name = "sc_small", col = "sc", sev = "fatal",
                                       expr = list(cmp = "<", val = 8)),
                                  list(rule = "fn", name = "no_col", col = "none",
                                       expr = list(cmp = "<", val = 8)))))
badj("rul", list(name = "", expr = function(v) TRUE), list(name = "", expr = list(cmp = "==", val = 1)))

ntr <- data.frame(year = c(2019, 2020, 2021, 2019, 2020, 2021),
                  group = rep(c("Male", "Female"), each = 3),
                  rate = c(20.1, 18.4, 19.9, 22.3, 21.0, 17.5), lo = c(18, 16, 17.5, 19, 18.2, 15),
                  hi = c(22.2, 20.8, 22.3, 25.6, 23.8, 20), flag = c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE))
ok("ncvplt", x = ntr)
ok("ncvplt", x = list(est = data.frame(pool = c("2017-2019", "2020-2022"), prev = c(1.2, 1.1),
                                       lo = c(0.9, NA), hi = c(1.5, NA))))
ok("ncvplt", x = data.frame(cv = c(5.1, 8.2, 12)), y = data.frame(cv = c(5.3, 9, 11.1)), type = "cmp")
ok("ncvplt", x = data.frame(cv = c(5.1, 8.2), p = c(0.2, 0.01)), y = data.frame(cv = c(5, 9), p = c(0.25, 0.02)),
   type = "cmp")
bad("ncvplt", x = data.frame(year = 2019, rate = 1))
bad("ncvplt", x = data.frame(cv = 1), type = "cmp")
bad("ncvplt", x = data.frame(cv = 1), y = data.frame(cv = 1:2), type = "cmp")
bad("ncvplt", x = data.frame(a = 1), y = data.frame(a = 1), type = "cmp")
bad("ncvplt", x = ntr, type = "pie")
grDevices::dev.off()
# kept forests: the model in its portable form, and rfprd() from it
ok("rfor", x = lx, y = fy, ntree = 3, seed = 2, keep = TRUE)
ok("rfor", x = lx, y = fy, ntree = 2, hon = TRUE, frac = 0.5, repl = FALSE, seed = 4, keep = TRUE)
okl("rfcls", c(kr, "mdl"), x = tx, y = tc, ntree = 4, seed = 2, keep = TRUE)
ok("rfprd", mdl = rfor(lx, fy, ntree = 3, seed = 2, keep = TRUE)$mdl, newx = lx[1:5, ])
ok("rfprd", mdl = rfcls(tx, tc, ntree = 4, seed = 2, keep = TRUE)$mdl, newx = tx[1:4, ])
ok("rfprd", mdl = rfcls(tx, tc, ntree = 4, seed = 2, keep = TRUE)$mdl, newx = tx[1:4, ], type = "vote")
ok("rfprd", mdl = rfcls(tx, tc, ntree = 4, seed = 2, keep = TRUE)$mdl, newx = tx[1:4, ], type = "clogit")
bad("rfprd", mdl = list(fmt = "forest"), newx = lx)
bad("rfprd", mdl = c(rfor(lx, fy, ntree = 1, keep = TRUE)$mdl[1:3], p = 9L), newx = lx)
# kept models of the learners: the portable form, and lrprd() from it
# (a model with categories written by R; a forest passed to rfprd())
set.seed(43)
cdf <- data.frame(a = round(rnorm(90), 3), g = sample(c("p", "q", "r"), 90, TRUE), b = round(runif(90), 3))
cyc <- ifelse(cdf$a + (cdf$g == "q") + rnorm(90, sd = 0.4) > 0.5, "hi", "lo")
cnd <- cdf[1:6, ]
cnd$g[2] <- "s"
lry <- round(tx[, 1] + 2 * (tx[, 3] > 0) + tx[, 2] / 3, 3)
ok("lrprd", mdl = cartr(tx, tc, minsplit = 10, cp = 0.001)$mdl, newx = tx[1:5, ])
ok("lrprd", mdl = cartr(tx, tc, minsplit = 10, cp = 0.001)$mdl, newx = tx[1:5, ], type = "prob")
ok("lrprd", mdl = cartr(tx, lry, minsplit = 8)$mdl, newx = tx[1:4, ], type = "node")
ok("lrprd", mdl = cartr(tx, lry, minsplit = 8)$mdl, newx = tx[1:4, ])
ok("lrprd", mdl = cartr(cdf, cyc, cp = 0.001)$mdl, newx = cnd)
ok("lrprd", mdl = sgbst(tx, tb, ntree = 30, nsplit = 2, bag = 1, minnode = 3)$mdl, newx = tx[1:5, ])
ok("lrprd", mdl = sgbst(tx, tb, ntree = 30, nsplit = 2, bag = 1, minnode = 3)$mdl, newx = tx[1:5, ], type = "link")
ok("lrprd", mdl = sgbst(tx, tc, fam = "adaboost", ntree = 10)$mdl, newx = tx[1:5, ], type = "class")
ok("lrprd", mdl = sgbst(tx, tp, fam = "poisson", ntree = 10, minnode = 5)$mdl, newx = tx[1:5, ])
ok("lrprd", mdl = sgbst(cdf, cdf$a * 2, fam = "gaussian", ntree = 8, minnode = 5)$mdl, newx = cnd)
ok("lrprd", mdl = svmfit(tx, tc, cost = 2, gamma = 0.5, eps = 1e-6)$mdl, newx = tx[1:4, ], type = "dec")
ok("lrprd", mdl = svmfit(tx, tc, cost = 2, gamma = 0.5, eps = 1e-6)$mdl, newx = tx[1:4, ])
ok("lrprd", mdl = mlpfit(tx, tc, size = 2, fam = "binomial", decay = 0.1, w = tw, seed = 7)$mdl, newx = tx[1:4, ], type = "class")
ok("lrprd", mdl = suppressWarnings(mlpfit(tx, lry, size = 2, wts = seq(-0.5, 0.5, length.out = 11), maxit = 5))$mdl, newx = tx[1:4, ])
ok("lrprd", mdl = poltr(pqx, score = pqg, depth = 2, minnode = 3)$mdl, newx = pqx)
ok("lrprd", mdl = ctrhon(pqx, score = pqg, split = pqs, depth = 2, minnode = 3)$mdl, newx = pqx)
ok("lrprd", mdl = rfor(lx, fy, ntree = 3, seed = 2, keep = TRUE)$mdl, newx = lx[1:5, ])
bad("lrprd", mdl = list(fmt = "x"), newx = tx)
bad("lrprd", mdl = replace(cartr(tx, tc)$mdl, "ver", 2L), newx = tx)
bad("lrprd", mdl = replace(cartr(tx, tc)$mdl, "rgt", list(c(0L, cartr(tx, tc)$mdl$rgt[-1L]))), newx = tx)
bad("lrprd", mdl = replace(cartr(tx, tc)$mdl, "lev", "fail"), newx = tx)
bad("lrprd", mdl = replace(svmfit(tx, tc)$mdl, "x", list(matrix(0, 1, 3))), newx = tx)
bad("lrprd", mdl = svmfit(tx, tc)$mdl, newx = tx, type = "prob")
bad("lrprd", mdl = sgbst(tx, lry, fam = "gaussian", ntree = 3)$mdl, newx = tx, type = "class")
bad("lrprd", mdl = replace(sgbst(tx, lry, fam = "gaussian", ntree = 3)$mdl, "ntree", 9L), newx = tx)
bad("lrprd", mdl = poltr(pqx, score = pqg)$mdl, newx = pqx, type = "class")
bad("lrprd", mdl = cartr(tx, tc)$mdl, newx = tx[, 1:2])
bad("lrprd", mdl = cartr(cdf, cyc)$mdl, newx = tx)
# Reference cases of the wp6a functions (queues and forecasts); in the
# format of dev/clref.R (ok() and bad() of its prelude), appended to its
# cases at integration.

# mgq()
ok("mgq", lam = 10 / 60, mu = 1 / 5.5, cs2 = (4 / 5.5)^2)
ok("mgq", lam = 0.5, mu = 0.2, cs2 = 0.6, c = 3, ca2 = 0.8)
ok("mgq", lam = 0.1, mu = 0.25, cs2 = 0.5, ca2 = 2)
bad("mgq", lam = 1, mu = 1)
bad("mgq", lam = 1, mu = 2, c = 1.5)

# bdq()
ok("bdq", lam = 1, mu = 1 / 6, c = 3, k = 7)
ok("bdq", lam = 1 / 30, mu = 1 / 3, c = 2, src = 5)
ok("bdq", lam = 1 / 30, mu = 1 / 20, mu0 = 1 / 40, ks = 2)
ok("bdq", lam = 2, mu = 1, c = 3)
ok("bdq", lam = 3, mu = 1, k = 5)
bad("bdq", lam = 3, mu = 1)
bad("bdq", lam = 1, mu = 1, c = 3, k = 2)

# jacknw()
ok("jacknw", gam = c(35, 0, 0), rt = rbind(c(0, 0.55, 0.45), c(0, 0, 0.02), c(0, 0.01, 0)),
   mu = c(120, 10, 3), c = c(1, 3, 7))
ok("jacknw", gam = c(1, 0), rt = rbind(c(0, 1), c(0, 0)), mu = c(2, 3))
bad("jacknw", gam = c(1, 0), rt = rbind(c(0, 1), c(1, 0)), mu = c(9, 9))

# fluidq()
ok("fluidq", tb = c(0, 20, 40, 80), lam = c(10, 40, 5), mu = 20)
ok("fluidq", tb = c(0, 5, 15), lam = 5, mu = c(0, 10))
ok("fluidq", tb = c(0, 10), lam = 5, mu = 2)
bad("fluidq", tb = c(0, 2, 1), lam = 1, mu = 1)

# qsamp()
ok("qsamp", at = c(0, 2, 3, 6, 7, 8, 12, 14, 19, 20, 24, 26), st = c(1, 3, 6, 2, 1, 1, 1, 2, 5, 1, 1, 3))
ok("qsamp", at = c(0, 1, 1, 2, 5), st = c(3, 2, 2, 1, 1), c = 2)
ok("qsamp", at = 5, st = 2)
bad("qsamp", at = c(1, 0), st = c(1, 1))

# erlcost()
ok("erlcost", lam = 12, mu = 4, cs = 30, cw = 40)
ok("erlcost", lam = 12, mu = 4, cs = 30, cw = 40, on = "lq", cmax = 9)
bad("erlcost", lam = 5, mu = 1, cs = 1, cw = 1, cmax = 4)

# qmlfit()
ok("qmlfit", na = 60, nc = 60, t = 400, tb = 300)
ok("qmlfit", na = 25, nc = 22, t = 50, tb = 30, level = 0.9)
bad("qmlfit", na = 1, nc = 1, t = 1, tb = 2)

# crstn()
ok("crstn", y = c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0), a = 0.2, h = 3)
ok("crstn", y = c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0), a = 0.2, type = "sba")
ok("crstn", y = c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0), a = 0.2, b = 0.1, type = "tsb")
ok("crstn", y = c(0, 0, 5))
bad("crstn", y = c(0, 0))

# cpelt()
ok("cpelt", y = c(0.1, -0.2, 0.3, 0, 5.2, 4.9, 5.1, 5, 1.1, 0.8, 1, 1.2), s2 = 0.05)
ok("cpelt", y = c(0.1, -0.2, 0.3, 0, 5.2, 4.9, 5.1, 5, 1.1, 0.8, 1, 1.2), pen = 3, s2 = 1, minseg = 3)
ok("cpelt", y = c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5))
bad("cpelt", y = 1)

# prepri()
ok("prepri", lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5))
ok("prepri", lam = c(0.2, 0.3), mu = c(1, 2), cs2 = c(1 / 3, 0.5))
ok("prepri", lam = c(0.5, 0), mu = 1)
bad("prepri", lam = c(0.6, 0.5), mu = 1)

# jackcl()
ok("jackcl", rt = rbind(c(0, 3 / 4, 1 / 4), c(2 / 3, 0, 1 / 3), c(1, 0, 0)), mu = c(2, 1, 3), c = c(2, 1, 1), n = 2)
ok("jackcl", rt = rbind(c(0, 0.5, 0.5), c(0.5, 0, 0.5), c(1, 0, 0)), mu = c(1, 5, 5), c = c(5, 2, 2), n = 8)
bad("jackcl", rt = diag(2), mu = 1, n = 2)

# erltr(), erlmap()
ok("erltr", lam = c(6, 6, 6, 6), mu = 1, c = 8, days = 1)
ok("erltr", lam = c(1, 3), mu = 1, c = c(2, 3), days = 1, nmax = 40, tgt = 0.3)
ok("erltr", lam = c(1, 3), mu = 1, c = c(2, 3), days = 2, nmax = 40, tgt = 0.3)
bad("erltr", lam = 1, mu = 0, c = 1)
bad("erltr", lam = c(7, 6, 6, 6), mu = 1, c = 7, days = 1e78)
ok("erlmap", lbar = 6, ra = c(0, 0.6), mu = 1, tgt = 0.2, np = 6, plen = 2)
bad("erlmap", lbar = 10, ra = 1.5, mu = 1, tgt = 0.2)
bad("erlmap", lbar = 6, ra = c(0, 0.6), mu = 1, tgt = 0.2, np = 6, plen = 2,
    days = .Machine$integer.max + 1)
bad("erlmap", lbar = 6, ra = 0.6, mu = 1, tgt = 0.2, np = 1e78)

# ediv()
ok("ediv", x = c(0.1, -0.3, 0.2, 0.4, -0.1, 0, 0.3, -0.2, 3.1, 2.8, 3.3, 2.9, 3, 3.2, 2.7, 3.1),
   nperm = 19, minseg = 4, seed = 5)
ok("ediv", x = rep(1:4, 20), nperm = 39, minseg = 20, seed = 2)
bad("ediv", x = c(1, 2, 3), minseg = 2)

# etsfit()
ok("etsfit", y = c(10, 12, 11, 13, 12, 14, 13, 15, 14, 16, 15, 17), model = "AAN", h = 3, nsim = 50, seed = 1)
ok("etsfit", y = c(5, 9, 6, 10, 6, 11, 7, 12, 7, 13, 8, 14, 8, 15), per = 2, h = 4, nsim = 50, seed = 2)
bad("etsfit", y = c(1, -2, 3, 4, 5), model = "MNN", seed = 1)

# tfarim()
ok("tfarim", y = c(20.1, 19.6, 20.4, 20.2, 19.8, 25.3, 23.1, 23.9, 24.6, 25.4, 24.8, 25.6, 25.1, 24.7, 25.3, 25.2),
   x = as.numeric(1:16 >= 6), tf = c(1, 0, 0), xnew = matrix(1, 3, 1))
ok("tfarim", y = cumsum(c(0.3, -0.1, 0.4, 0.2, -0.3, 0.1, 0.5, -0.2, 0.3, 0.1, 0.2, -0.4, 0.3, 0.2)), order = c(1, 1, 0),
   xnew = matrix(0, 2, 0))
bad("tfarim", y = 1:20, order = c(1, 0))

# Reference cases of the wp6b functions (runtst, evfac, svyrat, ppssmp,
# gform, ebwt); in the format of dev/clref.R (ok() and bad() of its
# prelude), appended to its cases at integration.

# runtst()
ok("runtst", x = c("A", "A", "B", "A", "B", "B", "A", "A", "A", "B"), alt = "greater")
ok("runtst", x = c(12362, 12739, 13057, 13955, 14123, 15698, 17523, 18610, 19842, 20310, 22500, 23080, 21916),
   type = "ud", alt = "less")
ok("runtst", x = c(5, 1, 7, 3, 3, 9, 2, 8))
ok("runtst", x = c(1, 5, 3, 5, 9), thr = 5, alt = "less")
ok("runtst", x = c(0, 0, 1, 1, 0, NA, 1), narm = TRUE)
ok("runtst", x = c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE))
bad("runtst", x = c(1, NA, 2, 3))
bad("runtst", x = c("a", "b", "c"))
bad("runtst", x = c(1, 2, 3), thr = 5)
bad("runtst", x = c(1, 2, 3, 4), type = "ud", thr = 2)
bad("runtst", x = c(1, 2, 2), type = "ud")
bad("runtst", x = c(1, 2, 3), alt = "up")

# evfac()
ok("evfac", p = c(0.0505, 0.0601))
ok("evfac", p = c(0.0505, 0.0601), trunc = 0.1)
ok("evfac", p = list(c(`1` = 0.0022, `1.4` = 0.0214, `Inf` = 1), c(`3` = 0.0030, `3.5` = 0.0304, `Inf` = 1)),
   trunc = 0.1)
ok("evfac", p = c(0.01, 0.3, 0.04, 0.9), trunc = 0.2, alpha = 0.01)
ok("evfac", y = data.frame(e1 = c(3.02, 6.6, 4.32, 10.7, 5.57), e2 = c(1.79, 2.15, 5.15, 7.46, 2.59),
                      c = c(1.45, 2.48, 0.2, 0.35, 0.29)))
ok("evfac", y = rbind(c(1, 1, 0, 2), c(2, 3, 3, 1), c(5, 4, 6, 6)), alt = "greater")
bad("evfac")
bad("evfac", p = c(0.2, 1.5))
bad("evfac", p = 0.2)
bad("evfac", p = c(0.1, 0.2), trunc = 0)
bad("evfac", y = rbind(c(1, 2), c(3, 4)))
bad("evfac", y = rbind(c(1, 1, 1), c(2, 2, 2)))

# svyrat()
px <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10, 9, 6, 11, 7, 9, 11, 10, 10)
py <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12, 9, 12, 13, 11, 10, 9, 8)
ok("svyrat", y = py, x = px, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), type = "reg", N = 100)
ok("svyrat", y = py, x = px, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), N = 100)
ok("svyrat", y = py, x = px, tx = 1130)
ok("svyrat", y = py, x = px, x1 = c(px, 8, 14, 9, 12, 11, 13, 7, 10, 15, 6), N = 100)
ok("svyrat", y = py, x = px, tx = 1500, w = rep(c(3, 5), c(12, 13)), strata = rep(c("a", "b"), c(12, 13)),
   psu = rep(1:5, 5), type = "reg", level = 0.9)
ok("svyrat", y = py, x = px, tx = 1500, strata = rep(c("a", "b"), c(1, 24)), lonely = "adjust")
ok("svyrat", y = c(py[1:24], NA), x = px, tx = 1130, narm = TRUE)
bad("svyrat", y = py, x = px)
bad("svyrat", y = py, x = px[-1], tx = 1)
bad("svyrat", y = py, x = rep(0, 25), tx = 1)
bad("svyrat", y = py, x = rep(3, 25), tx = 75, type = "reg")
bad("svyrat", y = py, x = px, tx = 1, N = 10)
bad("svyrat", y = py, x = px, x1 = px)
bad("svyrat", y = py, x = px, tx = 1, strata = rep(1:2, c(1, 24)))
bad("svyrat", y = py, x = px, tx = 1, fpc = c(rep(100, 24), 90))
bad("svyrat", y = c(py[1:24], NA), x = px, tx = 1130)

# ppssmp()
ok("ppssmp", size = c(4, 7, 1, 9, 3, 6, 2, 8), n = 3, seed = 1)
ok("ppssmp", size = c(100, 1, 1, 1, 1), n = 2, seed = 5)
ok("ppssmp", size = c(3, 0, 5, 2, 10, 4), n = 3, method = "pivot", seed = 2)
ok("ppssmp", size = rep(1, 12), n = 4, method = "lpm", x = data.frame(e = c(0:5, 0:5), n = rep(0:1, each = 6)),
   seed = 7)
ok("ppssmp", size = c(2, 3, 1, 4, 2, 5, 3, 2, 1, 4), n = 4, method = "cube",
   x = data.frame(calls = c(12, 30, 5, 41, 9, 50, 22, 18, 3, 35), area = c(1, 2, 1, 3, 2, 3, 1, 2, 2, 1)), seed = 11)
ok("ppssmp", size = c(1, 1, 1, 1, 1, 1), n = 2, method = "cube", x = c(1, 2, 3, 4, 5, 6), seed = 3)
bad("ppssmp", size = c(1, 0, 0), n = 2, seed = 1)
bad("ppssmp", size = c(1, -1), n = 1, seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 1.5, seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 2, method = "lpm", seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 2, x = c(1, 2, 3, 4, 5), seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 2, method = "cube", x = c(1, 2, 3, 4), seed = 1)

# gform()
hl <- rep(c(0, 1), c(8, 12))
ha <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, rep(1, 9))
hy <- c(0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0)
ok("gform", y = hy, d = ha, x = hl, fam = "binom", int = TRUE, reps = 20, seed = 1)
ok("gform", y = hy, d = ha, x = hl, est = "gest", reps = 20, seed = 1)
ok("gform", y = c(3.1, 2.2, 5.4, 4.1, 6.3, 2.9, 7.7, 5.2, 4.8, 6.1), d = c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1),
   x = data.frame(a = c(1, 0, 2, 1, 3, 0, 4, 2, 2, 3), b = c(0, 1, 1, 0, 0, 1, 1, 0, 1, 0)), int = TRUE, reps = 10,
   seed = 4)
# a = 2 holds both arms and every other value one: quasi-complete
# separation of d, refused
bad("gform", y = c(3.1, 2.2, 5.4, 4.1, 6.3, 2.9, 7.7, 5.2, 4.8, 6.1), d = c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1),
   x = data.frame(a = c(1, 0, 2, 1, 3, 0, 4, 2, 2, 3)), est = "gest", int = TRUE, reps = 0, seed = 4)
bad("gform", y = hy + 1, d = ha, x = hl, fam = "binom", reps = 0, seed = 1)
bad("gform", y = hy, d = rep(1, 20), x = hl, reps = 0, seed = 1)
bad("gform", y = hy, d = ha, x = hl[-1], reps = 0, seed = 1)
bad("gform", y = hy, d = ha, x = data.frame(a = hl, b = hl), reps = 0, seed = 1)
bad("gform", y = hy, d = ha, x = hl, reps = 1.5, seed = 1)

# ebwt()
ok("ebwt", d = c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0), x = c(1, 1, 1, 0, 1, 0, 0, 0, 0, 1))
ok("ebwt", d = c(1, 0, 1, 0, 0, 0, 1, 0, 0, 0), x = data.frame(a = c(2, 1, 4, 3, 5, 2, 3, 6, 1, 4),
   b = c(0, 1, 1, 0, 1, 0, 1, 1, 0, 0)), y = c(5, 3, 7, 4, 6, 2, 6, 7, 1, 4))
ok("ebwt", d = c(1, 0, 1, 0, 0, 0, 1, 0, 0, 0), x = c(2, 1, 4, 3, 5, 2, 3, 6, 1, 4), mom = 2,
   q = c(1, 2, 1, 1, 0.5, 1, 1, 2, 1, 1))
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = c(1, 2, 3, 4, 5, 6))
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = data.frame(a = c(1, 2, 3, 4, 5, 6), b = c(2, 4, 6, 8, 10, 12)))
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = c(1, 2, 3, 4, 5, 6), mom = 4)
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = c(1, 2, 3, 4, 5, 6), q = c(1, 2, 3, 4, 5))
# nbmix(): a mixture of two Poisson counts reaches the Poisson boundary
# (last, as it sets the seed)
nbp <- local({
  set.seed(3)
  c(rpois(200, 3), rpois(200, 15))
})
bad("nbmix", y = nbp, k = 2)
# erlcyc(), erlinf(), erlrel(), erlisa(): cyclic staffing (Green, Kolesar
# and Soares 2001; Green, Kolesar and Whitt 2007)
ok("erlcyc", lbar = 256, ra = 1, mu = 16, tgt = 0.2, rules = c("savg", "smax"), nrec = 96)
ok("erlcyc", lam = c(5, 9, 14, 11, 6, 3), mu = 2, tgt = 0.1, plen = 2, cyc = 12, nrec = 24, nint = 12)
ok("erlcyc", lbar = 20, ra = 0.6, mu = 2, tgt = 0.2, pat = 0.25, rules = c("lmix", "mavg", "spha"), lag = "mu", nrec = 48)
bad("erlcyc", lbar = 2, ra = 0.5, mu = 1, plen = 5)
bad("erlcyc", lam = c(1, 2), lbar = 2, ra = 0.5, mu = 1)
ok("erlinf", lbar = 200, ra = 0.5, mu = 2, cyc = 48, n = 12)
ok("erlinf", lam = c(10, 30, 20, 5), mu = 0.7, cyc = 8, n = 8)
ok("erlrel", mu = c(2, 4), rho = 2, ra = c(0.5, 1), plen = 2, tgt = 0.2, rules = "savg", nrec = 48)
bad("erlrel", mu = 1, rho = 2, ra = 2)
ok("erlisa", lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, pat = 0.5, nrec = 24, nint = 24)

# qdes(), qdesv(), erlcyc(eval = "sim"), erlisa(eval = "sim"): the queue
# simulation (one core generator: the same seed gives the same numbers)
ok("qdes", lbar = 1.5, ra = 0, mu = 1, s = 2, cyc = 50, plen = 50, nrec = 10, nrep = 3, seed = 1)
ok("qdes", lbar = 10, ra = 0.5, mu = 2, s = c(rep(8, 12), rep(5, 12)), svc = list(d = "gamma", cv2 = 0.5), pat = 1, patd = list(d = "weibull", cv2 = 1.5), nrep = 3, nrec = 48, seed = 12)
ok("qdes", lbar = 2, ra = 0, mu = 1, s = 3, svc = c(0.5, 1, 2.5), room = 1, rel = "pre", cyc = 20, plen = 10, nrec = 20, nrep = 2, trace = TRUE, seed = 3)
ok("qdesv", lbar = 0.8, ra = 0, mu = 1, s = 1, cv2 = c(0, 1, 4), cyc = 100, plen = 100, nrec = 10, nrep = 3)
ok("erlisa", lbar = 20, ra = 0.8, mu = 2, pat = 1, nrec = 24, nint = 24, eval = "sim", nrep = 3, seed = 5)
ok("erlcyc", lbar = 20, ra = 0.6, mu = 2, rules = "savg", nrec = 48, eval = "sim", svc = "det", nrep = 3)
bad("qdes", lbar = 1, ra = 0, mu = 1, s = 1, svc = list(d = "h2", cv2 = 0.5))
out <- file.path("cli", "test.tsv")
old <- readLines(out, encoding = "UTF-8")
mark <- grep("^# made by dev/clref.R", old)
keep <- if (length(mark)) old[seq_len(mark[1L] - 1L)] else old
# the cases written by the other generators after ours, kept as they are
km <- grep("^# kept as written by the other generators", old)
tail <- if (length(km)) old[km[1L]:length(old)] else character(0)
writeLines(c(keep, "# made by dev/clref.R: do not edit the lines below", cases, tail), out, useBytes = TRUE)
cat(length(cases), "cases written to", out, "\n")
outf <- file.path("cli", "testf.tsv")
hf <- "# made by dev/clref.R: cases that read the files of cli/vp, run in cli/"
writeLines(c(hf, fcases), outf, useBytes = TRUE)
cat(length(fcases), "cases written to", outf, "\n")
