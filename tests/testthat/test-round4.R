# Stress round 4: one test per site fixed, by class (FIX-crimlab-4.md).

r4named <- function(expr, fn) {
  m <- tryCatch({
    utils::capture.output(suppressWarnings(force(expr)))
    "(no error)"
  }, error = conditionMessage)
  expect_true(startsWith(m, paste0(fn, ": ")), info = paste(fn, "|", m))
  m
}

test_that("junk in otherwise valid calls is refused in the function's name", {
  set.seed(1)
  n <- 200
  x <- runif(n)
  d <- rbinom(n, 1, 0.5)
  y <- (x - 0.5) * d + rnorm(n, sd = 0.2)
  e <- new.env()
  f <- function(v) v
  r4named(polval(y, d, pol = e), "polval")
  r4named(polval(y, d, pol = x > 0.5, pol2 = f), "polval")
  risk <- runif(n)
  rel <- runif(n) < 1 - 0.6 * risk
  yr <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
  r4named(rernkr(e, rel, risk), "rernkr")
  r4named(rernkr(yr, rel, NULL), "rernkr")
  r4named(rernkr(yr, rel, f), "rernkr")
  r4named(rernkr(yr, rel, risk, imp = f), "rernkr")
  r4named(jdgdm(yr, rel, f, risk), "jdgdm")
  st <- as.numeric(seq_len(80) >= 41)
  ys <- 20 + 5 * st + rnorm(80)
  r4named(tfarim(ys, f), "tfarim")
  r4named(tfarim(ys, e), "tfarim")
  r4named(tfarim(ys, st, tf = 1e308), "tfarim")
  r4named(tfarim(ys, st, tf = c(1, 0, 0), order = c(1e308, 0, 0)), "tfarim")
  r4named(tfarim(ys, st, tf = c(1, 0, 0), xnew = f), "tfarim")
  xm <- matrix(rnorm(n * 2), n)
  r4named(cfrst(y, d, xm, fold = rep(1:2, length.out = n), ntree = 1e308,
                m = y, ps = 0.5), "cfrst")
  r4named(blproj(e, y, d, m1 = y, m0 = y, ps = 0.5), "blproj")
  r4named(abcbf(0.8, function(n) e, function(n) rnorm(n), n = 200,
                seed = 1), "abcbf")
})

test_that("an infinite covariate is refused as not finite", {
  set.seed(1234)
  n <- 240
  g <- rep(1:24, 10)
  a <- rnorm(n)
  b <- rnorm(n)
  yh <- 1 + 2 * a - b + rnorm(24)[g] + rnorm(n)
  a[5] <- Inf
  m <- r4named(hlmfit(yh ~ a + b + (1 | g), data.frame(yh, a, b, g)),
               "hlmfit")
  expect_match(m, "finite")
  expect_no_match(m, "combination")
  # the shared rank test of the other model fits (.mdlrk()) says the same
  X <- cbind(1, a, b)
  expect_error(.mdlrk(X, "qntreg"),
               "^qntreg: the columns of the design must be finite")
})

test_that("size arguments past one object's bound are refused in words", {
  I <- .Machine$integer.max
  # each would have been made in R or the binding first (8 to 16 GB)
  r4named(lckbox(n = I), "lckbox")
  y <- c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0)
  r4named(crstn(y, a = 0.2, h = I), "crstn")
  set.seed(1)
  cw <- data.frame(x = cumsum(rnorm(12)), y = cumsum(rnorm(12)))
  r4named(crwalk(x = cw, h = I, nsim = 9, seed = 1), "crwalk")
  r4named(fcroll(rep(1:4, 6) + 0, per = 4, h = I), "fcroll")
  r4named(etsfit(rep(1:4, 6) + 10, h = I), "etsfit")
  # within the bound the calls still run
  expect_s3_class(lckbox(n = 50, seed = 2), "lckbox")
  expect_length(crstn(y, a = 0.2, h = 3)$fc, 3L)
})

test_that("a time limit inside a resample's fit stops the call", {
  set.seed(1)
  d <- data.frame(x = rnorm(60))
  d$y <- rbinom(60, 1, stats::plogis(d$x))
  fit <- function(d) {
    Sys.sleep(0.05)
    stats::glm(y ~ x, stats::binomial, d)
  }
  br <- function(m, d) mean((d$y - stats::predict(m, d, type = "response"))^2)
  r <- tryCatch({
    setTimeLimit(elapsed = 1, transient = TRUE)
    optbs(fit, br, d, nboot = 100, seed = 2)
    "finished"
  }, error = conditionMessage)
  setTimeLimit()
  expect_match(r, "time limit")
  # the handler of the other resampling loops: the limit raised again,
  # any other error still the value of a failed step
  h <- .tlerr(NULL)
  expect_null(h(simpleError("singular fit")))
  expect_error(h(simpleError("reached elapsed time limit")), "time limit")
  expect_identical(.tlerr(identity)(simpleError("x"))$message, "x")
})

r4stops <- function(e) {
  ns <- asNamespace("crimlab")
  .Call(ns$C_clab_r_intrt, TRUE)
  on.exit(.Call(ns$C_clab_r_intrt, FALSE))
  tryCatch({
    force(e)
    FALSE
  }, interrupt = function(i) TRUE)
}

test_that("the loops of stress round 4 poll for an interrupt", {
  set.seed(1)
  inc <- matrix(runif(200), ncol = 2)
  off <- matrix(runif(100), ncol = 2)
  sq <- function(x0, id) {
    data.frame(x = x0 + c(0, 1, 1, 0), y = c(0, 0, 1, 1), id = id)
  }
  poly <- rbind(sq(0, "A"), sq(1, "B"), sq(2, "C"))
  lam <- 10 * (1 + 0.5 * sin(2 * pi * (1:24 - 0.5) / 24))
  df <- data.frame(a = rnorm(50), b = rnorm(50), c = rnorm(50))
  calls <- list(
    nordet = quote(nordet(inc, off, radius = 0.3, p = 0.7)),
    pinpl = quote(pinpl(cbind(x = c(0.5, 2.5), y = c(0.5, 0.5)),
                        poly = poly)),
    bufexp = quote(bufexp(inc, src = off, r = 0.2)),
    cortbl = quote(cortbl(df, mthd = "pearson")),
    erltr = quote(erltr(lam, mu = 2, c = ceiling(lam / 2) + 2, tgt = 0.2)),
    erlcyc = quote(erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2,
                          rules = "savg")),
    fzmode = quote(fzmode(inc[, 1], inc[, 2], r = 0.1))
  )
  for (nm in names(calls)) {
    expect_true(r4stops(eval(calls[[nm]])), info = nm)
  }
})

test_that("repeated labels are found without comparing every pair", {
  g <- c(as.character(seq_len(1e5)), "1")
  tm <- system.time(m <- r4named(fairsim(10, groups = g), "fairsim"))
  expect_match(m, "must not repeat a label")
  expect_lt(tm[["elapsed"]], 5)
  m <- r4named(tpdmc(pres = 0.4, states = c("a", "b", "a")), "tpdmc")
  expect_match(m, "each stage once")
  # distinct labels in two encodings of one text are one label, as match()
  l1 <- enc2native("café")
  expect_match(r4named(fairsim(10, groups = c(l1, "b", enc2utf8(l1))),
                       "fairsim"), "must not repeat")
})

test_that("a gzip bomb is bounded by its file whatever the manifest says", {
  skip_on_cran()
  gz <- function(r) {
    f <- tempfile()
    on.exit(unlink(f), add = TRUE)
    con <- gzfile(f, "wb")
    writeBin(r, con)
    close(con)
    readBin(f, "raw", file.size(f))
  }
  msg <- paste("odtab: `db/t` could not be read: as a table it takes more",
               "memory than a gzip file of its size can hold.")
  # 2^25 one-byte cells (some 50 kB of gzip): 17 bytes held a cell passes
  # 256 MiB, the floor of the cap, with no rows, or rows far too many
  b <- gz(c(charToRaw("a\n"), charToRaw(strrep("0\n", 2^25))))
  for (d in list(list(key = "db/t"), list(key = "db/t", rows = 1e9))) {
    tm <- system.time(m <- tryCatch(.odread(b, NULL, d, "odtab"),
                                    error = conditionMessage))
    expect_identical(m, msg)
    if (Sys.getenv("CRIMLAB_MEMCHECK") != "1") expect_lt(tm[["elapsed"]], 30)
  }
  # one endless line, and a quote never closed: held three times, refused
  b <- gz(c(charToRaw("a\n"), as.raw(rep(48L, 2^27))))
  expect_identical(tryCatch(.odread(b, NULL, list(key = "db/t"), "odtab"),
                            error = conditionMessage), msg)
  b <- gz(c(charToRaw("a\n\""), as.raw(rep(10L, 2^27))))
  expect_identical(tryCatch(.odread(b, NULL, list(key = "db/t", rows = 1e6),
                                    "odtab"), error = conditionMessage), msg)
})

test_that("honest wide tables are read, whatever their bytes a row", {
  gz <- function(r) {
    f <- tempfile()
    on.exit(unlink(f), add = TRUE)
    con <- gzfile(f, "wb")
    writeBin(r, con)
    close(con)
    readBin(f, "raw", file.size(f))
  }
  set.seed(4)
  # 3 rows of 30000 columns (some 250 kB a row), as refused in round 4
  m <- matrix(round(runif(3 * 30000), 6), 3)
  txt <- paste0(paste0("v", seq_len(30000), collapse = ","), "\n",
                paste(apply(m, 1, paste, collapse = ","), collapse = "\n"),
                "\n")
  r <- .odread(gz(charToRaw(txt)), NULL, list(key = "db/t", rows = 3),
               "odtab")
  expect_identical(dim(r), c(3L, 30000L))
  expect_identical(r$v30000, as.numeric(as.character(m[, 30000])))
  # two rows with a narrative of 1 MB
  s <- strrep("a quiet street, ", 65536)
  txt <- paste0("id,text\n1,\"", s, "\"\n2,short\n")
  r <- .odread(gz(charToRaw(txt)), NULL, list(key = "db/t", rows = 2),
               "odtab")
  expect_identical(r$text, c(s, "short"))
})

test_that("a stream reads small when the server is slow, and stops", {
  # the size of the next read: a quarter of a second at the last rate,
  # from 64 bytes to 1 MiB (readBin() waits for all it asks for)
  expect_identical(.odnext(1, 0.05), 64L)
  expect_identical(.odnext(64, 3.2), 64L)
  expect_identical(.odnext(1048576, 0.01), 1048576L)
  expect_identical(.odnext(65536, 0.25), 65536L)
  # under 1 kB a second after a minute: stopped as too slow
  expect_null(.odslow(100, 30))
  expect_null(.odslow(1e6, 120))
  expect_error(.odslow(1200, 61), class = "odslow")
})

test_that("odtab's retries do not swallow a time limit", {
  f <- tempfile()
  on.exit(unlink(c(f, paste0(f, ".out"))), add = TRUE)
  writeBin(as.raw(seq_len(3000) %% 256), f)
  u <- paste0("file://", normalizePath(f))
  o <- list(tries = 6, wait = 0)
  k <- new.env()
  k$n <- 0
  # every try fails with R's time limit: raised at once, never retried
  r <- with_mocked_bindings(
    tryCatch(.odone(u, paste0(f, ".out"), c("User-Agent" = "t"),
                    "`db/t`", "odtab", o, function(s) NULL),
             error = conditionMessage),
    .odstream = function(...) {
      k$n <- k$n + 1
      stop("reached elapsed time limit")
    },
    .package = "crimlab"
  )
  expect_identical(r, "reached elapsed time limit")
  expect_identical(k$n, 1)
})
