# ncvjn() and ncvrt() (R/ncv.R). The expected values are the formulas of
# the BJS guide to direct variance estimation (Shook-Sa, Couzens and
# Berzofsky 2015) written out by hand; the variance is svymx()'s.

files <- function() {
  hh <- data.frame(IDHH = c("h1", "h2"), YEARQ = 2022.1,
                   WGTHHCY = c(1500, 1700))
  per <- data.frame(IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p2", "p3"),
                    YEARQ = 2022.1, WGTPERCY = c(1400, 1600, 1800))
  inc <- data.frame(
    IDHH = c("h1", "h1", "h2", "h9"), IDPER = c("p1", "p1", "p3", "p9"),
    YEARQ = c("2022.1", "2022.1", "2022.1", "2022.1"),
    WGTVICCY = c(2800, 2800, 3600, 100), V4016 = c(1, 12, 998, 1),
    V4017 = c("(1) 1-5 incidents", "(2) 6 or more", "(2) 6 or more",
              "(1) 1-5 incidents"),
    V4018 = c(NA, "(1) Similar", "(1) Similar", NA),
    V4019 = c(NA, "(2) No (is a series)", "(2) No (is a series)", NA),
    V4529 = c(17, 20, 56, 1), SERIES_IWEIGHT = c(1400, 14000, 3600, 1)
  )
  list(hh = hh, per = per, inc = inc)
}

test_that("ncvjn() attaches the weights and the series count", {
  f <- files()
  j <- ncvjn(f$inc, f$per, f$hh)
  # a series of 12 counts 10 (the cap); one of an unknown number, 6
  expect_identical(j[["nser"]], c(1, 10, 6, 1))
  expect_identical(j[["wser"]], c(2800, 28000, 21600, 100))
  expect_identical(j[["wvic"]], j[["WGTVICCY"]])
  expect_identical(j[["winc"]], f$inc$SERIES_IWEIGHT)
  expect_identical(j[["wper"]], c(1400, 1400, 1800, NA))
  expect_identical(j[["whh"]], c(1500, 1500, 1700, NA))
  expect_identical(attr(j, "unmatched"), c(per = 1L, hh = 1L))
  expect_identical(ncvjn(f$inc, cap = 6)[["nser"]], c(1, 6, 6, 1))
  expect_identical(attr(ncvjn(f$inc), "unmatched"),
                   c(per = NA_integer_, hh = NA_integer_))
})

test_that("ncvjn() sums the victimisations of a person or household", {
  f <- files()
  p <- ncvjn(f$inc, f$per, f$hh, unit = "person")
  expect_identical(p[["nvic"]], c(11, 0, 6))
  expect_identical(p[["vwt"]], c(30800, 0, 21600))
  expect_identical(p[["whh"]], c(1500, 1500, 1700))
  expect_identical(p[["year"]], c(2022, 2022, 2022))
  expect_identical(attr(p, "unmatched"), c(inc = 1L, hh = 0L))
  h <- ncvjn(f$inc, hh = f$hh, unit = "household")
  expect_identical(h[["nvic"]], c(11, 6))
  expect_identical(attr(h, "unmatched"), c(inc = 1L))
})

test_that("ncvjn() refuses what it cannot join", {
  f <- files()
  expect_error(ncvjn(f$inc, unit = "person"),
               "`per` is needed for unit \"person\"")
  expect_error(ncvjn(f$inc, unit = "household"),
               "`hh` is needed for unit \"household\"")
  expect_error(ncvjn(f$inc[-4L]), "`inc` has no column WGTVICCY")
  expect_error(ncvjn(f$inc, per = 1), "`per` must be a data frame")
  expect_error(ncvjn(f$inc, cap = 5), "`cap` must be at least 6")
  expect_error(ncvjn(f$inc, unit = "street"), "`unit` must be one of")
})

# The rate and its design-based standard error of one year, by hand.
byhand <- function(s, t, codes, abroad = FALSE, dom = NULL) {
  pop <- s$pop[s$pop$WGTPERCY > 0, ]
  inc <- s$inc[s$inc$V4529 %in% codes & (abroad | s$inc$V4022 != 1), ]
  ser <- ifelse(inc$V4017 == 2, pmin(inc$V4016, 10), 1)
  key <- paste(pop$IDPER, pop$YEARQ)
  vw <- vapply(key, function(k) {
    sum((inc$WGTVICCY * ser)[paste(inc$IDPER, inc$YEARQ) == k])
  }, 0)
  u <- floor(pop$YEARQ) == t
  y <- vw[u] / pop$WGTPERCY[u]
  r <- svymx(unname(y), pop$WGTPERCY[u], as.character(pop$V2117[u]),
             as.character(pop$V2118[u]), by = dom[u])
  list(rate = 1000 * r$est$est, se = 1000 * r$est$se,
       num = 1000 * sum(vw[u]) / sum(pop$WGTPERCY[u]))
}

test_that("ncvrt() gives the rate of BJS and svymx()'s standard error", {
  s <- survey()
  r <- ncvrt(s$inc, s$pop, "violent")
  expect_named(r, c("year", "rate", "se", "lo", "hi", "cv", "nvic", "n",
                    "N", "df", "flag"))
  expect_identical(r[["year"]], c(2021, 2022))
  for (t in 1:2) {
    h <- byhand(s, 2020 + t, 1:20)
    expect_equal(r[["rate"]][[t]], h$num, tolerance = 1e-13)
    expect_equal(r[["rate"]][[t]], h$rate, tolerance = 1e-15)
    expect_equal(r[["se"]][[t]], h$se, tolerance = 1e-15)
  }
  # 2021: incidents 1, 5, 9, 14, 20, 27, 33, 40 less the property ones
  # (27, 33) and the one abroad (14), the series of 12 counting 10; 2022:
  # 49, 50, 66, 77, 90; incident 3 has an interview of weight 0
  expect_identical(r[["nvic"]], c(14, 5))
  expect_identical(r[["n"]], c(47, 48))
  expect_identical(r[["flag"]], r[["cv"]] > 30 | r[["nvic"]] <= 10)
  expect_identical(attr(r, "unmatched"), 1L)
  a <- ncvrt(s$inc, s$pop, "violent", abroad = TRUE, year = 2021)
  expect_equal(a[["rate"]], byhand(s, 2021, 1:20, TRUE)$rate,
               tolerance = 1e-15)
  g <- ncvrt(s$inc, s$pop, "violent", by = "V3018", year = 2022)
  h <- byhand(s, 2022, 1:20, dom = s$pop$V3018[s$pop$WGTPERCY > 0])
  expect_identical(g[["group"]], c("(1) Male", "(2) Female"))
  expect_equal(g[["rate"]], h$rate, tolerance = 1e-15)
  expect_equal(g[["se"]], h$se, tolerance = 1e-15)
  expect_identical(sum(g[["nvic"]]), 5)
})

test_that("ncvrt() takes the types of crime of BJS or codes", {
  s <- survey()
  r <- ncvrt(s$inc, s$pop, "smpasl", year = 2022)
  expect_equal(r[["rate"]], byhand(s, 2022, c(14, 17, 20))$rate,
               tolerance = 1e-15)
  expect_identical(ncvrt(s$inc, s$pop, c(17, 20), year = 2022)[["nvic"]], 2)
  expect_identical(ncvrt(s$inc, s$pop, "rob", year = 2021)[["nvic"]], 1)
  p <- ncvrt(s$inc, s$pop, "property")
  # households: every household of positive weight, by WGTHHCY
  expect_identical(p[["n"]], c(48, 48))
  expect_identical(p[["nvic"]], c(2, 1))
  s$pop$V3018[[2L]] <- NA
  m <- ncvrt(s$inc, s$pop, "violent", by = "V3018", year = 2021)
  expect_true("(missing)" %in% m[["group"]])
})

test_that("ncvrt() refuses what it cannot estimate", {
  s <- survey()
  expect_error(ncvrt(s$inc, s$pop, "arson"),
               "`type` must be one of \"violent\", \"rsa\"")
  expect_error(ncvrt(s$inc, s$pop, c(1, 31)),
               "`type` mixes personal (1 to 23) and property codes",
               fixed = TRUE)
  expect_error(ncvrt(s$inc, s$pop, 0), "`type` must be at least 1")
  expect_error(ncvrt(s$inc, s$pop[-4L], "violent"),
               "`pop` has no column WGTPERCY")
  expect_error(ncvrt(s$inc[-10L], s$pop), "`inc` has no column V4022")
  expect_error(ncvrt(s$inc, s$pop, by = 2), "`by` must be one piece")
  expect_error(ncvrt(s$inc, s$pop, by = "age"), "`pop` has no column age")
  expect_error(ncvrt(s$inc, s$pop, year = 1999),
               "no interview of positive weight in 1999")
  expect_error(ncvrt(s$inc, s$pop, abroad = 1), "`abroad` must be TRUE")
  expect_error(ncvrt(s$inc, s$pop, level = 2), "^ncvrt: ")
})

test_that("ncvpc() refuses an empty characteristic column name", {
  s <- survey()
  expect_error(ncvpc(s$inc, s$pop, chr = ""),
               "`inc` has no column .", fixed = TRUE)
})

# A design of 2 strata of 2 first-stage units, 2 people each, in each of
# the years given, every year the same units: weights and victimisations
# by hand.
tiny <- function(years = 2010) {
  k <- length(years)
  pop <- data.frame(
    IDPER = sprintf("p%d", seq_len(8 * k)),
    IDHH = sprintf("h%d", seq_len(8 * k)),
    YEARQ = rep(years + 0.1, each = 8),
    WGTPERCY = c(100, 200, 150, 250, 120, 180, 300, 50) *
      rep(seq_len(k), each = 8),
    WGTHHCY = 500,
    V2117 = rep(c(1, 1, 1, 1, 2, 2, 2, 2), k),
    V2118 = rep(c(1, 1, 2, 2, 1, 1, 2, 2), k),
    V3018 = rep(c("m", "f"), 4 * k)
  )
  v <- c(1, 4, 5, 7)
  inc <- data.frame(
    IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
    WGTVICCY = c(200, 500, 240, 600), V4016 = c(1, 7, 1, 1),
    V4017 = c(1, 2, 1, 1), V4018 = NA, V4019 = c(NA, 2, NA, NA),
    V4529 = c(17, 11, 5, 56), V4022 = 3, V4399 = c(1, 2, 1, 1)
  )
  for (j in seq_len(k)[-1L]) {
    u <- inc[1:3, ]
    u$IDPER <- pop$IDPER[v[1:3] + 8 * (j - 1)]
    u$IDHH <- pop$IDHH[v[1:3] + 8 * (j - 1)]
    u$YEARQ <- years[[j]] + 0.1
    u$WGTVICCY <- u$WGTVICCY * (j + 1)
    inc <- rbind(inc, u)
  }
  list(pop = pop, inc = inc)
}

# The Taylor variance of the total of z with replacement of first-stage
# units, by the formula of Williams et al. (2015, section 2.2.2).
tslv <- function(z, st, ps) {
  v <- 0
  for (h in unique(st)) {
    zh <- tapply(z[st == h], ps[st == h], sum)
    v <- v + length(zh) / (length(zh) - 1) * sum((zh - mean(zh))^2)
  }
  v
}

test_that("ncvrt() gives the Taylor variance of the guide, by hand", {
  s <- tiny()
  # violent: p1 200, p4 500 x a series of 7, p5 240; p7's theft is not
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0)
  w <- s$pop$WGTPERCY
  st <- s$pop$V2117
  ps <- s$pop$V2118
  r <- ncvrt(s$inc, s$pop, "violent")
  rr <- sum(y) / sum(w)
  z <- (y - rr * w) / sum(w)
  expect_equal(r$rate, 1000 * rr, tolerance = 1e-15)
  expect_equal(r$se, 1000 * sqrt(tslv(z, st, ps)), tolerance = 1e-14)
  expect_identical(r$nvic, 9)
  expect_identical(r$df, 2)
  t <- ncvrt(s$inc, s$pop, "violent", est = "total")
  expect_named(t, c("year", "total", "se", "lo", "hi", "cv", "nvic", "n",
                    "N", "df", "flag"))
  expect_equal(t$total, sum(y), tolerance = 1e-15)
  expect_equal(t$se, sqrt(tslv(y, st, ps)), tolerance = 1e-14)
  expect_equal(t$cv, 100 * t$se / t$total, tolerance = 1e-14)
  expect_true(t$flag)
})

test_that("ncvrt() gives the log interval by default, and Wald's", {
  s <- tiny()
  r <- ncvrt(s$inc, s$pop, "violent", level = 0.9)
  q <- qt(0.95, r$df)
  expect_equal(r$lo, r$rate * exp(-q * r$se / r$rate), tolerance = 1e-15)
  expect_equal(r$hi, r$rate * exp(q * r$se / r$rate), tolerance = 1e-15)
  w <- ncvrt(s$inc, s$pop, "violent", level = 0.9, ci = "wald")
  expect_equal(w$lo, r$rate - q * r$se, tolerance = 1e-15)
  expect_equal(w$hi, r$rate + q * r$se, tolerance = 1e-15)
  expect_lt(w$lo, 0)
  expect_gt(r$lo, 0)
  # no victimisation of the type: a rate of 0 with an interval at 0
  z <- ncvrt(s$inc, s$pop, "rsa")
  expect_identical(c(z$rate, z$se, z$lo, z$hi), c(0, 0, 0, 0))
  expect_identical(z$cv, NA_real_)
  expect_true(z$flag)
})

test_that("ncvrt() flags by cvmax and the count with series", {
  s <- tiny()
  r <- ncvrt(s$inc, s$pop, "violent")
  expect_true(ncvrt(s$inc, s$pop, "violent", cvmax = 50)$flag)
  b <- s$inc[rep(1:3, 4), ]
  b$IDPER <- s$pop$IDPER[rep(c(1, 4, 5), 4)]
  b$V4016 <- 1
  b$V4017 <- 1
  b$V4019 <- NA
  f <- ncvrt(b, s$pop, "violent", cvmax = 1000)
  expect_identical(f$nvic, 12)
  expect_false(f$flag)
  expect_true(ncvrt(b, s$pop, "violent", cvmax = f$cv - 1e-9)$flag)
  expect_false(ncvrt(b, s$pop, "violent", cvmax = f$cv)$flag)
  expect_error(ncvrt(s$inc, s$pop, cvmax = 0), "`cvmax` must be positive")
  expect_true(r$flag)
})

test_that("pooled years share their units within a Year Group", {
  s <- tiny(c(2004, 2005))
  st <- s$pop$V2117
  ps <- s$pop$V2118
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0, 600, 0, 0, 1500 * 7, 720, 0, 0, 0)
  w <- s$pop$WGTPERCY
  p <- ncvrt(s$inc, s$pop, "violent", pool = 2004:2005)
  expect_named(p, c("pool", "rate", "se", "lo", "hi", "cv", "nvic", "n",
                    "N", "df", "flag"))
  expect_identical(p$pool, "2004-2005")
  rr <- sum(y) / sum(w)
  expect_equal(p$rate, 1000 * rr, tolerance = 1e-15)
  # the same first-stage units in both years: their totals add
  z <- (y - rr * w) / sum(w)
  expect_equal(p$se, 1000 * sqrt(tslv(z, st, ps)), tolerance = 1e-14)
  expect_identical(p$df, 2)
  expect_identical(p$nvic, 18)
  # 2005 and 2006 are in different groups: independent
  s2 <- tiny(c(2005, 2006))
  y2 <- y
  t <- ncvrt(s2$inc, s2$pop, "violent", est = "total", pool = 2005:2006)
  g <- paste(c(rep(2, 8), rep(3, 8)), st)
  expect_equal(t$se, sqrt(tslv(y2, g, ps)), tolerance = 1e-14)
  one <- ncvrt(s2$inc, s2$pop, "violent", est = "total")
  expect_equal(t$se^2, sum(one$se^2), tolerance = 1e-14)
  expect_identical(t$df, 4)
  # named pools, several at once
  l <- ncvrt(s$inc, s$pop, "violent", pool = list(a = 2004, b = 2004:2005))
  expect_identical(l$pool, c("a", "b"))
  expect_equal(l$rate[[1L]], ncvrt(s$inc, s$pop, year = 2004)$rate,
               tolerance = 1e-15)
  expect_identical(ncvrt(s$inc, s$pop, pool = list(c(2004, 2006)))$pool,
                   "2004+2006")
})

test_that("pooled years outside the Year Groups are refused", {
  s <- tiny(c(2015, 2016))
  expect_error(ncvrt(s$inc, s$pop, pool = 2015:2016,
                     ygrp = c(1993, 1997, 2006, 2016)),
               paste("year 2016 is in no Year Group of `ygrp` (1993 to",
                     "2015): give `ygrp` with a group that holds it,",
                     "c(1993, 1997, 2006, 2016, Inf) for the years from",
                     "2016 on as one group"), fixed = TRUE)
  # by default the years from 2016 on are a fourth group
  expect_identical(ncvrt(s$inc, s$pop, pool = 2015:2016),
                   ncvrt(s$inc, s$pop, pool = 2015:2016,
                         ygrp = c(1993, 1997, 2006, 2016, 2026)))
  expect_error(ncvrt(s$inc, s$pop, pool = 2015:2016, ygrp = c(2016, Inf)),
               "year 2015 is in no Year Group of `ygrp` (2016 on)",
               fixed = TRUE)
  expect_error(ncvrt(s$inc, s$pop, pool = 2015:2016, ygrp = c(Inf, 2016)),
               "`ygrp` must be finite")
  g <- ncvrt(s$inc, s$pop, pool = 2015:2016,
             ygrp = c(1993, 1997, 2006, 2016, 2026))
  one <- ncvrt(s$inc, s$pop, est = "total")
  gt <- ncvrt(s$inc, s$pop, est = "total", pool = 2015:2016,
              ygrp = c(1993, 1997, 2006, 2016, 2026))
  expect_equal(gt$se^2, sum(one$se^2), tolerance = 1e-14)
  expect_identical(nrow(g), 1L)
  # a single year needs no Year Group
  expect_identical(nrow(ncvrt(s$inc, s$pop, year = 2016)), 1L)
  expect_error(ncvrt(s$inc, s$pop, year = 2015, pool = 2015),
               "`year` and `pool` cannot both be given")
  expect_error(ncvrt(s$inc, s$pop, pool = 2015:2016, ygrp = 2000),
               "`ygrp` must be two or more increasing years")
  expect_error(ncvrt(s$inc, s$pop, pool = 1990:1991),
               "no interview of positive weight in 1990-1991")
})

test_that("BRR gives Taylor's variance of a total, and by hand", {
  s <- tiny()
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0)
  w <- s$pop$WGTPERCY
  t0 <- ncvrt(s$inc, s$pop, "violent", est = "total")
  for (k in c(0, 0.3, 0.5)) {
    b <- ncvrt(s$inc, s$pop, "violent", est = "total", var = "brr", fay = k)
    expect_equal(b$se, t0$se, tolerance = 1e-14)
    expect_identical(b$total, t0$total)
  }
  # two strata: half-samples of Sylvester's matrix of order 4, columns 2
  # and 3: (+, +), (-, +), (+, -), (-, -); + takes the first unit
  a <- rbind(c(1, 1), c(-1, 1), c(1, -1), c(-1, -1))
  psu <- (s$pop$V2117 - 1) * 2 + s$pop$V2118
  k <- 0.5
  rate <- function(f) sum(f[psu] * y) / sum(f[psu] * w)
  fk <- function(x) if (x > 0) c(2 - k, k) else c(k, 2 - k)
  rg <- apply(a, 1L, function(r) rate(c(fk(r[[1L]]), fk(r[[2L]]))))
  b <- ncvrt(s$inc, s$pop, "violent", var = "brr", fay = k)
  expect_equal(b$se, 1000 * sqrt(sum((rg - sum(y) / sum(w))^2) /
                                   (4 * (1 - k)^2)), tolerance = 1e-14)
  expect_equal(b$cv, 100 * b$se / b$rate, tolerance = 1e-14)
  r <- ncvrt(s$inc, s$pop, "violent")
  expect_equal(b$se, r$se, tolerance = 0.2)
  expect_error(ncvrt(s$inc, s$pop, var = "brr", fay = 1),
               "`fay` must be below 1")
  p3 <- s$pop
  p3$V2118[[2L]] <- 3
  expect_error(ncvrt(s$inc, p3, var = "brr"),
               paste("`var = \"brr\"` needs two first-stage units in every",
                     "stratum: stratum 1 has 3; `var = \"jkn\"` takes any",
                     "number from two"), fixed = TRUE)
})

test_that("a stratum of one first-stage unit is refused", {
  s <- tiny()
  s$pop$V2118[s$pop$V2117 == 2] <- 1
  expect_error(ncvrt(s$inc, s$pop), "^ncvrt: a stratum has one first-stage")
})

test_that("ncvpc() gives the guide's percentage, by hand", {
  s <- tiny()
  # violent: p1 200 (reported), p4 3500 (not), p5 240 (reported)
  a <- c(200, 0, 0, 0, 240, 0, 0, 0)
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0)
  st <- s$pop$V2117
  ps <- s$pop$V2118
  p <- ncvpc(s$inc, s$pop, "V4399", 1)
  expect_named(p, c("year", "pc", "se", "lo", "hi", "cv", "rse", "nvic",
                    "df", "flag", "zero"))
  pp <- sum(a) / sum(y)
  z <- (a - pp * y) / sum(y)
  se <- 100 * sqrt(tslv(z, st, ps))
  expect_equal(p$pc, 100 * pp, tolerance = 1e-14)
  expect_equal(p$se, se, tolerance = 1e-13)
  # the logit interval and the RSE of log(P) of Williams et al.
  q <- qt(0.975, 2)
  lz <- log(pp / (1 - pp))
  sz <- (se / 100) / (pp * (1 - pp))
  expect_equal(p$lo, 100 * exp(lz - q * sz) / (1 + exp(lz - q * sz)),
               tolerance = 1e-13)
  expect_equal(p$hi, 100 * exp(lz + q * sz) / (1 + exp(lz + q * sz)),
               tolerance = 1e-13)
  expect_equal(p$rse, 100 * se / (100 * pp * abs(log(pp))), tolerance = 1e-13)
  expect_identical(p$nvic, 9)
  expect_true(p$flag)
  # above 50: the RSE of log(100 - P)
  n <- ncvpc(s$inc, s$pop, "V4399", 2)
  expect_equal(n$pc, 100 - p$pc, tolerance = 1e-14)
  expect_equal(n$rse, 100 * n$se / ((100 - n$pc) * abs(log(1 - n$pc / 100))),
               tolerance = 1e-14)
})

test_that("ncvpc() gives points at 0 and 100 and NaN without cases", {
  s <- tiny()
  z <- ncvpc(s$inc, s$pop, "V4399", 9)
  expect_identical(c(z$pc, z$se, z$lo, z$hi), c(0, 0, 0, 0))
  expect_identical(z$rse, NaN)
  # 0 of 9 victimisations (a series of 7 and two more): flagged by the
  # count, and marked as rounding to zero
  expect_identical(z$nvic, 9)
  expect_true(z$flag)
  expect_true(z$zero)
  h <- ncvpc(s$inc, s$pop, "V4399", 1:2)
  expect_identical(c(h$pc, h$lo, h$hi), c(100, 100, 100))
  expect_true(h$flag)
  # by sex: robbery (p5, a man) in one group only; the other group has
  # no percentage, a row of NaN
  g <- ncvpc(s$inc, s$pop, "V4399", 1, by = "V3018")
  expect_identical(g$group, c("f", "m"))
  e <- ncvpc(s$inc, s$pop, "V4399", 1, type = "robbery", by = "V3018")
  expect_identical(e$group, c("f", "m"))
  expect_identical(is.nan(e$pc), c(TRUE, FALSE))
  expect_identical(e$nvic, c(0, 1))
  expect_true(all(e$flag))
  expect_identical(e$pc[[2L]], 100)
  expect_error(ncvpc(s$inc, s$pop, "V9999"), "`inc` has no column V9999")
  expect_error(ncvpc(s$inc, s$pop, 1), "`chr` must be one piece of text")
})

test_that("ncvpc() by BRR is near Taylor's, NaN where a half-sample is empty", {
  s <- tiny()
  t <- ncvpc(s$inc, s$pop, "V4399", 1)
  b <- ncvpc(s$inc, s$pop, "V4399", 1, var = "brr", fay = 0.5)
  expect_equal(b$pc, t$pc, tolerance = testthat_tolerance())
  expect_equal(b$se, t$se, tolerance = 0.3)
  e <- ncvpc(s$inc, s$pop, "V4399", 1, type = "robbery", var = "brr")
  expect_identical(e$se, NaN)
})

test_that("ncvdf() takes the covariance of years of one Year Group", {
  s <- tiny(c(2004, 2005))
  st <- s$pop$V2117
  ps <- s$pop$V2118
  w <- s$pop$WGTPERCY
  y <- c(200, 0, 0, 3500, 240, 0, 0, 0, 600, 0, 0, 1500 * 7, 720, 0, 0, 0)
  d <- ncvdf(s$inc, s$pop, 2004, 2005)
  expect_named(d, c("a", "b", "ea", "sea", "eb", "seb", "diff", "se", "z",
                    "p"))
  i <- rep(1:2, each = 8)
  za <- ifelse(i == 1, (y - sum(y[i == 1]) / sum(w[i == 1]) * w) /
                 sum(w[i == 1]), 0)
  zb <- ifelse(i == 2, (y - sum(y[i == 2]) / sum(w[i == 2]) * w) /
                 sum(w[i == 2]), 0)
  se <- 1000 * sqrt(tslv(za - zb, st, ps))
  expect_equal(d$se, se, tolerance = 1e-13)
  expect_equal(d$diff, d$ea - d$eb, tolerance = 1e-13)
  expect_equal(d$z, abs(d$diff) / se, tolerance = 1e-13)
  expect_equal(d$p, 2 * pnorm(-d$z), tolerance = 1e-13)
  # not the independent variance: the years share their units
  expect_false(isTRUE(all.equal(d$se^2, d$sea^2 + d$seb^2)))
  r <- ncvrt(s$inc, s$pop)
  expect_equal(c(d$ea, d$eb), r$rate, tolerance = 1e-14)
  expect_equal(c(d$sea, d$seb), r$se, tolerance = 1e-14)
  # different groups: independent
  s2 <- tiny(c(2005, 2006))
  t <- ncvdf(s2$inc, s2$pop, 2005, 2006, est = "total")
  expect_equal(t$se^2, t$sea^2 + t$seb^2, tolerance = 1e-14)
})

test_that("ncvdf() compares two groups and every group", {
  s <- tiny(c(2004, 2005))
  g <- ncvdf(s$inc, s$pop, 2004, 2004, by = "V3018", grp = c("m", "f"))
  v <- svymx(c(200, 0, 0, 3500, 240, 0, 0, 0) / s$pop$WGTPERCY[1:8],
             s$pop$WGTPERCY[1:8], s$pop$V2117[1:8], s$pop$V2118[1:8],
             by = s$pop$V3018[1:8], ref = "f")
  expect_equal(g$diff, 1000 * v$cmp$diff, tolerance = 1e-14)
  expect_equal(g$se, 1000 * v$cmp$se, tolerance = 1e-14)
  a <- ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018")
  expect_identical(a$ga, c("f", "m"))
  expect_identical(a$gb, c("f", "m"))
  expect_identical(ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018",
                         grp = "m")$diff, a$diff[[2L]])
  expect_error(ncvdf(s$inc, s$pop, 2004, 2004),
               "`a` and `b` share years of the same group")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2005, grp = "m"),
               "`grp` needs `by`")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018",
                     grp = c("m", "f", "x")),
               "`grp` must be one or two groups")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2005, by = "V3018", grp = "x"),
               "group x has no interview of positive weight in 2004")
  expect_error(ncvdf(s$inc, s$pop, 2004, 2016, ygrp = c(1993, 2016)),
               "year 2016 is in no Year Group")
  expect_error(ncvdf(s$inc, s$pop, 2004.5, 2005), "`a` must be a whole")
})

test_that("ncvgvf() reproduces the examples of the GVF guide", {
  # example 1: total violent victimisations, 2012
  e1 <- ncvgvf(6842593, a = -0.00025343, b = 6439, c = 3.704)
  expect_equal(round(e1$se, 3), 313834.091)
  # example 2: 2011 against 2012, rho 0.11
  e2 <- ncvgvf(c(5812523, 6842593), a = c(-0.00060211, -0.00025343),
               b = c(2439, 6439), c = c(9.511, 3.704), test = TRUE,
               rho = 0.11)
  expect_equal(round(e2$sea, 3), 356534.327)
  expect_equal(round(e2$z, 3), 2.298)
  # example 3: household burglaries, 2010 to 2012 pooled, rho 0.14
  e3 <- ncvgvf(10554559, a = list(c(-0.00020353, -0.00028723, -0.00020722)),
               b = list(c(2450, 4182, 2345)), c = list(c(2.035, 2.809, 2.116)),
               rhoy = 0.14)
  expect_equal(signif(e3$a, 5), -0.000095649)
  expect_equal(round(e3$b, 2), 3690.54)
  expect_equal(round(e3$c, 8), 1.65199157)
  expect_equal(round(e3$se, 2), 291449.33)
  expect_equal(round(e3$se / 3, 2), 97149.78)
  # examples 5 and 6: property crimes by household income, 2012
  e5 <- ncvgvf(c(25.5, 51.5), 19751046, b = 2810, c = 2.057, est = "pc")
  expect_equal(round(e5$se, 3), c(0.752, 0.916))
  # example 7: violent victimisations reported to police, 2010 to 2012
  e7 <- ncvgvf(43.6, 6931634, b = list(c(1384, 2439, 6439)),
               c = list(c(13.696, 9.511, 3.704)), rhoy = 0.11, est = "pc")
  expect_equal(round(e7$b, 2), 4047.79)
  expect_equal(round(e7$c, 3), 6.129)
  expect_equal(round(e7$se, 2), 1.93)
  # example 8: males, the domain parameters
  e8 <- ncvgvf(41.5, 3770672, b = list(c(1960, 2309, 3893)),
               c = list(c(17.278, 12.916, 8.530)), rhoy = 0.11, est = "pc")
  expect_equal(round(e8$b, 3), 3219.456)
  expect_equal(round(e8$c, 3), 8.819)
  expect_equal(round(e8$se, 2), 2.53)
  # examples 9 and 10: simple and aggravated assault, 2012
  # (the guide adds the two terms rounded, 0.438 + 0.485 and 0.0931 +
  # 0.0503, and prints 0.961 and 0.378 where they are 0.9619 and 0.3786;
  # its z of 14.0 divides by the rounded 1.03, 13.9 unrounded)
  e9 <- ncvgvf(c(18.2, 3.80), 261996322, b = 6439, c = 3.704, est = "rate")
  expect_equal(round(e9$se, 2), c(0.96, 0.38))
  e10 <- ncvgvf(c(18.2, 3.80), 261996322, b = 6439, c = 3.704, est = "rate",
                test = TRUE)
  expect_equal(round(e10$z), 14, tolerance = testthat_tolerance())
  # examples 11 and 12: property crimes reported to police, 2010 to 2012
  e11 <- ncvgvf(50.9, 371844199, b = list(c(2450, 4182, 2345)),
                c = list(c(2.035, 2.809, 2.116)), rhoy = 0.47, est = "rate")
  expect_equal(round(e11$b), 5336, tolerance = testthat_tolerance())
  expect_equal(round(e11$c, 2), 2.39)
  expect_equal(round(e11$se, 2), 1.34)
  e12 <- ncvgvf(c(36.0, 53.1), c(68462070, 85397321),
                b = list(c(3297, 2981, 2810)), c = list(c(1.687, 3.852, 2.057)),
                rhoy = 0.47, est = "rate")
  expect_equal(round(e12$b), c(5402, 5402), tolerance = testthat_tolerance())
  expect_equal(round(e12$c, 2), c(2.61, 2.61))
  expect_equal(round(e12$se, 2), c(2.12, 2.42))
  z12 <- ncvgvf(c(36.0, 53.1), c(68462070, 85397321),
                b = list(c(3297, 2981, 2810)), c = list(c(1.687, 3.852, 2.057)),
                rhoy = 0.47, est = "rate", test = TRUE)
  # (5.31 in the guide, which divides by the rounded 3.22)
  expect_equal(round(z12$z, 1), 5.3)
})

test_that("ncvgvf() gives the bulletin's interval and the log one", {
  # a standard error of 1.52 around 23.3 (Criminal Victimization, 2024)
  b <- 1.52^2 / (23.3 * (1000 - 23.3))
  r <- ncvgvf(23.3, 1, b = b, c = 0, est = "rate", ci = "wald")
  expect_equal(r$se, 1.52, tolerance = 1e-15)
  expect_equal(r$lo, 23.3 - qnorm(0.975) * 1.52, tolerance = 1e-15)
  expect_equal(round(r$hi, 2), 26.28)
  l <- ncvgvf(23.3, 1, b = b, c = 0, est = "rate")
  expect_equal(l$lo, 23.3 * exp(-qnorm(0.975) * 1.52 / 23.3),
               tolerance = 1e-15)
  p <- ncvgvf(c(0, 100, 30), 1e6, b = 2810, c = 2.057, est = "pc")
  expect_identical(c(p$lo[1:2], p$hi[1:2]), c(0, 100, 0, 100))
  expect_identical(p$cv[[1L]], NA_real_)
  expect_identical(ncvgvf(4e9, a = -1, b = 1, c = 1)$se, NaN)
})

test_that("ncvgvf() refuses what it cannot compute", {
  expect_error(ncvgvf(1, b = 1), "`b` and `c` must be given")
  expect_error(ncvgvf(1, b = 1, c = 1, est = "pc"),
               "`n` is needed for est = \"pc\"")
  expect_error(ncvgvf(101, 10, b = 1, c = 1, est = "pc"),
               "`x` must be at most 100 for est = \"pc\"")
  expect_error(ncvgvf(1:3, b = 1:2, c = 1), "`b` must have one value per")
  expect_error(ncvgvf(1, b = list(1:2), c = list(1:3)),
               "`a`, `b` and `c` must give an estimate one number of years")
  expect_error(ncvgvf(1:3, b = 1, c = 1, test = TRUE),
               "`test = TRUE` compares two estimates")
  expect_error(ncvgvf(1, b = 1, c = 1, rhoy = 2), "`rhoy` must be between")
  expect_error(ncvgvf(1, b = 1, c = 1, level = 1),
               "`level` must be strictly between 0 and 1")
  expect_error(ncvgvf(-1, b = 1, c = 1), "`x` must be at least 0")
})

test_that("ncvplt() draws the trend and the comparison it returns", {
  s <- tiny(c(2004, 2005))
  r <- ncvrt(s$inc, s$pop, by = "V3018")
  k <- keeps(ncvplt(r))
  expect_false(k$visible)
  expect_true(k$par)
  expect_named(k$value, c("x", "series", "y", "lo", "hi", "flag"))
  expect_identical(k$value$y, r$rate)
  expect_identical(k$value$flag, r$flag)
  p <- drw(ncvplt(ncvpc(s$inc, s$pop, "V4399", 1, pool = list(2004:2005))))
  expect_identical(p$x, "2004-2005")
  b <- ncvrt(s$inc, s$pop, by = "V3018", var = "brr")
  c2 <- drw(ncvplt(r, b, type = "cmp"))
  expect_identical(c2$x, r$cv)
  expect_identical(c2$y, b$cv)
  d1 <- ncvdf(s$inc, s$pop, 2004, 2005)
  g1 <- ncvgvf(c(d1$ea, d1$eb), b = 3000, c = 3, test = TRUE)
  expect_identical(drw(ncvplt(g1, d1, type = "cmp"))$y, d1$p)
  expect_error(drw(ncvplt(r, type = "cmp")), "`y` is needed")
  expect_error(drw(ncvplt(r, r[1, ], type = "cmp")),
               "`y` must be a result with the rows of `x`")
  expect_error(drw(ncvplt(g1)), "`x` must be a result of ncvrt(), ncvpc() or",
               fixed = TRUE)
  expect_error(drw(ncvplt(1, type = "cmp")), "`x` must be a result")
})

# Prevalence (Berg and Tapp 2024; Berzofsky, Zimmer and Krebs 2024) and
# incidents. The files are built from the examples of NCJ 308745.
pvp <- function(id, q, w, st = 1, ps = 1) {
  data.frame(IDPER = id, IDHH = id, YEARQ = 2021 + q / 10, WGTPERCY = w,
             WGTHHCY = w, V2117 = st, V2118 = ps)
}
pvi <- function(id, q, wv, toc, n16 = 1, ser = 1) {
  data.frame(IDPER = id, IDHH = id, YEARQ = 2021 + q / 10, WGTVICCY = wv,
             V4016 = n16, V4017 = ser, V4018 = NA, V4019 = NA, V4529 = toc,
             V4022 = 3)
}
# 308745, tables 1 and 2 (section 1.3.1.1): five victims interviewed
# twice, WGTVICCY twice WGTPERCY; four non-victims.
ideal <- function() {
  pop <- rbind(pvp("p1", c(2, 4), 1570, 1, 1), pvp("p2", c(1, 3), 1545, 1, 2),
               pvp("p3", c(2, 4), 1780, 2, 1), pvp("p4", c(2, 4), 1668, 2, 2),
               pvp("p5", c(1, 3), 1615, 1, 1),
               pvp(rep(paste0("n", 1:4), each = 2), rep(c(1, 3), 4), 1000,
                   rep(1:2, each = 4), rep(1:2, 4)))
  inc <- rbind(pvi("p1", 2, 3140, 5), pvi("p1", 4, 3140, 11),
               pvi("p2", 1, 3090, 1), pvi("p3", 4, 3560, 17),
               pvi("p4", 2, 3336, 17), pvi("p4", 2, 3336, 11),
               pvi("p5", 1, 3230, 5))
  list(pop = pop, inc = inc)
}

test_that("prevalence: OVAM and the old method agree in the ideal case", {
  f <- ideal()
  # table 3, ideal: 22,832 victimisations, 16,356 victims by both
  expect_equal(ncvrt(f$inc, f$pop, est = "total")$total, 22832,
      tolerance = testthat_tolerance())
  o <- ncvrt(f$inc, f$pop, est = "prev", prev = "old")
  v <- ncvrt(f$inc, f$pop, est = "prev")
  expect_named(v, c("year", "prev", "se", "lo", "hi", "cv", "rse", "vict",
                    "sev", "nvic", "n", "N", "df", "flag"))
  expect_equal(o$vict, 16356, tolerance = 1e-14)
  expect_equal(v$vict, 16356, tolerance = 1e-14)
  expect_equal(v$prev, 100 * 16356 / (16356 + 8000), tolerance = 1e-14)
  expect_identical(v$nvic, 5)
  # the variance: svymx() of the indicator with the weights, by hand
  pv <- as.numeric(f$pop$IDPER %in% paste0("p", 1:5))
  r <- svymx(pv, f$pop$WGTPERCY, as.character(f$pop$V2117),
             as.character(f$pop$V2118))
  expect_equal(v$se, 100 * r$est$se, tolerance = 1e-14)
})

test_that("prevalence: one interview in the year, the methods differ", {
  f <- ideal()
  pop <- f$pop[!(f$pop$IDPER == "p2" & f$pop$YEARQ == 2021.3), ]
  # table 3, one interview: 14,811 victims by the old method
  o <- ncvrt(f$inc, pop, est = "prev", prev = "old")
  expect_equal(o$vict, 14811, tolerance = 1e-14)
  # OVAM: p2 starts at 3090 / 2 on its one interview; the persons with
  # one victimisation (p2, p3, p5) have WGTVICCY 3090 + 3560 + 3230 and
  # initial weights 1545 + 2 * 1780 + 2 * 1615, so every victim is scaled
  # by f1 and the non-victims by f2
  f1 <- (3090 + 3560 + 3230) / (1545 + 2 * 1780 + 2 * 1615)
  vic <- f1 * (2 * 1570 + 1545 + 2 * 1780 + 2 * 1668 + 2 * 1615)
  tot <- 14811 + 8000
  f2 <- (tot - vic) / 8000
  v <- ncvrt(f$inc, pop, est = "prev")
  expect_equal(v$vict, vic, tolerance = 1e-14)
  expect_equal(v$prev, 100 * vic / tot, tolerance = 1e-14)
  pw <- ifelse(grepl("^p", pop$IDPER), pop$WGTPERCY * f1, pop$WGTPERCY * f2)
  pw <- ifelse(pop$IDPER == "p2", 1545 * f1, pw)
  pw <- ifelse(pop$IDPER %in% c("p1", "p4"), pop$WGTPERCY * f1, pw)
  expect_equal(sum(pw), tot, tolerance = 1e-14)
  r <- svymx(as.numeric(grepl("^p", pop$IDPER)), pw,
             as.character(pop$V2117), as.character(pop$V2118))
  expect_equal(v$se, 100 * r$est$se, tolerance = 1e-13)
  # a series of 6 makes p2 a victim of six: out of f1's persons
  inc <- f$inc
  inc[inc$IDPER == "p2", c("V4016", "V4017")] <- c(6, 2)
  g1 <- (3560 + 3230) / (2 * 1780 + 2 * 1615)
  w <- ncvrt(inc, pop, est = "prev")
  expect_equal(w$vict, g1 * (vic / f1), tolerance = 1e-14)
  # a person seen three times in a year is refused
  expect_error(ncvrt(f$inc, rbind(f$pop, pvp("p1", 1, 1570)), est = "prev"),
               "1 person has more than two interviews in 2021")
})

test_that("prevalence: OVAM reproduces the 2021 steps of NCJ 308745", {
  # section 5.2: the sums of tables 13 to 16 carried by a few persons. A,
  # one interview, B two, one victimisation each: WGTVICCY 1,242,460 and
  # 1,331,606 give the sums 2,574,066 (WGTVICCY) and 1,952,836
  # (PREV_WGT0); C, two victimisations in one interview, 373,160.
  nw <- 276453869 / 4
  pop <- rbind(pvp("A", 1, 600000, 1, 1), pvp("B", c(1, 3), 845406.5, 1, 2),
               pvp("C", 2, 443890, 2, 1),
               pvp(paste0("N", 1:4), 1, nw, c(1, 1, 2, 2), c(1, 2, 1, 2)))
  inc <- rbind(pvi("A", 1, 1242460, 17), pvi("B", 1, 1331606, 17),
               pvi("C", 2, 746320, 17), pvi("C", 2, 746320, 11))
  o <- ncvrt(inc, pop, est = "prev", prev = "old")
  v <- ncvrt(inc, pop, est = "prev")
  expect_equal(o$vict, 2734703, tolerance = 1e-14)
  expect_equal(round(o$prev, 2), 0.98)
  f1 <- 2574066 / 1952836
  expect_equal(round(f1, 5), 1.31812)
  expect_equal(v$vict, 2574066 + 373160 * f1, tolerance = 1e-14)
  # the report prints 3,065,934 victims
  expect_equal(round(v$vict), 3065934, tolerance = testthat_tolerance())
  expect_equal(round((279188572 - v$vict) / 276453869, 5), 0.9988)
  expect_equal(round(v$prev, 2), 1.10)
})

test_that("prevalence: OIAM reproduces the 2021 steps of NCJ 308745", {
  # section 5.3: the weights of the response groups and of the times in
  # sample (table 17) shared out in proportion, one person per group and
  # time
  vg <- c(g1 = 387251, g3 = 90625, g4 = 880980, g5 = 813437, g7 = 562411)
  ng <- c(g2 = 55477263, g6 = 172580175, g8 = 48396432)
  vt <- c(1183583, 728396, 280533, 164694, 167879, 139632, 69986)
  pt <- c(83344585, 62440858, 36706316, 30119546, 28420237, 22560763,
          15596267)
  nt <- pt - vt
  pop <- NULL
  inc <- NULL
  k <- 0
  for (g in c(names(vg), names(ng))) {
    for (t in 1:7) {
      k <- k + 1
      id <- paste0(g, "t", t)
      w <- if (g %in% names(vg)) vg[[g]] * vt[[t]] / sum(vt) else
        ng[[g]] * nt[[t]] / sum(nt)
      q <- switch(g, g1 = , g2 = 1, g7 = , g8 = 3, c(1, 3))
      p <- pvp(id, q, w / length(q), k %% 2 + 1, (k %/% 2) %% 2 + 1)
      p$TIS <- t
      pop <- rbind(pop, p)
      iq <- switch(g, g1 = 1, g3 = c(1, 3), g4 = 1, g5 = 3, g7 = 3, NULL)
      for (h in iq) inc <- rbind(inc, pvi(id, h, 1, 17))
    }
  }
  expect_error(ncvrt(inc, pop, est = "prev", prev = "oiam"),
               "`tis` must name the time-in-sample column")
  v <- ncvrt(inc, pop, est = "prev", prev = "oiam", tis = "TIS")
  o <- ncvrt(inc, pop, est = "prev", prev = "old")
  # the groups sum to 2,734,704, table 17 to the 2,734,703 printed
  t1 <- sum(vg)
  expect_equal(o$vict, t1, tolerance = 1e-14)
  p2 <- 813437 / (813437 + 172580175)
  p8 <- 880980 / (880980 + 172580175)
  oi <- (t1 + p2 * 55477263 + p8 * 48396432) / t1
  expect_equal(oi, 1.1851, tolerance = 1e-4)
  vt <- vt * t1 / sum(vt)
  r <- vt * oi / (nt + vt * oi)
  bf <- mean(r[2:7]) / r[[1L]]
  expect_equal(round(bf, 3), 0.486)
  vic <- oi * (sum(vt[2:7]) + bf * vt[[1L]])
  expect_equal(v$vict, vic, tolerance = 1e-10)
  expect_equal(round(vic / 1e3), 2520, tolerance = testthat_tolerance())
  expect_equal(round(v$prev, 2), 0.90)
  expect_equal(round((sum(pt) - vic) / sum(nt), 4), 1.0008)
})

test_that("prevalence: the old method of tables 9 to 11 of NCJ 308745", {
  # section 5.1: the incidents of table 9 (a WGTSERIES above 1 a series),
  # violent ones coded 17, others 21; the interviews of table 11
  id <- c(4, 4, 5, 5, 6, 6, 7, 8, 8, 99, 99, 100, 101, 101, 102, 102, 198,
          198, 199, 199, 200, 200, 201, 530, 530, 531, 531, 532, 532, 533,
          533, 933, 933, 944, 945, 946, 946, 1099, 1099, 1100, 1100, 1101,
          1101)
  qq <- c(1, 3, 2, 4, 1, 3, 4, 1, 3, 2, 4, 4, 1, 3, 1, 3, 2, 4, 1, 3, 1, 3,
          1, 2, 4, 2, 4, 1, 3, 2, 4, 1, 3, 1, 3, 2, 4, 1, 3, 2, 4, 2, 4)
  w <- c(1601.3, 1601.3, 876.2, 876.2, 965.7, 965.7, 1387.4, 1401.1, 1401.1,
         1202.8, 1202.8, 1532.7, 589.2, 589.2, 1687.3, 1687.3, 999.4, 999.4,
         962.8, 962.8, 1234.5, 1234.5, 987.6, 521.2, 521.2, 1895.1, 1895.1,
         1591.8, 1591.8, 753.6, 753.6, 963.2, 963.2, 1345.3, 741.8, 852.3,
         852.3, 1099.1, 1099.1, 344.3, 344.3, 1206.9, 1206.9)
  pop <- pvp(paste0("P", id), qq, w, rep(1:2, length.out = 43),
             rep(c(1, 1, 2, 2), length.out = 43))
  ti <- data.frame(
    id = c(5, 5, 5, 100, 100, 100, 100, 199, 199, 199, 531, 531, 531, 531,
           531, 944, 944, 1100, 1100, 1100, 1100),
    q = c(2, 2, 4, 4, 4, 4, 4, 1, 1, 3, 2, 2, 4, 4, 4, 1, 1, 2, 2, 4, 4),
    vio = c(1, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0),
    ws = c(2, 1, 1, 3, 1, 1, 2, 2, 1, 2, 2, 3, 2, 1, 1, 1, 2, 1, 2, 2, 1))
  inc <- pvi(paste0("P", ti$id), ti$q, 1, ifelse(ti$vio == 1, 17, 21),
             ti$ws, ifelse(ti$ws > 1, 2, 1))
  o <- ncvrt(inc, pop, est = "prev", prev = "old", type = "personal")
  v <- ncvrt(inc, pop, est = "prev", prev = "old")
  # table 11: VICTIMY is 1 for persons 5, 100, 199 and 531 only
  vy <- 2 * 876.2 + 1532.7 + 2 * 962.8 + 2 * 1895.1
  expect_equal(v$vict, vy, tolerance = 1e-14)
  expect_equal(v$prev, 100 * vy / sum(w), tolerance = 1e-14)
  expect_identical(v$nvic, 4)
  # with personal theft, persons 944 and 1100 are victims too
  expect_equal(o$vict, vy + 1345.3 + 2 * 344.3, tolerance = 1e-14)
  # table 10: VICTIMQ, the series-adjusted violent victimisations
  r <- ncvrt(inc, pop, est = "total")
  expect_equal(r$total, 3 + 1 + 2 + 3 + 1, tolerance = testthat_tolerance())
})

test_that("prevalence: pools, domains, replication and the test", {
  f <- ideal()
  pop <- rbind(f$pop, transform(f$pop, YEARQ = YEARQ + 1))
  pop$SEX <- rep(1:2, length.out = nrow(pop))
  inc <- rbind(f$inc, transform(f$inc[1:3, ], YEARQ = YEARQ + 1))
  a <- ncvrt(inc, pop, est = "prev", year = 2021)
  b <- ncvrt(inc, pop, est = "prev", year = 2022)
  p <- ncvrt(inc, pop, est = "prev", pool = 2021:2022,
             ygrp = c(2016, 2026))
  expect_equal(p$vict, a$vict + b$vict, tolerance = 1e-14)
  expect_equal(p$prev, 100 * p$vict / sum(pop$WGTPERCY), tolerance = 1e-14)
  g <- ncvrt(inc, pop, est = "prev", by = "SEX", year = 2021)
  expect_equal(sum(g$vict), a$vict, tolerance = 1e-14)
  # replication with the old method: the ratio of the weighted indicator
  # to the weights, replicated as for a percentage
  s <- pop$YEARQ < 2022
  o <- ncvrt(inc, pop, est = "prev", prev = "old", year = 2021,
             var = "brr", fay = 0.5)
  vi <- as.numeric(grepl("^p", pop$IDPER[s]))
  se <- .ncvbrr(pop$WGTPERCY[s] * vi, pop$WGTPERCY[s], NULL, "all",
                          o$prev / 100, as.character(pop$V2117[s]),
                          as.character(pop$V2118[s]), 0.5, "x")
  expect_equal(o$se, 100 * se, tolerance = 1e-13)
  d <- ncvdf(inc, pop, 2021, 2022, est = "prev", ygrp = c(2016, 2026))
  expect_equal(d$ea, a$prev, tolerance = 1e-14)
  expect_equal(d$eb, b$prev, tolerance = 1e-14)
  expect_equal(d$diff, a$prev - b$prev, tolerance = 1e-13)
  expect_equal(d$z, abs(d$diff) / d$se, tolerance = 1e-14)
  w <- ncvrt(inc, pop, est = "prev", year = 2021, ci = "wald")
  q <- stats::qt(0.975, w$df)
  expect_equal(c(w$lo, w$hi), w$prev + c(-1, 1) * q * w$se,
               tolerance = 1e-14)
})

test_that("incidents: the incident weight of NCJ 251442", {
  f <- ideal()
  inc <- f$inc
  expect_error(ncvrt(inc, f$pop, est = "incident"),
               "no column SERIES_IWEIGHT, the incident weight of a personal")
  # two victims in p4's two incidents: half the weight each
  inc$SERIES_IWEIGHT <- inc$WGTVICCY / c(1, 1, 1, 1, 2, 2, 1)
  r <- ncvrt(inc, f$pop, est = "incident")
  expect_named(r, c("year", "incident", "se", "lo", "hi", "cv", "nvic", "n",
                    "N", "df", "flag"))
  expect_equal(r$incident, 22832 - 3336, tolerance = 1e-15)
  # a property crime without the column takes the series weight
  h <- rbind(f$inc[1:2, ], pvi("p3", 4, 4000, 56, 12, 2))
  h$V4018 <- NA
  t <- ncvrt(h, f$pop, "property", est = "incident")
  expect_equal(t$incident, 40000, tolerance = 1e-15)
  inc$V4399 <- c(1, 2, 1, 1, 1, 2, 2)
  p <- ncvpc(inc, f$pop, "V4399", est = "incident")
  expect_equal(p$pc, 100 * (3140 + 3090 + 3560 + 1668) / (22832 - 3336),
               tolerance = 1e-14)
})

test_that("ncvgvf() holds the published parameters and correlations", {
  g <- ncvgvf(table = TRUE)
  expect_identical(nrow(g$par), 88L)
  expect_identical(sort(unique(g$par$year)), as.numeric(1993:2014))
  expect_true(all(table(g$par$year) == 4L))
  expect_true(all(g$par$a < 0))
  neg <- g$par[g$par$b < 0, c("year", "set", "b")]
  expect_identical(neg$year, c(1997, 2000, 2001, 2003))
  expect_identical(neg$b, c(-526, -1921, -793, -197))
  expect_identical(g$par$a[g$par$year == 2013 & g$par$set == "pdom"],
                   -0.001118)
  expect_identical(g$par$b[g$par$year == 2008 & g$par$set == "pdom"], 5025)
  expect_identical(dim(g$rho), c(42L, 25L))
  expect_identical(g$rho[g$rho$crime == "burglary", "2011-2012"], 0.14)
  expect_identical(g$rho[g$rho$crime == "violent", "2014-2015"], 0.101)
  expect_identical(g$rho[g$rho$crime == "pta", "2013-2015"], 0)
  # examples 1, 2 and 3 of the guide from the tables
  expect_equal(ncvgvf(6842593, year = 2012, set = "person")$se,
               ncvgvf(6842593, a = -0.00025343, b = 6439, c = 3.704)$se,
               tolerance = 1e-15)
  t <- ncvgvf(c(5812523, 6842593), year = 2011:2012, set = "person",
              crime = "violent", test = TRUE)
  expect_equal(round(t$z, 3), 2.298)
  e3 <- ncvgvf(10554559, year = list(2010:2012), set = "property",
               crime = "burglary")
  expect_equal(round(e3$se, 2), 291449.33)
  # example 4: 2007-2009 pooled with the 2008-2009 correlation (0.31)
  e4 <- ncvgvf(3 * 3484566.33, year = list(2007:2009), set = "property",
               crime = "burglary")
  # printed 112,251.30: 0.02 above, the guide's rounding
  expect_equal(e4$se / 3, 112251.30, tolerance = 1e-6)
  z <- ncvgvf(c(10554559, 3 * 3484566.33), year = list(2010:2012, 2007:2009),
              set = "property", crime = "burglary", test = TRUE)
  expect_equal(round(z$z, 3), 0.226)
  # NCJ 251442, appendix F, illustrations 1 to 4
  expect_equal(round(ncvgvf(400000, a = -0.00020489, b = 3510,
                            c = 2.048)$se), 43466,
                                tolerance = testthat_tolerance())
  expect_equal(round(ncvgvf(26, 42e6, b = 3105, c = 2.282,
                            est = "rate")$se / 1000, 4), 0.0018)
  i3 <- ncvgvf(c(2.2, 2.1), c(130e6, 140e6), b = 3682, c = 13.251,
               est = "rate", test = TRUE)
  expect_equal(round(c(i3$sea, i3$seb, i3$se), 3), c(0.420, 0.397, 0.578))
  expect_equal(round(ncvgvf(5.4e6, year = 2014, set = "person")$se), 327958,
      tolerance = testthat_tolerance())
  i4 <- ncvgvf(c(5.4e6, 5e6), a = c(-0.00050049, -0.000482),
               b = c(4230, 4840), c = c(7.914, 7.618), year = 2014:2015,
               crime = "violent", test = TRUE)
  expect_equal(round(c(i4$seb, i4$se)), c(311964, 429198),
      tolerance = testthat_tolerance())
  # given values win; the refusals
  expect_identical(ncvgvf(1e6, year = 2012, set = "person", b = 1)$b, 1)
  expect_error(ncvgvf(1, year = 2015, set = "person"),
               "no GVF parameters are bundled for 2015 .*ICPSR")
  expect_error(ncvgvf(1:2, year = 2011:2012, set = "person", test = TRUE),
               "`crime` is needed for the correlation of 2011-2012")
  expect_error(ncvgvf(1, year = 2012), "`set` must be one of")
  expect_error(ncvgvf(1, year = 2012, set = "person", crime = "x"),
               "`crime` must be a row")
  expect_identical(ncvgvf(1:2, year = c(2004, 2008), set = "person",
                          test = TRUE)$p, ncvgvf(1:2, year = c(2004, 2008),
                          set = "person", test = TRUE, rho = 0)$p)
})

test_that("an empty or broken file is refused in the caller's terms", {
  s <- survey()
  m <- "`pop` has no interview of positive weight"
  expect_error(ncvrt(s$inc, s$pop[0L, ]), paste("ncvrt:", m), fixed = TRUE)
  expect_error(ncvrt(s$inc, transform(s$pop, WGTPERCY = NA_real_)), m,
               fixed = TRUE)
  expect_error(ncvrt(s$inc, transform(s$pop, WGTPERCY = "x")), m,
               fixed = TRUE)
  expect_error(ncvpc(transform(s$inc, V4399 = 1), s$pop[0L, ], "V4399"),
               paste("ncvpc:", m), fixed = TRUE)
  expect_error(ncvdf(s$inc, s$pop[0L, ], 2021, 2022), paste("ncvdf:", m),
               fixed = TRUE)
  expect_error(ncvst(s$inc, s$pop[0L, ], "V3018"), paste("ncvst:", m),
               fixed = TRUE)
  i <- s$inc
  i$WGTVICCY[[1L]] <- NA
  expect_error(ncvrt(i, s$pop),
               "`inc$WGTVICCY` has missing values in victimisations of the",
               fixed = TRUE)
  # a missing weight of a record of another type is not read
  i <- s$inc
  i$WGTVICCY[[6L]] <- NA
  expect_identical(ncvrt(i, s$pop), ncvrt(s$inc, s$pop))
  expect_error(ncvrt(s$inc, s$pop[1L, ]),
               "one interview of positive weight in 2021: an estimate needs")
  expect_error(ncvst(s$inc, s$pop[1L, ], "V3018"),
               "one interview of positive weight in 2021")
  # one victim whose victimisation weight is 10 times the weight of each
  # of four persons: f1 = 2, the victim's weight 10,000 of a total 4,000
  p <- pvp(paste0("p", 1:4), 1, 1000, 1, c(1, 1, 2, 2))
  expect_error(ncvrt(pvi("p1", 1, 10000, 17), p, est = "prev"),
               paste("the victims' prevalence weights exceed the weights of",
                     "the year: the file is too small for prev = \"ovam\""),
               fixed = TRUE)
  expect_identical(ncvrt(pvi("p1", 1, 10000, 17), p, est = "prev",
                         prev = "old")$prev, 25)
})

test_that("a repeated interview of `pop` is refused", {
  s <- survey()
  p2 <- rbind(s$pop, s$pop[1L, ])
  m <- "`pop` holds an interview twice (one IDPER and YEARQ)"
  expect_error(ncvrt(s$inc, p2), m, fixed = TRUE)
  expect_error(ncvpc(transform(s$inc, V4399 = 1), p2, "V4399"), m,
               fixed = TRUE)
  expect_error(ncvdf(s$inc, p2, 2021, 2022), m, fixed = TRUE)
  expect_error(ncvst(s$inc, p2, "V3018"), m, fixed = TRUE)
  expect_error(ncvrt(s$inc, p2, "property"),
               "`pop` holds an interview twice (one IDHH and YEARQ)",
               fixed = TRUE)
  # YEARQ as text or as a number is one key
  p3 <- rbind(transform(s$pop, YEARQ = as.character(YEARQ)),
              transform(s$pop[1L, ], YEARQ = "2021.10"))
  expect_error(ncvrt(s$inc, p3), m, fixed = TRUE)
  # a repeated record of weight 0 is no interview
  p4 <- rbind(s$pop, transform(s$pop[1L, ], WGTPERCY = 0))
  expect_identical(ncvrt(s$inc, p4), ncvrt(s$inc, s$pop))
})

test_that("prevalence checks the years asked and names no respondent", {
  # 2016: person p1 interviewed three times; 2022: one interview each
  per <- do.call(rbind, lapply(c(2016, 2022), function(y) {
    data.frame(IDHH = paste0("h", 1:8), IDPER = paste0("p", 1:8),
               YEARQ = y + 0.1, WGTPERCY = 1000 + 10 * (1:8),
               V2117 = rep(1:2, each = 4), V2118 = rep(1:2, 4))
  }))
  per <- rbind(per, transform(per[c(1, 1), ], YEARQ = 2016 + c(0.2, 0.3)))
  inc <- data.frame(IDHH = "h3", IDPER = "p3", YEARQ = c(2016.1, 2022.1),
                    WGTVICCY = 2000, V4016 = 1, V4017 = 1, V4018 = NA,
                    V4019 = NA, V4529 = 14, V4022 = 3)
  p22 <- per[floor(per$YEARQ) == 2022, ]
  for (m in c("old", "ovam")) {
    r <- ncvrt(inc, per, year = 2022, est = "prev", prev = m)
    q <- ncvrt(inc, p22, year = 2022, est = "prev", prev = m)
    # the victimisation of 2016 has no interview in the cut file
    attr(r, "unmatched") <- attr(q, "unmatched") <- NULL
    expect_identical(r, q)
  }
  # one victim of weight 1030 among 8 persons of total weight 8360
  expect_equal(ncvrt(inc, per, year = 2022, est = "prev", prev = "old")$prev,
               100 * 1030 / 8360, tolerance = 1e-14)
  e <- tryCatch(ncvrt(inc, per, est = "prev"), error = conditionMessage)
  expect_identical(e, paste("ncvrt: 1 person has more than two interviews",
                            "in 2016: prevalence counts one or two."))
  expect_false(grepl("p1", e, fixed = TRUE))
  per2 <- rbind(per, transform(per[c(2, 2), ], YEARQ = 2016 + c(0.2, 0.3)))
  expect_error(ncvdf(inc, per2, 2016, 2022, est = "prev",
                     ygrp = c(2016, 2026)),
               "ncvdf: 2 persons have more than two interviews in 2016")
  # the rate takes any number of interviews
  expect_identical(ncvrt(inc, per, year = 2016)$n, 10)
})

test_that("the time-in-sample column of the OIAM is checked", {
  f <- ideal()
  f$pop$TIS <- rep_len(1:7, nrow(f$pop))
  f$pop$TXT <- "a"
  f$pop$BAD <- rep_len(c(0, 8, NA, 99), nrow(f$pop))
  f$pop$HALF <- f$pop$TIS + 0.5
  expect_named(ncvrt(f$inc, f$pop, est = "prev", prev = "oiam", tis = "TIS"),
               c("year", "prev", "se", "lo", "hi", "cv", "rse", "vict",
                 "sev", "nvic", "n", "N", "df", "flag"))
  for (k in c("TXT", "BAD", "HALF")) {
    expect_error(ncvrt(f$inc, f$pop, est = "prev", prev = "oiam", tis = k),
                 sprintf("ncvrt: column %s of `pop` (`tis`) must hold the %s",
                         k, "time in sample of each interview, a whole"),
                 fixed = TRUE)
  }
  expect_error(ncvdf(f$inc, transform(f$pop, g = rep_len(1:2, nrow(f$pop))),
                     2021, 2021, by = "g", grp = 1:2, est = "prev",
                     prev = "oiam", tis = "BAD"),
               "ncvdf: column BAD of `pop` (`tis`) must hold", fixed = TRUE)
  # the other methods do not read it
  expect_identical(ncvrt(f$inc, f$pop, est = "prev", tis = "BAD"),
                   ncvrt(f$inc, f$pop, est = "prev"))
})

test_that("prevalence does not depend on the order of the incident file", {
  # one victim with two victimisations of weights 3000 and 3400 in one
  # interview, three non-victims: the victim's OVAM weight is 3400 / 2
  p <- pvp(paste0("p", 1:4), 1, 1000, 1, c(1, 1, 2, 2))
  i <- rbind(pvi("p1", 1, 3000, 17), pvi("p1", 1, 3400, 11))
  a <- ncvrt(i, p, est = "prev")
  expect_identical(a, ncvrt(i[2:1, ], p, est = "prev"))
  expect_identical(a$vict, 1700)
  expect_equal(a$prev, 42.5, tolerance = 1e-14)
})

# The files of the coverage sweep: n persons a year, strata 1 to 4 of two
# first-stage units, one violent victimisation of person p3 a year; the
# years `nay` without V2117.
swp <- function(years, nay = NULL, n = 40) {
  per <- do.call(rbind, lapply(years, function(y) {
    data.frame(IDHH = paste0("h", 1:n), IDPER = paste0("p", 1:n),
               YEARQ = y + 0.1, WGTPERCY = 1000 + 10 * (1:n),
               V2117 = rep(1:4, length.out = n),
               V2118 = rep(rep(1:2, each = 4), length.out = n),
               sex = rep(c("m", "f", "f"), length.out = n))
  }))
  per$V2117[floor(per$YEARQ) %in% nay] <- NA
  inc <- data.frame(IDHH = "h3", IDPER = "p3", YEARQ = years + 0.1,
                    WGTVICCY = 2000, V4016 = 1, V4017 = 1, V4018 = NA,
                    V4019 = NA, V4529 = 14, V4022 = 3, V4399 = 1)
  list(per = per, inc = inc)
}

test_that("a year without design variables has its estimate alone", {
  d <- swp(c(2016, 2022), 2016)
  full <- swp(c(2016, 2022))
  m <- paste("ncvrt: V2117 or V2118 is missing in interviews of 2016: the",
             "estimates with them have no standard error")
  expect_warning(r <- ncvrt(d$inc, d$per), m, fixed = TRUE)
  expect_identical(attr(r, "note"), sub("ncvrt: ", "", m, fixed = TRUE))
  f <- ncvrt(full$inc, full$per)
  expect_null(attr(f, "note"))
  # 2022 as with every design variable; 2016: 1000 * 2000 / sum of weights
  attr(r, "note") <- NULL
  expect_identical(r[2L, ], f[2L, ])
  expect_named(r, names(f))
  expect_equal(r$rate[[1L]], 1000 * 2000 / sum(1000 + 10 * (1:40)),
               tolerance = 1e-15)
  expect_identical(unlist(r[1L, c("se", "lo", "hi", "cv", "df")],
                          use.names = FALSE), rep(NA_real_, 5))
  expect_identical(r$nvic[[1L]], 1)
  expect_identical(r$n[[1L]], 40)
  expect_identical(r$flag, c(TRUE, TRUE))
  # the year alone, a total by domain in the order of the full design
  expect_warning(g <- ncvrt(d$inc, d$per, by = "sex", year = 2016,
                            est = "total"), "interviews of 2016")
  fg <- ncvrt(full$inc, full$per, by = "sex", year = 2016, est = "total")
  expect_identical(g$group, fg$group)
  expect_identical(g$total, c(2000, 0))
  expect_identical(g$total, fg$total)
  expect_identical(g$n, fg$n)
  # eleven victimisations or more: the flag is not known
  i12 <- d$inc[rep(1L, 12), ]
  i12$IDPER <- paste0("p", 1:12)
  expect_warning(b <- ncvrt(i12, d$per, year = 2016), "2016")
  expect_identical(b$flag, NA)
  expect_identical(b$nvic, 12)
  # a pool with the year, the percentage and the prevalence
  expect_warning(p <- ncvrt(d$inc, d$per, pool = c(2016, 2022),
                            ygrp = c(2016, 2026)), "2016")
  expect_equal(p$rate, 1000 * 4000 / (2 * sum(1000 + 10 * (1:40))),
               tolerance = 1e-15)
  expect_true(is.na(p$se))
  expect_warning(q <- ncvpc(d$inc, d$per, "V4399"), "ncvpc: V2117 or V2118")
  expect_identical(q$pc, c(100, 100))
  expect_identical(is.na(q$se), c(TRUE, FALSE))
  expect_warning(v <- ncvrt(d$inc, d$per, est = "prev", prev = "old",
                            var = "brr"), "2016")
  fv <- ncvrt(full$inc, full$per, est = "prev", prev = "old", var = "brr")
  expect_identical(v[c("prev", "vict", "nvic", "n")],
                   fv[c("prev", "vict", "nvic", "n")])
  expect_identical(is.na(v$sev), c(TRUE, FALSE))
  expect_named(v, names(fv))
  # a test or a state-level criterion needs the standard error
  expect_error(ncvdf(d$inc, d$per, 2016, 2022, ygrp = c(2016, 2026)),
               paste("ncvdf: V2117 or V2118 is missing in interviews of",
                     "2016: no standard error can be computed for them"))
  expect_error(ncvst(d$inc, d$per, "sex"),
               "ncvst: V2117 or V2118 is missing in interviews of 2016")
  d$per$V2118[d$per$YEARQ > 2022] <- NA
  expect_warning(ncvrt(d$inc, d$per), "interviews of 2016+2022",
                 fixed = TRUE)
})

# A design with strata of two and of three first-stage units, the same
# units in two years.
jkd <- function() {
  i <- 1:30
  one <- data.frame(
    IDPER = sprintf("p%02d", i), IDHH = sprintf("h%02d", i),
    WGTPERCY = 1000 + 37 * ((i * 7) %% 11), V2117 = rep(1:3, each = 10),
    V2118 = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 3, rep(1:2, each = 5),
              1, 1, 2, 2, 2, 3, 3, 3, 3, 3),
    sex = rep(c("m", "f", "f"), 10), area = rep(c("A", "B", "C", "A", "B"), 6)
  )
  per <- rbind(cbind(one, YEARQ = 2022.1), cbind(one, YEARQ = 2023.1))
  v <- c(2, 5, 8, 11, 14, 17, 21, 26, 29, 33, 34, 40, 47, 52, 58)
  inc <- data.frame(
    IDPER = per$IDPER[v], IDHH = per$IDHH[v], YEARQ = per$YEARQ[v],
    WGTVICCY = 2 * per$WGTPERCY[v] + 10 * seq_along(v), V4016 = 1, V4017 = 1,
    V4018 = NA, V4019 = NA,
    V4529 = c(17, 11, 5, 20, 1, 14, 17, 13, 12, 17, 5, 11, 20, 14, 1),
    V4022 = 3, V4399 = c(1, 2, 1, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2)
  )
  list(per = per, inc = inc)
}

# The stratified delete-one jackknife by hand (Wolter 2007, chapter 4):
# replicate (h, j) leaves unit j of stratum h out and gives the other
# units of the stratum n_h / (n_h - 1); the variance of est(factors) is
# sum_h (n_h - 1) / n_h sum_j (theta_hj - theta)^2.
jknv <- function(est, st, ps) {
  th <- est(rep(1, length(st)))
  v <- 0
  for (h in unique(st)) {
    u <- unique(ps[st == h])
    for (j in u) {
      f <- ifelse(ps == j, 0, length(u) / (length(u) - 1))
      f <- ifelse(st == h, f, 1)
      v <- v + (length(u) - 1) / length(u) * (est(f) - th)^2
    }
  }
  v
}

test_that("var = \"jkn\" is the stratified jackknife, by hand and survey", {
  d <- jkd()
  q <- d$per[d$per$YEARQ < 2023, ]
  w <- q$WGTPERCY
  vw <- numeric(30)
  vw[c(2, 5, 8, 11, 14, 17, 21, 26, 29)] <- d$inc$WGTVICCY[1:9]
  # the constants: survey 4.5, as.svrepdesign(svydesign(ids = ~V2118,
  # strata = ~V2117, weights = ~WGTPERCY, nest = TRUE), type = "JKn",
  # mse = TRUE), svymean(), svytotal(), svyratio(), svyby() and
  # svycontrast() on the person file with the victimisation weights
  r <- ncvrt(d$inc, d$per, year = 2022, var = "jkn")
  t <- ncvrt(d$inc, d$per, year = 2022)
  expect_identical(r[c("rate", "nvic", "n", "df")],
                   t[c("rate", "nvic", "n", "df")])
  expect_equal(r$se, 117.413797423625, tolerance = 1e-13)
  expect_equal(r$se, 1000 * sqrt(jknv(function(f) sum(f * vw) / sum(f * w),
                                      q$V2117, q$V2118)), tolerance = 1e-13)
  expect_equal(r$cv, 100 * r$se / r$rate, tolerance = 1e-14)
  expect_equal(ncvrt(d$inc, d$per, year = 2022, var = "jkn", by = "sex")$se,
               c(143.519846913263, 0), tolerance = 1e-13)
  # a total: the jackknife is Taylor's variance
  tt <- ncvrt(d$inc, d$per, year = 2022, var = "jkn", est = "total")
  expect_equal(tt$se, 4804.70311257626, tolerance = 1e-13)
  expect_equal(tt$se, ncvrt(d$inc, d$per, year = 2022, est = "total")$se,
               tolerance = 1e-12)
  expect_equal(ncvpc(d$inc, d$per, "V4399", year = 2022, var = "jkn")$se,
               20.3692765988061, tolerance = 1e-13)
  p <- ncvrt(d$inc, d$per, year = 2022, var = "jkn", est = "prev",
             prev = "old")
  expect_equal(c(p$se, p$sev), c(5.70219604115842, 2329.76243424088),
               tolerance = 1e-13)
  x <- ncvdf(d$inc, d$per, 2022, 2023, ygrp = c(2016, 2030), var = "jkn")
  expect_equal(c(x$se, x$sea, x$seb),
               c(145.551389158601, 117.413797423625, 106.338489424853),
               tolerance = 1e-13)
  expect_equal(x$z, abs(x$diff) / x$se, tolerance = 1e-15)
  expect_identical(x$diff, ncvdf(d$inc, d$per, 2022, 2023,
                                 ygrp = c(2016, 2030))$diff)
  s <- ncvst(d$inc, d$per, "area", pool = 2022, var = "jkn", test = TRUE)
  expect_equal(s$est$se, c(411.709458396675, 284.712463592084,
                           299.021523768946), tolerance = 1e-13)
  expect_equal(s$cmp$se[[1L]], 631.377287248452, tolerance = 1e-13)
  expect_equal(s$cmp$t, s$cmp$diff / s$cmp$se, tolerance = 1e-15)
  expect_equal(s$cmp$p, 2 * pt(-abs(s$cmp$t), 5), tolerance = 1e-15)
  # balanced repeated replication cannot take three units, and says so
  expect_error(ncvrt(d$inc, d$per, year = 2022, var = "brr"),
               "stratum 1 has 3; `var = \"jkn\"` takes any number from two",
               fixed = TRUE)
  expect_error(ncvdf(d$inc, d$per, 2022, 2023, var = "brr"),
               "`var` must be one of")
})

test_that("ncvrt() returns the estimated population of each domain", {
  s <- survey()
  u <- s$pop$WGTPERCY > 0
  yr <- floor(s$pop$YEARQ)
  r <- ncvrt(s$inc, s$pop)
  expect_equal(r$N, c(sum(s$pop$WGTPERCY[u & yr == 2021]),
                      sum(s$pop$WGTPERCY[u & yr == 2022])), tolerance = 1e-15)
  # the rate is 1000 times the total over it, and ncvgvf() takes it
  expect_equal(r$rate, 1000 * ncvrt(s$inc, s$pop, est = "total")$total / r$N,
               tolerance = 1e-14)
  g <- ncvrt(s$inc, s$pop, by = "V3018", year = 2022, est = "total")
  expect_equal(g$N, as.vector(tapply(s$pop$WGTPERCY[yr == 2022],
                                     s$pop$V3018[yr == 2022], sum)),
               tolerance = 1e-15)
  # pooled years: the sum over the years; households for a property crime
  p <- ncvrt(s$inc, s$pop, pool = 2021:2022, ygrp = c(2016, 2030))
  expect_equal(p$N, sum(r$N), tolerance = 1e-15)
  expect_equal(ncvrt(s$inc, s$pop, "property")$N,
               c(sum(s$pop$WGTHHCY[yr == 2021]),
                 sum(s$pop$WGTHHCY[yr == 2022])), tolerance = 1e-15)
  # the prevalence weights sum to the same population
  v <- ncvrt(s$inc, s$pop[yr == 2022, ], est = "prev")
  expect_equal(v$N, r$N[[2L]], tolerance = 1e-13)
  expect_equal(v$prev, 100 * v$vict / v$N, tolerance = 1e-13)
  # not in ncvst(), whose columns are those of the state-level guide
  expect_false("N" %in% names(ncvst(s$inc, s$pop, "V3018")$est))
})

test_that("ncvpc(na = ) keeps or drops the victimisations without a code", {
  # four victimisations of weight 2000, coded 1, 2, missing, 1: 2 of 4 by
  # the bulletins' rule, 2 of 3 with the missing one dropped (appendix F)
  p <- pvp(paste0("p", 1:8), 1, 1000, rep(1:2, each = 4), rep(1:2, 4))
  i <- cbind(pvi(paste0("p", c(1, 2, 5, 6)), 1, 2000, 5),
             V4399 = c("(1) Yes", "(2) No", NA, "(1) Yes"))
  a <- ncvpc(i, p, "V4399", type = "robbery")
  b <- ncvpc(i, p, "V4399", type = "robbery", na = "drop")
  expect_identical(a, ncvpc(i, p, "V4399", type = "robbery",
                            na = "denominator"))
  expect_identical(a$pc, 50)
  expect_identical(a$nvic, 4)
  expect_equal(b$pc, 100 * 2 / 3, tolerance = 1e-15)
  expect_identical(b$nvic, 3)
  # the ratio of svymx() on the file without the record
  expect_identical(b[c("pc", "se", "lo", "hi", "rse")],
                   ncvpc(i[-3L, ], p, "V4399",
                         type = "robbery")[c("pc", "se", "lo", "hi", "rse")])
  # without a missing value the two are one
  i$V4399[[3L]] <- "(2) No"
  expect_identical(ncvpc(i, p, "V4399", type = "robbery", na = "drop"),
                   ncvpc(i, p, "V4399", type = "robbery"))
  expect_error(ncvpc(i, p, "V4399", na = "zero"), "`na` must be one of")
})

test_that("ncvpc(val = NULL) gives every code of the column", {
  d <- jkd()
  d$inc$V4399[[3L]] <- NA
  a <- ncvpc(d$inc, d$per, "V4399", val = NULL, by = "sex")
  expect_identical(a, ncvpc(d$inc, d$per, "V4399", val = "all", by = "sex"))
  expect_identical(names(a)[1:4], c("year", "val", "group", "pc"))
  expect_identical(a$year, rep(c(2022, 2023), each = 4))
  expect_identical(a$val, rep(c(1, 1, 2, 2), 2))
  expect_identical(a$group, rep(c("f", "m"), 4))
  # each code as its own call
  for (v in 1:2) {
    b <- ncvpc(d$inc, d$per, "V4399", val = v, by = "sex")
    r <- a[a$val == v, -2L]
    row.names(r) <- NULL
    attributes(b)["unmatched"] <- NULL
    attributes(r)["unmatched"] <- NULL
    expect_identical(r, b)
  }
  # 2022, all: weights 2 w + 10 k of the victims, codes 1 2 NA 1 2 1 2 1 1
  w <- 2 * d$per$WGTPERCY[c(2, 5, 8, 11, 14, 17, 21, 26, 29)] + 10 * (1:9)
  cd <- c(1, 2, NA, 1, 2, 1, 2, 1, 1)
  o <- ncvpc(d$inc, d$per, "V4399", val = NULL, year = 2022)
  sw <- c(sum(w[.naeq(cd, 1)]), sum(w[.naeq(cd, 2)]))
  expect_equal(o$pc, 100 * sw / sum(w), tolerance = 1e-15)
  # the distribution sums to 100 once the record without a code is dropped
  expect_equal(sum(ncvpc(d$inc, d$per, "V4399", val = NULL, year = 2022,
                         na = "drop")$pc), 100, tolerance = 1e-14)
  d$inc$V4399 <- NA
  expect_error(ncvpc(d$inc, d$per, "V4399", val = NULL),
               "column V4399 of `inc` holds no code in the victimisations")
  expect_error(ncvpc(d$inc, d$per, "V4399", val = "some"),
               "`val` must be numeric")
})

test_that("a percentage of 0 is marked, not flagged for its RSE", {
  # table F-2 of the guide: of 19 victimisations none is "do not know"
  # (code 3): 0 percent, not flagged (19 > 10), rounds to zero
  p <- pvp(sprintf("p%02d", 1:24), 1, 1000, rep(1:2, each = 12),
           rep(rep(1:2, each = 6), 2))
  i <- cbind(pvi(sprintf("p%02d", 1:19), 1, 2000, 40),
             V4399 = rep(c(1, 2), c(17, 2)))
  p$WGTHHCY <- 1000
  a <- ncvpc(i, p, "V4399", 3, type = "mvt")
  expect_identical(a$pc, 0)
  expect_identical(a$nvic, 19)
  expect_false(a$flag)
  expect_true(a$zero)
  b <- ncvpc(i, p, "V4399", 1, type = "mvt")
  expect_equal(b$pc, 100 * 17 / 19, tolerance = 1e-15)
  expect_false(b$zero)
  expect_identical(b$flag, b$rse > 30)
  # 100 percent has no RSE either and stays flagged
  h <- ncvpc(i, p, "V4399", 1:2, type = "mvt")
  expect_identical(c(h$pc, h$flag, h$zero), c(100, 1, 0))
  # ncvst() keeps the criteria of the state-level guide
  expect_false("zero" %in% names(ncvst(i, transform(p, a = "x"), "a",
                                       type = "mvt", est = "pc",
                                       chr = "V4399")$est))
})

test_that("ncvdf(est = \"pc\") tests two percentages of one linearisation", {
  d <- jkd()
  # the constants: survey 4.5, svyby(~ya, ~yr, design, denominator = ~yy,
  # svyratio, covmat = TRUE) and svycontrast(), ya and yy the weights of
  # an interview's victimisations with code 1 and of all, over its weight
  x <- ncvdf(d$inc, d$per, 2022, 2023, est = "pc", chr = "V4399",
             ygrp = c(2016, 2030))
  expect_named(x, c("a", "b", "ea", "sea", "eb", "seb", "diff", "se", "z",
                    "p"))
  expect_equal(c(x$ea, x$eb), c(65.7916861279776, 45.6882148824059),
               tolerance = 1e-13)
  expect_equal(c(x$sea, x$seb, x$se),
               c(19.2417130390055, 23.2979983347609, 40.2039935993803),
               tolerance = 1e-13)
  expect_equal(x$p, 2 * pnorm(-abs(x$diff) / x$se), tolerance = 1e-15)
  # the estimates are those of ncvpc()
  p <- ncvpc(d$inc, d$per, "V4399")
  expect_equal(c(x$ea, x$eb, x$sea, x$seb), c(p$pc, p$se), tolerance = 1e-14)
  g <- ncvdf(d$inc, d$per, 2022, 2022, est = "pc", chr = "V4399",
             by = "area", grp = c("A", "B"))
  expect_equal(c(g$ea, g$eb, g$se),
               c(57.6683087027915, 69.5761998316026, 37.2912101637015),
               tolerance = 1e-13)
  j <- ncvdf(d$inc, d$per, 2022, 2023, est = "pc", chr = "V4399",
             ygrp = c(2016, 2030), var = "jkn")
  expect_equal(j$se, 42.35308916389, tolerance = 1e-12)
  # men have no victimisation in 2022: no percentage, no test
  n <- ncvdf(d$inc, d$per, 2022, 2022, est = "pc", chr = "V4399",
             by = "sex", grp = c("f", "m"))
  expect_true(all(is.nan(unlist(n[5:12]))))
  expect_error(ncvdf(d$inc, d$per, 2022, 2023, est = "pc"),
               "`chr` is needed for est = \"pc\"")
})

test_that("the years from 2016 on are one Year Group by default", {
  # 2022 and 2023 on the same units: the test of the bulletins runs
  # without `ygrp`, with the covariance of the shared units
  d <- jkd()
  x <- ncvdf(d$inc, d$per, 2022, 2023)
  expect_identical(x, ncvdf(d$inc, d$per, 2022, 2023, ygrp = c(2016, 2030)))
  expect_true(x$se^2 != x$sea^2 + x$seb^2)
  # two groups: the years are independent
  y <- ncvdf(d$inc, d$per, 2022, 2023, ygrp = c(2016, 2023, Inf))
  expect_equal(y$se^2, y$sea^2 + y$seb^2, tolerance = 1e-13)
  expect_identical(nrow(ncvrt(d$inc, d$per, pool = 2022:2023)), 1L)
  expect_identical(nrow(ncvpc(d$inc, d$per, "V4399", pool = 2022:2023)), 1L)
})

test_that("a pooled total is the years' total, a pooled rate their average", {
  s <- tiny(c(2004, 2005))
  y <- ncvrt(s$inc, s$pop, est = "total")
  p <- ncvrt(s$inc, s$pop, est = "total", pool = 2004:2005)
  expect_equal(p$total, sum(y$total), tolerance = 1e-15)
  r <- ncvrt(s$inc, s$pop, pool = 2004:2005)
  expect_equal(r$rate, 1000 * sum(y$total) / sum(y$N), tolerance = 1e-15)
  expect_equal(r$N, sum(y$N), tolerance = 1e-15)
  # a characteristic of the incident: the file cut to those incidents
  w <- ncvrt(s$inc[s$inc$V4399 == 1, ], s$pop, year = 2004)
  a <- ncvrt(s$inc, s$pop, year = 2004)
  expect_identical(w$N, a$N)
  # the victimisations coded 1: weights 200 and 240
  expect_equal(w$rate, 1000 * (200 + 240) / a$N, tolerance = 1e-15)
})

test_that("ci = \"bjs\" gives the limits BJS prints, on the normal", {
  s <- tiny()
  r <- ncvrt(s$inc, s$pop, "violent", level = 0.9, ci = "bjs")
  z <- qnorm(0.95)
  expect_equal(r$lo, r$rate - z * r$se, tolerance = 1e-15)
  expect_equal(r$hi, r$rate + z * r$se, tolerance = 1e-15)
  # the default stays the log interval
  expect_equal(ncvrt(s$inc, s$pop, "violent", level = 0.9)$hi,
               r$rate * exp(qt(0.95, r$df) * r$se / r$rate),
               tolerance = 1e-15)
  f <- ideal()
  p <- ncvrt(f$inc, f$pop, est = "prev", ci = "bjs")
  expect_equal(c(p$lo, p$hi), p$prev + c(-1, 1) * qnorm(0.975) * p$se,
               tolerance = 1e-14)
  # a BJS appendix table: the violent victimisation prevalence of
  # persons in 2021, printed 1.10 % with standard error
  # 0.041 and limits 1.018 and 1.178. BJS computed the limits from the
  # unrounded estimate, so from the printed figures the limits agree to
  # the printed precision of the percentage (half a unit of 0.01, plus
  # 1.96 times half a unit of 0.001 of the standard error)
  lim <- .ncvci(1.10, 0.041, qnorm(0.975), "wald")
  e <- 0.005 + qnorm(0.975) * 0.0005
  expect_lte(abs(lim$lo - 1.018), e)
  expect_lte(abs(lim$hi - 1.178), e)
})
