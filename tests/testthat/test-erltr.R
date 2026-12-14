# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("erltr keeps the Erlang C law of a constant day", {
  e <- erltr(rep(6, 4), mu = 1, c = 8, days = 1)
  r <- 6
  cc <- 8
  pc <- (r^cc / factorial(cc) * cc / (cc - r)) /
    (sum(r^(0:(cc - 1)) / factorial(0:(cc - 1))) +
       r^cc / factorial(cc) * cc / (cc - r))
  expect_equal(e$tab$pd, rep(pc, 4), tolerance = 1e-6)
  expect_equal(e$tab$pst, rep(pc, 4), tolerance = 1e-12)
  expect_equal(e$tab$lq, rep(pc * r / (cc - r), 4), tolerance = 1e-5)
  expect_true(is.na(e$rel))
})

test_that("erltr agrees with uniformisation of the generator", {
  lam <- c(1, 3)
  mu <- 1
  cc <- c(2, 3)
  nm <- 40
  e <- erltr(lam, mu, cc, plen = 1, days = 1, nmax = nm)
  n <- 0:nm
  gen <- function(l, s) {
    q <- matrix(0, nm + 1, nm + 1)
    for (i in 1:nm) q[i, i + 1] <- l
    for (i in 2:(nm + 1)) q[i, i - 1] <- min(n[i], s) * mu
    diag(q) <- -rowSums(q)
    q
  }
  unif <- function(p, q, t) {
    lb <- max(-diag(q))
    pm <- diag(nm + 1) + q / lb
    out <- 0 * p
    v <- p
    for (k in 0:200) {
      out <- out + stats::dpois(k, lb * t) * v
      v <- drop(v %*% pm)
    }
    out
  }
  lp <- c(0, cumsum(log(1) - log(pmin(n[-1], 2) * mu)))
  p <- exp(lp - max(lp))
  p <- p / sum(p)
  p1 <- unif(p, gen(1, 2), 1)
  p2 <- unif(p1, gen(3, 3), 1)
  path <- e$path
  expect_equal(path$pd[which.min(abs(path$t - 1))], sum(p1[n >= 2]),
               tolerance = 1e-6)
  expect_equal(path$pd[which.min(abs(path$t - 2))], sum(p2[n >= 3]),
               tolerance = 1e-6)
  # period means are the time averages of the path
  v <- c(sum(p1[n >= 3]), path$pd[path$t > 1 + 1e-9])
  expect_equal(e$tab$pd[2], (sum(v) - (v[1] + v[length(v)]) / 2) /
                 (length(v) - 1), tolerance = 1e-8)
})

test_that("erltr reliability, warnings, refusals and plot", {
  lam <- 10 * (1 + 0.5 * sin(2 * pi * (1:24 - 0.5) / 24))
  e <- erltr(lam, mu = 2, c = ceiling(lam / 2) + 2, tgt = 0.2)
  expect_equal(e$rel, mean(e$tab$pd <= 0.2), tolerance = testthat_tolerance())
  expect_equal(e$pdavg, sum(lam * e$tab$pd) / sum(lam), tolerance = 1e-12)
  expect_output(print(e), "reliability")
  expect_warning(erltr(c(5, 5), 1, c = 2, nmax = 4), "nmax")
  expect_error(erltr(1, 0, 1), "mu")
  expect_error(erltr(1, 1, 1, tgt = 2), "tgt")
  expect_error(erltr(c(7, 6, 6, 6), 1, 7, days = 1e78),
               "`days` must be between 1 and 2147483647", fixed = TRUE)
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_named(plot(e), c("t", "pd", "lq"))
})
