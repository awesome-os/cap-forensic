# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("erlmap staffs by SIPP and evaluates with erltr", {
  m <- erlmap(lbar = 6, ra = c(0, 0.6), mu = 1, tgt = 0.2, np = 6,
              plen = 2)
  # amplitude 0: a constant day, stationary staffing meets the target
  expect_equal(m$tab$rel[1], 1, tolerance = testthat_tolerance())
  sh <- 6 / (2 * pi) * (cos(2 * pi * (0:5) / 6) - cos(2 * pi * (1:6) / 6))
  lam <- 6 * (1 + 0.6 * sh)
  # the period means of the sinusoid average to lbar
  expect_equal(mean(lam), 6, tolerance = 1e-12)
  s <- vapply(lam, function(r) {
    k <- floor(r) + 1
    while (bdq(r, 1, c = k)$lq * (k - r) / r > 0.2) k <- k + 1
    k
  }, 0)
  e <- erltr(lam, 1, s, plen = 2, tgt = 0.2)
  expect_equal(m$tab$need[2], sum(s), tolerance = testthat_tolerance())
  expect_equal(m$tab$rel[2], e$rel, tolerance = testthat_tolerance())
  expect_equal(m$tab$pdmax[2], e$pdmax, tolerance = 1e-12)
  expect_output(print(m), "reliability")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_named(plot(m), c("ra", "mu", "rel", "pdmax", "pdavg", "need"))
})

test_that("erlmap refuses impossible inputs", {
  expect_error(erlmap(10, ra = 1.5, mu = 1, tgt = 0.2), "ra")
  expect_error(erlmap(10, ra = 0.5, mu = 1, tgt = 1), "tgt")
  expect_error(erlmap(10, ra = 0.5, mu = 1, tgt = 0.2, np = 1), "np")
  expect_error(erlmap(6, ra = 0.5, mu = 1, tgt = 0.2,
                      days = .Machine$integer.max + 1),
               "`days` must be between 1 and 2147483647", fixed = TRUE)
  expect_error(erlmap(6, ra = 0.5, mu = 1, tgt = 0.2, np = 1e78),
               "`np` must be between 2 and 2147483647", fixed = TRUE)
})
