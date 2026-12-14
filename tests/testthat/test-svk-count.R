# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

test_that("SVK erltr refuses oversized days before integer conversion", {
  a <- list(lam = c(7, 6, 6, 6), mu = 1, c = 7, plen = 1, tgt = 0,
            days = 1e78, nmax = 100)
  expect_error(.Call(C_clab_r_svk, "erltr", a),
               "`days` must be one whole number", fixed = TRUE)
})

test_that("SVK erlmap refuses oversized days and np before conversion", {
  a <- list(lbar = 6, ra = 0.5, mu = 1, tgt = 0.2, np = 2, plen = 1,
            days = 1e78)
  expect_error(.Call(C_clab_r_svk, "erlmap", a),
               "`days` must be one whole number", fixed = TRUE)
  a$days <- 2
  a$np <- 1e78
  expect_error(.Call(C_clab_r_svk, "erlmap", a),
               "`np` must be one whole number", fixed = TRUE)
})
