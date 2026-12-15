# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# The lagged rates of a tiny service rate used to run past the period grid's
# precision and dereference an empty window. The load is then too large to
# count servers for, which must be a refusal rather than a crash.
test_that("erlstf refuses an uncountable load after lag(mix)", {
  expect_error(
    erlstf(c(10, 30, 20, 5, 7, 9), mu = 4e-17, tgt = 0.3, by = "pw",
           lag = "mix", plen = 0.5),
    "needs more servers than can be counted"
  )
})
