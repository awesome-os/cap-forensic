# The interval of a likelihood ratio: the delta method on the log scale, and
# the cases where there is no interval to give.

# the counts the help page uses
dt_tp <- c(46, 23, 73, 59, 67, 29, 30, 58)
dt_fn <- c(16, 9, 13, 12, 9, 16, 20, 14)
dt_tn <- c(79, 66, 82, 85, 79, 49, 48, 31)
dt_fp <- c(32, 11, 19, 20, 27, 19, 5, 18)

test_that("both fits report bounds that bracket the ratio", {
  for (m in c("ml", "np")) {
    r <- dtamet(dt_tp, dt_fn, dt_tn, dt_fp, method = m)
    expect_identical(r$lrpos, r$se[["est"]] / (1 - r$sp[["est"]]))
    expect_lte(r$lrposlo, r$lrpos)
    expect_lte(r$lrpos, r$lrposhi)
    expect_lte(r$lrneglo, r$lrneg)
    expect_lte(r$lrneg, r$lrneghi)
    expect_true(all(is.finite(c(r$lrposlo, r$lrposhi, r$lrneglo, r$lrneghi))))
    expect_gt(r$lrposlo, 0)
    expect_gte(r$lrneglo, 0)
  }
})

test_that("both bounds use finite-difference gradients on the fit scale", {
  # An independent path to both numbers: perturb the fitted parameters, not
  # the probabilities after a logit fit; include the covariance off-diagonal.
  for (m in c("ml", "np")) {
    r <- dtamet(dt_tp, dt_fn, dt_tn, dt_fp, method = m)
    vc <- r$vcov
    expect_gt(abs(vc[1L, 2L]), 0)
    if (m == "ml") {
      # the fit holds its covariance on the logit scale
      se <- function(d) stats::plogis(r$coef[["muA"]] + d[1L])
      sp <- function(d) stats::plogis(r$coef[["muB"]] + d[2L])
    } else {
      se <- function(d) r$se[["est"]] + d[1L]
      sp <- function(d) r$sp[["est"]] + d[2L]
    }
    fs <- list(
      pos = function(d) log(se(d) / (1 - sp(d))),
      neg = function(d) log((1 - se(d)) / sp(d))
    )
    for (side in names(fs)) {
      f <- fs[[side]]
      h <- 1e-6
      g <- c(
        (f(c(h, 0)) - f(c(-h, 0))) / (2 * h),
        (f(c(0, h)) - f(c(0, -h))) / (2 * h)
      )
      v <- as.numeric(crossprod(g, vc %*% g))
      z <- stats::qnorm(0.975)
      est <- r[[paste0("lr", side)]]
      expect_equal(exp(log(est) - z * sqrt(v)),
                   r[[paste0("lr", side, "lo")]], tolerance = 1e-6)
      expect_equal(exp(log(est) + z * sqrt(v)),
                   r[[paste0("lr", side, "hi")]], tolerance = 1e-6)
    }
  }
})

test_that("a wider level gives a wider interval", {
  a <- dtamet(dt_tp, dt_fn, dt_tn, dt_fp, method = "np", level = 0.95)
  b <- dtamet(dt_tp, dt_fn, dt_tn, dt_fp, method = "np", level = 0.99)
  expect_lt(b$lrposlo, a$lrposlo)
  expect_gt(b$lrposhi, a$lrposhi)
})

test_that("a ratio at the edge of the unit interval has no interval", {
  # every case positive: se = 1 and sp = 1, so LR+ is infinite and LR- is zero
  r <- dtamet(c(2, 2), c(0, 0), c(2, 2), c(0, 0), method = "np")
  expect_true(is.na(r$lrposlo) || is.finite(r$lrposlo))
  expect_true(all(is.na(c(r$lrposlo, r$lrposhi, r$lrneglo, r$lrneghi))))
})

test_that(".dtlr() refuses missing and non-positive-definite covariances", {
  missing <- matrix(c(1, NA_real_, NA_real_, 1), 2L, 2L)
  # Eigenvalues 3 and -1, although both LR gradients have positive quadratic
  # forms on either parameter scale. Checking only g'Vg would accept this.
  indefinite <- matrix(c(1, 2, 2, 1), 2L, 2L)
  zero <- matrix(0, 2L, 2L)
  for (logit in c(FALSE, TRUE)) {
    expect_true(all(is.na(.dtlr(0.8, 0.9, missing, 1.96, logit))))
    expect_true(all(is.na(.dtlr(0.8, 0.9, indefinite, 1.96, logit))))
    expect_true(all(is.na(.dtlr(0.8, 0.9, zero, 1.96, logit))))
  }

  ok <- matrix(c(0.01, 0.002, 0.002, 0.01), 2L, 2L)
  p <- .dtlr(0.8, 0.9, ok, 1.96, logit = FALSE)
  expect_lt(p[1L, 1L], 0.8 / (1 - 0.9))
  expect_gt(p[1L, 2L], 0.8 / (1 - 0.9))
  expect_lt(p[2L, 1L], (1 - 0.8) / 0.9)
  expect_gt(p[2L, 2L], (1 - 0.8) / 0.9)
})

test_that(".dtlr() returns NA when finite variance gives non-finite bounds", {
  # Both directional quadratic forms are finite and positive, but their
  # exponential lower and upper bounds underflow and overflow respectively.
  large <- diag(1e300, 2L)
  for (logit in c(FALSE, TRUE)) {
    lr <- .dtlr(0.8, 0.9, large, 1.96, logit)
    expect_true(all(is.na(lr)))
  }
  # The quadratic-form overflow path is distinct from the exp() path.
  expect_true(all(is.na(.dtlr(0.8, 0.9, diag(1e308, 2L), 1.96, FALSE))))
})

# The development coverage helper takes LR+/LR- coverage, missing intervals,
# then replicates; test its denominators and Monte Carlo standard errors here.
test_that("coverage uses each ratio's denominator and Monte Carlo SE", {
  root <- normalizePath(test_path("..", ".."))
  helper <- file.path(root, "dev", "dtcvr.R")
  skip_if_not(file.exists(helper), "development helper is not installed")
  source(helper)
  # LR+: 7 covered of 12 - 2 available intervals; LR-: 8 of 12 - 1.
  r <- dtcvr(c(7, 8, 2, 1, 12))
  expect_identical(r$n, c(10, 11))
  expect_identical(r$p, c(7 / 10, 8 / 11))
  expect_identical(r$mcse, sqrt(r$p * (1 - r$p) / r$n))
  expect_identical(r$miss, c(2, 1))
})
