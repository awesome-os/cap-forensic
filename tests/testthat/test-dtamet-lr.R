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
    expect_true(r$lrposlo <= r$lrpos && r$lrpos <= r$lrposhi)
    expect_true(r$lrneglo <= r$lrneg && r$lrneg <= r$lrneghi)
    expect_true(all(is.finite(c(r$lrposlo, r$lrposhi, r$lrneglo, r$lrneghi))))
    expect_true(r$lrposlo > 0 && r$lrneglo >= 0)
  }
})

test_that("the bounds are the variance the fit reports, transformed", {
  # an independent path to the same number: finite differences of log(LR) to
  # get the gradient, rather than the closed form the kernel uses
  for (m in c("ml", "np")) {
    r <- dtamet(dt_tp, dt_fn, dt_tn, dt_fp, method = m)
    vc <- r$vcov
    if (m == "ml") {
      # the fit holds its covariance on the logit scale
      se <- function(d) stats::plogis(r$coef[["muA"]] + d[1L])
      sp <- function(d) stats::plogis(r$coef[["muB"]] + d[2L])
    } else {
      se <- function(d) r$se[["est"]] + d[1L]
      sp <- function(d) r$sp[["est"]] + d[2L]
    }
    f <- function(d) log(se(d) / (1 - sp(d)))
    h <- 1e-6
    g <- c(
      (f(c(h, 0)) - f(c(-h, 0))) / (2 * h),
      (f(c(0, h)) - f(c(0, -h))) / (2 * h)
    )
    v <- as.numeric(crossprod(g, vc %*% g))
    z <- stats::qnorm(0.975)
    expect_equal(exp(log(r$lrpos) - z * sqrt(v)), r$lrposlo, tolerance = 1e-6)
    expect_equal(exp(log(r$lrpos) + z * sqrt(v)), r$lrposhi, tolerance = 1e-6)
  }
})

test_that("a wider level gives a wider interval", {
  a <- dtamet(dt_tp, dt_fn, dt_tn, dt_fp, method = "np", level = 0.95)
  b <- dtamet(dt_tp, dt_fn, dt_tn, dt_fp, method = "np", level = 0.99)
  expect_true(b$lrposlo < a$lrposlo)
  expect_true(b$lrposhi > a$lrposhi)
})

test_that("a ratio at the edge of the unit interval has no interval", {
  # every case positive: se = 1 and sp = 1, so LR+ is infinite and LR- is zero
  r <- dtamet(c(2, 2), c(0, 0), c(2, 2), c(0, 0), method = "np")
  expect_true(is.na(r$lrposlo) || is.finite(r$lrposlo))
  expect_true(all(is.na(c(r$lrposlo, r$lrposhi, r$lrneglo, r$lrneghi))))
})

test_that(".dtlr() refuses a covariance that is not positive definite", {
  bad <- matrix(c(1, NA_real_, NA_real_, 1), 2L, 2L)
  expect_true(all(is.na(.dtlr(0.8, 0.9, bad, 1.96, logit = FALSE))))

  ok <- matrix(c(0.01, 0, 0, 0.01), 2L, 2L)
  p <- .dtlr(0.8, 0.9, ok, 1.96, logit = FALSE)
  expect_true(p[1L, 1L] < 0.8 / (1 - 0.9))
  expect_true(p[1L, 2L] > 0.8 / (1 - 0.9))
})
