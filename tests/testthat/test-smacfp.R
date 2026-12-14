# smacf(p > 2, p = Inf, smooth =): Groenen, Heiser and Meulman (1999).

.mkd <- function(X, p) {
  n <- nrow(X)
  D <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    a <- abs(X[i, ] - X[j, ])
    D[i, j] <- if (is.infinite(p)) max(a) else sum(a^p)^(1 / p)
  }
  D
}

.rst <- function(X, D, p) {
  E <- .mkd(X, p)
  sum((D - E)[upper.tri(D)]^2)
}

# brute force: the lowest stress over many Nelder-Mead runs, plain R
.bf <- function(D, p, m = 2, k = 40) {
  n <- nrow(D)
  set.seed(7)
  b <- Inf
  for (r in seq_len(k)) {
    o <- stats::optim(rnorm(n * m), function(v) .rst(matrix(v, n), D, p),
                      control = list(maxit = 4000, reltol = 1e-14))
    o <- stats::optim(o$par, function(v) .rst(matrix(v, n), D, p),
                      control = list(maxit = 4000, reltol = 1e-14))
    b <- min(b, o$value)
  }
  b
}

.skip_memcheck_search <- function() {
  if (Sys.getenv("CRIMLAB_MEMCHECK") == "1") {
    testthat::skip("brute-force search is too slow under memcheck")
  }
}

X0 <- cbind(c(0, 1, 3, 0.5, 2), c(0, 2, 1, -1, 3))
Dn <- matrix(c(0, 2.1, 3.3, 1.2, 3.9,
               2.1, 0, 2.6, 2.7, 1.8,
               3.3, 2.6, 0, 2.4, 1.9,
               1.2, 2.7, 2.4, 0, 3.6,
               3.9, 1.8, 1.9, 3.6, 0), 5)

test_that("smacf recovers error-free Minkowski p = 3 and dominance data", {
  for (p in c(3, 5, Inf)) {
    D <- .mkd(X0, p)
    r <- smacf(D, p = p, nstart = 10, smooth = 20, maxit = 2000, tol = 1e-12)
    expect_lt(r$stress, 1e-5)
    expect_equal(r$stress, .rst(r$coords, D, p), tolerance = 1e-8)
    expect_identical(r$p, p)
    expect_identical(r$smooth, 20L)
  }
})

test_that("smacf p = 3 reaches the brute-force minimum with smoothing", {
  .skip_memcheck_search()
  r <- smacf(Dn, p = 3, nstart = 10, smooth = 20, maxit = 3000, tol = 1e-12)
  expect_equal(r$stress, .rst(r$coords, Dn, 3), tolerance = 1e-8)
  expect_lt(r$stress, .bf(Dn, 3) + 1e-4)
})

test_that("smacf p = Inf: the global minimum is a fixed point", {
  .skip_memcheck_search()
  # brute force (Nelder-Mead, 40 starts) finds 0.0981818; the majorisation
  # returns to it from a perturbed start, but smoothed random starts do not
  # reach its narrow basin on these data (best 0.30375)
  set.seed(7)
  b <- Inf
  for (r in 1:40) {
    o <- stats::optim(rnorm(10), function(v) .rst(matrix(v, 5), Dn, Inf),
                      control = list(maxit = 4000, reltol = 1e-14))
    o <- stats::optim(o$par, function(v) .rst(matrix(v, 5), Dn, Inf),
                      control = list(maxit = 4000, reltol = 1e-14))
    if (o$value < b) {
      b <- o$value
      X <- matrix(o$par, 5)
    }
  }
  expect_equal(b, 0.0981818181818, tolerance = 1e-6)
  set.seed(1)
  r <- smacf(Dn, p = Inf, init = X + rnorm(10, sd = 0.05), maxit = 5000,
             tol = 1e-12)
  expect_equal(r$stress, b, tolerance = 1e-6)
  s <- smacf(Dn, p = Inf, nstart = 10, smooth = 20, maxit = 3000,
             tol = 1e-12)
  u <- smacf(Dn, p = Inf, nstart = 10, maxit = 3000, tol = 1e-12)
  expect_lt(s$stress, u$stress)
  # what is not guaranteed (the paper's own caveat, section 5.2): smoothed
  # dominance starts miss the narrow basin, whatever e0
  for (f in c(0.25, 1)) {
    e <- smacf(Dn, p = Inf, nstart = 10, smooth = 20, maxit = 3000,
               tol = 1e-12, eps0 = f * 2 * max(Dn))
    expect_gt(e$stress, b + 0.1)
  }
  # smoothing with q = 21 (their KYST approximation), then q = Inf from it
  q <- smacf(Dn, p = 21, nstart = 100, smooth = 20, maxit = 3000, tol = 1e-12)
  r2 <- smacf(Dn, p = Inf, init = q$coords, maxit = 5000, tol = 1e-12)
  expect_equal(r2$stress, b, tolerance = 1e-6)
})

test_that("each start of smacf p > 2 is a descent from its start", {
  set.seed(3)
  S <- matrix(rnorm(10), 5)
  for (p in c(2.5, 4, Inf)) {
    r <- smacf(Dn, p = p, init = S, maxit = 500)
    expect_lte(r$stress, .rst(S, Dn, p) + 1e-12)
  }
})

test_that("distance smoothing with p <= 2 gives a consistent fit", {
  .skip_memcheck_search()
  for (p in c(1, 1.5, 2)) {
    r <- smacf(Dn, p = p, smooth = 10, maxit = 1000, tol = 1e-12)
    expect_equal(r$stress, .rst(r$coords, Dn, p), tolerance = 1e-8)
    expect_lt(r$stress, .bf(Dn, p, k = 10) + 0.05)
  }
})

test_that("smacf refuses p below 1 and a negative smooth", {
  expect_error(smacf(Dn, p = 0.5), "p")
  expect_error(smacf(Dn, smooth = -1), "smooth")
  expect_error(smacf(Dn, smooth = 1.5), "smooth")
})

test_that("smacf with p = 2 and smooth = 0 is unchanged", {
  a <- smacf(Dn)
  b <- smacf(Dn, smooth = 0)
  expect_identical(a, b)
})
