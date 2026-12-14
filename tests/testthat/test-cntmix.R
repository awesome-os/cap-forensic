# The count model with a random intercept per cluster (cntmix()), checked
# against the exact marginal likelihood and against repeated rows.

test_that("cntmix() finds the maximum of the marginal likelihood", {
  set.seed(3)
  g <- rep(1:4, each = 6)
  d <- rep(0:1, 12)
  y <- rpois(24, exp(-0.3 + 0.5 * d + c(-0.6, 0, 0.4, 0.8)[g]))
  f <- cntmix(y, data.frame(d = d), g, fam = "poisson")
  # the exact marginal likelihood by quadrature, at (b0, b1, sigma)
  ex <- function(b0, b1, s) {
    sum(vapply(
      1:4,
      function(j) {
        i <- g == j
        log(
          stats::integrate(
            function(u) {
              vapply(
                u,
                function(v) {
                  exp(sum(stats::dpois(
                    y[i],
                    exp(b0 + b1 * d[i] + v),
                    log = TRUE
                  )))
                },
                0
              ) *
                stats::dnorm(u, 0, s)
            },
            -8 * s,
            8 * s
          )$value
        )
      },
      0
    ))
  }
  b <- f$coef$est
  l0 <- ex(b[1], b[2], f$sigma)
  # the Laplace value is close to the exact one at the estimate
  expect_lt(abs(f$loglik - l0), 0.05)
  # and moving the treatment coefficient lowers the exact likelihood
  expect_lt(ex(b[1], b[2] + 0.1, f$sigma), l0)
  expect_lt(ex(b[1], b[2] - 0.1, f$sigma), l0)
  # relabelling the clusters changes nothing
  f2 <- cntmix(y, data.frame(d = d), letters[5 - g], fam = "poisson")
  expect_equal(f2$coef$est, f$coef$est, tolerance = 1e-6)
  errs(
    "cntmix",
    list(
      list("two clusters or more", y, data.frame(d = d), rep(1, 24)),
      list("0 throughout", 0 * y, data.frame(d = d), g),
      list("one complete row", y, data.frame(d = d[-1]), g),
      list("must be one of", y, data.frame(d = d), g, fam = "x")
    )
  )
})

test_that("cntmix() takes weights and a matrix, and says when theta runs off", {
  set.seed(1)
  g <- rep(1:6, each = 10)
  d <- rep(0:1, 30)
  # binomial counts are less dispersed than Poisson: theta runs off
  y <- stats::rbinom(
    60,
    3,
    stats::plogis(-0.5 + 0.4 * d + c(-0.3, 0, 0.2, 0.4, -0.1, 0.1)[g])
  )
  x <- data.frame(d = d)
  fp <- cntmix(y, x, g, fam = "poisson")
  # integer weights are the rows repeated
  w <- rep(1:3, 20)
  i <- rep(seq_along(y), w)
  fw <- cntmix(y, x, g, fam = "poisson", w = w)
  fr <- cntmix(y[i], data.frame(d = d[i]), g[i], fam = "poisson")
  expect_equal(
    fw$coef[c("est", "se")],
    fr$coef[c("est", "se")],
    tolerance = 1e-6
  )
  expect_equal(fw$sigma, fr$sigma, tolerance = 1e-6)
  expect_equal(fw$loglik, fr$loglik, tolerance = 1e-8)
  # a numeric matrix is its data frame
  expect_equal(cntmix(y, cbind(d = d), g, fam = "poisson"), fp,
               tolerance = testthat_tolerance())
  # the Poisson limit: the Poisson fit, theta named in fam
  fn <- cntmix(y, x, g, fam = "nb")
  expect_match(fn$fam, "^poisson \\(negative binomial theta .*Poisson limit\\)")
  expect_gt(as.numeric(sub(".*theta ([^:]+):.*", "\\1", fn$fam)), 1e6)
  expect_identical(fn$theta, NA_real_)
  expect_equal(fn$coef$est, fp$coef$est, tolerance = 1e-4)
  expect_equal(fn$coef$se, fp$coef$se, tolerance = 1e-3)
  # where the likelihood overflows, a very low value
  expect_equal(
    .cmlap(c(800, 0, 0), y, cbind(1, d), g, rep(1, 60), "poisson"),
    -1e300,
    tolerance = 1e-12
  )
  errs(
    "cntmix",
    list(
      list("one value per count", y, x, g, w = 1:3),
      list("a cluster for every count", y, x, g[-1]),
      list("a cluster for every count", y, x, replace(g, 1, NA))
    )
  )
  prt(fn, "^cntmix: poisson \\(negative binomial theta .*\n60 counts in 6 ")
  expect_false(any(grepl("theta [0-9.]+;", capture.output(print(fn)))))
  # an overdispersed sample keeps the negative binomial and shows theta
  yn <- stats::rnbinom(60, size = 1, mu = exp(0.5 + 0.4 * d))
  fb <- cntmix(yn, x, g, fam = "nb")
  expect_identical(fb$fam, "nb")
  prt(fb, "^cntmix: nb counts with a random intercept per cluster\n60 counts")
  expect_output(print(fb), paste0("theta ", format(fb$theta, digits = 4)))
  fb$conv <- 1L
  expect_output(print(fb), "\\(the optimiser did not converge\\)")
  # a singular Hessian (as when a column is given twice): no standard
  # error, the estimates as they were
  fit <- .cmfit
  local_mocked_bindings(.cmfit = function(...) {
    f <- fit(...)
    f$hess[] <- 0
    f
  })
  fs <- cntmix(y, x, g, fam = "poisson")
  expect_true(all(is.na(fs$coef[c("se", "z", "p", "lo", "hi")])))
  expect_identical(fs$coef$est, fp$coef$est)
})

test_that("cntmix() reports an aliased column as NA, with the reason", {
  set.seed(5)
  n <- 200
  g <- sample(10, n, TRUE)
  x <- rnorm(n)
  y <- rpois(n, exp(0.2 + 0.3 * x + rnorm(10, 0, 0.5)[g]))
  f <- cntmix(y, data.frame(x, k = 5, x2 = 2 * x), g, fam = "poisson")
  a <- cntmix(y, data.frame(x), g, fam = "poisson")
  expect_identical(f$coef$term, c("(Intercept)", "x", "k", "x2"))
  expect_false(anyNA(f$coef[1:2, ]))
  expect_true(all(is.na(f$coef[3:4, -1])))
  expect_equal(f$coef[1:2, ], a$coef, tolerance = 1e-6)
  expect_identical(f$notes, paste("k, x2: aliased with the other columns",
                                  "(constant, or collinear), dropped"))
  expect_identical(a$notes, character(0))
  expect_output(print(f), "note: k, x2: aliased")
  errs("cntmix", list(
    list("`level` must be one number strictly between 0 and 1", y,
         data.frame(x), g, level = 1),
    list("`level` must be one number strictly between 0 and 1", y,
         data.frame(x), g, level = 0)
  ))
})

test_that("cntmix() says when a 0/1 column separates the counts", {
  set.seed(6)
  n <- 200
  g <- sample(8, n, TRUE)
  d <- rbinom(n, 1, 0.3)
  f <- cntmix(rpois(n, 2) * (1 - d), data.frame(d), g, fam = "poisson")
  expect_identical(is.na(f$coef$se), c(FALSE, TRUE))
  expect_identical(f$notes,
                   "d: every count where it is 1 is 0, so its rate ratio is 0")
  f <- cntmix(rpois(n, 2) * d, data.frame(d), g, fam = "poisson")
  expect_identical(is.na(f$coef$est), c(TRUE, TRUE))
  expect_match(f$notes, "where it is 0 is 0, so its rate ratio is infinite")
})

test_that("a variance from the Hessian that is not positive is NA", {
  X <- cbind("(Intercept)" = 1, a = c(0, 1, 0, 1))
  e <- list(keep = 1:2, na = character(0), notes = NULL)
  fit <- list(par = c(0.1, 0.2, 0), hess = diag(c(1, -1, 1)), ll = -1,
              conv = 0, fam = "poisson", nb = FALSE)
  o <- .cmout(fit, X, e, rep(1, 4), c(1, 1, 2, 2), 0.95)
  expect_identical(is.na(o$coef$se), c(FALSE, TRUE))
  expect_identical(o$notes, paste("a: the Hessian gives no positive",
                                  "variance, so no standard error"))
  fit$hess <- matrix(0, 3, 3)
  o <- .cmout(fit, X, e, rep(1, 4), c(1, 1, 2, 2), 0.95)
  expect_identical(is.na(o$coef$se), c(TRUE, TRUE))
})

test_that("a text or factor covariate of one value is aliased, as a number", {
  set.seed(12)
  n <- 80
  g <- sample(8, n, TRUE)
  a <- rnorm(n)
  y <- rpois(n, exp(0.3 * a))
  k <- cntmix(y, data.frame(a = a, k = 5), g, fam = "poisson")
  for (v in list("same", factor("same"))) {
    f <- cntmix(y, data.frame(a = a, k = v), g, fam = "poisson")
    expect_identical(f$coef, k$coef)
    expect_identical(f$notes, k$notes)
  }
  # unnamed columns are named by position; the rest is refused in words
  f <- cntmix(y, stats::setNames(data.frame(a, a^2), c("", "")), g,
              fam = "poisson")
  expect_identical(f$coef$term, c("(Intercept)", "x1", "x2"))
  errs("cntmix", list(
    list("two columns named a", y,
         stats::setNames(data.frame(a, a), c("a", "a")), g),
    list("finite numbers, text", y, data.frame(a = replace(a, 1, Inf)), g),
    list("finite numbers, text", y, data.frame(a = Sys.Date() + seq_len(n)), g),
    list("`grp` must give a cluster", y, data.frame(a), as.list(g)),
    list("`y` must be between 0 and", replace(y, 1, 1e308), data.frame(a), g)
  ))
})

test_that("cntmix() takes an exposure as the offset log(expo)", {
  set.seed(7)
  g <- rep(1:10, each = 30)
  d <- rbinom(300, 1, 0.4)
  pop <- round(runif(300, 200, 3000))
  u <- rnorm(10, 0, 0.5)[g]
  yp <- rpois(300, pop / 1000 * exp(0.2 + 0.5 * d + u))
  yn <- rnbinom(300, size = 3, mu = pop / 1000 * exp(0.2 + 0.5 * d + u))
  x <- data.frame(d = d)
  # an exposure of 1 throughout is no exposure, to the last bit
  for (fm in c("poisson", "nb")) {
    expect_identical(cntmix(yn, x, g, fam = fm, expo = rep(1, 300)),
                     cntmix(yn, x, g, fam = fm))
  }
  # one exposure c throughout moves the intercept by -log(c), nothing else
  f1 <- cntmix(yp, x, g, fam = "poisson")
  f4 <- cntmix(yp, x, g, fam = "poisson", expo = rep(4, 300))
  tol <- if (Sys.getenv("CRIMLAB_MEMCHECK") == "1") 1e-6 else 1e-7
  expect_equal(f4$coef$est, f1$coef$est - c(log(4), 0), tolerance = tol)
  expect_equal(f4$coef$se, f1$coef$se, tolerance = tol)
  expect_equal(f4$sigma, f1$sigma, tolerance = tol)
  expect_equal(f4$loglik, f1$loglik, tolerance = 1e-9)
  # against glmmTMB 1.1.14 (Laplace), y ~ d + (1 | g) + offset(log(pop)):
  # intercept, d, their standard errors, sigma, log-likelihood (and theta)
  fp <- cntmix(yp, x, g, fam = "poisson", expo = pop)
  tp <- c(-6.72368346648732, 0.516707436748015, 0.146586576964187,
          0.0723258573144953, 0.429854764880151, -537.673236689245)
  expect_equal(unname(c(fp$coef$est, fp$coef$se, fp$sigma, fp$loglik)), tp,
               tolerance = 1e-6)
  fn <- cntmix(yn, x, g, fam = "nb", expo = pop)
  expect_identical(fn$fam, "nb")
  tn <- c(-6.76036273996191, 0.584134021060497, 0.15052857235777,
          0.105696285820355, 0.411703860006497, 2.96859713596559,
          -578.862572967926)
  expect_equal(
    unname(c(fn$coef$est, fn$coef$se, fn$sigma, fn$theta, fn$loglik)), tn,
    tolerance = 1e-5
  )
  errs("cntmix", list(
    list("`expo` must be positive", yp, x, g, expo = replace(pop, 1, 0)),
    list("`expo` must be positive", yp, x, g, expo = -pop),
    list("`expo` must be finite", yp, x, g, expo = replace(pop, 2, NA)),
    list("`expo` must have one value per count", yp, x, g, expo = pop[-1]),
    list("`expo` must be numeric", yp, x, g, expo = as.character(pop))
  ))
})

test_that("the variance parameters: errors, intervals and boundary tests", {
  r <- refget("cntmixvc")
  set.seed(2)
  g <- rep(1:12, each = 40)
  d <- rbinom(480, 1, 0.3)
  u <- rnorm(12, 0, 0.5)[g]
  y <- rpois(480, exp(-1 + 0.4 * d + u))
  yn <- rnbinom(480, size = 2, mu = exp(-0.5 + 0.4 * d + u))
  expect_identical(c(sum(y), sum(yn), sum(d)), r$inp)
  fp <- cntmix(y, data.frame(d = d), g, fam = "poisson")
  fn <- cntmix(yn, data.frame(d = d), g)
  # glmmTMB fits the same Laplace likelihood; the two optimisers stop
  # within about 1e-4 of each other, and the Hessians (numerical here,
  # automatic there) agree to about 1e-3
  expect_identical(fp$vc$kind, "wald-log")
  expect_equal(fp$vc$est, r$pois[["sd"]], tolerance = 1e-4)
  expect_equal(c(fp$vc$lo, fp$vc$hi), unname(r$pois[c("wald2", "wald3")]),
               tolerance = 1e-3)
  expect_identical(fn$vc$par, c("sigma", "theta"))
  expect_identical(fn$vc$kind, c("wald-log", "wald-log"))
  expect_equal(fn$vc$est, unname(r$nb[c("sd", "theta1")]), tolerance = 1e-4)
  expect_equal(c(fn$vc$lo, fn$vc$hi),
               unname(r$nb[c("wald2", "theta2", "wald3", "theta3")]),
               tolerance = 1e-3)
  # the delta method and the Wald interval on the log scale, from the
  # Hessian of the fit
  v <- solve(stats::optimHess(
    c(fp$coef$est, log(fp$sigma)),
    function(p) -.cmlap(p, y, cbind(1, d), g, rep(1, 480), "poisson")
  ))
  expect_equal(fp$vc$se, unname(fp$sigma) * sqrt(v[3, 3]), tolerance = 1e-6)
  expect_equal(fp$vc$hi / fp$vc$est, exp(qnorm(0.975) * sqrt(v[3, 3])),
               tolerance = 1e-6)
  # the profile interval where the Hessian is used for the Wald one: the
  # same region by the likelihood ratio, near glmmTMB's profile limits
  expect_gt(fp$lr0$stat, qchisq(0.95, 1))
  expect_identical(fp$lr0$p, 0.5 * pchisq(fp$lr0$stat, 1, lower.tail = FALSE))
  # sigma near 0: the boundary inside the region, a profile interval from 0
  set.seed(5)
  y3 <- rpois(480, exp(-1 + 0.4 * d + rnorm(12, 0, 0.05)[g]))
  f3 <- cntmix(y3, data.frame(d = d), g, fam = "poisson")
  expect_identical(f3$vc$kind, "profile")
  expect_identical(f3$vc$lo, 0)
  expect_gt(f3$lr0$p, 0.05)
  # the boundary is in the interval exactly when its test does not reject
  # at 1 - level: c is the 0.95 quantile of the 50:50 mixture
  expect_lte(f3$lr0$stat, qchisq(0.90, 1))
  # the upper limit is where the profile deviance meets the quantile
  hi <- log(f3$vc$hi)
  pf <- -stats::optim(f3$coef$est, function(b) {
    -.cmlap(c(b, hi), y3, cbind(1, d), g, rep(1, 480), "poisson")
  }, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12))$value
  expect_equal(2 * (f3$loglik - pf), qchisq(0.95, 1), tolerance = 1e-6)
  # nearly Poisson counts: theta's interval reaches Inf
  f4 <- cntmix(y, data.frame(d = d), g)
  expect_identical(f4$vc$kind[2L], "profile")
  expect_identical(f4$vc$hi[2L], Inf)
  expect_gt(f4$lr0$p[2L], 0.05)
  expect_output(print(f4), "variance parameters")
})

test_that("the intervals of sigma cover it at about their level", {
  skip_on_cran()
  # 60 fits of a fixed-seed design: 20 clusters of 15, sigma 0.6
  set.seed(11)
  g <- rep(1:20, each = 15)
  hit <- vapply(1:60, function(k) {
    y <- rpois(300, exp(0.2 + rnorm(20, 0, 0.6)[g]))
    f <- cntmix(y, data.frame(z = rep(1, 300)), g, fam = "poisson")
    f$vc$lo <= 0.6 && 0.6 <= f$vc$hi
  }, NA)
  # 95% nominal; 60 draws give a binomial standard error of about 0.03
  expect_gt(mean(hit), 0.85)
})
