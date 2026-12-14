# wdlng(), crcar() and gbtrj() (R/pnl.R). The expected values are written
# out by hand from the definitions in the help pages; the trajectory
# model is also checked against 'lcmm' 2.2.2 (hlme(), R 4.6.1).

wide <- function() {
  data.frame(
    PUBID = 1:3, SEX = c("(1) Male", "(2) Female", "(1) Male"),
    DESTROY_CY14 = c("(0) No", "(1) Yes", ""),
    DESTROY_CY15 = c("(1) Yes", "(0) No", "(0) No"),
    ASSAULT_CY15 = c("(0) No", "", "(1) Yes"),
    BDATE_Y = c(1981, 1982, 1983)
  )
}

test_that("wdlng() makes one row per person and period", {
  l <- wdlng(wide(), id = "PUBID", keep = "SEX")
  expect_named(l, c("PUBID", "time", "SEX", "DESTROY", "ASSAULT"))
  expect_identical(l[["PUBID"]], rep(1:3, each = 2))
  expect_identical(l[["time"]], rep(c(14, 15), 3))
  expect_identical(l[["SEX"]], c(1, 1, 2, 2, 1, 1))
  expect_identical(l[["DESTROY"]], c(0, 1, 1, 0, NA, 0))
  # ASSAULT is asked at 15 only: NA at 14
  expect_identical(l[["ASSAULT"]], c(NA, 0, NA, NA, NA, 1))
  expect_identical(attr(l, "unparsed"), "BDATE_Y")
  t <- wdlng(wide(), id = "PUBID", codes = FALSE)
  expect_identical(t[["DESTROY"]], c("(0) No", "(1) Yes", "(1) Yes",
                                     "(0) No", "", "(0) No"))
  expect_identical(attr(t, "unparsed"), c("SEX", "BDATE_Y"))
})

test_that("wdlng() reads other patterns of names", {
  d <- data.frame(id = 1:2, CY1_a = 1:2, CY12_a = 3:4, CY3b = 5:6,
                  f = factor(c("u", "v")))
  l <- wdlng(d, "id", prefix = "CY", pos = "start", keep = "f")
  expect_identical(l[["time"]], c(1, 12, 1, 12))
  expect_identical(l[["a"]], c(1L, 3L, 2L, 4L))
  expect_identical(l[["f"]], c("u", "u", "v", "v"))
  expect_identical(attr(l, "unparsed"), "CY3b")
  # no separator, no prefix: the shortest item, all the digits
  l <- wdlng(data.frame(id = 1, x2001 = 5, x2002 = 6), "id", sep = "",
             prefix = "")
  expect_identical(l[["time"]], c(2001, 2002))
  expect_identical(l[["x"]], c(5, 6))
  # the digits of the period at the start, the item after them
  l <- wdlng(data.frame(id = 1, CY14 = 2), "id", sep = "", pos = "start")
  expect_named(l, c("id", "time", "4"))
  expect_identical(l[["time"]], 1)
  # an item numbers in one period and text in another: text
  l <- wdlng(data.frame(id = 1, a_CY1 = 2, a_CY2 = "z"), "id", codes = FALSE)
  expect_identical(l[["a"]], c("2", "z"))
})

test_that("wdlng() goes back to wide", {
  l <- wdlng(wide(), id = "PUBID", keep = "SEX")
  w <- wdlng(l, id = "PUBID", keep = "SEX", long = FALSE)
  expect_named(w, c("PUBID", "SEX", "DESTROY_CY14", "DESTROY_CY15",
                    "ASSAULT_CY14", "ASSAULT_CY15"))
  expect_identical(w[["DESTROY_CY14"]], c(0, 1, NA))
  expect_identical(w[["ASSAULT_CY15"]], c(0, NA, 1))
  s <- wdlng(l, id = "PUBID", long = FALSE, sep = ".", prefix = "",
             pos = "start")
  expect_true(all(c("14.DESTROY", "15.SEX") %in% names(s)))
  # a person whose periods are all missing keeps a row
  l2 <- data.frame(id = c(1, 1, 2), time = c(1, 2, NA), v = 1:3)
  w2 <- wdlng(l2, "id", long = FALSE)
  expect_identical(w2[["id"]], c(1, 2))
  expect_identical(w2[["v_CY1"]], c(1L, NA))
})

test_that("wdlng() reads the codes of each period's column", {
  # one period in labelled codes, the other in numbers
  w <- data.frame(pid = 1:3, A_CY14 = c("(0) No", "(1) Yes", ""),
                  A_CY15 = c(1, 0, NA))
  l <- wdlng(w, "pid")
  expect_identical(l[["A"]], c(0, 1, 1, 0, NA, NA))
  expect_identical(wdlng(w, "pid", codes = FALSE)[["A"]],
                   c("(0) No", "1", "(1) Yes", "0", "", NA))
})

test_that("wdlng() refuses what it cannot reshape", {
  d <- wide()
  expect_error(wdlng(list(a = 1), "a"), "`d` must be a data frame")
  expect_error(wdlng(d, id = "ID"), "no column named ID")
  expect_error(wdlng(d, id = 1), "`id` must be one piece of text")
  expect_error(wdlng(d, "PUBID", keep = NA_character_),
               "column names must be text")
  expect_error(wdlng(d, "PUBID", sep = 1), "`sep` must be one piece")
  expect_error(wdlng(d, "PUBID", prefix = "Z"),
               "no column name has the form <item>_Z<period>")
  expect_error(wdlng(d, "PUBID", prefix = "Z", pos = "start"),
               "the form Z<period>_<item>")
  expect_error(wdlng(data.frame(i = 1, a_CY1 = 1, a_CY01 = 2), "i"),
               "two columns hold one item for one period")
  expect_error(wdlng(data.frame(i = 1, time_CY1 = 1), "i"),
               "an item has the name of `id`, `time` or a `keep` column")
  expect_error(wdlng(d, "PUBID", long = NA), "`long` must be TRUE or FALSE")
  expect_error(wdlng(d, "PUBID", pos = "mid"), "`pos` must be one of")
  l <- data.frame(id = c(1, 1), time = c(1, 1), v = 1:2)
  expect_error(wdlng(l, "id", long = FALSE),
               "a person has two rows for one period")
  l$time <- c("a", "b")
  expect_error(wdlng(l, "id", long = FALSE), "`time` must name a numeric")
  expect_error(wdlng(l, "id", long = FALSE, time = "t"), "no column named t")
})

careers <- function() {
  data.frame(
    id = rep(1:4, each = 6), age = rep(14:19, 4),
    n = c(0, 1, 2, 0, 0, 0,  0, 0, 0, 0, 0, 0,
          1, 3, 2, 4, 1, 2,  0, NA, 1, 0, NA, NA)
  )
}

test_that("crcar() gives each person's career", {
  r <- crcar(careers(), id = "id", y = "n", time = "age", k = 2)
  p <- r[["per"]]
  expect_named(p, c("id", "nobs", "first", "last", "ever", "onset",
                    "lastoff", "career", "active", "total", "lambda",
                    "gap", "chronic", "status"))
  expect_identical(p[["nobs"]], c(6, 6, 6, 3))
  expect_identical(p[["last"]], c(19, 19, 19, 17))
  expect_identical(p[["ever"]], c(TRUE, FALSE, TRUE, TRUE))
  expect_identical(p[["onset"]], c(15, NA, 14, 16))
  expect_identical(p[["career"]], c(1, NA, 5, 0))
  expect_identical(p[["active"]], c(2, 0, 6, 1))
  expect_identical(p[["total"]], c(3, 0, 13, 1))
  expect_equal(p[["lambda"]], c(1.5, NA, 13 / 6, 1), tolerance = 1e-15)
  expect_identical(p[["gap"]], c(1, NA, 1, NA))
  expect_identical(p[["chronic"]], c(FALSE, FALSE, TRUE, FALSE))
  # person 4 offended at 16 and is seen once after (17): not 2 clean
  # periods, so still active by the rule
  expect_identical(p[["status"]], c("desisted", "never", "active", "active"))
  k3 <- crcar(careers(), id = "id", y = "n", time = "age")
  expect_identical(k3[["per"]][["status"]][[1L]], "desisted")
  expect_identical(k3[["k"]], 3)
})

test_that("crcar() gives participation, frequency and concentration", {
  r <- crcar(careers(), id = "id", y = "n", time = "age", k = 2)
  q <- r[["pop"]]
  expect_identical(q[["n"]], c(4L, 3L, 4L, 4L, 3L, 3L))
  expect_identical(q[["off"]], c(1L, 2L, 3L, 1L, 1L, 1L))
  expect_equal(q[["prev"]], c(1 / 4, 2 / 3, 3 / 4, 1 / 4, 1 / 3, 1 / 3),
               tolerance = 1e-15)
  # at 17: persons 1, 3 and 4 have offended by then, of 4 observed
  expect_equal(q[["cum"]][[4L]], 3 / 4, tolerance = 1e-15)
  expect_equal(q[["lambda"]], c(1, 2, 5 / 3, 4, 1, 2), tolerance = 1e-15)
  expect_equal(q[["rate"]], q[["prev"]] * q[["lambda"]], tolerance = 1e-15)
  s <- r[["stat"]]
  expect_equal(
    s,
    c(persons = 4, offenders = 3, prev = 0.75, lambda = 17 / 9,
      mean = 17 / 3, chronic = 1, chrshare = 13 / 17,
      # Gini of 0, 1, 3, 13: 2 * (1*0 + 2*1 + 3*3 + 4*13) / (4 * 17) - 5 / 4
      gini = 2 * 63 / 68 - 5 / 4),
    tolerance = 1e-14
  )
  expect_identical(r[["top"]][["units"]], c(1, 1, 1))
  expect_equal(r[["top"]][["share"]], rep(13 / 17, 3), tolerance = 1e-14)
  expect_output(print(r), "crcar: 4 persons, 3 offenders")
})

test_that("crcar() handles people never observed and no offences", {
  d <- rbind(careers(), data.frame(id = 9, age = 14:15, n = NA))
  p <- crcar(d, "id", "n", "age")[["per"]]
  expect_identical(p[["nobs"]][[5L]], 0)
  expect_true(all(is.na(unlist(p[5L, -(1:2)]))))
  z <- crcar(data.frame(i = 1:2, t = 1, y = 0), "i", "y", "t")
  expect_null(z[["top"]])
  expect_identical(z[["stat"]][["gini"]], NA_real_)
  expect_identical(z[["stat"]][["mean"]], NA_real_)
  # labelled codes as y
  w <- data.frame(i = 1, t = 1:2, y = c("(0) No", "(1) Yes"))
  expect_identical(crcar(w, "i", "y", "t")[["per"]][["onset"]], 2)
})

test_that("crcar() refuses what it cannot read", {
  d <- careers()
  expect_error(crcar(d, "id", "n", "age", k = 0), "`k` must be at least 1")
  expect_error(crcar(d, "id", "n", "age", chr = 0.5), "`chr` must be at")
  expect_error(crcar(d, "id", "n", "age", top = 0),
               "`top` must be fractions above 0 and at most 1")
  expect_error(crcar(d, "id", "n", "age", top = 2),
               "`top` must be fractions above 0 and at most 1")
  expect_error(crcar(d, "id", "n"), "no column named time")
  expect_error(crcar(d, "id", 3, "age"), "`y` must be one piece of text")
  d2 <- d
  d2$n[[1L]] <- -1
  expect_error(crcar(d2, "id", "n", "age"), "counts from 0, or NA")
  d2$n <- "a"
  expect_error(crcar(d2, "id", "n", "age"), "counts from 0, or NA")
  d2 <- d
  d2$n[[1L]] <- 0.5
  expect_error(crcar(d2, "id", "n", "age"), "counts from 0, or NA")
  d2 <- d
  d2$age[[1L]] <- NA
  expect_error(crcar(d2, "id", "n", "age"), "`time` must name a column")
  expect_error(crcar(rbind(d, d[1L, ]), "id", "n", "age"),
               "a person has two rows for one period")
})

# Four people at three periods, two groups of constant rates.
pois4 <- function() {
  data.frame(id = rep(1:4, each = 3), t = rep(1:3, 4),
             y = c(0, 0, 1, 0, 1, 0, 2, 3, 4, 5, 3, 4))
}

test_that("gbtrj() refuses an empty time column name", {
  expect_error(gbtrj(pois4(), "id", "y", time = "", deg = 3),
               "no column named .", fixed = TRUE)
})

test_that("gbtrj() makes one EM step as written by hand", {
  expect_warning(r <- gbtrj(pois4(), "id", "y", "t", k = 2, deg = 0,
                            maxit = 1),
                 "gbtrj: the fit did not converge in 1 iterations")
  # start: means 1/3, 1/3, 3 and 4 cut at the median, groups 1 1 2 2;
  # the M-step gives shares 1/2 and the groups' means as rates (the
  # Newton step from log(mean) is 0 for a constant rate)
  la <- c(2 / 6, 21 / 6)
  expect_equal(exp(r[["coef"]][["est"]]), la, tolerance = 1e-14)
  s <- c(1, 1, 9, 12)
  L <- vapply(la, function(l) s * log(l) - 3 * l, numeric(4))
  tau <- exp(L) / rowSums(exp(L))
  expect_equal(r[["post"]][["p1"]], tau[, 1L], tolerance = 1e-12)
  ll <- sum(log(0.5 * rowSums(exp(L)))) - sum(lgamma(pois4()$y + 1))
  expect_equal(r[["stat"]][["loglik"]], ll, tolerance = 1e-13)
  expect_identical(r[["stat"]][["conv"]], 0)
})

test_that("gbtrj() converges to the fixed point of EM", {
  r <- gbtrj(pois4(), "id", "y", "t", k = 2, deg = 0, tol = 1e-12,
             maxit = 2000)
  tau <- unname(as.matrix(r[["post"]][c("p1", "p2")]))
  s <- c(1, 1, 9, 12)
  expect_equal(r[["groups"]][["share"]], colMeans(tau), tolerance = 1e-8)
  expect_equal(exp(r[["coef"]][["est"]]),
               colSums(tau * s) / colSums(tau * 3), tolerance = 1e-8)
  expect_identical(r[["stat"]][["conv"]], 1)
  expect_identical(r[["post"]][["group"]], c(1L, 1L, 2L, 2L))
  expect_identical(r[["groups"]][["n"]], c(2L, 2L))
  g <- r[["groups"]]
  # 1 - avepp as the mean posterior of the other group over those assigned
  gr <- r[["post"]][["group"]]
  qq <- vapply(1:2, function(j) mean(tau[gr == j, 3 - j]), 0)
  expect_equal(qq, 1 - g[["avepp"]], tolerance = 1e-6)
  expect_equal(g[["occ"]],
               (g[["avepp"]] / qq) /
                 (g[["share"]] / (1 - g[["share"]])), tolerance = 1e-12)
  ent <- 1 - sum(-tau * log(tau)) / (4 * log(2))
  expect_equal(r[["stat"]][["entropy"]], ent, tolerance = 1e-12)
  expect_equal(r[["stat"]][["bic"]],
               -2 * r[["stat"]][["loglik"]] + 3 * log(4), tolerance = 1e-14)
  expect_output(print(r), "gbtrj: poisson, 2 groups, 4 persons")
})

test_that("gbtrj() agrees with lcmm for a normal outcome", {
  set.seed(11)
  tt <- 1:8
  d <- do.call(rbind, lapply(1:80, function(i) {
    mu <- if (i <= 50) 2 + 0.3 * tt else 6 - 0.5 * tt + 0.05 * tt^2
    data.frame(id = i, t = tt, y = round(mu + rnorm(8, 0, 1), 3))
  }))
  d$y[c(5, 50, 300)] <- NA
  # censoring points outside the data: no period is censored
  r <- gbtrj(d, "id", "y", "t", k = 2, deg = 2, model = "cnorm",
             lo = -100, hi = 100, starts = 3)
  # lcmm 2.2.2: hlme(y ~ x + x2, mixture = ~ x + x2, random = ~ -1,
  # subject = "id", ng = 2) with x = (t - 4.5) / 3.5, convB = convL =
  # convG = 1e-10: log-likelihood -952.891273507277, intercepts 3.27714
  # and 4.79454, residual standard deviation 0.995581
  expect_equal(r[["stat"]][["loglik"]], -952.891273507277, tolerance = 1e-7)
  b0 <- r[["coef"]][r[["coef"]][["term"]] == "b0", "est"]
  expect_equal(b0, c(3.27714405, 4.79454125), tolerance = 1e-5)
  expect_equal(exp(r[["coef"]][["est"]][[7L]]), 0.99558106, tolerance = 1e-5)
  expect_identical(r[["center"]], 4.5)
  expect_identical(r[["scale"]], 3.5)
  expect_identical(r[["stat"]][["nobs"]], 637)
})

test_that("gbtrj() fits the zero-inflated, logit and censored models", {
  set.seed(7)
  age <- 12:20
  d <- do.call(rbind, lapply(1:40, function(i) {
    lam <- if (i <= 25) rep(0.2, 9) else exp(1 - 0.1 * (age - 16)^2)
    data.frame(id = i, age = age, n = rpois(9, lam))
  }))
  z <- gbtrj(d, "id", "n", "age", k = 2, deg = 1, model = "zip", starts = 2)
  expect_identical(z[["coef"]][["term"]][1:3], c("b0", "b1", "gamma"))
  expect_equal(sum(z[["groups"]][["share"]]), 1, tolerance = 1e-14)
  expect_identical(z[["stat"]][["npar"]], 7)
  d$b <- as.numeric(d$n > 0)
  g <- gbtrj(d, "id", "b", "age", k = 2, deg = 2, model = "logit")
  expect_true(all(g[["fit"]][["fit"]] > 0 & g[["fit"]][["fit"]] < 1))
  # counts censored at 0 and at 3
  d$c <- pmin(d$n, 3)
  cn <- gbtrj(d, "id", "c", "age", k = 2, deg = 1, model = "cnorm")
  expect_identical(cn[["coef"]][["term"]][[5L]], "logsigma")
  expect_true(is.na(cn[["coef"]][["group"]][[5L]]))
  expect_lte(cn[["stat"]][["entropy"]], 1)
  one <- gbtrj(d, "id", "n", "age", k = 1, deg = 0)
  expect_identical(one[["groups"]][["se"]], 0)
  expect_true(is.na(one[["groups"]][["occ"]]))
  expect_true(is.na(one[["stat"]][["entropy"]]))
  expect_equal(exp(one[["coef"]][["est"]]), mean(d$n), tolerance = 1e-10)
})

test_that("gbtrj() climbs where the zero-inflated Hessian is indefinite", {
  set.seed(7)
  age <- 12:24
  lam <- list(low = exp(-2 + 0 * age), peak = exp(1 - 0.08 * (age - 17)^2))
  d <- do.call(rbind, lapply(1:30, function(i) {
    data.frame(id = i, age = age,
               n = rpois(13, lam[[if (i <= 20) "low" else "peak"]]))
  }))
  z <- gbtrj(d, "id", "n", "age", k = 1, deg = 1, model = "zip")
  # the same likelihood maximised by optim(), x = (age - 18) / 6
  x <- (d$age - 18) / 6
  nll <- function(p) {
    la <- exp(p[[1L]] + p[[2L]] * x)
    om <- stats::plogis(p[[3L]])
    -sum(ifelse(d$n == 0, log(om + (1 - om) * exp(-la)),
                log(1 - om) + stats::dpois(d$n, la, log = TRUE)))
  }
  o <- stats::optim(c(0, 0, 0), nll, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 1000))
  expect_lt(abs(z[["stat"]][["loglik"]] + o[["value"]]), 1e-6)
  expect_equal(z[["coef"]][["est"]], o[["par"]], tolerance = 1e-5)
  se <- sqrt(diag(solve(stats::optimHess(o[["par"]], nll))))
  expect_equal(z[["coef"]][["se"]], se, tolerance = 1e-4)
  expect_identical(z[["stat"]][["conv"]], 1)
  # the shifted step where -h is not positive definite: src/t_trj.cpp
  # no step taken where one promises a gain: not converged, and said so
  local_mocked_bindings(.gbhalf = function() FALSE)
  expect_warning(s <- gbtrj(d, "id", "n", "age", k = 1, deg = 1,
                            model = "zip"),
                 "no step raised the log-likelihood")
  expect_identical(s[["stat"]][["conv"]], 0)
})

# the solver, the step halving, log(1 + exp(x)) and the standard errors of
# the shares without a covariance (.gbsese()) are kernels now: src/t_trj.cpp
# and src/gbt.h

test_that("gbtrj() refuses what it cannot fit", {
  d <- pois4()
  expect_error(gbtrj(d, "id", "y", "t", deg = 3),
               "`deg` must be below the number of distinct times, 3")
  expect_error(gbtrj(d, "id", "y", "t", deg = 9), "`deg` must be between")
  expect_error(gbtrj(d, "id", "y", "t", k = 0), "`k` must be between 1")
  expect_error(gbtrj(d, "id", "y", "t", starts = 6), "`starts` must be")
  expect_error(gbtrj(d, "id", "y", "t", maxit = 0), "`maxit` must be at")
  expect_error(gbtrj(d, "id", "y", "t", tol = 0), "`tol` must be positive")
  expect_error(gbtrj(d, "id", "y", "t", model = "nb"), "`model` must be")
  expect_error(gbtrj(d, "id", "y", "t", model = "logit"),
               "`y` must be 0 or 1 for model \"logit\"")
  expect_error(gbtrj(d, "id", "y", "t", model = "cnorm", lo = 1),
               "`lo` must be below `hi`, with every `y` between them")
  expect_error(gbtrj(d, "id", "y", "t", model = "cnorm", lo = "a"),
               "`lo` must be numeric")
  d$y[[1L]] <- 0.5
  expect_error(gbtrj(d, "id", "y", "t"),
               "`y` must be whole numbers for model \"poisson\"")
  d$y <- NA
  expect_error(gbtrj(d, "id", "y", "t"), "`y` has no observed value")
})

test_that("gbtrj() reports a degenerate fit without standard errors", {
  # two people and three groups: more groups than persons, refused (it
  # was fitted with an empty group and no standard error)
  expect_error(gbtrj(data.frame(id = 1:2, t = 1, y = c(0, 0)), "id", "y",
                     "t", k = 3, deg = 0),
               "`k` must be at most the number of persons (2)", fixed = TRUE)
  # one observation: no spread to start log sigma from
  r <- gbtrj(data.frame(id = 1, t = 1, y = 1), "id", "y", "t", k = 1,
             deg = 0, model = "cnorm", lo = 0, hi = 2)
  expect_identical(r[["coef"]][["term"]], c("b0", "logsigma"))
})

test_that("gbtrj() warns when it has not converged and gives no false se", {
  p <- data.frame(id = rep(1:30, each = 5), time = rep(1:5, 30),
                  y = as.numeric((rep(1:30, each = 5) * rep(1:5, 30)) %% 7 < 2))
  expect_warning(g <- gbtrj(p, "id", "y", k = 3, model = "logit", maxit = 3),
                 paste("gbtrj: the fit did not converge in 3 iterations",
                       "(`maxit`); it is not a maximum (`conv` is 0)"),
                 fixed = TRUE)
  expect_identical(unname(g$stat[c("iter", "conv")]), c(3, 0))
  s <- g$coef$se
  expect_false(any(.naeq(s, 0)))
  expect_identical(is.na(g$coef$z), is.na(s))
  expect_false(any(is.infinite(g$coef$z)))
  # converged: no warning
  expect_silent(h <- gbtrj(p, "id", "y", k = 1, model = "logit"))
  expect_identical(unname(h$stat[["conv"]]), 1)
  expect_error(gbtrj(p[p$id == 1, ], "id", "y", k = 2, model = "logit"),
               "`k` must be at most the number of persons (1)", fixed = TRUE)
})

test_that("crcar() says what `top` must be", {
  p <- data.frame(id = rep(1:4, each = 2), time = rep(1:2, 4), y = 1)
  for (v in list(2, 0, c(0.1, 1.5), -0.2)) {
    expect_error(crcar(p, "id", "y", top = v),
                 "crcar: `top` must be fractions above 0 and at most 1",
                 fixed = TRUE)
  }
  expect_identical(nrow(crcar(p, "id", "y", top = 1)$top), 1L)
})
