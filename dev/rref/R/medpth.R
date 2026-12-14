#' Controlled and natural direct and indirect effects of a group
#'
#' Splits the gap in an outcome between two groups (in detention, in
#' charging, in admission) into the part that runs through a mediator
#' (prior record, offence seriousness, the department applied to) and the
#' part that does not: the natural direct and indirect effects of Pearl
#' (2001), both ways round, their interaction, and the controlled direct
#' effect at fixed mediator values, by the mediation formula on cells or
#' by two linear regressions.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{y_i}, group
#' \eqn{A_i}
#' (`a`), mediator \eqn{M_i} (`m`) and pre-group covariates \eqn{C_i} (`x`),
#' each case standing for \eqn{w_i} people (`w`: frequency weights, 1 by
#' default; \eqn{N = \sum_i w_i}{N = sum w_i}). \eqn{a_0} is the reference
#' group `ref`, \eqn{a_1} each other group in turn. \eqn{Y(a, m)} is the
#' outcome under group \eqn{a} and mediator \eqn{m}, \eqn{M(a)} the mediator
#' under group \eqn{a}, and
#' \deqn{\Psi(a, a^*) = E\big[Y(a, M(a^*))\big].}{Psi(a, a*) = E[Y(a,
#'   M(a*))].}
#' The estimands, for the contrast \eqn{a_1} against \eqn{a_0}:
#' \deqn{\begin{aligned}
#'   \mathrm{te} &= \Psi(a_1, a_1) - \Psi(a_0, a_0), \\
#'   \mathrm{nde0} &= \Psi(a_1, a_0) - \Psi(a_0, a_0), &
#'   \mathrm{nie1} &= \Psi(a_1, a_1) - \Psi(a_1, a_0), \\
#'   \mathrm{nde1} &= \Psi(a_1, a_1) - \Psi(a_0, a_1), &
#'   \mathrm{nie0} &= \Psi(a_0, a_1) - \Psi(a_0, a_0), \\
#'   \mathrm{int} &= \mathrm{nde1} - \mathrm{nde0} = \mathrm{nie1} -
#'   \mathrm{nie0}, &
#'   \mathrm{cde}(m) &= E[Y(a_1, m) - Y(a_0, m)],
#' \end{aligned}}{te = Psi(a1,a1) - Psi(a0,a0); nde0 = Psi(a1,a0) -
#'   Psi(a0,a0); nie1 = Psi(a1,a1) - Psi(a1,a0); nde1 = Psi(a1,a1) -
#'   Psi(a0,a1); nie0 = Psi(a0,a1) - Psi(a0,a0); int = nde1 - nde0 =
#'   nie1 - nie0; cde(m) = E[Y(a1,m) - Y(a0,m)],}
#' so that \eqn{\mathrm{te} = \mathrm{nde0} + \mathrm{nie1} = \mathrm{nde1} +
#' \mathrm{nie0}}{te = nde0 + nie1 = nde1 + nie0} exactly. `nde0` and `nie0`
#' are the pure natural direct and indirect effects, the "natural direct
#' effect" \eqn{E[Y_{X:=1, Z:=Z_{X:=0}} - Y_{X:=0, Z:=Z_{X:=0}}]}{E[Y(1,
#' Z(0)) - Y(0, Z(0))]} and "natural indirect effect"
#' \eqn{E[Y_{X:=0, Z:=Z_{X:=1}} - Y_{X:=0, Z:=Z_{X:=0}}]}{E[Y(0, Z(1)) -
#' Y(0, Z(0))]} of Barocas, Hardt and Narayanan (2023, ch. 5); these two do
#' not add up to `te` unless `int` is 0. `nie1` is the total indirect
#' effect, the one that completes `nde0` to `te`. `pm` is each row over
#' `te` (the share mediated, for `nie1` and `nie0`).
#'
#' @section Estimator est = "plug":
#' Discrete \eqn{M} and \eqn{C}: with cell means \eqn{\hat\mu(a, m, c)}{mu(a,
#' m, c)} of \eqn{y}, mediator shares \eqn{\hat p(m \mid a, c)}{p(m | a, c)},
#' group shares \eqn{\hat P(a \mid c)}{P(a | c)} and covariate shares
#' \eqn{\hat P(c)}{P(c)}, all weighted by \eqn{w}, the mediation formula
#' (Pearl 2001)
#' \deqn{\hat\Psi(a, a^*) = \sum_c \hat P(c) \sum_m \hat\mu(a, m, c)\,
#'   \hat p(m \mid a^*, c), \qquad \widehat{\mathrm{cde}}(m) = \sum_c
#'   \hat P(c) \big(\hat\mu(a_1, m, c) - \hat\mu(a_0, m, c)\big).}{Psi(a,
#'   a*) = sum_c P(c) sum_m mu(a, m, c) p(m | a*, c), cde(m) = sum_c P(c)
#'   (mu(a1, m, c) - mu(a0, m, c)).}
#' With `n`, `y` is the count of outcomes equal to 1 among `n` people of
#' the row (a cell table): the row becomes two rows of outcome 1 and 0
#' with weights \eqn{w y} and \eqn{w (n - y)}{w (n - y)}.
#'
#' @section Estimator est = "reg":
#' Numeric \eqn{M} (and numeric or factor columns \eqn{C}): weighted least
#' squares fits of
#' \deqn{E[Y \mid a, m, c] = \theta_0 + \theta_1' d + \theta_2 m +
#'   \theta_3' d\, m + \theta_4' c, \qquad E[M \mid a, c] = \beta_0 +
#'   \beta_1' d + \beta_2' c,}{E[Y | a, m, c] = th0 + th1'd + th2 m + th3'd m
#'   + th4'c, E[M | a, c] = b0 + b1'd + b2'c,}
#' \eqn{d} the indicators of the non-reference groups. For group \eqn{g}
#' with \eqn{\bar c}{cbar} the weighted mean of \eqn{C} and \eqn{b = \beta_0 +
#' \beta_2'\bar c}{b = b0 + b2'cbar} (VanderWeele 2015, ch. 2, averaged
#' over \eqn{C} at its mean because the formulas are linear in \eqn{c}):
#' \deqn{\begin{aligned}
#'   \mathrm{nde0} &= \theta_{1g} + \theta_{3g} b, &
#'   \mathrm{nie1} &= \beta_{1g} (\theta_2 + \theta_{3g}), \\
#'   \mathrm{nde1} &= \theta_{1g} + \theta_{3g} (b + \beta_{1g}), &
#'   \mathrm{nie0} &= \beta_{1g} \theta_2, \\
#'   \mathrm{int} &= \theta_{3g} \beta_{1g}, &
#'   \mathrm{cde}(m) &= \theta_{1g} + \theta_{3g} m .
#' \end{aligned}}{nde0 = th1g + th3g b; nie1 = b1g (th2 + th3g); nde1 =
#'   th1g + th3g (b + b1g); nie0 = b1g th2; int = th3g b1g; cde(m) = th1g +
#'   th3g m.}
#' Only the mean of \eqn{M} given \eqn{a, c} enters, so a 0/1 mediator
#' fitted as a linear probability model is allowed; the outcome is on the
#' difference scale (a 0/1 outcome as a linear probability model). The
#' logistic forms of VanderWeele (2015) and weighting estimators are not
#' implemented.
#'
#' @section Variance and tests:
#' Delta method on influence functions. For `"plug"`, the plug-in is the
#' nonparametric maximum likelihood estimate and its influence function is
#' the efficient one (Tchetgen Tchetgen and Shpitser 2012):
#' \deqn{\begin{aligned}
#'   \phi_i(a, a^*) ={}& \frac{1\{A_i = a\}\, p(M_i \mid a^*, C_i)}{P(a
#'   \mid C_i)\, p(M_i \mid a, C_i)} \big(y_i - \mu(a, M_i, C_i)\big) \\
#'   &+ \frac{1\{A_i = a^*\}}{P(a^* \mid C_i)} \big(\mu(a, M_i, C_i) -
#'   \eta(C_i)\big) + \eta(C_i) - \Psi(a, a^*),
#' \end{aligned}}{phi_i(a, a*) = 1{A_i = a} p(M_i | a*, C_i) / (P(a | C_i)
#'   p(M_i | a, C_i)) (y_i - mu(a, M_i, C_i)) + 1{A_i = a*} / P(a* | C_i)
#'   (mu(a, M_i, C_i) - eta(C_i)) + eta(C_i) - Psi(a, a*),}
#' \eqn{\eta(c) = \sum_m \mu(a, m, c) p(m \mid a^*, c)}{eta(c) = sum_m mu(a,
#' m, c) p(m | a*, c)}; an effect's function is the difference of those of
#' its two terms (for `cde(m)`: \eqn{1\{A_i = a_1, M_i = m\}/(P(a_1, m \mid
#' C_i))(y_i - \mu(a_1, m, C_i))}{1{A_i = a1, M_i = m} / P(a1, m | C_i) (y_i
#' - mu(a1, m, C_i))} minus the same at \eqn{a_0}, plus \eqn{\mu(a_1, m,
#' C_i) - \mu(a_0, m, C_i) - \mathrm{cde}(m)}{mu(a1, m, C_i) - mu(a0, m,
#' C_i) - cde(m)}), and \eqn{\widehat{\mathrm{Var}} = \sum_i w_i \hat\phi_i^2
#' / N^2}{Var = sum w_i phi_i^2 / N^2}. For `"reg"`, the influence rows of
#' the two fits, \eqn{(X'WX)^{-1} x_i w_i e_i}, and of \eqn{\bar c}{cbar},
#' \eqn{w_i (c_i - \bar c) / N}{w_i (c_i - cbar) / N}, are stacked and
#' multiplied by the gradient of each effect (HC0: no small-sample factor;
#' the two fits' covariance is kept). Intervals \eqn{\hat\theta \pm
#' z_{(1+\mathrm{level})/2}\,\mathrm{se}}{est +/- z se}; `p` is the
#' two-sided normal p-value for the hypothesis that the effect is 0
#' (asymptotic). With `nboot` \eqn{> 0}: for `"plug"` each replicate draws
#' \eqn{N} people with replacement (multinomial weights; whole weights
#' needed), for `"reg"` cases with replacement; standard errors are the
#' replicates' standard deviation and intervals their percentile intervals.
#'
#' @section Algorithm:
#' Closed form: cell sums (\eqn{O(n)}) or two QR fits (\eqn{O(n q^2)}).
#'
#' @section Assumptions:
#' The effects are causal only under: (1) no unmeasured confounding of
#' group and outcome given \eqn{C}; (2) of mediator and outcome given group
#' and \eqn{C}; (3) of group and mediator given \eqn{C}; (4) no
#' confounder of mediator and outcome that the group itself affects (the
#' cross-world assumption the natural effects need; the controlled effect
#' does not). The book's example: a state of residence that drives both
#' the department applied to and admission breaks (2), and conditioning on
#' the department then opens a path through it. Group membership is not
#' an intervention; read the effects as a decomposition of a disparity
#' (Jackson and VanderWeele 2018). Positivity: every mediator value given
#' under \eqn{a^*} must occur under \eqn{a} in each covariate cell. For a
#' confounder the data do not hold, see [evlx()] for a sensitivity bound;
#' none is applied here.
#'
#' @section Edge cases:
#' A cell needed by an estimand that holds no one (an empty \eqn{(a, m,
#' c)}) makes that row `NA`, with a warning naming the cells. Missing
#' values: refused unless `narm = TRUE`, which drops the cases (`ndrop`).
#' Groups and mediator levels are sorted as [fair()] sorts groups; `a` and
#' `x` may be lists of label vectors (their intersections).
#'
#' @section Relation to other functions:
#' [clrsmp()] splits a change of aggregate rate by Kitagawa's (1955)
#' midpoint weights: its rate effect weighs the within-cell differences by
#' the mean of the two groups' mediator shares and its mix effect the
#' shift of shares by the mean of the two groups' cell rates. That split
#' is a symmetric average of the two natural splits, not either of them.
#' On the Berkeley admissions of 1973 (the book's Table 5.1, women against
#' men, departments as \eqn{M}) `te` is -0.1332, `nde0` 0.0759 and `nie0`
#' -0.1337 (the book's natural direct and indirect effects), `nie1`
#' -0.2091 and `nde1` 0.0005; `clrsmp()` gives a rate effect of 0.0382
#' and a mix effect of -0.1714. With one level of \eqn{C} and the
#' reference group's mediator shares, `nde0` is direct standardisation
#' ([dastd()]).
#'
#' @param y The outcomes: numbers, one per case; with `n`, counts of 1s.
#' @param a The group of each case: labels, or a list of label vectors.
#' @param m The mediator: labels for `"plug"` (numbers are taken as
#'   labels), numbers for `"reg"`.
#' @param x `NULL`, or pre-group covariates: labels (or a list of them) for
#'   `"plug"`, a numeric vector, matrix or data frame for `"reg"`.
#' @param n `NULL`, or for `"plug"` the people of each row, `y` then
#'   counting the outcomes equal to 1 (from 0 to `n`).
#' @param ref The reference group: `NULL` for the first, a label or a position.
#' @param mval `NULL` or mediator values for the controlled direct
#'   effects: by default every level for `"plug"`, none for `"reg"`.
#' @param est `"plug"` (mediation formula on cells, the default) or
#'   `"reg"` (linear regressions).
#' @param w `NULL`, or frequency weights: numbers from 0.
#' @param level The confidence level, between 0 and 1. Default 0.95.
#' @param nboot 0 (the default) for the delta method, or the bootstrap
#'   replicates.
#' @inheritParams fbloop
#' @param narm `TRUE` to drop cases with a missing value.
#' @return An object of class `medpth`, a list: `eff`, one row per
#'   non-reference group and effect (`te`, `nde0`, `nie1`, `nde1`, `nie0`,
#'   `int`, then `cde` at each of `mval`): `group`, `effect`, `mval`, `est`,
#'   `se`, `lo`, `hi`, `p`, `pm`; `cells` for `"plug"` (`a`, `m`, `x`, `w`
#'   the people, `mean` of `y`, `share` of the mediator level within group
#'   and covariate cell) or the two fits' coefficients `coef` for `"reg"`;
#'   `assum`, the assumptions in words; `ref`, `est`, `n` (people), `ndrop`,
#'   `nboot`, `nfail`.
#' @references Pearl, J. (2001). Direct and indirect effects. *Proceedings
#'   of the 17th Conference on Uncertainty in Artificial Intelligence*, 411-420.
#'
#'   VanderWeele, T. J. (2015). *Explanation in Causal Inference: Methods
#'   for Mediation and Interaction*. New York: Oxford University Press.
#'
#'   Tchetgen Tchetgen, E. J. and Shpitser, I. (2012). Semiparametric
#'   theory for causal mediation analysis: efficiency bounds, multiple
#'   robustness and sensitivity analysis. *Annals of Statistics*, 40(3),
#'   1816-1845. \doi{10.1214/12-AOS990}
#'
#'   Jackson, J. W. and VanderWeele, T. J. (2018). Decomposition analysis
#'   to identify intervention targets for reducing disparities.
#'   *Epidemiology*, 29(6), 825-835. \doi{10.1097/ede.0000000000000901}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [clrsmp()] for Kitagawa's split, [gelbd()], [dagcol()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Berkeley 1973, six largest departments (Barocas et al. 2023, Table 5.1)
#' app <- c(825, 520, 325, 417, 191, 373, 108, 25, 593, 375, 393, 341)
#' rate <- c(62, 60, 37, 33, 28, 6, 82, 68, 34, 35, 24, 7) / 100
#' sex <- rep(c("men", "women"), each = 6)
#' dep <- rep(LETTERS[1:6], 2)
#' r <- medpth(app * rate, sex, dep, n = app, ref = "men")
#' r$eff[1:6, ]
#' @export
medpth <- function(y, a, m, x = NULL, n = NULL, ref = NULL, mval = NULL,
                   est = c("plug", "reg"), w = NULL, level = 0.95,
                   nboot = 0, seed = NULL, narm = FALSE) {
  fn <- "medpth"
  est <- .ckmarg("est", fn)
  level <- .fmlev(level, fn)
  nboot <- .fmnb(nboot, fn)
  d <- .mdin(y, a, m, x, n, ref, mval, est, w, .ckflag(narm, "narm", fn), fn)
  f <- .mdfit(d, fn, TRUE)
  nfail <- 0L
  if (nboot > 0) {
    rep <- .fmseed(seed, fn, .mdboot(d, nboot, length(f$est), fn))
    nfail <- sum(is.na(rep[, 1L]))
    tab <- .fmpct(f$est, rep, level)
  } else {
    tab <- .fmci(f$est, f$se, level)
  }
  eff <- data.frame(f$lab, tab, row.names = NULL)
  te <- eff$est[eff$effect == "te"][match(eff$group, eff$group[eff$effect ==
                                                                 "te"])]
  eff$pm <- eff$est / te
  out <- list(eff = eff, assum = .mdass)
  if (est == "plug") out$cells <- f$cells else out$coef <- f$coef
  structure(c(out, list(ref = levels(d$a)[d$r], est = est, n = sum(d$w),
                        ndrop = d$ndrop, nboot = nboot, nfail = nfail)),
            class = "medpth")
}

#' @export
print.medpth <- function(x, digits = 4, ...) {
  cat(sprintf("medpth: %s, %s people, reference group %s\n", x$est,
              format(x$n), x$ref))
  print(x$eff, digits = digits, row.names = FALSE)
  invisible(x)
}

.mdass <- c(
  "no unmeasured confounding of group and outcome given x",
  "no unmeasured confounding of mediator and outcome given group and x",
  "no unmeasured confounding of group and mediator given x",
  paste("no confounder of mediator and outcome affected by the group",
        "(natural effects only)"),
  paste("every mediator value occurs in every group within each cell of x",
        "(positivity)")
)

#' Checked inputs of medpth().
#' @noRd
.mdin <- function(y, a, m, x, n, ref, mval, est, w, narm, fn) {
  N <- length(y)
  if (!N) .ckstop(fn, "`y` must have at least one value")
  y <- .fmnum(y, N, "y", fn)
  a <- .fmlab(a, N, "a", fn)
  w <- .fmw(w, N, fn)
  if (est == "plug") {
    m <- .fmlab(m, N, "m", fn)
    s <- if (is.null(x)) factor(rep("all", N)) else .fmlab(x, N, "x", fn)
    X <- NULL
    bx <- is.na(s)
  } else {
    m <- .fmnum(m, N, "m", fn)
    X <- .fmmat(x, N, "x", fn, fac = TRUE)
    s <- NULL
    bx <- rowSums(is.na(X)) > 0
  }
  if (!is.null(n)) {
    if (est != "plug") .ckstop(fn, "`n` is for `est = \"plug\"` only")
    n <- .fmnum(n, N, "n", fn)
    if (any(y < 0 | y > n, na.rm = TRUE)) {
      .ckstop(fn, "`y` must be counts from 0 to `n`")
    }
  }
  bad <- is.na(y) | is.na(a) | is.na(m) | is.na(w) | bx |
    (if (is.null(n)) FALSE else is.na(n))
  if (any(bad) && !narm) {
    .ckstop(fn, "%d cases have missing values: `narm = TRUE` drops them",
            sum(bad))
  }
  k <- which(!bad)
  if (!is.null(n)) {
    w <- c(w[k] * y[k], w[k] * (n[k] - y[k]))
    y <- rep(c(1, 0), each = length(k))
    k <- c(k, k)
  } else {
    w <- w[k]
    y <- y[k]
  }
  a <- droplevels(a[k])
  if (nlevels(a) < 2L) .ckstop(fn, "`a` must hold at least two groups")
  r <- .fmref(ref, levels(a), "ref", fn)
  d <- list(y = y, a = a, r = r, w = w, est = est, ndrop = sum(bad))
  d <- .mdmed(d, m, s, X, k, mval, fn)
  if (sum(d$w) <= 0) .ckstop(fn, "the weights sum to 0")
  d
}

#' The mediator part of the checked inputs of medpth(): the rows `k` of
#' `m` and of the cells `s` (plug-in) or covariates `X` (regression), and
#' the mediator values `mv` of the controlled direct effects.
#' @keywords internal
#' @noRd
.mdmed <- function(d, m, s, X, k, mval, fn) {
  if (d$est == "plug") {
    d$m <- droplevels(m[k])
    d$s <- droplevels(s[k])
    d$mv <- if (is.null(mval)) levels(d$m) else as.character(mval)
    bad <- setdiff(d$mv, levels(d$m))
    if (length(bad)) .ckstop(fn, "`mval` names no level of `m`: %s", bad[1L])
  } else {
    d$m <- m[k]
    d$X <- X[k, , drop = FALSE]
    d$mv <- if (is.null(mval)) numeric(0) else .cknum(mval, "mval", fn,
                                                     scalar = FALSE)
  }
  d
}

#' The effects: est, se, the labels of the rows; cells or coefficients.
#' @noRd
.mdfit <- function(d, fn, warn = FALSE) {
  if (d$est == "plug") .mdplug(d, warn) else .mdreg(d, fn)
}

#' Mediation formula on cells with its efficient influence function.
#' @noRd
.mdplug <- function(d, warn) {
  a <- as.integer(d$a)
  m <- as.integer(d$m)
  s <- as.integer(d$s)
  w <- d$w
  y <- d$y
  N <- sum(w)
  G <- nlevels(d$a)
  K <- nlevels(d$m)
  S <- nlevels(d$s)
  W <- array(0, c(G, K, S))
  Sy <- W
  cid <- a + G * (m - 1L) + G * K * (s - 1L)
  tw <- rowsum(cbind(w, w * y), cid)
  W[as.integer(rownames(tw))] <- tw[, 1L]
  Sy[as.integer(rownames(tw))] <- tw[, 2L]
  mu <- Sy / W
  Was <- apply(W, c(1L, 3L), sum)
  Ws <- colSums(Was)
  Pas <- sweep(Was, 2L, Ws, "/")
  pm <- sweep(W, c(1L, 3L), Was, "/")
  ms <- new.env()
  ms$v <- character(0)
  z <- environment()
  psi <- function(g, h) .mdpsi(g, h, z)
  cde <- function(g, h, j) .mdcde(g, h, j, z)
  r <- d$r
  out <- .mdrows(d, function(g) {
    p11 <- psi(g, g)
    p10 <- psi(g, r)
    p01 <- psi(r, g)
    p00 <- psi(r, r)
    df <- function(u, v) list(est = u$est - v$est, phi = u$phi - v$phi)
    e <- list(te = df(p11, p00), nde0 = df(p10, p00), nie1 = df(p11, p10),
              nde1 = df(p11, p01), nie0 = df(p01, p00))
    e$int <- df(e$nde1, e$nde0)
    for (v in d$mv) e[[length(e) + 1L]] <- cde(g, r, match(v, levels(d$m)))
    list(est = vapply(e, `[[`, 0, "est"),
         P = vapply(e, function(u) sqrt(w) * u$phi / N, numeric(length(y))))
  })
  if (warn && length(ms$v)) {
    warning(sprintf(
      "medpth: no one in the cells %s: the effects that need them are NA",
      toString(unique(ms$v))), call. = FALSE)
  }
  out$cells <- .mdcell(W, mu, pm, d)
  out
}

#' The non-empty cells of .mdplug(): group, mediator level, stratum, weight,
#' mean outcome and the mediator share within group and stratum.
#' @keywords internal
#' @noRd
.mdcell <- function(W, mu, pm, d) {
  ce <- which(W > 0, arr.ind = TRUE)
  data.frame(
    a = levels(d$a)[ce[, 1L]], m = levels(d$m)[ce[, 2L]],
    x = levels(d$s)[ce[, 3L]], w = W[ce], mean = mu[ce], share = pm[ce]
  )
}

#' The mean of the outcome in group `g` with the mediator distributed as in
#' group `h`, within the cells, and its influence function; `z` is the
#' frame of .mdplug(). Empty cells are recorded in `z$ms$v` and give NA.
#' @keywords internal
#' @noRd
.mdpsi <- function(g, h, z) {
  S <- z$S
  K <- z$K
  W <- z$W
  pm <- z$pm
  Was <- z$Was
  mu <- z$mu
  d <- z$d
  ms <- z$ms
  y <- z$y
  a <- z$a
  m <- z$m
  s <- z$s
  th <- vapply(seq_len(S), function(k) {
    p <- pm[h, , k]
    if (Was[h, k] <= 0 || Was[g, k] <= 0) return(NA_real_)
    u <- p > 0
    sum(mu[g, u, k] * p[u])
  }, 0)
  if (anyNA(th) || any(is.nan(th))) {
    for (k in seq_len(S)) {
      p <- pm[h, , k]
      e <- which((p > 0 | is.nan(p)) & W[g, , k] <= 0)
      if (Was[h, k] <= 0) e <- seq_len(K)
      for (j in e) {
        ms$v <- c(ms$v, sprintf("a = %s, m = %s, x = %s",
                                 levels(d$a)[g], levels(d$m)[j],
                                 levels(d$s)[k]))
      }
    }
    return(list(est = NA_real_, phi = rep(NA_real_, length(y))))
  }
  P <- sum(z$Ws / z$N * th)
  ma <- mu[cbind(g, m, s)]
  phi <- (a == g) * pm[cbind(h, m, s)] / (z$Pas[cbind(g, s)] *
                                            pm[cbind(g, m, s)]) *
    (y - ma)
  phi[a != g] <- 0
  t2 <- (a == h) / z$Pas[cbind(h, s)] * (ma - th[s])
  t2[a != h] <- 0
  list(est = P, phi = phi + t2 + th[s] - P)
}

#' The controlled direct effect of group `g` against `h` at mediator level
#' `j`, within the cells, and its influence function; `z` is the frame of
#' .mdplug(). Empty cells are recorded in `z$ms$v` and give NA.
#' @keywords internal
#' @noRd
.mdcde <- function(g, h, j, z) {
  W <- z$W
  mu <- z$mu
  d <- z$d
  ms <- z$ms
  y <- z$y
  a <- z$a
  m <- z$m
  s <- z$s
  ok <- W[g, j, ] > 0 & W[h, j, ] > 0
  if (!all(ok)) {
    for (k in which(!ok)) {
      ms$v <- c(ms$v, sprintf("a = %s or %s, m = %s, x = %s",
                               levels(d$a)[g], levels(d$a)[h],
                               levels(d$m)[j], levels(d$s)[k]))
    }
    return(list(est = NA_real_, phi = rep(NA_real_, length(y))))
  }
  dk <- mu[g, j, ] - mu[h, j, ]
  e <- sum(z$Ws / z$N * dk)
  f <- function(q) {
    v <- (a == q & m == j) / (z$Pas[cbind(q, s)] * z$pm[cbind(q, j, s)]) *
      (y - mu[cbind(q, j, s)])
    v[!(a == q & m == j)] <- 0
    v
  }
  list(est = e, phi = f(g) - f(h) + dk[s] - e)
}

#' Effects of each non-reference group from fun(g) -> list(est, P);
#' se = sqrt(colSums(P^2)).
#' @noRd
.mdrows <- function(d, fun) {
  G <- setdiff(seq_len(nlevels(d$a)), d$r)
  nm <- c("te", "nde0", "nie1", "nde1", "nie0", "int")
  est <- se <- numeric(0)
  lab <- NULL
  for (g in G) {
    u <- fun(g)
    P <- matrix(u$P, ncol = length(u$est))
    est <- c(est, unname(u$est))
    se <- c(se, sqrt(colSums(P^2)))
    lab <- rbind(lab, data.frame(
      group = levels(d$a)[g], effect = c(nm, rep("cde", length(d$mv))),
      mval = c(rep(NA, 6L), as.character(d$mv)), stringsAsFactors = FALSE
    ))
  }
  list(est = est, se = se, lab = lab)
}

#' Regression forms (VanderWeele 2015) with stacked influence rows.
#' @noRd
.mdreg <- function(d, fn) {
  lv <- levels(d$a)
  G <- setdiff(seq_along(lv), d$r)
  D <- vapply(lv[G], function(l) as.numeric(d$a == l), numeric(length(d$y)))
  D <- matrix(D, length(d$y))
  colnames(D) <- paste0("a=", lv[G])
  X <- d$X
  w <- d$w
  nd <- ncol(D)
  p <- ncol(X)
  DM <- D * d$m
  colnames(DM) <- paste0(colnames(D), ":m")
  O <- cbind(`(const)` = 1, D, m = d$m, DM, X)
  Mx <- cbind(`(const)` = 1, D, X)
  fo <- .fmols(d$y, O, w, fn)
  fm <- .fmols(d$m, Mx, w, fn)
  N <- sum(w)
  xb <- colSums(X * w) / N
  Px <- sweep(X, 2L, xb) * w / N
  Phi <- cbind(fo$psi, fm$psi, Px)
  no <- ncol(O)
  nm <- ncol(Mx)
  th <- fo$b
  be <- fm$b
  i2 <- 2L + nd
  z <- environment()
  out <- .mdrows(d, function(g) .mdrg1(g, z))
  out$coef <- list(out = th, med = be)
  out
}

#' The effects of group `g` against the reference in .mdreg() and their
#' influence rows (Phi times the gradient); `z` is the frame of .mdreg().
#' @keywords internal
#' @noRd
.mdrg1 <- function(g, z) {
  nd <- z$nd
  p <- z$p
  be <- z$be
  th <- z$th
  xb <- z$xb
  no <- z$no
  nm <- z$nm
  i2 <- z$i2
  k <- match(g, z$G)
  i1 <- 1L + k
  i3 <- 2L + nd + k
  j1 <- 1L + k
  jx <- 1L + nd + seq_len(p)
  b <- be[1L] + sum(be[jx] * xb)
  gr <- function(t1 = 0, t2 = 0, t3 = 0, b0 = 0, b1 = 0, bx = 0, xx = 0) {
    v <- numeric(no + nm + p)
    v[i1] <- t1
    v[i2] <- t2
    v[i3] <- t3
    v[no + 1L] <- b0
    v[no + j1] <- b1
    v[no + jx] <- bx * xb
    v[no + nm + seq_len(p)] <- xx * be[jx]
    v
  }
  t1 <- th[i1]
  t2 <- th[i2]
  t3 <- th[i3]
  b1 <- be[j1]
  e <- list(
    nde0 = list(t1 + t3 * b, gr(1, 0, b, t3, 0, t3, t3)),
    nie1 = list(b1 * (t2 + t3), gr(0, b1, b1, 0, t2 + t3)),
    nde1 = list(t1 + t3 * (b + b1), gr(1, 0, b + b1, t3, t3, t3, t3)),
    nie0 = list(b1 * t2, gr(0, b1, 0, 0, t2)),
    int = list(t3 * b1, gr(0, 0, b1, 0, t3))
  )
  e <- c(list(te = list(e$nde0[[1]] + e$nie1[[1]],
                        e$nde0[[2]] + e$nie1[[2]])), e)
  e <- e[c("te", "nde0", "nie1", "nde1", "nie0", "int")]
  for (v in z$d$mv) e[[length(e) + 1L]] <- list(t1 + t3 * v, gr(1, 0, v))
  list(est = vapply(e, function(u) unname(u[[1]]), 0),
       P = z$Phi %*% vapply(e, `[[`, numeric(no + nm + p), 2L))
}

#' nboot replicates of the effects.
#' @noRd
.mdboot <- function(d, nboot, k, fn) {
  out <- matrix(NA_real_, nboot, k)
  if (d$est == "plug") {
    N <- sum(d$w)
    if (any(d$w != round(d$w)) || N > .Machine$integer.max) {
      .ckstop(fn, "the bootstrap of `est = \"plug\"` needs whole weights")
    }
  }
  for (r in seq_len(nboot)) {
    e <- d
    if (d$est == "plug") {
      e$w <- as.numeric(stats::rmultinom(1L, N, d$w / N))
    } else {
      i <- sample.int(length(d$y), replace = TRUE)
      e$y <- d$y[i]
      e$a <- d$a[i]
      e$m <- d$m[i]
      e$w <- d$w[i]
      e$X <- d$X[i, , drop = FALSE]
    }
    f <- tryCatch(.mdfit(e, fn), error = function(err) NULL)
    if (!is.null(f) && length(f$est) == k) out[r, ] <- f$est
  }
  out
}
