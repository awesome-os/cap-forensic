# Risk-assessment family (rsk): the accuracy-fairness frontier over rules
# with a cut (and a probability at the cut) for each group.

#' The accuracy and fairness trade-off of cut-offs by group
#'
#' For each tolerated gap \eqn{\delta}{d} between groups in a chosen rate
#' (false positive rate, true positive rate or share flagged), the least
#' expected cost per case, and the best accuracy, that rules with one cut
#' per group (and a probability at the cut) can reach on the cases given,
#' with the rules that reach it. The curve gives in numbers the trade-off
#' Berk (2019, secs. 6.4 and 7.3) describes: what a stated degree of
#' equality costs in errors, from \eqn{\delta = 0}{d = 0} (equal rates) to
#' the unconstrained rules. It also compares, with the same costs, the
#' five policies of Barocas, Hardt and Narayanan (2023, sec. 3,
#' "Case study: Credit scoring"): each group's own best cut, a single cut,
#' demographic parity, equal opportunity and equalised odds.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} have a score \eqn{s_i}, an
#' outcome \eqn{y_i \in \{0, 1\}}{y_i in {0, 1}} and a group \eqn{g_i \in
#' \{1, \dots, G\}}{g_i in {1, ..., G}}. A rule gives each group a cut
#' \eqn{t_g} and a probability \eqn{q_g \in [0, 1)}{q_g in [0, 1)} and
#' flags case \eqn{i} with probability \eqn{\pi_i = \mathbf{1}\{s_i >
#' t_{g_i}\} + q_{g_i} \mathbf{1}\{s_i = t_{g_i}\}}{pi_i = 1{s_i > t_g(i)}
#' + q_g(i) 1{s_i = t_g(i)}}, as in [eqthr()]. Its expected counts are
#' \eqn{FP = \sum_i \pi_i (1 - y_i)}{FP = sum_i pi_i (1 - y_i)} and
#' \eqn{FN = \sum_i (1 - \pi_i) y_i}{FN = sum_i (1 - pi_i) y_i}, and the
#' rate \eqn{r_g} of group \eqn{g} is its false positive rate, true
#' positive rate or share flagged (`crit`).
#'
#' @section The frontier:
#' With \eqn{\lambda}{l} the cost of a false negative relative to a false
#' positive (`ratio`), for each \eqn{\delta}{d} in the grid
#' \deqn{L(\delta) = \min_{(t_g, q_g)_g} \frac{FP + \lambda FN}{n}
#'   \quad \text{subject to} \quad \max_g r_g - \min_g r_g \le
#'   \delta.}{L(d) = min over (t_g, q_g) of (FP + l FN) / n subject to
#'   max_g r_g - min_g r_g <= d.}
#' The constraint holds exactly when every \eqn{r_g} lies in a common
#' window \eqn{[a, a + \delta]}{[a, a + d]}; for fixed \eqn{a} the
#' problem separates by group. In each group the rules form a path in
#' order of decreasing cut along which the counts are piecewise linear
#' (linear in \eqn{q} between two distinct scores), so the least cost of a
#' group over a window is reached at a vertex of the path inside it or at
#' the first point of rate \eqn{a} or the last of rate \eqn{a + \delta}{a +
#' d}. Between two consecutive values of \eqn{a} at which some group's
#' vertex rate equals \eqn{a} or \eqn{a + \delta}{a + d}, each group's
#' least cost is the minimum of constants and of functions linear in
#' \eqn{a}, hence concave, and so is their sum: the minimum over \eqn{a}
#' is attained at one of those values (or at 0 or \eqn{1 - \delta}{1 -
#' d}), which are all searched. The result is the exact minimum over this
#' class of rules, not an approximation. `acc` is \eqn{1 - (FP + FN) /
#' n} of the rule found; with \eqn{\lambda = 1}{l = 1}, \eqn{L(\delta) = 1
#' - \mathrm{acc}}{L(d) = 1 - acc}.
#'
#' The grid defaults to 11 equally spaced values from 0 to
#' \eqn{\delta_0}{d0}, the gap of the unconstrained rules (each group's
#' least-cost rule on its own); \eqn{\delta_0}{d0} is added to a grid
#' given, and its row is marked `unc`. Ties: the smallest \eqn{a}, and in
#' a group the rule earliest on the path (fewest flagged).
#'
#' @section The five policies:
#' `pol` and `tot` compare, with cost \eqn{FP + \lambda FN}{FP + l FN}:
#' `maxutil`, each group's own least-cost cut (a vertex of its path, the
#' first on ties); `single`, the one cut on all cases of least total cost
#' (the cut that flags fewest on ties); `parity`, equal shares flagged at
#' least cost among rules with one cut per group and a probability at the
#' cut (the frontier above at \eqn{\delta = 0}{d = 0} with `crit =
#' "use"`); `opp` and `odds`, the least-cost randomised rules over the
#' groups' ROC hulls of [eqthr()]. `diff` is each policy's cost minus that
#' of `maxutil`. When a group lacks an outcome, `pol` and `tot` are
#' `NULL`.
#'
#' @section Algorithm:
#' For \eqn{V} distinct scores in all, the search evaluates
#' \eqn{O(V)} windows, each in \eqn{O(V)} time: \eqn{O(V^2)} per value of
#' \eqn{\delta}{d}: about a second in R for a few hundred distinct
#' scores and eleven gaps, growing with the square (the command line and
#' Python run the same search compiled); round the scores to coarsen it.
#'
#' @section Assumptions and what the curve means:
#' The score is fixed; only the cuts move. The costs and rates are those
#' of the cases given, so the curve is optimistic on the cases used to
#' choose the rules: compute it on evaluation cases, and expect the
#' chosen rules to do somewhat worse on new ones. The curve shows a price,
#' not which point to choose; Berk (2019, sec. 6.4) cautions that
#' equalising one rate moves the others (see `rule`) and that different
#' cuts by group are unequal treatment by group.
#'
#' @section Conventions:
#' Missing values are refused. A group with no negative case (for
#' `"fpr"`) or no positive case (for `"tpr"`) is refused by name. Rates
#' with an empty denominator are `NaN`.
#'
#' @section What it does not do:
#' It searches one cut per group, with a probability at that cut. Mixing
#' two cuts per group reaches the convex hull of the group's ROC curve and
#' can do better where the curve is not concave; that, and constraints on
#' two rates at once (equalised odds, Hardt, Price and Srebro 2016), are
#' not searched for the frontier; only the policies `opp` and `odds` use
#' the ROC hulls (see [eqthr()] for equalised odds at least cost). It
#' does not refit the score: remedies before or within fitting
#' ([eqbase()]) can move the frontier itself; training under a fairness
#' constraint is not provided.
#'
#' @param score The score of each case: finite numbers, higher meaning
#'   higher risk.
#' @inheritParams eqbase
#' @inheritParams cstcut
#' @inheritParams ctrhon
#' @param crit The rate whose gap between groups is constrained: `"fpr"`
#'   (the default), `"tpr"` or `"use"` (the share flagged).
#' @param ratio The cost of a false negative relative to a false positive:
#'   a positive number. Default 1.
#' @param grid `NULL` (11 gaps from 0 to that of the unconstrained rules),
#'   or the tolerated gaps: numbers in \[0, 1\].
#' @return A list of class `"fairfr"`:
#'   \item{front}{A data frame with one row per gap: `delta`, `gap` (the
#'     largest difference of rates of the rule found), `loss` (expected
#'     cost per case), `acc`, `unc` (`TRUE` for the unconstrained row).}
#'   \item{rule}{A data frame with one row per gap and group: `delta`,
#'     `group`, `cut`, `q`, `rate`, `use`, `tpr`, `fpr`, `ppv`.}
#'   \item{pol}{A data frame with one row per policy and group: `policy`,
#'     `group`, `use`, `tpr`, `fpr`, `ppv`.}
#'   \item{tot}{A data frame with one row per policy: `policy`, `loss`
#'     (expected cost per case), `diff`.}
#'   \item{crit, ratio}{As given.}
#' @references Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness
#'   and Machine Learning: Limitations and Opportunities*. MIT Press.
#'   Ch. 3 (credit scoring, pp. 67-71).
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in
#'   Criminal Justice Settings*. Springer.
#'   \doi{10.1007/978-3-030-02272-3}
#'
#'   Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity
#'   in supervised learning. *Advances in Neural Information Processing
#'   Systems*, 29. Curran Associates.
#'   <https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html>
#' @seealso [eqthr()] for the rule at one stated rate; [eqbase()];
#'   [cnftab()], [fairdf()], [impfpr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' g <- rep(c("a", "b"), each = 150)
#' y <- rbinom(300, 1, ifelse(g == "a", 0.4, 0.2))
#' s <- round(plogis(-1 + 2 * y + rnorm(300)), 2)
#' r <- fairfr(s, y, g, crit = "fpr")
#' r$front
#' plot(r$front$gap, r$front$acc, type = "b", xlab = "gap in fpr",
#'      ylab = "accuracy")
#' @export
fairfr <- function(score, y = NULL, grp = NULL,
                   crit = c("fpr", "tpr", "use"), ratio = 1, grid = NULL) {
  fn <- "fairfr"
  crit <- .ckmarg("crit", fn)
  a <- .rkthra(score, y, grp, crit, fn, ny = FALSE)
  ratio <- .cknum(ratio, "ratio", fn, positive = TRUE)
  if (!is.null(grid)) {
    grid <- .cknum(grid, "grid", fn, scalar = FALSE, min = 0, max = 1)
  }
  g <- a$g
  ix <- split(seq_len(a$n), g)
  ps <- lapply(ix, function(i) {
    p <- .rkgp(a$s[i], a$y[i], crit)
    p$cv <- p$fp + ratio * (p$np - p$tp)
    p
  })
  d0 <- .rkfrrow(ps, ix, 1, ratio, crit, a, g)[[1L]]$gap
  dl <- if (is.null(grid)) seq(0, d0, length.out = 11L) else grid
  dl <- unique(c(dl, d0))
  rows <- lapply(dl, function(d) .rkfrrow(ps, ix, d, ratio, crit, a, g))
  front <- do.call(rbind, lapply(rows, `[[`, 1L))
  front$unc <- dl == d0
  pl <- .rkpol(a, ix, ratio)
  out <- list(front = front, rule = do.call(rbind, lapply(rows, `[[`, 2L)),
              pol = pl$pol, tot = pl$tot, crit = crit, ratio = ratio)
  class(out) <- "fairfr"
  out
}

#' @param x A result of `fairfr()`.
#' @rdname fairfr
#' @export
print.fairfr <- function(x, digits = 4, ...) {
  cat(sprintf("Least cost (ratio %s) by tolerated gap in %s\n",
              format(x$ratio, digits = digits), x$crit))
  print(x$front, digits = digits, row.names = FALSE)
  if (!is.null(x$tot)) {
    cat("Policies:\n")
    print(x$tot, digits = digits, row.names = FALSE)
  }
  invisible(x)
}

#' A position as a reference count k, rounded to the nearest whole count
#' when within rounding error of it.
#' @noRd
.rkrk <- function(k, m) {
  if (abs(k - round(k)) < 1e-9 * max(1, m)) round(k) else k
}

#' The best rule of one group (path p with vertex costs cv) whose rate
#' lies in \[lo, hi\]: the cost FP + ratio FN at the candidate positions (the
#' first point at rate lo, the vertices after it, the last point at rate
#' hi), the first least. Returns tau and the cost.
#' @noRd
.rkbest <- function(p, lo, hi, ratio) {
  m <- p$mr
  ta <- .rktau(p, .rkrk(lo * m, m), TRUE)
  tb <- .rktau(p, .rkrk(hi * m, m), FALSE)
  v <- seq_along(p$rr) - 1L
  iv <- v > ta & v < tb
  ce <- function(t) {
    r <- .rkrq(p, t)
    r[["fp"]] + ratio * (p$np - r[["tp"]])
  }
  tau <- c(ta, v[iv], tb)
  cst <- c(ce(ta), p$cv[iv], ce(tb))
  k <- which.min(cst)
  c(tau = tau[k], cost = cst[k])
}

#' The least total cost over groups when every group's rate lies in
#' \[a, a + d\], over the candidate values of a; returns a and each group's
#' tau.
#' @noRd
.rkfr1 <- function(ps, d, ratio) {
  if (d >= 1) {
    b <- vapply(ps, .rkbest, numeric(2), lo = 0, hi = 1, ratio = ratio)
    return(list(a = 0, tau = b[1L, ], cost = sum(b[2L, ])))
  }
  rv <- unlist(lapply(ps, function(p) p$rr / p$mr))
  a <- sort(unique(c(0, 1 - d, rv, rv - d)))
  a <- a[a >= 0 & a <= 1 - d]
  f <- vapply(a, function(x) {
    sum(vapply(ps, function(p) .rkbest(p, x, x + d, ratio)[[2L]], 0))
  }, 0)
  k <- which.min(f)
  b <- vapply(ps, .rkbest, numeric(2), lo = a[k], hi = a[k] + d,
              ratio = ratio)
  list(a = a[k], tau = b[1L, ], cost = sum(b[2L, ]))
}

#' One row of the frontier and its rule, at gap d.
#' @noRd
.rkfrrow <- function(ps, ix, d, ratio, crit, a, g) {
  r <- .rkfr1(ps, if (d >= 1) 1 else d, ratio)
  v <- t(mapply(.rkrq, ps, r$tau))
  np <- vapply(ps, `[[`, 0, "np")
  nn <- vapply(ps, `[[`, 0, "nn")
  ng <- lengths(ix)
  tp <- v[, "tp"]
  fp <- v[, "fp"]
  rt <- switch(crit, fpr = fp / nn, tpr = tp / np, use = (tp + fp) / ng)
  fnn <- sum(np - tp)
  list(
    data.frame(delta = d, gap = max(rt) - min(rt),
               loss = (sum(fp) + ratio * fnn) / a$n,
               acc = 1 - (sum(fp) + fnn) / a$n),
    data.frame(delta = d, group = levels(g), cut = v[, "t"], q = v[, "q"],
               rate = rt, use = (tp + fp) / ng, tpr = tp / np,
               fpr = fp / nn, ppv = tp / (tp + fp),
               stringsAsFactors = FALSE, row.names = NULL)
  )
}

#' The five policies of Barocas, Hardt and Narayanan (2023, sec. 3.11)
#' by group and in total: NULL when a group lacks an outcome.
#' @noRd
.rkpol <- function(a, ix, ratio) {
  y <- a$y
  if (!all(vapply(ix, function(i) length(unique(y[i])) == 2L, TRUE))) {
    return(list(pol = NULL, tot = NULL))
  }
  s <- a$s
  g <- a$g
  rs <- lapply(ix, function(i) .rkroc(.rkgp(s[i], y[i], "use")))
  own <- vapply(rs, function(r) {
    r$cut[which.min(r$fp + ratio * (r$np - r$tp))]
  }, 0)
  u <- c(sort(unique(s), decreasing = TRUE), -Inf)
  cs <- vapply(u, function(t) {
    sum((s > t) * (1 - y)) + ratio * sum((s <= t) * y)
  }, 0)
  pu <- lapply(ix, function(i) {
    p <- .rkgp(s[i], y[i], "use")
    p$cv <- p$fp + ratio * (p$np - p$tp)
    p
  })
  r0 <- .rkfr1(pu, 0, ratio)
  par <- t(mapply(.rkrq, pu, r0$tau))
  hp <- function(cr) {
    .rkmix(rs, .rkhpp(rs, cr, ratio)$mix, ix, s, levels(g))$p
  }
  gi <- as.integer(g)
  ps <- list(
    maxutil = as.numeric(s > own[gi]),
    single = as.numeric(s > u[which.min(cs)]),
    parity = .rkprq(s, par[gi, "t"], par[gi, "q"]), opp = hp("opp"),
    odds = hp("odds")
  )
  pol <- do.call(rbind, lapply(names(ps), function(k) {
    tb <- .rkgtw(y, ps[[k]], g)
    data.frame(policy = k, tb[, c("group", "use", "tpr", "fpr", "ppv")],
               stringsAsFactors = FALSE)
  }))
  ls <- vapply(ps, function(p) {
    (sum(p * (1 - y)) + ratio * sum((1 - p) * y)) / length(y)
  }, 0)
  list(pol = pol, tot = data.frame(policy = names(ps), loss = unname(ls),
                                   diff = unname(ls - ls[[1L]]),
                                   stringsAsFactors = FALSE))
}
