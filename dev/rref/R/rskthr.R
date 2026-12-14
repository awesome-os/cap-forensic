# Risk-assessment family (rsk): cut-offs by group that give each group a
# stated rate, and the helpers for rules on a score that flag the cases
# above a cut and those at the cut with a probability, shared with
# fairfr().

#' Cut-offs by group for a common error rate or stated detention rates
#'
#' A remedy applied after fitting: for each group, the rule on a given
#' score that flags the cases above a group-specific cut, and those at the
#' cut with a stated probability, so that the group's false positive rate
#' (`crit = "fpr"`), true positive rate (`"tpr"`, equality of opportunity
#' in the sense of Hardt, Price and Srebro 2016) or share flagged (`"use"`,
#' a detention quota such as the judges' detention rate for the group,
#' Kleinberg et al. 2018, sec. V.B) equals a target; or the randomised
#' rules of least expected cost under equal opportunity (`"opp"`) or
#' equalised odds (`"odds"`), the post-processing of Hardt, Price and
#' Srebro (2016) over the convex hulls of the groups' ROC curves. Returns
#' the rules, each case's probability of being flagged, the groups' ROC
#' points, the cost and its price against each group's own best cut, and
#' the table of fairness measures by group under the new rule and under
#' the one common cut.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} have a score \eqn{s_i}
#' (higher meaning higher risk), a group \eqn{g_i} and, unless
#' `crit = "use"`, an outcome \eqn{y_i \in \{0, 1\}}{y_i in {0, 1}}. In
#' group \eqn{g} the rule \eqn{(t_g, q_g)} flags case \eqn{i} with
#' probability
#' \deqn{\pi_i = \mathbf{1}\{s_i > t_g\} + q_g\, \mathbf{1}\{s_i = t_g\},
#'   \qquad 0 \le q_g < 1.}{pi_i = 1{s_i > t_g} + q_g 1{s_i = t_g},
#'   0 <= q_g < 1.}
#' Its rates are expectations over that randomisation, computed exactly
#' (no draw is made): with \eqn{TP_g = \sum_{i \in g} \pi_i y_i}{TP_g =
#' sum_(i in g) pi_i y_i}, \eqn{FP_g = \sum_{i \in g} \pi_i (1 -
#' y_i)}{FP_g = sum_(i in g) pi_i (1 - y_i)}, \eqn{P_g} and \eqn{N_g} the
#' numbers of positive and negative cases and \eqn{n_g} the group size,
#' \deqn{\mathrm{fpr}_g = FP_g / N_g, \quad \mathrm{tpr}_g = TP_g / P_g,
#'   \quad \mathrm{use}_g = (TP_g + FP_g) / n_g.}{fpr_g = FP_g / N_g,
#'   tpr_g = TP_g / P_g, use_g = (TP_g + FP_g) / n_g.}
#'
#' @section The rule chosen:
#' Write \eqn{R_g} for the reference count of the criterion (\eqn{FP_g},
#' \eqn{TP_g} or \eqn{TP_g + FP_g}) and \eqn{M_g} for its denominator
#' (\eqn{N_g}, \eqn{P_g} or \eqn{n_g}). With the distinct scores of the
#' group \eqn{u_1 > \dots > u_m}{u_1 > ... > u_m}, the rules
#' \eqn{(u_j, q)}, \eqn{q \in [0, 1]}{q in [0, 1]}, form a path from
#' "flag nobody" to "flag everybody" along which \eqn{TP_g}, \eqn{FP_g} and
#' \eqn{R_g} are non-decreasing and linear in \eqn{q}. For the target rate
#' \eqn{\rho_g}{rho_g} the rule chosen is a point of this path with
#' \deqn{R_g = \rho_g M_g;}{R_g = rho_g M_g;}
#' such a point always exists, and where several do (a stretch of the path
#' on which only cases of the other outcome are added) it is the last one
#' for `"fpr"` (the most true positives at that false positive rate) and
#' the first one for `"tpr"` (the fewest false positives at that true
#' positive rate). Among rules that flag by the score within a group these
#' maximise \eqn{TP_g} at the stated \eqn{\mathrm{fpr}_g}{fpr_g} and
#' minimise \eqn{FP_g} at the stated \eqn{\mathrm{tpr}_g}{tpr_g}. A point
#' at a vertex is reported with \eqn{q_g = 0} and the next lower distinct
#' score as cut (\eqn{t_g = -\infty}{t_g = -Inf} when everybody is
#' flagged). With `crit = "use"` and integer quotas \eqn{\rho_g n_g}{rho_g
#' n_g} and no tied scores at the boundary, the rule flags exactly the
#' \eqn{\rho_g n_g}{rho_g n_g} highest scores of the group, as the
#' constrained reranking of Kleinberg et al. (2018, Table VII) does.
#'
#' The target is one rate for every group or one per group. Left out, it
#' is the rate of the common rule \eqn{s_i > c}{s_i > c} (`cut`) over all
#' cases pooled, so that the new rule matches the pooled rate in every group.
#'
#' @section Equal opportunity and equalised odds at least cost:
#' With `crit = "opp"` or `"odds"` the target is not stated but chosen.
#' In group \eqn{g}, the ROC points of the cuts, \eqn{(f_{gj}, t_{gj}) =
#' (FP_{gj} / N_g, TP_{gj} / P_g)}{(f_gj, t_gj) = (FP_gj / N_g, TP_gj /
#' P_g)} for the rules flagging the \eqn{j} highest distinct scores
#' (\eqn{j = 0} flags nobody, the last everybody), span a convex hull
#' \eqn{H_g}; a rule that draws one of these cuts at random with
#' probabilities \eqn{w_{gj}}{w_gj} attains every point of \eqn{H_g} and
#' nothing else among rules that use the score and the group only through
#' cuts. The expected cost of rates \eqn{(f_g, t_g)} in every group is
#' \deqn{C = \sum_g \left[ N_g f_g + \lambda P_g (1 - t_g) \right],}{C =
#'   sum_g [N_g f_g + l P_g (1 - t_g)],}
#' with \eqn{\lambda}{l} = `ratio`. Equalised odds asks for a common point
#' \eqn{(f, t) \in \bigcap_g H_g}{(f, t) in the intersection of the H_g},
#' and then \eqn{C = N f + \lambda P (1 - t)}{C = N f + l P (1 - t)}: since
#' each hull contains the diagonal and lies between its lower hull
#' \eqn{L_g} and upper hull \eqn{U_g}, the intersection is \eqn{\{(f, t):
#' \max_g L_g(f) \le t \le \min_g U_g(f)\}}{{(f, t): max_g L_g(f) <= t <=
#' min_g U_g(f)}} for every \eqn{f \in [0, 1]}{f in [0, 1]}, so the best
#' point is \eqn{t = U(f) = \min_g U_g(f)}{t = U(f) = min_g U_g(f)} with
#' \eqn{f} minimising \eqn{N f - \lambda P U(f)}{N f - l P U(f)}, a convex
#' piecewise-linear function whose breaks are the abscissae of the hull
#' vertices and of the crossings of two groups' upper hulls: all of them
#' are evaluated, and the result is the exact optimum of the linear
#' programme of Hardt, Price and Srebro (2016) on the empirical hulls,
#' found without a solver. A group whose upper hull passes through the
#' point mixes two adjacent vertices; any other mixes its upper and lower
#' hull at \eqn{f} (at most four cuts). Equal opportunity asks only for a
#' common \eqn{t}: each group then takes the least \eqn{f_g} on its upper
#' hull at \eqn{t}, the total \eqn{\sum_g N_g f_g(t) + \lambda P (1 -
#' t)}{sum_g N_g f_g(t) + l P (1 - t)} is convex and piecewise linear in
#' \eqn{t} with breaks at the ordinates of the upper hull vertices, all of
#' which are evaluated. Ties go to the smallest \eqn{f} (odds) or
#' \eqn{t} (opp). The mixture reported is one of possibly several that
#' give the same rates.
#'
#' `cost` gives, per case, the expected cost of the rule (`con`), the
#' cost of each group's own least-cost cut (`unc`, a vertex of its path)
#' and their difference (`price`), for every `crit`.
#'
#' @section The tables:
#' `tab` (the rule by group) and `tab0` (the common cut, \eqn{\pi_i =
#' \mathbf{1}\{s_i > c\}}{pi_i = 1{s_i > c}}) give for each group, in
#' expected counts: `n`, `base`, `use`, `tpr`, `fpr`, `fnr`, `ppv`, `npv`,
#' `fpfn` (false positives over false negatives), `fnn` (false negatives
#' per case of the group: with flagging meaning detention, the failures
#' among those released per case heard, the "crime rate" of Kleinberg et
#' al. 2018) and `acc`; with `crit = "use"` and no `y`, only `n` and
#' `use`. These are the measures of [cnftab()] and [eqbase()] for two classes.
#'
#' @section Assumptions and what the rule means:
#' The score is taken as given; nothing is refitted. A randomised rule
#' (\eqn{q_g > 0}) treats cases with the same score differently by
#' chance; Berk (2019, sec. 6.4) cautions that equalising one rate moves
#' others (compare `tab` with `tab0`) and that different cuts by group is
#' itself unequal treatment by group. The rates are those of the cases
#' given: on training cases they are optimistic; set the cuts on
#' evaluation cases.
#'
#' @section Conventions:
#' Missing values are refused. A group with no negative case (for
#' `"fpr"`) or no positive case (for `"tpr"`) is refused by name. A
#' rate with an empty denominator is `NaN`. Groups are ordered as a
#' factor's levels, otherwise sorted as text. Computing time is
#' \eqn{O(n \log n)}{O(n log n)}.
#'
#' @section What it does not do:
#' It does not choose a stated target, which is a policy decision, and
#' does not draw the randomised flags: `p` gives the probabilities. The
#' rates and costs are those of the cases given, without intervals (a
#' bootstrap that repeats the choice in each resample is not provided).
#' Rules are mixtures of cuts on the score within group: a derived
#' predictor that reverses the score is not considered. For the best
#' accuracy within a tolerated gap, and the comparison of policies, see
#' [fairfr()].
#'
#' @inheritParams fairfr
#' @inheritParams eqbase
#' @inheritParams cstcut
#' @inheritParams ctrhon
#' @param y The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case; may
#'   be `NULL` with `crit = "use"`.
#' @param crit The rate made equal to the target: `"fpr"`, `"tpr"` or
#'   `"use"` (the share flagged); or `"opp"` (equal opportunity) or
#'   `"odds"` (equalised odds) at least cost, where `target` is not used
#'   (default `"fpr"`).
#' @param grp The group of each case: labels, no missing values. Required:
#'   the default `NULL` is refused.
#' @param target `NULL` (the default) for the pooled rate of the common
#'   rule at `cut`, one rate in \[0, 1\] for all groups, or one per group
#'   (in the order of the groups, or named by them).
#' @param cut The common cut whose pooled rate is the default target and
#'   whose table is `tab0` (default 0.5).
#' @param ratio The cost of a false negative relative to a false positive,
#'   \eqn{\lambda}{l}: a positive number (default 1).
#' @return A list of class `"eqthr"`:
#'   \item{rule}{A data frame with one row per group: `group`, `target`,
#'     `cut` (\eqn{t_g}), `q` (\eqn{q_g}); `NULL` for `"opp"` and
#'     `"odds"`.}
#'   \item{mix}{For `"opp"` and `"odds"`, a data frame with one row per
#'     group and cut used: `group`, `cut` (flag when the score exceeds
#'     it), `w` (its probability), `fpr`, `tpr` (of that cut); otherwise
#'     `NULL`.}
#'   \item{p}{Each case's probability of being flagged, in the order
#'     given.}
#'   \item{tab, tab0}{The tables by group of the rule and of the common
#'     cut: `group`, `n`, `base`, `use`, `tpr`, `fpr`, `fnr`, `ppv`, `npv`,
#'     `fpfn`, `fnn`, `acc`.}
#'   \item{roc}{With `y`, the ROC points of every group: `group`, `cut`,
#'     `fpr`, `tpr`, `up` and `low` (on the upper or lower hull).}
#'   \item{cost}{With `y`, `con`, `unc`, `price` as above.}
#'   \item{crit, cut, ratio}{As given.}
#' @references Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness
#'   and Machine Learning: Limitations and Opportunities*. MIT Press.
#'   Ch. 3 (separation, pp. 56-60).
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in
#'   Criminal Justice Settings*. Springer.
#'   \doi{10.1007/978-3-030-02272-3}
#'
#'   Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity
#'   in supervised learning. *Advances in Neural Information Processing
#'   Systems*, 29. Curran Associates.
#'   <https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html>
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#' @seealso [fairfr()] for the trade-off; [eqbase()] for a remedy before
#'   fitting; [cstcut()], [cnftab()], [fair()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- rep(c("a", "b"), each = 4)
#' s <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
#' r <- eqthr(s, NULL, g, crit = "use", target = c(a = 0.25, b = 0.5))
#' r$rule
#' r$p
#' set.seed(1)
#' g <- rep(c("a", "b"), each = 200)
#' y <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.2))
#' s <- plogis(-1 + 2 * y + rnorm(400))
#' eqthr(s, y, g, crit = "fpr", target = 0.1)
#' eqthr(s, y, g, crit = "odds")$cost
#' @export
eqthr <- function(score, y = NULL, grp = NULL,
                  crit = c("fpr", "tpr", "use", "opp", "odds"),
                  target = NULL, cut = 0.5, ratio = 1) {
  fn <- "eqthr"
  crit <- .ckmarg("crit", fn)
  a <- .rkthra(score, y, grp, crit, fn)
  cut <- .cknum(cut, "cut", fn)
  ratio <- .cknum(ratio, "ratio", fn, positive = TRUE)
  g <- a$g
  ix <- split(seq_len(a$n), g)
  rs <- if (!is.null(a$y)) {
    lapply(ix, function(i) .rkroc(.rkgp(a$s[i], a$y[i], "use")))
  }
  if (crit %in% c("opp", "odds")) {
    h <- .rkhpp(rs, crit, ratio)
    mx <- .rkmix(rs, h$mix, ix, a$s, levels(g))
    rule <- NULL
    p <- mx$p
  } else {
    tg <- .rkthrt(target, cut, a, crit, fn)
    rq <- .rkeqr(a, ix, tg, crit)
    rule <- data.frame(group = levels(g), target = tg, cut = rq[, 1L],
                       q = rq[, 2L], stringsAsFactors = FALSE)
    p <- .rkprq(a$s, rq[as.integer(g), 1L], rq[as.integer(g), 2L])
    mx <- NULL
  }
  out <- list(
    rule = rule, mix = mx$mix, p = p, tab = .rkgtw(a$y, p, g),
    tab0 = .rkgtw(a$y, as.numeric(a$s > cut), g),
    roc = if (!is.null(rs)) .rkrocdf(rs, levels(g)),
    cost = if (!is.null(rs)) .rkcost(a$y, p, rs, ratio),
    crit = crit, cut = cut, ratio = ratio
  )
  class(out) <- "eqthr"
  out
}

#' @param x A result of `eqthr()`.
#' @rdname eqthr
#' @export
print.eqthr <- function(x, digits = 4, ...) {
  if (is.null(x$rule)) {
    cat(sprintf("Least-cost randomised rules (%s), ratio %s\n", x$crit,
                format(x$ratio, digits = digits)))
    print(x$mix, digits = digits, row.names = FALSE)
  } else {
    cat(sprintf("Cuts by group for a stated %s\n", x$crit))
    print(x$rule, digits = digits, row.names = FALSE)
  }
  cat("By group under these cuts:\n")
  print(x$tab, digits = digits, row.names = FALSE)
  cat(sprintf("Under the common cut %s:\n", format(x$cut, digits = digits)))
  print(x$tab0, digits = digits, row.names = FALSE)
  if (!is.null(x$cost)) {
    cat("Cost per case (constrained, unconstrained, price):\n")
    print(x$cost, digits = digits, row.names = FALSE)
  }
  invisible(x)
}

#' The path of the rules "flag when s > t, and with probability q when
#' s == t" of one group, in order of decreasing cut: vertex j (0 to m)
#' flags the cases at the j highest distinct scores. Returns the distinct
#' scores u (decreasing), the counts tp, fp and the reference count rr at
#' each vertex, and the reference size mr.
#' @noRd
.rkgp <- function(s, y, crit) {
  u <- sort(unique(s), decreasing = TRUE)
  j <- match(s, u)
  m <- length(u)
  pos <- if (is.null(y)) tabulate(j, m) else tabulate(j[y == 1L], m)
  neg <- if (is.null(y)) integer(m) else tabulate(j[y == 0L], m)
  tp <- c(0, cumsum(pos))
  fp <- c(0, cumsum(neg))
  rr <- switch(crit, fpr = fp, tpr = tp, use = tp + fp)
  list(u = u, tp = tp, fp = fp, rr = rr, mr = rr[m + 1L],
       np = sum(pos), nn = sum(neg))
}

#' The positions tau along a path (vertex j at tau = j, linear between)
#' where the reference count first and last equals k: lo = TRUE the first,
#' FALSE the last. The count is non-decreasing in tau.
#' @noRd
.rktau <- function(p, k, lo) {
  r <- p$rr
  m <- length(r) - 1L
  if (lo) {
    j <- which(r >= k)[1L] - 1L
    if (j == 0L || r[j + 1L] == k) {
      return(j)
    }
    return(j - 1 + (k - r[j]) / (r[j + 1L] - r[j]))
  }
  j <- max(which(r <= k)) - 1L
  if (j == m || r[j + 1L] == k) {
    return(j)
  }
  j + (k - r[j + 1L]) / (r[j + 2L] - r[j + 1L])
}

#' The rule at position tau: cut t and probability q at the cut, with the
#' counts tp and fp it gives (expected counts inside a segment).
#' @noRd
.rkrq <- function(p, tau) {
  m <- length(p$u)
  j <- floor(tau)
  q <- tau - j
  lin <- function(v) {
    if (q == 0) v[j + 1L] else v[j + 1L] + q * (v[j + 2L] - v[j + 1L])
  }
  t <- if (j >= m) -Inf else p$u[j + 1L]
  c(t = t, q = q, tp = lin(p$tp), fp = lin(p$fp))
}

#' The probability that each case is flagged under cut t, probability q.
#' @noRd
.rkprq <- function(s, t, q) {
  as.numeric(s > t) + q * (s == t)
}

#' The table by group of a rule that flags case i with probability p_i,
#' in expected counts.
#' @noRd
.rkgtw <- function(y, p, g) {
  r <- t(vapply(levels(g), function(l) {
    i <- g == l
    n <- sum(i)
    if (is.null(y)) {
      return(c(n = n, base = NaN, use = sum(p[i]) / n, tpr = NaN, fpr = NaN,
               fnr = NaN, ppv = NaN, npv = NaN, fpfn = NaN, fnn = NaN,
               acc = NaN))
    }
    tp <- sum(p[i] * y[i])
    fp <- sum(p[i] * (1 - y[i]))
    fn <- sum((1 - p[i]) * y[i])
    tn <- sum((1 - p[i]) * (1 - y[i]))
    c(n = n, base = (tp + fn) / n, use = (tp + fp) / n, tpr = tp / (tp + fn),
      fpr = fp / (fp + tn), fnr = fn / (tp + fn), ppv = tp / (tp + fp),
      npv = tn / (tn + fn), fpfn = fp / fn, fnn = fn / n,
      acc = (tp + tn) / n)
  }, numeric(11)))
  data.frame(group = levels(g), r, stringsAsFactors = FALSE, row.names = NULL)
}

#' The checked inputs of eqthr() and fairfr(): scores, outcomes (NULL
#' allowed for crit "use" when ny), groups, and crit.
#' @noRd
.rkthra <- function(score, y, grp, crit, fn, ny = TRUE) {
  s <- .rkscr(score, "score", fn)
  n <- length(s)
  if (is.null(y) && !(ny && crit == "use")) {
    .ckstop(fn, "`y` must be given for crit = \"%s\"", crit)
  }
  if (!is.null(y)) {
    y <- .rkbin(y, "y", fn, n)
  }
  if (is.null(grp)) {
    .ckstop(fn, "`grp` must be a vector of labels, one per case")
  }
  g <- .rkgrp(grp, fn, n)
  if (!is.null(y) && crit != "use") {
    vs <- switch(crit, fpr = 0L, tpr = , opp = 1L, 0:1)
    for (v in vs) {
      hit <- tapply(y == v, g, any)
      if (!all(hit)) {
        .ckstop(fn, "group %s has no case with y = %d: its %s is undefined",
                levels(g)[!hit][1L], v, if (v == 0L) "fpr" else "tpr")
      }
    }
  }
  list(s = s, y = y, g = g, n = n)
}

#' The target rate of each group: one number for all, or one per group
#' (in the order of the groups, or named by them); the default is the rate
#' of the one rule "score > cut" over all cases.
#' @noRd
.rkthrt <- function(target, cut, a, crit, fn) {
  lev <- levels(a$g)
  if (is.null(target)) {
    f <- as.numeric(a$s > cut)
    target <- switch(crit,
      fpr = sum(f * (1 - a$y)) / sum(1 - a$y),
      tpr = sum(f * a$y) / sum(a$y),
      use = mean(f)
    )
  }
  v <- .cknum(target, "target", fn, scalar = FALSE, min = 0, max = 1)
  if (length(v) == 1L) {
    return(rep(v, length(lev)))
  }
  if (length(v) != length(lev)) {
    .ckstop(fn, "`target` must be one rate or one per group (%d), not %d",
            length(lev), length(v))
  }
  nm <- names(target)
  if (!is.null(nm)) {
    k <- match(lev, nm)
    if (anyNA(k)) {
      .ckstop(fn, "`target` has no rate for group %s", lev[is.na(k)][1L])
    }
    v <- v[k]
  }
  v
}

#' The cut and probability of each group for stated rates.
#' @noRd
.rkeqr <- function(a, ix, tg, crit) {
  t(vapply(seq_along(ix), function(k) {
    i <- ix[[k]]
    yi <- if (is.null(a$y)) NULL else a$y[i]
    pt <- .rkgp(a$s[i], yi, crit)
    v <- .rkrq(pt, .rktau(pt, .rkrk(tg[k] * pt$mr, pt$mr), crit == "tpr"))
    c(v[["t"]], v[["q"]])
  }, numeric(2)))
}

#' The expected cost per case of flag probabilities p (false positives
#' plus ratio times false negatives), that of the groups' own least-cost
#' cuts, and the difference.
#' @noRd
.rkcost <- function(y, p, rs, ratio) {
  n <- length(y)
  con <- (sum(p * (1 - y)) + ratio * sum((1 - p) * y)) / n
  unc <- .rkunc(rs, ratio) / n
  data.frame(con = con, unc = unc, price = con - unc)
}
