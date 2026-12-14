#' Recourse for a linear or points score
#'
#' For each person a linear (or points) risk score flags, the least costly
#' change of the features they can act on that brings the score down to the
#' cut, within bounds and, for points scales, in whole steps (actionable
#' recourse, Ustun, Spangher and Liu 2019); and, by group, the share of
#' flagged people for whom no such change exists.
#'
#' @section Setting and notation:
#' People \eqn{i = 1, \dots, n}{i = 1, ..., n} with features \eqn{x_i \in
#' \mathbb{R}^p}{x_i in R^p} (rows of `x`); the score \eqn{s(x) = b +
#' w'x} flags \eqn{i} when \eqn{s(x_i) > t}. \eqn{A} is the set of
#' actionable features (`act`), \eqn{[l_j, u_j]} their bounds (`lo`,
#' `hi`), \eqn{h_j \ge 0}{h_j >= 0} their steps (`step`; 0 for a
#' continuous feature) and \eqn{c_j \ge 0}{c_j >= 0} the cost of one unit
#' of change (`cost`).
#'
#' @section Estimand:
#' For a flagged person, the recourse problem
#' \deqn{\min_{\Delta} \sum_{j \in A} c_j |\Delta_j| \quad \text{s.t.} \quad
#'   b + w'(x_i + \Delta) \le t,\ l_j \le x_{ij} + \Delta_j \le u_j,\
#'   \Delta_j \in h_j \mathbb{Z} \ (h_j > 0),\ \Delta_j = 0\ (j \notin
#'   A).}{min sum_{j in A} c_j |D_j| subject to b + w'(x_i + D) <= t, l_j <=
#'   x_ij + D_j <= u_j, D_j a whole multiple of h_j when h_j > 0, D_j = 0
#'   for j not in A.}
#' Reaching the cut exactly counts as not flagged. Its optimal cost is
#' `cost`; `feasible` is `FALSE` when no \eqn{\Delta}{D} satisfies the
#' constraints (`cost` `Inf`).
#'
#' @section Algorithm:
#' A change against the direction of \eqn{-\mathrm{sign}(w_j)}{-sign(w_j)}
#' raises both score and cost, so each feature moves one way only, by at
#' most its room to the bound \eqn{r_j} (\eqn{x_{ij} - l_j}{x_ij - l_j} when
#' \eqn{w_j > 0}, \eqn{u_j - x_{ij}}{u_j - x_ij} when \eqn{w_j < 0}). With
#' continuous features only, the problem is a fractional knapsack: with
#' the needed reduction \eqn{g = s(x_i) - t}, features are used in order
#' of \eqn{c_j / |w_j|}{c_j / |w_j|}, each up to its room, until \eqn{g} is
#' covered: exact (the linear programme has one constraint besides the
#' boxes). With stepped features, every count of steps \eqn{k_j \in \{0,
#' \dots, \min(\lfloor r_j / h_j \rfloor, \lceil g / (|w_j| h_j) \rceil)\}}{k_j
#' in 0..min(floor(r_j / h_j), ceiling(g / (|w_j| h_j)))} is enumerated
#' and the rest covered by the continuous features as above: exact, at a
#' cost of the product of the counts per person (refused above `maxcomb`).
#'
#' @section What is not done:
#' Features are treated as independent: a change in one does not move
#' another (no causal model), and every actionable change is assumed
#' feasible for the person. Costs are linear in units; percentile-shift
#' costs are not implemented. A recourse is a property of the score, not a
#' claim that the person's risk changes.
#'
#' @section Edge cases:
#' People not flagged have cost 0. A feature with \eqn{w_j = 0}, a cost of
#' 0, or a person outside a bound (no room that way) are handled as the
#' formulas say. Missing values in `x` are refused.
#'
#' @param x The features: a numeric vector (one person), matrix or data
#'   frame (one row per person).
#' @param w The score's weights: one per column of `x` (matched by name when
#'   both are named).
#' @param b The score's constant. Default 0.
#' @param t The cut: a person is flagged when the score is above it. Default 0.
#' @param act `NULL` (all features actionable), or the actionable features:
#'   names, positions or one logical per feature.
#' @param lo,hi `NULL` (no bound), or one bound per feature (`-Inf`, `Inf`
#'   for none).
#' @param step `NULL` (all continuous), or one step per feature (0 for
#'   continuous).
#' @param cost `NULL` (1 each), or one cost per unit per feature, from 0.
#' @param grp `NULL`, or group labels for the summary.
#' @param maxcomb The most step combinations enumerated for one person.
#'   Default `1e6`.
#' @return An object of class `rcours`, a list: `tab`, one row per person:
#'   `group`, `score`, `flag`, `feasible`, `cost`, `new` (the score after
#'   the change); `delta`, the changes (people by features); `sum`, by
#'   group (`"all"` first): `n`, `nflag`, `ninf` (flagged without
#'   recourse), `shinf` (their share of the flagged), `cost` (mean over
#'   flagged people with recourse).
#' @references Ustun, B., Spangher, A. and Liu, Y. (2019). Actionable
#'   recourse in linear classification. *Proceedings of the Conference on
#'   Fairness, Accountability, and Transparency*, 10-19.
#'   \doi{10.1145/3287560.3287566}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [lgtreg()] for a fitted linear score.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- rbind(c(prior = 4, prog = 0), c(prior = 1, prog = 0),
#'            c(prior = 6, prog = 0))
#' rcours(x, c(prior = 0.3, prog = -0.8), b = -1, act = "prog",
#'        hi = c(Inf, 2), grp = c("a", "a", "b"))
#' @export
rcours <- function(x, w, b = 0, t = 0, act = NULL, lo = NULL, hi = NULL,
                   step = NULL, cost = NULL, grp = NULL, maxcomb = 1e6) {
  fn <- "rcours"
  if (is.atomic(x) && is.null(dim(x))) {
    x <- matrix(x, 1L, dimnames = list(NULL, names(x)))
  }
  X <- .fmmat(x, nrow(x), "x", fn)
  if (anyNA(X)) .ckstop(fn, "`x` must have no missing values")
  p <- ncol(X)
  w <- .rcvec(w, colnames(X), p, "w", fn, NULL)
  b <- .cknum(b, "b", fn)
  t <- .cknum(t, "t", fn)
  lo <- .rcvec(lo, colnames(X), p, "lo", fn, -Inf, inf = TRUE)
  hi <- .rcvec(hi, colnames(X), p, "hi", fn, Inf, inf = TRUE)
  if (any(lo > hi)) .ckstop(fn, "`lo` must not exceed `hi`")
  step <- .rcvec(step, colnames(X), p, "step", fn, 0)
  cost <- .rcvec(cost, colnames(X), p, "cost", fn, 1)
  if (any(step < 0) || any(cost < 0)) {
    .ckstop(fn, "`step` and `cost` must be 0 or more")
  }
  A <- .rcact(act, colnames(X), p, fn)
  maxcomb <- .cknum(maxcomb, "maxcomb", fn, min = 1)
  g <- if (is.null(grp)) {
    factor(rep("all", nrow(X)))
  } else {
    .fmlab(grp, nrow(X), "grp", fn)
  }
  if (anyNA(g)) .ckstop(fn, "`grp` must have no missing labels")
  s <- drop(b + X %*% w)
  D <- matrix(0, nrow(X), p, dimnames = list(NULL, colnames(X)))
  cs <- numeric(nrow(X))
  for (i in which(s > t)) {
    r <- .rcone(X[i, ], w, s[i] - t, A, lo, hi, step, cost, maxcomb, fn)
    cs[i] <- r$cost
    D[i, ] <- r$d
  }
  tab <- data.frame(group = as.character(g), score = s, flag = s > t,
                    feasible = is.finite(cs), cost = cs,
                    new = drop(b + (X + D) %*% w), row.names = NULL)
  structure(list(tab = tab, delta = D, sum = .rcsum(tab, g)),
            class = "rcours")
}

#' @export
print.rcours <- function(x, digits = 4, ...) {
  cat(sprintf("rcours: %d people, %d flagged, %d without recourse\n",
              nrow(x$tab), sum(x$tab$flag), sum(!x$tab$feasible)))
  print(x$sum, digits = digits, row.names = FALSE)
  invisible(x)
}

#' One number per feature (matched by name when named), def when NULL.
#' @noRd
.rcvec <- function(v, nm, p, what, fn, def, inf = FALSE) {
  if (is.null(v)) {
    if (is.null(def)) .ckstop(fn, "`%s` must be given", what)
    return(rep(def, p))
  }
  vn <- names(v)
  if (inf) {
    if (!is.numeric(v) || anyNA(v)) .ckstop(fn, "`%s` must be numbers", what)
    v <- as.numeric(v)
  } else {
    v <- .cknum(v, what, fn, scalar = FALSE)
  }
  if (length(v) != p) {
    .ckstop(fn, "`%s` must have one value per feature (%d)", what, p)
  }
  if (!is.null(vn) && all(nzchar(vn)) && !is.null(nm)) {
    k <- match(nm, vn)
    if (anyNA(k)) .ckstop(fn, "`%s` names no feature `%s`", what,
                          nm[is.na(k)][1L])
    v <- v[k]
  }
  v
}

#' The actionable features as a logical vector.
#' @noRd
.rcact <- function(act, nm, p, fn) {
  if (is.null(act)) return(rep(TRUE, p))
  if (is.logical(act) && length(act) == p && !anyNA(act)) return(act)
  k <- if (is.character(act)) match(act, nm) else act
  if (!is.numeric(k) || anyNA(k) || any(k < 1 | k > p)) {
    .ckstop(fn, "`act` names no feature: %s", toString(act))
  }
  seq_len(p) %in% k
}

#' The least-cost change for one person needing a reduction of gap.
#' @noRd
.rcone <- function(x, w, gap, A, lo, hi, step, cost, maxcomb, fn) {
  rate <- abs(w)
  room <- pmax(0, ifelse(w > 0, x - lo, hi - x))
  use <- A & rate > 0 & room > 0
  ci <- which(use & step == 0)
  si <- which(use & step > 0)
  kmax <- pmin(floor(room[si] / step[si] + 1e-9),
               ceiling(gap / (rate[si] * step[si]) - 1e-9))
  nc <- prod(kmax + 1)
  if (nc > maxcomb) {
    .ckstop(fn, "%s step combinations for one person exceed `maxcomb`",
            format(nc))
  }
  ks <- if (length(si)) {
    as.matrix(expand.grid(lapply(kmax, function(k) 0:k)))
  } else {
    matrix(0, 1L, 0L)
  }
  best <- list(cost = Inf, d = rep(0, length(x)))
  o <- ci[order(cost[ci] / rate[ci])]
  for (r in seq_len(nrow(ks))) {
    d <- rep(0, length(x))
    d[si] <- ks[r, ] * step[si]
    left <- gap - sum(d[si] * rate[si])
    for (j in o) {
      if (left <= 0) break
      d[j] <- min(room[j], left / rate[j])
      left <- left - d[j] * rate[j]
    }
    if (left > 1e-12 * max(1, gap)) next
    cc <- sum(cost * d)
    if (cc < best$cost) best <- list(cost = cc, d = -sign(w) * d)
  }
  best
}

#' Summary by group.
#' @noRd
.rcsum <- function(tab, g) {
  one <- function(k) {
    f <- tab$flag[k]
    inf <- f & !tab$feasible[k]
    ok <- f & tab$feasible[k]
    c(sum(k), sum(f), sum(inf), if (any(f)) sum(inf) / sum(f) else NaN,
      if (any(ok)) mean(tab$cost[k][ok]) else NaN)
  }
  lv <- levels(g)
  m <- rbind(one(rep(TRUE, nrow(tab))),
             t(vapply(lv, function(l) one(g == l), numeric(5L))))
  if (length(lv) == 1L && lv == "all") m <- m[1L, , drop = FALSE]
  data.frame(group = c("all", if (!identical(lv, "all")) lv),
             n = as.integer(m[, 1L]), nflag = as.integer(m[, 2L]),
             ninf = as.integer(m[, 3L]), shinf = m[, 4L], cost = m[, 5L],
             row.names = NULL)
}
