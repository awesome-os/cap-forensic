#' Roemer's equality of opportunity
#'
#' Compares the outcomes of people who exert the same degree of effort
#' relative to their type: types are groups defined by circumstances
#' people are not held responsible for, effort is measured by the quantile
#' a person occupies within their type, and inequality of opportunity at a
#' given effort quantile is the spread of the types' outcomes there
#' (Roemer 1998).
#'
#' @section Setting and notation:
#' People \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{y_i}, type
#' \eqn{\tau_i}{tau_i}
#' (`type`), optional effort \eqn{e_i} (`effort`) and weights \eqn{w_i}.
#' For a type \eqn{\tau}{tau} and \eqn{\pi \in (0, 1]}{pi in (0, 1]}
#' (`probs`), the weighted type-1 quantile of a variable \eqn{v} within
#' \eqn{\tau}{tau} is \eqn{Q_\tau^v(\pi) = \min\{v_i : \tau_i = \tau,\,
#' F_\tau^v(v_i) \ge \pi\}}{Q(pi) = min{v_i in tau : F(v_i) >= pi}} with
#' \eqn{F_\tau^v}{F} the weighted distribution function of \eqn{v} in
#' \eqn{\tau}{tau} (no interpolation; \eqn{F \ge \pi}{F >= pi} is
#' tested as \eqn{F \ge \pi - 10^{-12}}{F >= pi - 1e-12}, so that a
#' cumulative weight equal to \eqn{\pi}{pi} up to rounding counts).
#'
#' @section Estimand and estimator:
#' The outcome of type \eqn{\tau}{tau} at effort quantile \eqn{\pi}{pi}:
#' without `effort`, Roemer's identification of effort with the rank of the
#' outcome within type, \eqn{q_\tau(\pi) = Q_\tau^y(\pi)}{q_tau(pi) =
#' Q^y(pi)}; with `effort`, the weighted mean of \eqn{y} over the people
#' of \eqn{\tau}{tau} whose effort equals \eqn{Q_\tau^e(\pi)}{Q^e(pi)}.
#' Then
#' \deqn{\mathrm{range}(\pi) = \max_\tau q_\tau(\pi) - \min_\tau
#'   q_\tau(\pi), \quad \mathrm{iop} = \frac{1}{|P|} \sum_{\pi \in P}
#'   \mathrm{range}(\pi), \quad \mathrm{value} = \frac{1}{|P|} \sum_{\pi
#'   \in P} \min_\tau q_\tau(\pi),}{range(pi) = max_tau q_tau(pi) - min_tau
#'   q_tau(pi), iop = mean over pi of range(pi), value = mean over pi of
#'   min_tau q_tau(pi),}
#' \eqn{P} the set `probs`: `iop` is the mean gap between the best- and
#' worst-placed types at equal effort, `value` Roemer's objective (the
#' average over effort levels of the worst-off type's outcome, which an
#' equal-opportunity policy maximises).
#'
#' @section Variance:
#' With `nboot` \eqn{> 0}, people are drawn with replacement within each
#' type (type sizes fixed) and `boot` gives the replicates' standard
#' deviation and percentile intervals of `iop` and `value`.
#'
#' @section Algorithm:
#' Within each type the values are ordered (`order()`), their weights
#' cumulated and divided by the type's total, and \eqn{Q(\pi)}{Q(pi)} is
#' the first ordered value whose cumulative share reaches \eqn{\pi -
#' 10^{-12}}{pi - 1e-12}; \eqn{O(n \log n)}{O(n log n)}, no iteration. A
#' bootstrap replicate draws, within each type, as many people as it has
#' uniformly with replacement by R's `sample.int()` (the weights travel
#' with the people drawn; they do not change the draw), from R's
#' generator at `seed`, restored afterwards as in [gelbd()].
#'
#' @section Assumptions and what is not done:
#' The split into types (circumstances) and effort is a normative choice
#' the data cannot make; identifying effort with the within-type rank of
#' the outcome assumes that, within a type, a higher outcome means more
#' effort. Inequality measures other than the range (Gini, variance of
#' log outcomes across types) are not computed.
#'
#' @section Edge cases:
#' A type with one person gives that person's outcome at every quantile.
#' Missing values: refused unless `narm = TRUE`. Types are sorted as
#' [fair()] sorts groups.
#'
#' @param y The outcomes: numbers.
#' @param type The types: labels, or a list of label vectors.
#' @param effort `NULL`, or a measure of effort: numbers.
#' @param probs The effort quantiles: numbers in (0, 1].
#'   Default `seq(0.1, 0.9, 0.1)`.
#' @param w `NULL`, or weights: numbers from 0.
#' @inheritParams cfair
#' @return An object of class `roemer`, a list: `q`, a data frame with one
#'   row per quantile: `prob`, one column per type, `range`, `low`; `sum`,
#'   named numbers `iop` and `value`; `boot` (with `nboot`): `stat`, `est`,
#'   `se`, `lo`, `hi`, `p`; `n` (people per type), `ndrop`.
#' @references Roemer, J. E. (1998). *Equality of Opportunity*. Cambridge,
#'   MA: Harvard University Press. \doi{10.4159/9780674042872}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [fdrep()], whose target distribution is also built from
#'   within-group quantiles.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' y <- c(10, 12, 15, 20, 5, 8, 9, 14)
#' ty <- rep(c("t1", "t2"), each = 4)
#' roemer(y, ty, probs = c(0.25, 0.5, 0.75, 1))
#' @export
roemer <- function(y, type, effort = NULL, probs = seq(0.1, 0.9, 0.1),
                   w = NULL, nboot = 0, seed = NULL, level = 0.95,
                   narm = FALSE) {
  fn <- "roemer"
  n <- length(y)
  if (!n) .ckstop(fn, "`y` must have at least one value")
  y <- .fmnum(y, n, "y", fn)
  ty <- .fmlab(type, n, "type", fn)
  e <- if (is.null(effort)) NULL else .fmnum(effort, n, "effort", fn)
  w <- .fmw(w, n, fn)
  probs <- .cknum(probs, "probs", fn, scalar = FALSE, min = 0, max = 1)
  if (any(probs <= 0)) .ckstop(fn, "`probs` must be above 0")
  nboot <- .fmnb(nboot, fn)
  level <- .fmlev(level, fn)
  bad <- is.na(y) | is.na(ty) | is.na(w) | (if (is.null(e)) FALSE else
    is.na(e))
  if (any(bad) && !.ckflag(narm, "narm", fn)) {
    .ckstop(fn, "%d cases have missing values: `narm = TRUE` drops them",
            sum(bad))
  }
  k <- !bad
  d <- list(y = y[k], t = droplevels(ty[k]), e = e[k], w = w[k])
  if (nlevels(d$t) < 2L) .ckstop(fn, "`type` must hold at least two types")
  q <- .rmq(d, probs)
  st <- .rmsum(q)
  out <- list(q = data.frame(prob = probs, q, range = st$range,
                             low = st$low, check.names = FALSE,
                             row.names = NULL),
              sum = c(iop = st$iop, value = st$value),
              n = c(table(d$t)), ndrop = sum(bad))
  if (nboot > 0) {
    ix <- split(seq_along(d$y), d$t)
    rep <- .fmseed(seed, fn, t(vapply(seq_len(nboot), function(r) {
      i <- unlist(lapply(ix, function(v) {
        v[sample.int(length(v), replace = TRUE)]
      }))
      s <- .rmsum(.rmq(list(y = d$y[i], t = d$t[i], e = d$e[i],
                            w = d$w[i]), probs))
      c(s$iop, s$value)
    }, numeric(2L))))
    out$boot <- data.frame(stat = c("iop", "value"),
                           .fmpct(c(st$iop, st$value), rep, level))
  }
  structure(out, class = "roemer")
}

#' @export
print.roemer <- function(x, digits = 4, ...) {
  cat(sprintf("roemer: %d types; iop %s, value %s\n", length(x$n),
              format(x$sum[["iop"]], digits = digits),
              format(x$sum[["value"]], digits = digits)))
  print(x$q, digits = digits, row.names = FALSE)
  invisible(x)
}

#' Weighted type-1 quantile of v at p.
#' @noRd
.rmwq <- function(v, w, p) {
  o <- order(v)
  cw <- cumsum(w[o]) / sum(w)
  v[o][vapply(p, function(z) which(cw >= z - 1e-12)[1L], 1L)]
}

#' q_tau(pi): a probs x types matrix.
#' @noRd
.rmq <- function(d, probs) {
  v <- vapply(levels(d$t), function(l) {
    k <- d$t == l
    if (is.null(d$e)) return(.rmwq(d$y[k], d$w[k], probs))
    eq <- .rmwq(d$e[k], d$w[k], probs)
    vapply(eq, function(z) {
      j <- d$e[k] == z
      sum(d$w[k][j] * d$y[k][j]) / sum(d$w[k][j])
    }, 0)
  }, numeric(length(probs)))
  matrix(v, length(probs), dimnames = list(NULL, levels(d$t)))
}

#' Range, low, iop and value from the quantile matrix.
#' @noRd
.rmsum <- function(q) {
  rg <- apply(q, 1L, function(v) max(v) - min(v))
  lw <- apply(q, 1L, min)
  list(range = rg, low = lw, iop = mean(rg), value = mean(lw))
}
