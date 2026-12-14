#' Do two scores flag the same cases?
#'
#' Two risk scores can rank a population almost alike and still disagree
#' about who is in the top one per cent, which is where a detention or
#' supervision decision is made. For each top share, `flgcmp()` forms the
#' set each score flags, reports how far the two sets overlap, and gives
#' the observed outcome rate of the cases flagged by both, by the first
#' only, by the second only and by each score as a whole: the comparison
#' of boosted trees with a logistic regression in Kleinberg et al. (2018,
#' Table II). With further scores (`more`) it also measures systemic
#' failure across the \eqn{K} systems: the share of cases flagged by all of
#' them against the share independent systems with the same flag rates
#' would give, overall and by group, with a permutation test (algorithmic
#' monoculture: Kleinberg and Raghavan 2021; Barocas, Hardt and Narayanan
#' 2023, ch. 8). It gives no intervals.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with weights \eqn{w_i \ge 0}{w_i
#' >= 0}
#' (1 when `w` is `NULL`), scores \eqn{a_i} and \eqn{b_i} (a larger score
#' flags first), an outcome \eqn{y_i \in \{0, 1\}}{y_i = 0 or 1} known
#' for the cases with \eqn{o_i = 1} (`obs`; by default those with a
#' non-missing `y`), and \eqn{W = \sum_i w_i}{W = sum_i w_i}. Everything
#' is a description of these \eqn{n} cases: no population quantity is
#' estimated.
#'
#' @section Estimator:
#' For a top share \eqn{q} the cut of score \eqn{a} is the largest value
#' whose upper tail holds a share \eqn{q} of the weight,
#' \deqn{t_a(q) = \max\Big\{t : \sum_{i : a_i \ge t} w_i \ge q W\Big\},
#'   \qquad A_q = \{i : a_i \ge t_a(q)\},}{t_a(q) = max(t : sum over
#'   a_i >= t of w_i >= q W), A_q = (i : a_i >= t_a(q)),}
#' and likewise \eqn{B_q} from \eqn{b}. With unit weights \eqn{t_a(q)} is
#' the \eqn{\lceil q n \rceil}{ceiling(q n)}-th largest score. For a set
#' \eqn{S} write \eqn{W(S) = \sum_{i \in S} w_i}{W(S) = sum over S of w_i}
#' and
#' \deqn{\bar y(S) = \frac{\sum_{i \in S} o_i w_i y_i}{\sum_{i \in S} o_i
#'   w_i}.}{ybar(S) = sum over S of o_i w_i y_i / sum over S of o_i w_i.}
#' The table gives `na` \eqn{= W(A_q)}, `nb` \eqn{= W(B_q)}, `nab`
#' \eqn{= W(A_q \cap B_q)}{= W(A_q and B_q)}, `ovl` \eqn{= W(A_q \cap
#' B_q) / W(A_q)}{= W(A_q and B_q) / W(A_q)}, and the rates `both`
#' \eqn{= \bar y(A_q \cap B_q)}{= ybar(A_q and B_q)}, `aonly`
#' \eqn{= \bar y(A_q \setminus B_q)}{= ybar(A_q not B_q)}, `bonly`
#' \eqn{= \bar y(B_q \setminus A_q)}{= ybar(B_q not A_q)}, `a`
#' \eqn{= \bar y(A_q)}{= ybar(A_q)} and `b` \eqn{= \bar y(B_q)}{=
#' ybar(B_q)}; `oboth`, `oaonly` and `obonly` count the cases with a
#' known outcome and a positive weight behind the first three rates.
#'
#' @section Systemic failure across K systems:
#' With the scores \eqn{s^{(1)} = a}{s1 = a}, \eqn{s^{(2)} = b}{s2 = b}
#' and the columns of `more`, \eqn{F_k} the set system \eqn{k} flags at
#' the top share \eqn{q} (as above) and, for a group \eqn{g} of `grp`
#' (and for all cases), \eqn{W_g} its weight, `sys` gives
#' \deqn{\mathrm{all} = \frac{W(\bigcap_k F_k \cap g)}{W_g}, \qquad
#'   \mathrm{indep} = \prod_{k=1}^K \frac{W(F_k \cap g)}{W_g}, \qquad
#'   \mathrm{ratio} = \mathrm{all} / \mathrm{indep},}{all = W(F_1 and
#'   ... and F_K and g) / W_g, indep = prod_k W(F_k and g) / W_g, ratio =
#'   all / indep,}
#' the share flagged by every system and what it would be if the systems
#' flagged independently of each other at their own rates in that group.
#' With `nperm` above 0, each system's flags are permuted at random among
#' the cases of each stratum (`strata`), independently across systems,
#' `nperm` times, and \eqn{p = (1 + \#\{b : \mathrm{all}^{(b)} \ge
#' \mathrm{all}\}) / (1 + \mathrm{nperm})}{p = (1 + #(b : all(b) >= all))
#' / (1 + nperm)} (ties within \eqn{10^{-9}}): the one-sided test of the
#' null hypothesis that, within strata, the systems' flags are
#' independent, exact in size as a randomisation test. Replicate \eqn{b}
#' draws `cunif(K n, s_b)` (\eqn{s_b} from `cunif(nperm, seed)` as in
#' [jdgbal()]); system \eqn{k} uses the \eqn{k}-th block of \eqn{n}
#' uniforms. With unequal weights a permutation also moves weight between
#' flagged and unflagged cases, so the flag rates vary slightly across
#' replicates. Kleinberg and Raghavan's welfare analysis is not done.
#'
#' @section Variance, intervals and tests:
#' No intervals. The permutation test of `sys` is described above. The
#' rates are binomial proportions on the counts reported, and the two sets
#' share cases, so an interval for a difference between `a` and `b` would
#' have to allow for the overlap.
#'
#' @section Algorithm:
#' One sort of each score, \eqn{O(n \log n)}{O(n log n)}, then one pass
#' per top share.
#'
#' @section Assumptions:
#' None for the description itself. Read as evidence about the scores,
#' the rates rest on the cases with a known outcome standing for all the
#' flagged cases: where outcomes are seen only for the released, a rate
#' describes the flagged cases that were released (Kleinberg et al.
#' restrict the comparison to them), not the flagged cases that were detained.
#'
#' @section Edge cases and conventions:
#' Ties at the cut are all flagged, so a set can hold more than the share
#' \eqn{q} (`na` and `nb` show how much); the rule does not depend on the
#' order of the rows. A rate with no known outcome is `NaN`. Cases with
#' weight 0 count for nothing. A missing score or weight is refused
#' unless `narm = TRUE`, which drops those cases; a missing `y` only
#' marks the outcome as unknown.
#'
#' @section Relation to other functions:
#' [fair()] gives the error rates of one score at one cut by group;
#' [sellab()], [cntrct()] and [rernkr()] evaluate a release rule built on
#' a score when outcomes are seen only for the released.
#'
#' @param a The first score: numbers, one per case; larger flags first.
#' @param b The second score: numbers, one per case.
#' @param y The outcome: 0 or 1 (or `FALSE`/`TRUE`), one per case; `NA`
#'   where it is unknown.
#' @param top The top shares: numbers above 0 and at most 1.
#'   Default `c(0.01, 0.05, 0.1, 0.25)`.
#' @param obs `NULL` (the outcome is known where `y` is not missing), or
#'   `TRUE`/`FALSE` per case: whether the outcome is known (released
#'   cases, say); `y` must not be missing where it is `TRUE`.
#' @param more `NULL`, or further scores: a numeric matrix or data frame,
#'   one column per system, one row per case.
#' @param grp `NULL`, or a group of each case (labels) for `sys`.
#' @param strata `NULL`, or the strata within which flags are permuted: labels.
#' @param nperm The permutations of the test of `sys`: a whole number from
#'   0 (no test). Default `0`.
#' @inheritParams jdgbal
#' @inheritParams cntrct
#' @param narm `FALSE` refuses missing scores, weights, groups or strata;
#'   `TRUE` drops those cases.
#' @return A list of class `flgcmp`: `tab`, a data frame with one row per
#'   top share (`top`, `na`, `nb`, `nab`, `ovl`, `both`, `aonly`,
#'   `bonly`, `a`, `b`, `oboth`, `oaonly`, `obonly`, as defined above);
#'   `sys`, a data frame with a row per top share and group (`top`, `grp`
#'   (`"all"` for all cases), `n` the weight, `k` the systems, `all`,
#'   `indep`, `ratio`, `p`, `NA` without `nperm`); `n`, the cases used;
#'   `ndrop`, the cases dropped by `narm`; `seed` (`NULL` without permutations).
#' @references Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#'
#'   Kleinberg, J. and Raghavan, M. (2021). Algorithmic monoculture and
#'   social welfare. *Proceedings of the National Academy of Sciences*,
#'   118(22), e2018340118. \doi{10.1073/pnas.2018340118}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [fair()], [sellab()], [cntrct()], [rernkr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' x <- matrix(rnorm(2000), 1000)
#' p <- plogis(-1 + x[, 1] + x[, 1] * x[, 2])
#' y <- rbinom(1000, 1, p)
#' flgcmp(p, plogis(-1 + x[, 1]), y, top = c(0.05, 0.25))
#' @export
flgcmp <- function(a, b, y, top = c(0.01, 0.05, 0.1, 0.25), obs = NULL,
                   w = NULL, more = NULL, grp = NULL, strata = NULL,
                   nperm = 0, seed = NULL, narm = FALSE) {
  fn <- "flgcmp"
  n <- length(a)
  a <- .j2v(a, "a", fn, n)
  b <- .j2v(b, "b", fn, n)
  y <- .j2ym(y, fn, n)
  if (ncol(y) != 1L) .ckstop(fn, "`y` must be one outcome")
  y <- y[, 1L]
  o <- if (is.null(obs)) !is.na(y) else .j2b(obs, "obs", fn, n)
  if (anyNA(o) || any(o & is.na(y))) {
    .ckstop(fn, "`obs` must be TRUE or FALSE, and `y` known where it is TRUE")
  }
  w <- .j2wt(w, fn, n)
  top <- .cknum(top, "top", fn, scalar = FALSE, max = 1, positive = TRUE)
  mo <- .j2more(more, fn, n)
  gl <- if (!is.null(grp)) .j2l(grp, "grp", fn, n)
  st <- if (!is.null(strata)) .j2l(strata, "strata", fn, n)
  nperm <- .cknum(nperm, "nperm", fn, min = 0, max = 1e6, whole = TRUE)
  if (nperm > 0) seed <- .j2seed(seed, fn)
  keep <- .j2keep(list(a = a, b = b, w = w, more = mo, grp = gl,
                       strata = st), narm, fn)
  d <- list(a = a[keep], b = b[keep], y = ifelse(o, y, 0)[keep],
            o = o[keep], w = w[keep])
  if (sum(d[["w"]]) <= 0) .ckstop(fn, "`w` must have a positive total")
  tab <- do.call(rbind, lapply(top, function(q) .j2flg(d, q)))
  sc <- cbind(d[["a"]], d[["b"]], mo[keep, , drop = FALSE])
  sys <- .j2sys(sc, d[["w"]], top, if (!is.null(gl)) gl[keep],
                if (!is.null(st)) st[keep], nperm, seed)
  structure(list(tab = tab, sys = sys, n = sum(keep), ndrop = sum(!keep),
                 seed = if (nperm > 0) seed),
            class = "flgcmp")
}

#' @export
print.flgcmp <- function(x, ...) {
  cat("flgcmp:", x[["n"]], "cases\n")
  print(x[["tab"]], row.names = FALSE)
  invisible(x)
}

#' Further scores as an n by m matrix (m = 0 for NULL).
#' @noRd
.j2more <- function(more, fn, n) {
  if (is.null(more)) {
    return(matrix(0, n, 0L))
  }
  if (is.data.frame(more)) {
    if (!all(vapply(more, is.numeric, TRUE))) {
      .ckstop(fn, "`more` must be numbers, one column per score")
    }
    more <- as.matrix(more)
  }
  if (is.null(dim(more))) more <- matrix(more, ncol = 1L)
  ok <- (is.numeric(more) || all(is.na(more))) && length(dim(more)) == 2L &&
    nrow(more) == n
  if (!ok) {
    .ckstop(fn, "`more` must be numbers, one column per score, one row per %s",
            sprintf("case, %d", n))
  }
  if (any(is.infinite(more))) .ckstop(fn, "`more` must be finite")
  matrix(as.numeric(more), n)
}

#' The table sys of flgcmp(): flagged by all systems against independence.
#' @noRd
.j2sys <- function(sc, w, top, gl, st, nperm, seed) {
  n <- nrow(sc)
  k <- ncol(sc)
  gs <- c("all", if (!is.null(gl)) sort(unique(gl), method = "radix"))
  ing <- lapply(gs, function(g) if (g == "all") rep(TRUE, n) else gl == g)
  stc <- if (is.null(st)) rep(1L, n) else
    match(st, sort(unique(st), method = "radix"))
  o0 <- order(stc)
  ea <- if (nperm > 0) .j2each(nperm, seed)
  out <- lapply(top, function(q) {
    f <- vapply(seq_len(k), function(j) .j2top(sc[, j], w, q), logical(n))
    f <- matrix(f, n)
    sh <- function(f) {
      vapply(ing, function(i) sum(w[i & rowSums(f) == k]) / sum(w[i]), 0)
    }
    al <- sh(f)
    ind <- vapply(ing, function(i) {
      prod(colSums(w[i] * f[i, , drop = FALSE]) / sum(w[i]))
    }, 0)
    p <- rep(NA_real_, length(gs))
    if (nperm > 0) {
      hit <- numeric(length(gs))
      for (e in ea) {
        u <- cunif(k * n, e)
        fp <- f
        for (j in seq_len(k)) {
          oo <- order(stc, u[(j - 1L) * n + seq_len(n)])
          fp[oo, j] <- f[o0, j]
        }
        hit <- hit + (sh(fp) >= al - 1e-9)
      }
      p <- (1 + hit) / (1 + nperm)
    }
    data.frame(top = q, grp = gs,
               n = vapply(ing, function(i) sum(w[i]), 0), k = k, all = al,
               indep = ind, ratio = al / ind, p = p)
  })
  do.call(rbind, out)
}

#' The cases a score flags at the top share q: those at or above the
#' largest value whose upper tail holds q of the weight.
#' @noRd
.j2top <- function(s, w, q) {
  u <- sort(unique(s), decreasing = TRUE)
  cw <- cumsum(rowsum(w, match(s, u))[, 1L])
  j <- which(cw >= q * cw[[length(cw)]] - 1e-9 * cw[[length(cw)]])[1L]
  s >= u[[j]]
}

#' One row of flgcmp() for the top share q.
#' @noRd
.j2flg <- function(d, q) {
  fa <- .j2top(d[["a"]], d[["w"]], q)
  fb <- .j2top(d[["b"]], d[["w"]], q)
  w <- d[["w"]]
  ow <- w * d[["o"]]
  rate <- function(s) sum(ow[s] * d[["y"]][s]) / sum(ow[s])
  cnt <- function(s) sum(d[["o"]][s] & w[s] > 0)
  data.frame(
    top = q, na = sum(w[fa]), nb = sum(w[fb]), nab = sum(w[fa & fb]),
    ovl = sum(w[fa & fb]) / sum(w[fa]),
    both = rate(fa & fb), aonly = rate(fa & !fb), bonly = rate(fb & !fa),
    a = rate(fa), b = rate(fb),
    oboth = cnt(fa & fb), oaonly = cnt(fa & !fb), obonly = cnt(fb & !fa)
  )
}
