#' Permutation test within blocks
#'
#' The randomisation test of a treatment effect in a blocked (or
#' stratified, or matched) experiment: the treatment labels are permuted
#' within each block, so that every arrangement keeps each block's number
#' of treated units, as the design randomised them, and the observed
#' statistic is compared with its values over the arrangements (Rosenbaum
#' 2002, ch. 2; Good 2005, sec. 3.6).
#'
#' `stat = "diff"` is the difference between the mean outcome of the
#' treated and of the controls over all units; `stat = "strat"` is the
#' mean over blocks of the blocks' own differences, weighted by the
#' blocks' sizes, the stratified estimate of the average effect (every
#' block then needs treated and control units). With `exact = TRUE` every
#' arrangement is enumerated (at most 1000000) and `p` is the share at
#' least as extreme as the observed value; otherwise `nperm` arrangements
#' are drawn from the package's generator and `p = (1 + k) / (1 + nperm)`,
#' `k` of them at least as extreme, which is never 0 (Phipson and Smyth
#' 2010). Values within `1e-9 (|T| + max|y|)` of the observed `T` count
#' as at least as extreme, so that arrangements equal to it in exact
#' arithmetic are never lost to rounding.
#'
#' `stat = "rank"` is `"strat"` on the aligned ranks of Hodges and Lehmann
#' (1962): the ranks over all units (ties averaged) of \eqn{y} less its
#' block's mean, the plain ranks with one block, so that the test is the
#' Wilcoxon rank-sum test without blocks and resists outlying outcomes.
#'
#' `ci = TRUE` inverts the test into an interval for a constant additive
#' effect \eqn{\tau}{tau}: the values of \eqn{\tau}{tau} for which the outcomes
#' with \eqn{\tau}{tau} taken from the treated, \eqn{y_i - \tau d_i}{y_i - tau
#' d_i}, are not
#' rejected under the same arrangements (Rosenbaum 2002, ch. 2), by each
#' one-sided test at \eqn{(1 - level) / 2} (`alt = "two.sided"`) or by the
#' one of `alt` at \eqn{1 - level}, the other end then infinite. Each
#' one-sided p-value is \eqn{(c + k) / (M + c)} over the \eqn{M}
#' arrangements, \eqn{c} 0 when they are enumerated and 1 when drawn. For
#' `"diff"` and `"strat"` the statistic of \eqn{y - \tau d}{y - tau d} under an
#' arrangement \eqn{\pi}{pi} is \eqn{A_\pi - \tau B_\pi}{A_pi - tau B_pi}
#' (\eqn{A_\pi}{A_pi} that
#' of \eqn{y}, \eqn{B_\pi}{B_pi} that of \eqn{d}, at most 1), so the ends are
#' order statistics of
#' \deqn{\tau_\pi = (A_\pi - T) / (B_\pi - 1)}{tau_pi = (A_pi - T) / (B_pi - 1)}
#' over the arrangements other than the observed one, exactly; for
#' `"rank"` they are found by 60 bisections between \eqn{\pm 2 (\max y -
#' \min y)}{+/- 2 (max y - min y)}. An end is infinite when too few arrangements
#' exist to reject
#' any effect there. The interval goes with the one-sided p-values
#' `pone`, not with `p` (which counts \eqn{|T^*| \ge |T|}{|T^(*)| >= |T|}):
#' twice the
#' smaller of `pone` is the two-sided p-value that agrees with it.
#'
#' With \eqn{n} units, \eqn{m_b} of them in block \eqn{b}, and
#' \eqn{\bar y_{1b}}{ybar_1b}, \eqn{\bar y_{0b}}{ybar_0b} the block's treated
#' and control means,
#' \deqn{T_{\mathrm{diff}} = \bar y_1 - \bar y_0, \qquad
#'   T_{\mathrm{strat}} = \sum_b \frac{m_b}{n} (\bar y_{1b} - \bar
#'   y_{0b}),}{T_diff = ybar_1 - ybar_0,  T_strat = sum_b (m_b / n)
#'   (ybar_1b - ybar_0b),}
#' with \eqn{\bar y_1}{ybar_1}, \eqn{\bar y_0}{ybar_0} the means over all units.
#' "At least
#' as extreme" is \eqn{|T| \ge |T_{obs}|}{|T| >= |T_obs|} for
#' `"two.sided"`, \eqn{T \ge T_{obs}}{T >= T_obs} for `"greater"` and
#' \eqn{T \le T_{obs}}{T <= T_obs} for `"less"`. The test needs no model
#' of the outcome: its only assumption is that treatment was assigned at
#' random within blocks, with the numbers treated fixed. Without that
#' design (an observational comparison), `p` is a description of how
#' unusual the split is, not a randomisation test.
#'
#' Errors: `data` not a data frame; `y`, `d` or `block` not one column of
#' it; `d` not 0 or 1, or without both treated and control units; with
#' `"strat"`, a block without both; `stat` or `alt` not one of theirs;
#' `exact` with more than 1000000 arrangements; `nperm` not a whole number
#' from 1 to 10000000; `seed` out of range; `ci = TRUE` with the units
#' times the arrangements above 10000000 (every arrangement is kept).
#'
#' For paired audit and correspondence studies, see Barocas, Hardt and Narayanan
#' (2023, ch. 7).
#'
#' @section Setting and notation:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n} in blocks \eqn{b}{b} of
#' size \eqn{m_b}{m_b} with \eqn{t_b}{t_b} treated; \eqn{d_i \in \{0,
#' 1\}}{d_i in {0, 1}} the treatment (the \eqn{D_i}{D_i} of the shared
#' notation), \eqn{y_i}{y_i} the outcome; an arrangement \eqn{\pi}{pi}
#' permutes the labels within every block, \eqn{M = \prod_b
#' \binom{m_b}{t_b}}{M = prod_b choose(m_b, t_b)} of them in all;
#' \eqn{T}{T} the statistic and \eqn{T_{obs}}{T_obs} its observed value.
#' The null hypothesis is Fisher's sharp null, \eqn{y_i(1) = y_i(0)}{y_i(1)
#' = y_i(0)} for every unit; with `ci`, \eqn{y_i(1) = y_i(0) + \tau}{y_i(1)
#' = y_i(0) + tau}.
#'
#' @inheritParams cemtch
#' @inheritParams ifesc
#' @inheritParams pwrsim
#' @param d The name of the treatment column: 0 or 1 (or `FALSE`, `TRUE`),
#'   both present.
#' @param block The name of the block column (labels).
#' @param stat `"diff"` (the difference in means, the default), `"strat"`
#'   (the block-weighted mean of the blocks' differences) or `"rank"`
#'   (`"strat"` in aligned ranks).
#' @param nperm The number of arrangements drawn: a whole number from 1 to
#'   10000000 (not used with `exact`). Default `2000`.
#' @param exact `TRUE` to enumerate every arrangement. Default `FALSE`.
#' @param seed `NULL` (drawn from R's generator, so [set.seed()] fixes it)
#'   or a whole number from 0 to 2147483647; not used with `exact`.
#' @param ci `TRUE` for the interval of a constant effect and the
#'   arrangements. Default `FALSE`.
#' @param level The level of the interval: one number strictly between 0
#'   and 1. Default `0.95`.
#' @return An object of class `blkprm`, a list: `est` (the observed
#'   statistic), `p`, `nperm` (the arrangements used), `nge` (those at
#'   least as extreme), `nblock`, `stat`, `alt`, `exact`, `dist` (the
#'   permuted values) and `seed` (`NA` with `exact`); with `ci = TRUE`
#'   also `ci` (`lo`, `hi`), `level`, `pone` (the one-sided p-values
#'   `greater` and `less`) and `z`, a logical matrix with a column per
#'   arrangement in the order of `dist`, `TRUE` for the units it treats.
#' @references
#'   Rosenbaum, P. R. (2002). *Observational Studies*, 2nd ed. New York:
#'   Springer.
#'   \doi{10.1007/978-1-4757-3692-2}
#'
#'   Good, P. I. (2005). *Permutation, Parametric, and Bootstrap Tests of
#'   Hypotheses*, 3rd ed. New York: Springer. \doi{10.1007/b138696}
#'
#'   Phipson, B. and Smyth, G. K. (2010). Permutation p-values should never
#'   be zero: calculating exact p-values when permutations are randomly
#'   drawn. *Statistical Applications in Genetics and Molecular Biology*,
#'   9(1), 39. \doi{10.2202/1544-6115.1585}
#'
#'   Hodges, J. L. and Lehmann, E. L. (1962). Rank methods for combination
#'   of independent experiments in analysis of variance. *The Annals of
#'   Mathematical Statistics*, 33(2), 482-497. \doi{10.1214/aoms/1177704575}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [cemtch()] to form matched blocks.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' d <- data.frame(site = rep(1:6, each = 4), t = rep(c(1, 0, 1, 0), 6))
#' d$y <- d$site + 0.8 * d$t + rnorm(24, sd = 0.5)
#' blkprm(d, "y", "t", "site", nperm = 999, seed = 1)
#' blkprm(d[1:12, ], "y", "t", "site", stat = "strat", exact = TRUE)$p
#' # the interval, in aligned ranks
#' r <- blkprm(d[1:12, ], "y", "t", "site", stat = "rank", exact = TRUE,
#'             ci = TRUE)
#' c(r$ci, r$pone)
#' try(blkprm(d, "y", "t", "site", nperm = 1e6, ci = TRUE))
#' @export
blkprm <- function(
  data,
  y,
  d,
  block,
  stat = c("diff", "strat", "rank"),
  alt = c("two.sided", "greater", "less"),
  nperm = 2000,
  exact = FALSE,
  seed = NULL,
  ci = FALSE,
  level = 0.95
) {
  f <- "blkprm"
  dd <- .axdat(data, f)
  .axcols(dd, y, "y", f, n = 1L)
  .axcols(dd, d, "d", f, n = 1L)
  .axcols(dd, block, "block", f, n = 1L)
  stat <- .ckmarg("stat", f)
  alt <- .ckmarg("alt", f)
  yv <- .axmat(dd, y, f)[, 1L]
  tr <- .axmat(dd, d, f)[, 1L]
  if (!all(tr %in% c(0, 1))) .ckstop(f, "column `%s` must hold 0 or 1", d)
  if (all(tr == 1) || all(tr == 0)) {
    .ckstop(f, "column `%s` must hold treated and control units", d)
  }
  b <- .axcode(dd[[block]])
  m <- tabulate(b$c + 1L, b$n)
  t1 <- tabulate(b$c[tr == 1] + 1L, b$n)
  if (stat != "diff" && any(t1 == 0L | t1 == m)) {
    .ckstop(f, paste("with `stat = \"%s\"` every block needs treated and",
                     "control units"), stat)
  }
  exact <- .ckflag(exact, "exact", f)
  a <- .bpnp(exact, m, t1, nperm, seed, f)
  ci <- .ckflag(ci, "ci", f)
  if (ci) level <- .bpci(level, length(yv), a$np, f)
  k <- .Call(C_clab_r_blkprm, yv, as.integer(tr), as.integer(b$c), b$n,
             match(stat, c("diff", "strat", "rank")) - 1L,
             match(alt, c("two.sided", "greater", "less")) - 1L,
             as.integer(a$np), exact, a$seed, ci, if (ci) level else 0.95)
  st <- k$st
  r <- list(est = st[1L], p = st[2L], nperm = st[3L], nge = st[4L],
            nblock = b$n, stat = stat, alt = alt, exact = exact,
            dist = k$dist, seed = a$seed)
  if (ci) {
    r <- c(r, list(ci = c(lo = k$ci[[1L]], hi = k$ci[[2L]]), level = level,
                   pone = c(greater = k$ci[[3L]], less = k$ci[[4L]]),
                   z = k$z))
  }
  structure(r, class = "blkprm")
}

#' @rdname blkprm
#' @param x An object of class `blkprm`.
#' @inheritParams cemtch
#' @export
print.blkprm <- function(x, ...) {
  lab <- c(diff = "difference in means", strat = "block-weighted difference",
           rank = "aligned-rank statistic")
  cat("blkprm: ", lab[[x[["stat"]]]], " ", format(x[["est"]], digits = 4),
      ", p = ", format(x[["p"]], digits = 3), " (", x[["alt"]], ", ",
      if (x[["exact"]]) "all " else "",
      format(x[["nperm"]], scientific = FALSE),
      " arrangements within ", x[["nblock"]], " blocks)\n", sep = "")
  if (!is.null(x[["ci"]])) {
    cat("constant effect, ", format(100 * x[["level"]]), "% interval: ",
        format(x[["ci"]][[1L]], digits = 4), " to ",
        format(x[["ci"]][[2L]], digits = 4), "\n", sep = "")
  }
  invisible(x)
}

#' The arrangements: every one (at most 1e6) or nperm drawn, and the seed.
#' @noRd
.bpnp <- function(exact, m, t1, nperm, seed, f) {
  if (exact) {
    tot <- prod(choose(m, t1))
    if (tot > 1e6) {
      .ckstop(f, paste("`exact` enumerates at most 1000000 arrangements;",
                       "these blocks have %s"), format(tot))
    }
    return(list(np = tot, seed = NA_real_))
  }
  np <- .cknum(nperm, "nperm", f, min = 1, max = 1e7, whole = TRUE)
  list(np = np, seed = .xpseed(seed, f))
}

#' The level of the interval, and room for every arrangement.
#' @noRd
.bpci <- function(level, n, np, f) {
  level <- .xpopen(level, "level", f)
  if (n * np > 1e7) {
    .ckstop(f, paste("with `ci = TRUE` the units times the arrangements",
                     "must be at most 10000000"))
  }
  level
}
