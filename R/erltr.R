# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Transient M(t)/M/s(t) queue: the delay a staffing plan achieves
#'
#' The probability of delay and the queue length over a cyclic day when
#' the arrival rate and the number of servers change from period to
#' period, from the exact time-dependent law of the Markovian queue
#' rather than the stationary formula of each period (which `erlq()` and
#' `erlstf()` use): the reliability of a staffing plan, as tested by
#' Green, Kolesar and Soares (2001).
#'
#' @section Setting and notation:
#' Periods \eqn{j = 1, \dots, J}{j = 1..J} of length \eqn{\ell}{plen},
#' arrival rate \eqn{\lambda_j}{lam_j}, servers \eqn{s_j}, service rate
#' \eqn{\mu}{mu}; \eqn{p_n(t) = P(N(t) = n)}{p_n(t) = P(N(t) = n)}.
#'
#' @section Estimator:
#' The forward equations of the birth-death chain, in period \eqn{j},
#' \deqn{p_n' = \lambda_j p_{n-1} - (\lambda_j + \min(n, s_j)\mu) p_n +
#'   \min(n + 1, s_j)\mu\, p_{n+1},}{p_n' = lam_j p_(n-1) - (lam_j +
#'   min(n, s_j) mu) p_n + min(n + 1, s_j) mu p_(n+1),}
#' run over `days` repeats of the day from the stationary law of period
#' 1 (truncated at \eqn{N}); the last day (close to the periodic steady
#' state) is reported. In period \eqn{j} the
#' probability an arrival waits is, by PASTA, the time average
#' \eqn{\bar P_j = \ell^{-1}\int_j P(N(t) \ge s_j)\,dt}{Pbar_j = mean
#' over period j of P(N(t) >= s_j)}; likewise the mean queue
#' \eqn{\bar L_{q,j}}{Lq_j}. With a target \eqn{\alpha}{tgt}, period
#' \eqn{j} meets it when \eqn{\bar P_j \le \alpha}{Pbar_j <= tgt}; the
#' reliability is the share of periods that meet it; `pdmax` is
#' \eqn{\max_j \bar P_j}{max Pbar_j} and `pdavg` the arrival-weighted
#' mean \eqn{\sum \lambda_j \bar P_j / \sum \lambda_j}{sum lam_j Pbar_j /
#' sum lam_j}.
#'
#' @section Algorithm:
#' Classical fourth-order Runge-Kutta with a fixed step \eqn{h \le
#' 1/(4(\max_j\lambda_j + \max_j s_j \mu))}{h <= 1 / (4 (max lam +
#' max s mu))}
#' that divides every period (well inside the stability region), the
#' state space truncated at \eqn{N} (the most present: default
#' \eqn{\max_j s_j + \lceil 10\sqrt{\max_j \lambda_j/\mu}\rceil + 60}{max
#' s + ceiling(10 sqrt(max lam / mu)) + 60}) with no arrivals at
#' \eqn{N}; time averages by the trapezoid rule on the step grid. A
#' warning is given if \eqn{P(N = N_{max}) > 10^{-8}}{P(N = Nmax) >
#' 1e-8} at any step. \eqn{O(J \ell N / h)}{O(J plen N / h)}.
#'
#' @section Assumptions:
#' Poisson arrivals at a rate constant within each period, exponential
#' service, no abandonment, and when \eqn{s} drops the service rate
#' falls at once to \eqn{\min(n, s_j)\mu}{min(n, s_j) mu} (calls beyond
#' the new servers wait again: the convention of the Markovian tests), a
#' day that repeats.
#'
#' @section Relation to other software:
#' With constant \eqn{\lambda}{lambda} and \eqn{s} the result converges to the
#' Erlang C probability of `erlq()`. See [erlmap()] for reliability over
#' a grid of sinusoidal arrival patterns.
#'
#' @inheritParams erlstf
#' @param mu The service rate: one number above 0.
#' @param c The servers of each period: whole numbers from 1 (recycled).
#' @param plen The length of a period in the time unit of `lam`: one
#'   number above 0. Default `1`.
#' @param tgt `NULL` (no target: `rel` and `ok` are `NA`), or the target
#'   probability of delay: one number in (0, 1).
#' @param days The repeats of the day computed: one whole number from 1.
#'   Default `2`.
#' @param nmax `NULL` (the default above) or the truncation of the state.
#' @return A list of class `erltr`: `tab`, a data frame with a row per
#'   period (`per`, `lam`, `c`, `pd` the probability of delay, `lq`, `pst`
#'   the stationary Erlang C probability of the period, 1 when its load is
#'   not below its servers, `ok`); `rel` the
#'   reliability (`NA` without `tgt`); `pdmax`, `pdavg`; `path`, a data
#'   frame (`t`, `pd`, `lq`) on the step grid of the last day; `tgt`.
#' @references
#' Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
#' approach for staffing service systems that have cyclic demands.
#' *Operations Research* 49, 549-564. Sections 3-5.
#' \doi{10.1287/opre.49.4.549.11228}
#'
#' Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
#' time-varying demand when setting staffing requirements for a service
#' system. *Production and Operations Management* 16(1), 13-39. Section 4.
#' \doi{10.1111/j.1937-5956.2007.tb00164.x}
#' @seealso [erlmap()], [erlstf()], [bdq()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lam <- 10 * (1 + 0.5 * sin(2 * pi * (1:24 - 0.5) / 24))
#' e <- erltr(lam, mu = 2, c = ceiling(lam / 2) + 2, tgt = 0.2)
#' e
#' plot(e)
#' @export
erltr <- function(lam, mu, c, plen = 1, tgt = NULL, days = 2,
                  nmax = NULL) {
  fn <- "erltr"
  lam <- .cknum(lam, "lam", fn, scalar = FALSE, min = 0)
  mu <- .cknum(mu, "mu", fn, positive = TRUE)
  np <- length(lam)
  c <- rep_len(.cknum(c, "c", fn, scalar = FALSE, min = 1, whole = TRUE),
               np)
  plen <- .cknum(plen, "plen", fn, positive = TRUE)
  if (!is.null(tgt)) {
    tgt <- .cknum(tgt, "tgt", fn, positive = TRUE, max = 1)
  }
  days <- .cknum(days, "days", fn, min = 1, max = .Machine$integer.max,
                 whole = TRUE)
  nmax <- if (is.null(nmax)) {
    max(c) + ceiling(10 * sqrt(max(lam) / mu)) + 60
  } else {
    .cknum(nmax, "nmax", fn, min = max(c), whole = TRUE, max = 1e7)
  }
  r <- .Call(C_clab_r_svk, "erltr",
             list(lam = as.double(lam), mu = mu, c = as.double(c),
                  plen = plen, tgt = if (is.null(tgt)) 0 else tgt,
                  days = days, nmax = nmax))
  if (r$big > 1e-8) {
    warning("erltr: the truncation `nmax` holds probability ",
            format(r$big, digits = 3), ": give a larger `nmax`",
            call. = FALSE)
  }
  tab <- data.frame(per = seq_along(lam), lam = lam, c = c, pd = r$pd,
                    lq = r$lq, pst = r$pst, ok = r$ok)
  structure(list(tab = tab, rel = if (is.null(tgt)) NA_real_ else r$rel,
                 pdmax = r$pdmax, pdavg = r$pdavg,
                 path = data.frame(t = r$pt, pd = r$pp, lq = r$pl),
                 tgt = tgt),
            class = "erltr")
}

#' @export
print.erltr <- function(x, ...) {
  cat("erltr: ", nrow(x$tab), " periods; P(delay) max ",
      format(x$pdmax, digits = 4), ", arrival-weighted ",
      format(x$pdavg, digits = 4),
      if (!is.null(x$tgt)) paste0("; reliability ", format(x$rel,
                                                             digits = 4),
                                  " at target ", format(x$tgt)),
      "\n", sep = "")
  print(format(x$tab, digits = 4), row.names = FALSE)
  invisible(x)
}

#' @rdname erltr
#' @param pal A palette name for the colours, for `plot.erltr()`.
#'   `NULL` (the default) is the session palette.
#' @param main The title (default a description), for `plot.erltr()`.
#' @param ... Graphical parameters passed to `plot()`, for `plot.erltr()`.
#' @param x An `erltr` result.
#' @param col Two colours: transient and stationary probability.
#'   `NULL` (the default) takes them from `pal`.
#' @details `plot()` draws the probability of delay through the day, the
#'   stationary value of each period as steps beside it and the target
#'   as a dashed line (the comparison of Green, Kolesar and Soares 2001);
#'   it returns the path.
#' @export
plot.erltr <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "erltr", c("tab", "path"))
  fn <- "erltr"
  p <- x[["path"]]
  d <- x[["tab"]]
  cl <- .pcols(2L, col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  stp <- max(p$t) / nrow(d)
  graphics::plot(range(0, p$t), c(0, 1), type = "n", xlab = "Time",
                 ylab = "P(delay)", ...)
  graphics::lines(p$t, p$pd, col = cl[1], lwd = 2)
  graphics::segments((d$per - 1) * stp, d$pst, d$per * stp, d$pst,
                     col = cl[2], lwd = 2, lty = 2)
  if (!is.null(x$tgt)) graphics::abline(h = x$tgt, lty = 3)
  graphics::legend("topleft", c("time-dependent", "stationary"),
                   col = cl, lwd = 2, lty = 1:2, bty = "n")
  graphics::title(main = .pmain(main, "Delay through the day", fn),
                  font.main = 2, cex.main = 1.05)
  invisible(p)
}
