# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Reliability of stationary staffing over a grid of cyclic demands
#'
#' For each pair of relative amplitude and service rate on a grid, the
#' day of sinusoidal arrivals is staffed period by period by the
#' stationary (SIPP) rule, and the time-dependent probability of delay
#' that staffing achieves is computed by [erltr()]: the share of periods
#' that meet the target (the reliability maps of Green, Kolesar and
#' Soares 2001, Sections 4-5).
#'
#' @section Setting and notation:
#' Daily mean rate \eqn{\bar\lambda}{lbar}, relative amplitude
#' \eqn{R_A}{ra}, \eqn{J} periods of length \eqn{\ell}{plen}, cycle
#' \eqn{T = J\ell}{T = J plen}:
#' \eqn{\lambda(t) = \bar\lambda(1 + R_A\sin(2\pi t/T))}{lam(t) = lbar (1 +
#' ra sin(2 pi t / T))}; each period takes its exact mean
#' \deqn{\lambda_j = \bar\lambda\Big(1 + R_A\frac{T}{2\pi\ell}\big[\cos
#'   \tfrac{2\pi(j-1)}{J} - \cos\tfrac{2\pi j}{J}\big]\Big).}{lam_j = lbar
#'   (1 + ra T / (2 pi plen) (cos(2 pi (j - 1) / J) - cos(2 pi j / J))).}
#'
#' @section Estimator:
#' SIPP staffing: \eqn{s_j = \min\{s > \lambda_j/\mu : C(s,
#' \lambda_j/\mu) \le \alpha\}}{s_j = smallest s > lam_j / mu with Erlang
#' C(s, lam_j / mu) <= tgt}; then [erltr()] gives the achieved
#' \eqn{\bar P_j}{Pbar_j} and the reliability, the share of periods with
#' \eqn{\bar P_j \le \alpha}{Pbar_j <= tgt}.
#'
#' @section Algorithm:
#' One [erltr()] run per grid point (Runge-Kutta, see there); the cost
#' grows with \eqn{\bar\lambda/\mu}{lbar / mu} and the grid size.
#'
#' @section Assumptions:
#' Those of [erltr()]; the stationary staffing ignores the lag of the
#' load behind the arrivals, which is what the map exposes (low
#' reliability for slow service and large amplitude).
#'
#' @param lbar The daily mean arrival rate: one number above 0.
#' @param ra The relative amplitudes: numbers in \[0, 1\].
#' @param mu The service rates: numbers above 0.
#' @param tgt The target probability of delay: one number in (0, 1).
#' @inheritParams erlcmp
#' @param np The periods of the day: one whole number from 2. Default `24`.
#' @param plen The period length: one number above 0. Default `1`.
#' @param days The repeats of the day: one whole number from 1. Default `2`.
#' @return A list of class `erlmap`: `tab`, a data frame with a row per
#'   grid point (`ra`, `mu`, `rel`, `pdmax`, `pdavg`, `need` the
#'   server-periods of the staffing); `tgt`; `lbar`.
#' @references
#' Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
#' approach for staffing service systems that have cyclic demands.
#' *Operations Research* 49(4), 549-564. \doi{10.1287/opre.49.4.549.11228}
#'
#' Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
#' time-varying demand when setting staffing requirements for a service
#' system. *Production and Operations Management* 16(1), 13-39.
#' \doi{10.1111/j.1937-5956.2007.tb00164.x}
#' @seealso [erltr()], [erlstf()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' m <- erlmap(lbar = 10, ra = c(0.1, 0.9), mu = c(0.5, 2), tgt = 0.2, np = 8)
#' m
#' plot(m)
#' @export
erlmap <- function(lbar, ra, mu, tgt, np = 24, plen = 1, days = 2) {
  fn <- "erlmap"
  lbar <- .cknum(lbar, "lbar", fn, positive = TRUE)
  ra <- .cknum(ra, "ra", fn, scalar = FALSE, min = 0, max = 1)
  mu <- .cknum(mu, "mu", fn, scalar = FALSE, positive = TRUE)
  tgt <- .cknum(tgt, "tgt", fn, positive = TRUE, max = 1)
  if (tgt >= 1) .ckstop(fn, "`tgt` must be below 1")
  np <- .cknum(np, "np", fn, min = 2, max = .Machine$integer.max,
               whole = TRUE)
  plen <- .cknum(plen, "plen", fn, positive = TRUE)
  days <- .cknum(days, "days", fn, min = 1, max = .Machine$integer.max,
                 whole = TRUE)
  r <- .Call(C_clab_r_svk, "erlmap",
             list(lbar = lbar, ra = as.double(ra), mu = as.double(mu),
                  tgt = tgt, np = np, plen = plen, days = days))
  for (b in r$big[r$big > 1e-8]) {
    warning("erltr: the truncation `nmax` holds probability ",
            format(b, digits = 3), ": give a larger `nmax`", call. = FALSE)
  }
  tab <- data.frame(ra = r$ra, mu = r$mu, rel = r$rel, pdmax = r$pdmax,
                    pdavg = r$pdavg, need = r$need)
  structure(list(tab = tab, tgt = tgt, lbar = lbar), class = "erlmap")
}

#' @export
print.erlmap <- function(x, ...) {
  cat("erlmap: reliability of stationary staffing, mean rate ",
      format(x$lbar), ", target P(delay) <= ", format(x$tgt), "\n",
      sep = "")
  print(format(x$tab, digits = 4), row.names = FALSE)
  invisible(x)
}

#' @rdname erlmap
#' @param x An `erlmap` result.
#' @inheritParams plot.cpelt
#' @param col One colour for the curves.
#' @param pal A palette name for the colours (one per service rate).
#' @details `plot()` draws the reliability against the relative amplitude,
#'   one line per service rate (the layout of the reliability figures of
#'   Green, Kolesar and Soares 2001); it returns the table.
#' @export
plot.erlmap <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "erlmap", "tab")
  fn <- "erlmap"
  d <- x[["tab"]]
  ms <- unique(d$mu)
  cl <- .pcols(length(ms), col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(range(d$ra), c(0, 1), type = "n",
                 xlab = "Relative amplitude", ylab = "Reliability", ...)
  for (i in seq_along(ms)) {
    s <- d[d$mu == ms[i], ]
    graphics::lines(s$ra, s$rel, col = cl[i], lwd = 2, type = "b",
                    pch = 19)
  }
  graphics::legend("bottomleft", paste("mu =", format(ms)), col = cl,
                   lwd = 2, bty = "n")
  graphics::title(main = .pmain(main, "Reliability of SIPP staffing", fn),
                  font.main = 2, cex.main = 1.05)
  invisible(d)
}
