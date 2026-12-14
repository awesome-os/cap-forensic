# Regression discontinuity: local polynomial fits on either side of a
# cutoff with kernel weights (the fits are clab_ivfe of src/apx.cpp with
# weights and one group), the bandwidth of Imbens and Kalyanaraman (2012),
# the robust interval of Calonico, Cattaneo and Titiunik (2014) with the
# pilot bandwidth equal to the main one, placebo cutoffs, and the density
# test of McCrary (2008) (src/rdd.cpp).

#' Regression discontinuity by local polynomials
#'
#' Estimates the jump at a cutoff in a running variable: the outcome's
#' (sharp design) or its ratio to the jump in the treatment (fuzzy
#' design), by local-linear fits on either side with kernel weights,
#' with the bandwidth of Imbens and Kalyanaraman (2012) or one given,
#' conventional and robust intervals, clustered errors and placebo
#' cutoffs. Carrillo, Lopez-Luzuriaga and Malik (2018, equation 6, p. 8)
#' use the sharp design in space: crime counts by distance to a
#' restriction border, a line on each side, within a window.
#'
#' Use it when a rule assigns a treatment by a threshold in a measured
#' score (a risk score, a distance, a date) and the question is whether
#' the outcome jumps there. The estimate is local: it holds for units near
#' the cutoff, and it is credible only when units cannot place themselves
#' on one side of it (see [rddens()]).
#'
#' The fit. With \eqn{r_i} the running variable less `cut`,
#' \eqn{D_i = 1(r_i \ge 0)}{D_i = 1(r_i >= 0)} and \eqn{h} the bandwidth,
#' \deqn{(\hat\alpha, \hat\tau, \hat\beta, \hat\gamma) =
#'   \arg\min \sum_i K(r_i / h) \, (y_i - \alpha - \tau D_i - \beta r_i -
#'   \gamma D_i r_i)^2,}{(alpha, tau, beta, gamma) = argmin sum_i K(r_i /
#'   h) (y_i - alpha - tau D_i - beta r_i - gamma D_i r_i)^2,}
#' and the jump \eqn{\hat\tau}{tau} is the difference of the two
#' local-linear intercepts. Fuzzy (`trt` given): two-stage least squares
#' of `y` on the treatment, instrumented by `D`, with `1, r, D r` and the
#' same weights, which is the ratio of the jumps in `y` and in the
#' treatment. Kernels (`kern`, each on \eqn{[-1, 1]}): `"tri"` (the
#' default, \eqn{K(u) = 1 - |u|}, the edge kernel Imbens and Kalyanaraman
#' recommend, p. 941), `"uni"` (a constant: a plain window, as Carrillo
#' et al.), `"epa"` (\eqn{K(u) = \frac{3}{4}(1 - u^2)}{K(u) = 3/4 (1 -
#' u^2)}).
#'
#' The bandwidth (`bw`): `"ik"` (the default), the algorithm of Imbens and
#' Kalyanaraman (2012, section 4.2, steps 1-3, equations 11-17, p.
#' 941-943) for the outcome: a pilot
#' \eqn{h_1 = 1.84 S_X N^{-1/5}}{h1 = 1.84 S_X N^(-1/5)} (\eqn{S_X} the
#' standard deviation of the running variable, \eqn{N} the rows) for the
#' density \eqn{f} and the variances \eqn{\sigma_-^2}{sigma-^2},
#' \eqn{\sigma_+^2}{sigma+^2} at the cutoff, a cubic with a jump for the
#' third derivative, local quadratics within \eqn{h_{2,\pm}}{h2} for the
#' second derivatives \eqn{m_\pm''}{m''}, the regularisation terms
#' \eqn{r_\pm = 2160 \sigma_\pm^2 / (N_{2,\pm} h_{2,\pm}^4)}{r+- = 2160
#' sigma^2 / (N2 h2^4)} (\eqn{N_{2,\pm}}{N2} the rows within
#' \eqn{h_{2,\pm}}{h2}), and
#' \deqn{h = C_K \left(\frac{\sigma_-^2 + \sigma_+^2}{f \,
#'   ((m_+'' - m_-'')^2 + r_+ + r_-)}\right)^{1/5} N^{-1/5}}{h = C_K
#'   ((sigma-^2 + sigma+^2) / (f ((m+'' - m-'')^2 + r+ + r-)))^(1/5)
#'   N^(-1/5)}
#' with \eqn{C_K = (C_2 / (4 C_1))^{1/5}}{C_K = (C2 / (4 C1))^(1/5)} from
#' the kernel's moments (their Lemma 3.1; 3.4375 for the triangle, 2.70
#' for the uniform on `[-1, 1]`, which is their 5.40 for the uniform on
#' `[-1/2, 1/2]`). For a fuzzy design it
#' is the outcome's bandwidth, the simplification the paper offers (p.
#' 946); its fuzzy formula (equation 24) is not built, as the paper does
#' not say at which bandwidth its preliminary `tau` is estimated. `"user"`:
#' the bandwidth `h`. The selector of Calonico, Cattaneo and Titiunik
#' (2014, section 4) is not built.
#'
#' Intervals (`ci`): both are returned in `coef`, the one named first.
#' `"robust"` (the default): Calonico, Cattaneo and Titiunik (2014) bias-
#' correct the local-linear estimate with a local-quadratic one at a pilot
#' bandwidth `b` and widen the variance accordingly; with `b = h` the
#' bias-corrected estimate is the local-quadratic estimate and its robust
#' variance is that estimate's variance (their Remark 7, p. 2305), which
#' is what is computed: the row `"robust"` gives the local-quadratic
#' estimate, its standard error and interval (`b != h` is not built).
#' `"conventional"`: the local-linear estimate with its own standard
#' error, which ignores the smoothing bias. Standard errors (`se`) from
#' the rows' scores of the weighted least-squares fit on the \eqn{m} rows
#' in the window, \eqn{k = 2(p + 1)} coefficients (intercept, jump and
#' \eqn{p} powers on each side): `"hc1"`, heteroskedasticity-robust, or
#' `"cluster"` by `clus`. `ssc = "G"` multiplies the sandwich by
#' \eqn{\frac{G}{G - 1} \frac{m - 1}{m - k}}{(G / (G - 1)) (m - 1) / (m -
#' k)}, \eqn{G} the clusters in the window (for `"hc1"` \eqn{G = m}, so
#' the factor is \eqn{m / (m - k)}{m / (m - k)}), the factor of
#' `sandwich::vcovCL(type = "HC1")` on that regression (Zeileis, Koll and
#' Graham 2020) and of Stata's `regress, vce(robust)` and `vce(cluster)`;
#' `"none"` gives the plain sandwich (HC0, CR0). `rdrobust` applies its
#' HC1 factor on each side separately, \eqn{m_s / (m_s - p - 1)}{m_s /
#' (m_s - p - 1)}, so its standard errors differ slightly. The normal gives
#' the intervals.
#'
#' Placebo cutoffs (`plac`): at each false cutoff the same sharp fit of
#' `y` (the same `h` and kernel, conventional errors) on the rows of that
#' side of the true cutoff only, so that the true jump cannot enter; jumps
#' found there speak against the design. For the density of the running
#' variable at the cutoff see [rddens()].
#'
#' Notation and assumptions: rows \eqn{i = 1, \dots, n}{i = 1, ..., n}
#' with outcome \eqn{y_i}, running variable \eqn{r_i} (less `cut`) and,
#' fuzzy, treatment \eqn{t_i}; the estimand is \eqn{\tau = \lim_{r
#' \downarrow 0} E[y \mid r] - \lim_{r \uparrow 0} E[y \mid r]}{tau =
#' E[y | r = 0+] - E[y | r = 0-]} (sharp) or its ratio to the jump in
#' \eqn{E[t \mid r]}{E[t | r]} (fuzzy). It is the effect at the cutoff
#' when the conditional means of the potential outcomes are continuous in
#' \eqn{r} there (no manipulation, no other rule changing at `cut`); the
#' fuzzy ratio further needs monotone take-up and exclusion. With
#' \eqn{X} the weighted design, \eqn{W = \mathrm{diag}\{K(r_i / h)\}}{W =
#' diag(K(r_i / h))} and \eqn{\hat e_i}{e_i} the residuals, the `"hc1"`
#' variance is \eqn{c\, [(X^\top W X)^{-1} X^\top W
#' \mathrm{diag}(\hat e_i^2) W X (X^\top W X)^{-1}]_{\tau\tau}}{c
#' [(X'WX)^-1 X'W diag(e^2) WX (X'WX)^-1]_tau} with \eqn{c = \frac{G}{G -
#' 1} \frac{m - 1}{m - k} = \frac{m}{m - k}}{c = (G / (G - 1)) (m - 1) /
#' (m - k) = m / (m - k)} under `ssc = "G"` (\eqn{G = m}, the rows of
#' positive weight) and 1 under `"none"`.
#' Algorithm: weighted least squares in closed form; the IK
#' bandwidth is the closed-form sequence of steps above, nothing is
#' iterated.
#'
#' Regression discontinuity as a test of the impact of a decision is row 4 of
#' Barocas, Hardt and Narayanan (2023, Table 7.1).
#'
#' @inheritParams rddens
#' @inheritParams dosebin
#' @param run The name of the running-variable column.
#' @param cut The cutoff (treated from `cut` on). Default 0.
#' @param trt `NULL` (sharp) or the name of the treatment column (fuzzy).
#' @param bw `"ik"` (the default) or `"user"`.
#' @param h The bandwidth, for `bw = "user"`.
#' @param kern `"tri"` (the default), `"uni"` or `"epa"`.
#' @param ci `"robust"` (the default) or `"conventional"`: the interval
#'   named first.
#' @param se `"hc1"` (the default) or `"cluster"`.
#' @param clus The name of the cluster column, for `se = "cluster"`.
#' @param ssc `"G"` (the default) or `"none"`.
#' @param plac `NULL` or false cutoffs, none equal to `cut`.
#' @param x An object of class `rdloc`.
#' @param object An object of class `rdloc`.
#' @return An object of class `rdloc`, a list: `coef`, two rows (`method`,
#'   `est`, `se`, `stat`, `p`, `lo`, `hi`), the one of `ci` first; `h`;
#'   `n`, `nl`, `nr`, the rows within the bandwidth (all, left, right);
#'   `ncl`; `ik`, the steps of the bandwidth (`h1`, `f`, `vl`, `vr`, `m3`,
#'   `h2l`, `h2r`, `m2l`, `m2r`, `ck`; `NULL` for `"user"`); `placebo`
#'   (`cut`, `est`, `se`, `p`, `n`; `NULL` without `plac`); `cut`, `kern`,
#'   `fuzzy`, `se`, `level`. `summary()` returns `coef`.
#' @references
#'   Imbens, G. and Kalyanaraman, K. (2012). Optimal bandwidth choice for
#'   the regression discontinuity estimator. *Review of Economic Studies*,
#'   79(3), 933-959. \doi{10.1093/restud/rdr043}
#'
#'   Zeileis, A., Koll, S. and Graham, N. (2020). Various versatile
#'   variances: an object-oriented implementation of clustered covariances
#'   in R. *Journal of Statistical Software*, 95(1), 1-36.
#'   \doi{10.18637/jss.v095.i01}
#'
#'   Calonico, S., Cattaneo, M. D. and Titiunik, R. (2014). Robust
#'   nonparametric confidence intervals for regression-discontinuity
#'   designs. *Econometrica*, 82(6), 2295-2326. \doi{10.3982/ECTA11757}
#'
#'   Carrillo, P. E., Lopez-Luzuriaga, A. and Malik, A. S. (2018).
#'   Pollution or crime: the effect of driving restrictions on criminal
#'   activity. *Journal of Public Economics*, 164, 50-69.
#'   \doi{10.1016/j.jpubeco.2018.05.007}
#'
#'   Lee, D. S. and Lemieux, T. (2010). Regression discontinuity designs in
#'   economics. *Journal of Economic Literature*, 48(2), 281-355.
#'   \doi{10.1257/jel.48.2.281}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [rddens()], [ivfe()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' d <- data.frame(r = runif(2000, -1, 1))
#' d$y <- 1 + 0.8 * d$r + 0.5 * (d$r >= 0) + rnorm(2000, 0, 0.3)
#' f <- rdloc(d, "y", "r")
#' f
#' plot(f)
#' # a given bandwidth, the uniform kernel and two placebo cutoffs
#' summary(rdloc(d, "y", "r", bw = "user", h = 0.3, kern = "uni",
#'               plac = c(-0.5, 0.5)))
#' # fuzzy: treatment taken up more often above the cutoff
#' d$t <- as.numeric(runif(2000) < 0.2 + 0.6 * (d$r >= 0))
#' d$y2 <- 1 + 0.8 * d$r + 0.7 * d$t + rnorm(2000, 0, 0.3)
#' rdloc(d, "y2", "r", trt = "t")$coef
#' @export
rdloc <- function(
  data,
  y,
  run,
  cut = 0,
  trt = NULL,
  bw = c("ik", "user"),
  h = NULL,
  kern = c("tri", "uni", "epa"),
  ci = c("robust", "conventional"),
  se = c("hc1", "cluster"),
  clus = NULL,
  ssc = c("G", "none"),
  plac = NULL,
  level = 0.95
) {
  f <- "rdloc"
  bw <- .ckmarg("bw", f)
  kern <- .ckmarg("kern", f)
  ci <- .ckmarg("ci", f)
  se <- .ckmarg("se", f)
  ssc <- .ckmarg("ssc", f)
  d <- .axdat(data, f)
  v <- .rdin(d, y, run, trt, cut, f)
  yv <- v$yv
  rv <- v$rv
  cut <- v$cut
  level <- .axlevel(level, f)
  cl <- .rdcl(d, se, clus, f)
  kc <- match(kern, c("tri", "uni", "epa")) - 1L
  bb <- .rdbw(bw, h, yv, rv, cut, kc, f)
  h <- bb$h
  ik <- bb$ik
  r1 <- .rdfit(yv, rv - cut, v$tv, h, kern, 1L, cl, ssc, f)
  r2 <- .rdfit(yv, rv - cut, v$tv, h, kern, 2L, cl, ssc, f)
  tab <- .axtab(c("conventional", "robust"), c(r1$est, r2$est),
                c(r1$se, r2$se), level)
  names(tab)[1L] <- "method"
  if (ci == "robust") tab <- tab[2:1, , drop = FALSE]
  rownames(tab) <- NULL
  pl <- NULL
  if (!is.null(plac)) pl <- .rdplc(plac, cut, yv, rv, h, kern, cl, ssc, f)
  structure(
    list(coef = tab, h = h, n = r1$n, nl = r1$nl, nr = r1$nr, ncl = r1$g,
         ik = ik, placebo = pl, cut = cut, kern = kern,
         fuzzy = !is.null(trt), se = se, level = level),
    class = "rdloc",
    plt = .rdplt(yv, rv, cut, h, kern)
  )
}

#' @rdname rdloc
#' @export
print.rdloc <- function(x, ...) {
  cat("rdloc: ", if (x[["fuzzy"]]) "fuzzy" else "sharp",
      " regression discontinuity at ", format(x[["cut"]]), ", ",
      x[["kern"]], " kernel, bandwidth ", format(x[["h"]], digits = 4),
      if (is.null(x[["ik"]])) " (given)" else " (Imbens-Kalyanaraman)",
      "; ", x[["nl"]], " + ", x[["nr"]], " rows within it\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  if (!is.null(x[["placebo"]])) {
    cat("placebo cutoffs:\n")
    print(x[["placebo"]], row.names = FALSE, digits = 4)
  }
  invisible(x)
}

#' @rdname rdloc
#' @export
summary.rdloc <- function(object, ...) object[["coef"]]

#' The density test of McCrary at a cutoff
#'
#' Tests whether the density of a running variable jumps at the cutoff,
#' which manipulation of the running variable would cause, by the
#' two-step estimator of McCrary (2008): a finely binned histogram, then
#' local-linear smoothing of the bin heights on each side with the
#' triangle kernel.
#'
#' The steps, as the paper states them. The bins:
#' \eqn{g(R) = \lfloor (R - c) / b \rfloor b + b / 2 + c}{g(R) = floor((R -
#' c) / b) b + b / 2 + c} (equation 2, p. 702), with \eqn{c} the cutoff,
#' so no bin straddles the cutoff, on a grid of width \eqn{b} over the
#' support, each height the share of the rows in the bin over \eqn{b}; the
#' binsize by default \eqn{b = 2 s n^{-1/2}}{b = 2 s n^(-1/2)} with
#' \eqn{s} the standard deviation of the running variable and \eqn{n} the
#' rows (p. 705, step 1). The bandwidth by default: a quartic in the bin
#' midpoints on each side, and
#' \deqn{h = 3.348 \left(\frac{\hat\sigma^2 (b_{\max} - b_{\min})}{\sum_j
#'   \hat f''(X_j)^2}\right)^{1/5}}{h = 3.348 (s2 (b - a) / sum
#'   f''(X_j)^2)^(1/5)}
#' with \eqn{\hat\sigma^2}{s2} the quartic's mean squared error,
#' \eqn{b_{\max} - b_{\min}}{b - a} the side's length and
#' \eqn{\hat f''(X_j)}{f''(X_j)} the quartic's second derivative at bin
#' midpoint \eqn{X_j}, averaged over the two sides (p. 705, step 2; the
#' paper calls it a guide for subjective choice and halves it to
#' undersmooth in its simulations, p. 702-703). The estimate and its
#' standard error (equation 5), from the two local-linear intercepts
#' \eqn{\hat f^+}{f+} and \eqn{\hat f^-}{f-}:
#' \deqn{\hat\theta = \ln \hat f^+ - \ln \hat f^-, \qquad
#'   \mathrm{se} = \sqrt{\frac{1}{n h} \, \frac{24}{5}
#'   \left(\frac{1}{\hat f^+} + \frac{1}{\hat f^-}\right)};}{theta = ln f+ -
#'   ln f-, se = sqrt((1 / (n h)) (24 / 5) (1 / f+ + 1 / f-));}
#' the test uses the normal. A positive \eqn{\hat\theta}{theta} is more
#' mass just above the cutoff than just below; a small p-value is
#' evidence of sorting around the cutoff, not proof of manipulation, and a
#' large one does not prove its absence.
#'
#' Notation and algorithm: \eqn{n} rows, bins \eqn{j} with midpoints
#' \eqn{X_j} and heights \eqn{Y_j}; on each side the intercept at the
#' cutoff of the weighted least squares line of \eqn{Y_j} on \eqn{X_j -
#' c} with weights \eqn{K((X_j - c) / h) = \max(0, 1 - |X_j - c| /
#' h)}{max(0, 1 - |X_j - c| / h)} gives \eqn{\hat f^\pm}{f+-}; closed form,
#' no iteration. Assumptions: the density of the running variable is
#' smooth on each side; the standard error is McCrary's asymptotic one
#' and treats the rows as independent.
#'
#' Regression discontinuity as a test of the impact of a decision is row 4 of
#' Barocas, Hardt and Narayanan (2023, Table 7.1); this test checks one
#' condition of that design.
#'
#' @param r The running variable (numbers).
#' @param cut The cutoff. Default 0.
#' @param b `NULL` (the rule above) or the binsize.
#' @param h `NULL` (the rule above) or the bandwidth.
#' @param x An object of class `rddens`.
#' @param object An object of class `rddens`.
#' @inheritParams bbxerr
#' @inheritParams ppmlfe
#' @return An object of class `rddens`, a list: `tab`, one row (`theta`,
#'   `se`, `stat`, `p`, `lo`, `hi`, `fl`, `fr`, the densities left and
#'   right); `b`, `h`, `nbin`, `n`, `cut`, `level`. `summary()` returns
#'   `tab`.
#' @references
#'   McCrary, J. (2008). Manipulation of the running variable in the
#'   regression discontinuity design: a density test. *Journal of
#'   Econometrics*, 142(2), 698-714. \doi{10.1016/j.jeconom.2007.05.005}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [rdloc()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(6)
#' rddens(runif(3000, -1, 1))
#' # bunching just above the cutoff
#' r <- rddens(c(runif(3000, -1, 1), runif(300, 0, 0.1)))
#' r
#' plot(r)
#' @export
rddens <- function(r, cut = 0, b = NULL, h = NULL, level = 0.95) {
  f <- "rddens"
  if (!is.numeric(r) || anyNA(r) || !all(is.finite(r))) {
    .ckstop(f, "`r` must hold finite numbers")
  }
  if (length(r) < 10L) .ckstop(f, "`r` must hold at least 10 values")
  cut <- .cknum(cut, "cut", f)
  b <- if (is.null(b)) 0 else .cknum(b, "b", f, positive = TRUE)
  h <- if (is.null(h)) 0 else .cknum(h, "h", f, positive = TRUE)
  level <- .axlevel(level, f)
  s <- .Call(C_clab_r_mccr, as.numeric(r), cut, b, h)
  tab <- .axtab("theta", s[1L], s[2L], level)[, -1L]
  tab$fl <- s[3L]
  tab$fr <- s[4L]
  names(tab)[1L] <- "theta"
  structure(
    list(tab = tab, b = s[5L], h = s[6L], nbin = as.integer(s[7L]),
         n = length(r), cut = cut, level = level),
    class = "rddens",
    plt = .rddplt(as.numeric(r), cut, s[5L], s[6L])
  )
}

#' @rdname rddens
#' @export
print.rddens <- function(x, ...) {
  cat("rddens: McCrary density test at ", format(x[["cut"]]), ", ",
      x[["n"]], " rows, binsize ", format(x[["b"]], digits = 4),
      ", bandwidth ", format(x[["h"]], digits = 4), "\n", sep = "")
  print(x[["tab"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname rddens
#' @export
summary.rddens <- function(object, ...) object[["tab"]]

#' The kernel weights of u = distance / h: 0 outside (-1, 1).
#' @noRd
.rdkw <- function(u, kern) {
  switch(
    kern,
    tri = pmax(1 - abs(u), 0),
    uni = ifelse(abs(u) <= 1, 0.5, 0),
    epa = pmax(0.75 * (1 - u^2), 0)
  )
}

#' One local polynomial fit of order p at 0 of the centred running
#' variable rv with bandwidth h: the jump in y (sharp) or its ratio to the
#' jump in tv (fuzzy, the treatment instrumented by the side), and its
#' variance from the rows' scores, heteroskedasticity-robust or clustered
#' by cl (the labels of all rows, or NULL); src/rdd.cpp, clab_rdfit.
#' @noRd
.rdfit <- function(yv, rv, tv, h, kern, p, cl, ssc, fn) {
  cc <- if (is.null(cl)) NULL else .axcode(cl)$c
  s <- .Call(C_clab_r_rdfit, as.numeric(yv), as.numeric(rv),
             if (is.null(tv)) NULL else as.numeric(tv), h,
             match(kern, c("tri", "uni", "epa")) - 1L, as.integer(p), cc,
             as.integer(ssc == "G"))
  if (s[7L] == 1) {
    .ckstop(fn, paste0("fewer than %d rows on a side within the bandwidth ",
                       "%g: widen it"), p + 2L, h)
  }
  if (s[7L] == 2) .ckstop(fn, "one cluster within the bandwidth")
  m <- as.integer(s[3:6])
  list(est = s[1L], se = s[2L], n = m[1L], nl = m[2L], nr = m[3L], g = m[4L])
}

#' The bandwidth of rdloc(): h as given (bw = "user") or that of Imbens and
#' Kalyanaraman (2012) from src/rdd.cpp, with its steps: list(h, ik).
#' rdloc(): the outcome, running and treatment columns as numbers, and the
#' cut, with rows on both sides of it
#' @noRd
.rdin <- function(d, y, run, trt, cut, f) {
  .axcolsj(d, list(y, run), "y, run", f, 2L)
  .axcols(d, trt, "trt", f, n = 1L, null = TRUE)
  yv <- .axmat(d, y, f)[, 1L]
  rv <- .axmat(d, run, f)[, 1L]
  tv <- if (is.null(trt)) NULL else .axmat(d, trt, f)[, 1L]
  cut <- .cknum(cut, "cut", f)
  if (!any(rv < cut) || !any(rv >= cut)) {
    .ckstop(f, "`cut` must have rows on both sides")
  }
  list(yv = yv, rv = rv, tv = tv, cut = cut)
}

#' rdloc(): the clusters with se = "cluster", else NULL
#' @noRd
.rdcl <- function(d, se, clus, f) {
  if (se != "cluster") return(NULL)
  if (is.null(clus)) .ckstop(f, "`se = \"cluster\"` needs `clus`")
  .axcols(d, clus, "clus", f, n = 1L)
  d[[clus]]
}

#' The bandwidth of rdloc(): the caller's `h`, or the one of Imbens and
#'   Kalyanaraman.
#' @noRd
.rdbw <- function(bw, h, yv, rv, cut, kc, f) {
  ik <- NULL
  if (bw == "user") {
    if (is.null(h)) .ckstop(f, "`bw = \"user\"` needs `h`")
    h <- .cknum(h, "h", f, positive = TRUE)
  } else {
    if (!is.null(h)) .ckstop(f, "give `h` with `bw = \"user\"`")
    if (length(yv) < 10L) {
      .ckstop(f, paste0("the bandwidth of Imbens and Kalyanaraman needs at ",
                        "least 10 rows; give `h` with `bw = \"user\"`"))
    }
    b <- .Call(C_clab_r_ikbw, as.numeric(yv), as.numeric(rv), cut, kc)
    h <- b$h
    ik <- stats::setNames(b$st, c("h1", "f", "vl", "vr", "m3", "h2l", "h2r",
                                  "m2l", "m2r", "ck"))
  }
  list(h = h, ik = ik)
}

#' The placebo cutoffs of rdloc(): the local linear fit at each false
#' cutoff on the rows of its own side of the true one.
#' @noRd
.rdplc <- function(plac, cut, yv, rv, h, kern, cl, ssc, f) {
  plac <- .cknum(plac, "plac", f, scalar = FALSE)
  if (any(plac == cut)) .ckstop(f, "`plac` must not hold `cut` itself")
  do.call(rbind, lapply(plac, function(p0) {
    s <- if (p0 < cut) rv < cut else rv >= cut
    q <- .rdfit(yv[s], rv[s] - p0, NULL, h, kern, 1L,
                if (is.null(cl)) NULL else cl[s], ssc, f)
    data.frame(cut = p0, est = q$est, se = q$se,
               p = 2 * stats::pnorm(-abs(q$est / q$se)), n = q$n)
  }))
}
