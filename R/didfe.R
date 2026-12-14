#' Difference in differences with two-way fixed effects
#'
#' The effect of a policy on a unit-by-period panel (towns by year, beats by
#' month, courts by quarter) from a regression of the outcome on the
#' treatment with unit and period fixed effects, with standard errors
#' clustered by unit or by any coarser grouping, one-way or two-way. Counts
#' can be fitted by Poisson or negative binomial regression with the same
#' effects. Options give the estimate leaving out each treated unit in
#' turn, its Goodman-Bacon decomposition, and the estimate after matching
#' treated units to comparison units on their outcomes before treatment.
#'
#' The model is
#' \deqn{y_{it} = \beta\, d_{it} + x_{it}^\top \gamma + \alpha_i + \mu_t +
#'   \varepsilon_{it},}{y_it = b d_it + x_it' g + a_i + m_t + e_it,}
#' with \eqn{d_{it}}{d_it} the treatment `trt`, \eqn{x_{it}}{x_it} the
#' columns of `adj`, and \eqn{\alpha_i}{a_i}, \eqn{\mu_t}{m_t} the unit
#' and period effects; \eqn{\beta}{b} is the effect, in the units of `y`.
#' It is fitted by
#' least squares after the within transformation (alternating projections,
#' so an unbalanced panel is fine; weights `w` give weighted least squares
#' with weighted means). With `fe = "time"` the unit effects are left out.
#' The variance is the cluster-robust CR1 estimator,
#' \deqn{V = \frac{G}{G - 1} \frac{n - 1}{n - K} (\tilde X^\top \tilde
#'   X)^{-1} \Big(\sum_h \tilde X_h^\top \hat e_h \hat e_h^\top \tilde
#'   X_h\Big) (\tilde X^\top \tilde X)^{-1},}{V = G / (G - 1) (n - 1) /
#'   (n - K) (X'X)^-1 (sum_h X_h' e_h e_h' X_h) (X'X)^-1,}
#' \eqn{\tilde X}{X} the demeaned regressors, \eqn{\hat e_h}{e_h} the
#' residuals of cluster \eqn{h}, \eqn{G} clusters, \eqn{n} rows and
#' \eqn{K} counting the regressors, the constant, and the levels less one
#' of each fixed effect not nested in a cluster; with two kinds of cluster
#' it is \eqn{V_1 + V_2 - V_{12}}{V1 + V2 - V12} (Cameron, Gelbach and
#' Miller 2011) with \eqn{G} the smaller number of clusters. With `w`,
#' the weights enter the bread and the scores as in weighted least
#' squares. Tests and intervals
#' use Student's t on `G - 1` degrees of freedom. These are the conventions
#' of 'fixest' and Stata's 'reghdfe'. Fewer than ten clusters given in
#' `clus` give a warning: [wcbx()] is the tool for so few (the default
#' clustering by unit does not warn). A variance that vanishes against the
#' classical one (diagonal element below \eqn{10^{-20}}{1e-20} times
#' \eqn{\hat\sigma^2 [(\tilde X^\top \tilde X)^{-1}]_{jj}}{s^2
#' [(X'X)^-1]_jj}) is not an estimate: with two units in a design with unit
#' and period effects the residuals and the demeaned regressors of the two
#' units are opposite in each period, every cluster score is 0, and CR1 is
#' 0 by construction. Such terms get `NA` for `se`, `lo`, `hi`, `stat`
#' and `p` (and `NaN` in `vcov`), with a warning.
#'
#' With `fam = "pois"` or `"nb"` the model is `E(y_it) = exp(b trt_it +`
#' `adj_it'g + a_i + m_t)` times the exposure `expo`, fitted by maximum
#' likelihood with dummies for the effects (the steps of [cntreg()]). Units
#' and periods whose counts are all zero carry nothing about `b` and are
#' dropped first. The Poisson estimate is consistent whatever the
#' dispersion (Wooldridge 1999); the sandwich and its factor are those of
#' the least-squares fit, and intervals are normal; `rr` is the rate ratio
#' `exp(b)`. With unit dummies the negative binomial is the unconditional
#' fixed-effects model, which behaves well when there are many periods per
#' unit (Allison and Waterman 2002).
#'
#' `releff` is the estimate over `ctlmean`, the mean outcome of the units
#' never treated before the first treatment (the untreated rows before it
#' when every unit is treated at some point): "a 12% fall". For counts it is
#' `rr - 1`.
#'
#' With `bacon = TRUE` (a balanced panel, treatment that stays on, no
#' adjustment or weights), the estimate is split into the two-group,
#' two-period comparisons it averages, with their weights (Goodman-Bacon
#' 2021, theorem 1): treated against never treated, earlier against later
#' treated before the later start, and later against earlier treated after
#' the earlier start (already-treated units as controls). The weights sum
#' to 1 and `sum(weight * est)` is the estimate exactly. Units treated from
#' the first period act as an already-treated group.
#'
#' With `mtch` a whole number above 0, each treated unit is matched, with
#' replacement, to its `mtch` nearest units never treated by the
#' Mahalanobis distance of their outcomes in every period before the first
#' adoption, with the pooled within-group covariance (as 'MatchIt' computes
#' it), within its `exact` group and, with `calip`, within `calip` standard
#' deviations of all the distances computed. A comparison unit's weight is
#' the sum, over the treated units it serves, of one over their number of
#' matches; matched treated units weigh 1 and the rest 0. The estimate is
#' then the weighted fit. Matching on the outcomes before treatment can
#' bring in regression to the mean when units were chosen for an unusual
#' pre-period (Daw and Hatfield 2018).
#'
#' The estimate is a causal effect only under parallel trends: without
#' the policy, treated and comparison units would have moved alike. With
#' adoption at different times and effects that change, the two-way
#' estimate can weight some comparisons negatively; `bacon` shows them,
#' and [evtst()] and [stgdid()] look period by period.
#'
#' Errors: `trt` not 0 and 1 in some rows each; `fe`, `fam` not one of
#' theirs; `expo` without `fam = "pois"` or `"nb"`; `bacon` or `mtch` with
#' a count family, or on an unbalanced panel; `bacon` with `adj`, `w` or
#' `fe = "time"`; `mtch` not a whole number from 0, with no unit never
#' treated, no period before the first adoption, or pre-period outcomes
#' collinear across units; `exact` or `calip` without `mtch`; `exact` not
#' constant within units; `calip` below 0; no treated unit with a match;
#' `level` not between 0 and 1.
#'
#' The two-way fixed-effects coefficient of a 2 x 2 design is the difference of
#' differences, and unit and period effects cancel in it: `proof("didfe")`.
#'
#' Barocas, Hardt and Narayanan (2023, ch. 7, Table 7.1, row 2) use difference
#' in differences to test the impact of blinding, and note that serially
#' correlated outcomes complicate its standard error.
#'
#' @section Setting and notation:
#' Units \eqn{i}{i}, periods \eqn{t}{t}, rows \eqn{(i, t)}{(i, t)}
#' (\eqn{n}{n} of them), outcome \eqn{y_{it}}{y_it}, treatment
#' \eqn{d_{it}}{d_it} (the \eqn{D}{D} of the shared notation), adjustment
#' columns \eqn{x_{it}}{x_it}, weights \eqn{w_{it}}{w_it}, clusters \eqn{h =
#' 1, \dots, G}{h = 1, ..., G}. The estimand under parallel trends and a
#' common effect is the effect of treatment on the treated, \eqn{\beta =
#' E[Y_{it}(1) - Y_{it}(0) \mid d_{it} = 1]}{b = E[Y_it(1) - Y_it(0) | d_it =
#' 1]}.
#'
#' @section Algorithm:
#' Least squares: every column demeaned by the two sets of effects by
#' alternating projections (weighted means with `w`) until the change is
#' below the tolerance, then the regression of \eqn{\tilde y}{y} on
#' \eqn{\tilde X}{X}, CR1 (and its two-way form), and the
#' \eqn{t_{G-1}}{t_(G-1)} intervals. Counts: the dummy-variable Poisson or
#' negative binomial fit of [cntreg()] (iteratively reweighted least
#' squares, relative deviance change below \eqn{10^{-8}}{1e-8}) after
#' all-zero units and periods are dropped. The leave-one-out, Bacon and
#' matched estimates rerun the least-squares fit on the subsets they define.
#'
#' @section Assumptions:
#' Parallel trends (without treatment the treated and comparison units
#' would have moved alike), no anticipation, and, for the two-way
#' estimate to be the average effect, a constant effect: with staggered
#' adoption and effects that change over time the coefficient mixes
#' comparisons with already-treated units and can even take the wrong sign
#' (the Bacon decomposition shows the weights). Clusters independent and
#' numerous; serial correlation within units is what clustering by unit
#' allows for.
#'
#' @param y The outcome: finite numbers, one per row (counts from 0 for
#'   `fam = "pois"` or `"nb"`).
#' @param unit The unit of each row: labels.
#' @param time The period of each row: numbers (a year, a month index);
#'   each unit at most once per period.
#' @param trt The treatment of each row: 0 or 1 (or `FALSE` or `TRUE`).
#' @param adj `NULL` or time-varying controls: a data frame or list of
#'   columns, a numeric matrix, or one vector, one value per row. Factor,
#'   text and logical columns enter as indicators of each level but the
#'   first. `NULL`, the default, fits no controls.
#' @param clus `NULL` (cluster by unit), the cluster of each row (labels),
#'   or a list or data frame of two such columns for two-way clustering.
#' @param w `NULL` (the default: every row weight 1) or weights from 0, one
#'   per row (population, matching weights); rows of weight 0 take no part.
#' @param fe `"both"` (unit and period effects) or `"time"` (period effects
#'   only). Default `"both"`.
#' @param fam `"ols"` (least squares), `"pois"` (Poisson) or `"nb"`
#'   (negative binomial) regression. Default `"ols"`.
#' @param expo `NULL` (the default: no offset) or the exposure of each row
#'   for counts (population, person-days): positive numbers; its logarithm
#'   is the offset.
#' @param loo `TRUE` for the estimate leaving out each ever-treated unit in
#'   turn. Default `FALSE`.
#' @param bacon `TRUE` for the Goodman-Bacon decomposition. Default `FALSE`.
#' @param mtch `0`, or the number of comparison units matched to each
#'   treated unit before the fit (more than there are comparison units
#'   matches them all). Default `0`.
#' @param exact `NULL` (the default: no exact groups) or labels, constant
#'   within units: match only within them (a region, a district).
#' @param calip `NULL` (the default: no caliper) or the largest distance of
#'   a match, in standard deviations of the distances.
#' @inheritParams cntreg
#' @return An object of class `didfe`, a list: `coef`, one row per term
#'   (the treatment `"trt"` first, then the controls): `term`, `est`, `se`,
#'   `lo`, `hi`, `stat` (t or z), `p`, and for counts `rr`, `rrlo`, `rrhi`;
#'   `fit`, one row: `n` (rows used), `units`, `periods`, `ncl` (`G`), `k`
#'   (`K`), `ctlmean`, `releff`, `theta` (negative binomial), `dropped`
#'   (units with no counts); `vcov`, the variance of the terms; `loo`
#'   (`unit`, `est`, `se`), `bacon` (`type`, `treated`, `control`, `est`,
#'   `weight`; `control` is `Inf` for the never treated) and `match`
#'   (`treated`, `control`, `dist`), each `NULL` unless asked for; `fam`;
#'   and `level`.
#' @references
#'   Bertrand, M., Duflo, E. and Mullainathan, S. (2004). How much should
#'   we trust differences-in-differences estimates? *Quarterly Journal of
#'   Economics*, 119(1), 249-275. \doi{10.1162/003355304772839588}
#'
#'   Cameron, A. C., Gelbach, J. B. and Miller, D. L. (2011). Robust
#'   inference with multiway clustering. *Journal of Business and Economic
#'   Statistics*, 29(2), 238-249. \doi{10.1198/jbes.2010.07136}
#'
#'   Goodman-Bacon, A. (2021). Difference-in-differences with variation in
#'   treatment timing. *Journal of Econometrics*, 225(2), 254-277.
#'   \doi{10.1016/j.jeconom.2021.03.014}
#'
#'   Wooldridge, J. M. (1999). Distribution-free estimation of some
#'   nonlinear panel data models. *Journal of Econometrics*, 90(1), 77-97.
#'   \doi{10.1016/S0304-4076(98)00033-5}
#'
#'   Allison, P. D. and Waterman, R. P. (2002). Fixed-effects negative
#'   binomial regression models. *Sociological Methodology*, 32(1), 247-265.
#'   \doi{10.1111/1467-9531.00117}
#'
#'   Daw, J. R. and Hatfield, L. A. (2018). Matching and regression to the
#'   mean in difference-in-differences analysis. *Health Services
#'   Research*, 53(6), 4138-4156. \doi{10.1111/1475-6773.12993}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # twelve towns over ten years; four adopt a by-law in 2019, four in 2021
#' d <- expand.grid(year = 2015:2024, town = LETTERS[1:12])
#' i <- match(d$town, LETTERS)
#' first <- c(2019, 2019, 2019, 2019, 2021, 2021, 2021, 2021, NA, NA, NA, NA)
#' d$bylaw <- as.integer(!is.na(first[i]) & d$year >= first[i])
#' d$rate <- 30 + i + 0.5 * (d$year - 2015) - 4 * d$bylaw + sin(seq_len(120))
#' r <- didfe(d$rate, d$town, d$year, d$bylaw)
#' r
#' # its comparisons, and each adopting town left out in turn
#' didfe(d$rate, d$town, d$year, d$bylaw, bacon = TRUE, loo = TRUE)$bacon
#' # the simulated panel of polex(): a reform with a known effect of -3
#' p <- polex()
#' didfe(p$crmrate, p$district, p$month, p$reformed)
#' @export
didfe <- function(y, unit, time, trt, adj = NULL, clus = NULL, w = NULL,
                  fe = "both", fam = "ols", expo = NULL, loo = FALSE,
                  bacon = FALSE, mtch = 0, exact = NULL, calip = NULL,
                  level = 0.95) {
  .Call(C_clab_r_didfe, y, unit, time, trt, adj, clus, w, fe, fam, expo, loo,
        bacon, mtch, exact, calip, level)
}

#' @export
print.didfe <- function(x, ...) {
  f <- x[["fit"]]
  cat("didfe: ", x[["fam"]], ", ", f[["n"]], " rows, ", f[["units"]],
      " units, ", f[["periods"]], " periods, ", f[["ncl"]], " clusters\n",
      sep = "")
  print(x[["coef"]], row.names = FALSE)
  cat("comparison mean ", format(f[["ctlmean"]]), ", relative effect ",
      format(f[["releff"]]), "\n", sep = "")
  if (!is.null(x[["bacon"]])) {
    b <- x[["bacon"]]
    cat("Goodman-Bacon weights by type:\n")
    print(tapply(b[["weight"]], b[["type"]], sum))
  }
  invisible(x)
}
