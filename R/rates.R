#' Rates and proportions by group: ratios and differences
#'
#' The rate (events over exposure) or the proportion (events over trials)
#' of each group, and its ratio to and difference from a reference group,
#' with approximate and exact intervals. Rows that share a group are
#' pooled: give one row per group, or one per case (0/1 outcomes with
#' `n = 1`, the default for proportions), or anything between.
#'
#' Notation: for group \eqn{g} write \eqn{x_g} for its events, \eqn{n_g} for its
#' exposure (or trials) and \eqn{r_g = x_g / n_g} for its rate (or
#' proportion); the reference group is \eqn{0}, \eqn{z} is the normal
#' quantile of `level` and \eqn{\alpha = 1 - }{alpha = 1 -} `level`.
#'
#' For a rate the approximate interval is
#' \eqn{r_g \exp(\mp z / \sqrt{x_g})}{r_g exp(-+ z / sqrt(x_g))} and the
#' exact one Garwood's Poisson interval,
#' \eqn{[G_{\alpha/2}(x_g), G_{1-\alpha/2}(x_g + 1)] / n_g}{[G(alpha/2;
#' x_g), G(1 - alpha/2; x_g + 1)] / n_g} with \eqn{G_q(a)}{G(q; a)} the
#' \eqn{q} quantile of a gamma distribution of shape \eqn{a} (lower limit 0
#' when \eqn{x_g = 0}), as [stats::poisson.test()]. The ratio
#' \eqn{R = r_g / r_0} has the log-normal interval
#' \deqn{R \exp\left(\mp z \sqrt{1 / x_g + 1 / x_0}\right)}{R exp(-+ z
#'   sqrt(1 / x_g + 1 / x_0))}
#' and the exact interval conditional on the total count: with
#' \eqn{[p_L, p_U]} the Clopper-Pearson interval of \eqn{x_g} successes in
#' \eqn{x_g + x_0} trials, \eqn{[p_L n_0 / ((1 - p_L) n_g), p_U n_0 / ((1 -
#' p_U) n_g)]}{[pL n_0 / ((1 - pL) n_g), pU n_0 / ((1 - pU) n_g)]}, as the
#' two-sample [stats::poisson.test()]. The difference \eqn{r_g - r_0} has
#' the Wald interval with variance \eqn{x_g / n_g^2 + x_0 / n_0^2}.
#'
#' For a proportion the approximate interval is Wilson's score interval,
#' \deqn{\frac{r_g + z^2 / (2 n_g) \mp z \sqrt{r_g (1 - r_g) / n_g +
#'   z^2 / (4 n_g^2)}}{1 + z^2 / n_g},}{(r_g + z^2 / (2 n_g) -+ z sqrt(r_g
#'   (1 - r_g) / n_g + z^2 / (4 n_g^2))) / (1 + z^2 / n_g),}
#' cut to \eqn{[0, 1]}, and the exact one Clopper-Pearson's beta-quantile
#' interval ([stats::binom.test()]). The ratio's interval is log-normal
#' with Katz et al.'s variance
#' \eqn{1 / x_g - 1 / n_g + 1 / x_0 - 1 / n_0}, with no exact interval
#' (`NA`). The difference has Newcombe's hybrid score interval: with
#' \eqn{[l_g, u_g]} and \eqn{[l_0, u_0]} the Wilson limits,
#' \deqn{\left[d - \sqrt{(r_g - l_g)^2 + (u_0 - r_0)^2},\;
#'   d + \sqrt{(u_g - r_g)^2 + (r_0 - l_0)^2}\right],}{[d - sqrt((r_g -
#'   l_g)^2 + (u_0 - r_0)^2), d + sqrt((u_g - r_g)^2 + (r_0 - l_0)^2)],}
#' \eqn{d = r_g - r_0}. With a zero count the log-normal intervals are
#' `NA`: no continuity correction is made. Rates, limits and differences
#' are multiplied by `per`; ratios are not.
#'
#' `rep` is a group's share of the events over its share of the exposure
#' (or the trials), \eqn{(x_g / \sum_h x_h) / (n_g / \sum_h n_h)}{(x_g /
#' sum x) / (n_g / sum n)}: over 1 when the group is over-represented among the
#' events, as in a comparison of who is placed in segregation with who is
#' in custody.
#'
#' The change in a rate from one period to the next is a comparison of
#' two groups: give the periods as `grp` and the earlier one as `ref`, and
#' `ratio` is the later rate over the earlier, `100 (ratio - 1)` the
#' percent change, with the exact interval conditional on the two counts.
#'
#' Algorithm: the rows are pooled by group (sums of \eqn{x} and \eqn{n}),
#' then every quantity is a closed form or a quantile of the gamma, beta
#' or normal distribution; nothing is iterated. Assumptions: for rates the
#' counts are Poisson with the exposure fixed and known; for proportions
#' binomial; groups independent of one another. Overdispersion (events
#' that cluster in people or places) makes every interval too narrow.
#'
#' The intervals describe chance variation in the counts. A ratio above 1
#' says the group's recorded rate is higher; it does not say why (how
#' events are recorded, who is counted in the exposure, and differences in
#' the groups' situations all move it), and it says nothing about any one
#' person in the group.
#'
#' Errors: a negative, missing or infinite count; an exposure that is not
#' positive and finite; `n` missing for rates; a count above its trials
#' for proportions; `ref` naming no group; `type` not `"rate"` or
#' `"prop"`; `per` not one positive number; `level` not strictly between 0
#' and 1.
#'
#' Swapping the groups changes the sign of the rate difference:
#' `proof("grprr")`.
#'
#' @param x The events: numbers from 0; or a `clpre` list from [clprep()].
#' @param n The exposure (person-time, population) of each row for rates,
#'   or the trials for proportions: positive numbers; `NULL` for one trial
#'   per row (proportions only).
#' @param grp `NULL` (each row is a group, named by the names of `x`) or
#'   the group of each row: labels.
#' @param type `"rate"` (events over exposure, the default) or `"prop"`
#'   (a proportion).
#' @param per The rates and differences are given per `per` units of `n`
#'   (1e5 for rates per 100,000, 100 for percentages): one positive number.
#'   Default 1.
#' @inheritParams cntreg
#' @return An object of class `grprr`, a list: `rates`, a data frame with
#'   one row per group (`group`, `x`, `n`, `rate`, `lo`, `hi` the
#'   approximate interval, `elo`, `ehi` the exact one, `rep`); `cmp`, one
#'   row per group but the reference (`group`, `ratio`, `lo`, `hi`, `elo`,
#'   `ehi`, `diff`, `dlo`, `dhi`); `ref`, `type`, `per` and `level`.
#' @references
#'   Garwood, F. (1936). Fiducial limits for the Poisson distribution.
#'   *Biometrika*, 28(3-4), 437-442. \doi{10.1093/biomet/28.3-4.437}
#'
#'   Wilson, E. B. (1927). Probable inference, the law of succession, and
#'   statistical inference. *Journal of the American Statistical
#'   Association*, 22(158), 209-212.
#'   \doi{10.1080/01621459.1927.10502953}
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#'
#'   Katz, D., Baptista, J., Azen, S. P. and Pike, M. C. (1978). Obtaining
#'   confidence intervals for the risk ratio in cohort studies.
#'   *Biometrics*, 34(3), 469-474. \doi{10.2307/2530610}
#'
#'   Newcombe, R. G. (1998). Interval estimation for the difference between
#'   independent proportions: comparison of eleven methods. *Statistics in
#'   Medicine*, 17(8), 873-890.
#'   \doi{10.1002/(SICI)1097-0258(19980430)17:8<873::AID-SIM779>3.0.CO;2-I}
#' @seealso [dastd()] when the groups differ in age or another make-up;
#'   [sirex()] for observed against expected counts; [tabrpt()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # use-of-force incidents per 1,000 contacts by perceived race
#' grprr(c(white = 120, black = 95, other = 30),
#'       c(white = 60000, black = 21000, other = 15000), per = 1000)
#' # proportions from one row per case
#' grprr(c(1, 0, 0, 1, 1, 0, 1, 1), grp = c(1, 1, 1, 1, 2, 2, 2, 2),
#'       type = "prop")
#' @export
grprr <- function(
  x,
  n = NULL,
  grp = NULL,
  ref = NULL,
  type = "rate",
  per = 1,
  level = 0.95
) {
  if (inherits(x, "clpre")) {
    return(.prep(grprr, x, match.call(), parent.frame()))
  }
  .Call(C_clab_r_grprr, x, n, grp, ref, type, per, level)
}

#' Directly standardised rates
#'
#' The rate each group would have with the stratum make-up (age bands,
#' say) of a standard population: the sum over strata of the standard's
#' weights times the group's stratum rates. The interval is Fay and Feuer's
#' gamma interval; the ratio of two standardised rates has a log-normal
#' interval and their difference a normal one. Use it to compare groups
#' whose make-up differs (an older population, say); the standardised rate
#' is a summary for comparison, not a rate any group observed.
#'
#' With \eqn{w_s} the standard's weight of stratum \eqn{s} over the sum of
#' the weights, and \eqn{x_{gs}} and \eqn{n_{gs}} the events and exposure
#' of group \eqn{g} in it, the rate and its variance are
#' \deqn{y_g = \sum_s \frac{w_s}{n_{gs}} x_{gs}, \qquad
#'   v_g = \sum_s \left(\frac{w_s}{n_{gs}}\right)^2 x_{gs},}{y_g = sum_s
#'   (w_s / n_gs) x_gs, v_g = sum_s (w_s / n_gs)^2 x_gs,}
#' and, with \eqn{m_g = \max_s w_s / n_{gs}}{m_g = max_s w_s / n_gs} and
#' \eqn{\chi^2_q(k)}{chisq(q; k)} the \eqn{q} quantile of a chi-squared
#' distribution on \eqn{k} degrees of freedom, Fay and Feuer's interval is
#' \deqn{\left[\frac{v_g}{2 y_g} \chi^2_{\alpha/2}\left(\frac{2 y_g^2}{v_g}
#'   \right),\; \frac{v_g + m_g^2}{2 (y_g + m_g)} \chi^2_{1-\alpha/2}
#'   \left(\frac{2 (y_g + m_g)^2}{v_g + m_g^2}\right)\right]}{[v_g / (2
#'   y_g) chisq(alpha/2; 2 y_g^2 / v_g), (v_g + m_g^2) / (2 (y_g + m_g))
#'   chisq(1 - alpha/2; 2 (y_g + m_g)^2 / (v_g + m_g^2))]}
#' (lower limit 0 when \eqn{y_g = 0}). The ratio \eqn{y_g / y_0} has the
#' interval \eqn{(y_g / y_0) \exp(\mp z \sqrt{v_g / y_g^2 + v_0 / y_0^2})}{
#' (y_g / y_0) exp(-+ z sqrt(v_g / y_g^2 + v_0 / y_0^2))} and the
#' difference the variance \eqn{v_g + v_0}. Rates, limits, `var` (times
#' `per` squared) and differences are given per `per`.
#'
#' Notation as above, \eqn{s} the strata in the order of `std`'s names
#' (or of the sorted labels), \eqn{z} the normal quantile of `level`.
#' Algorithm: closed forms and chi-squared quantiles, no iteration.
#' Assumptions: the stratum counts are independent Poisson counts with
#' fixed exposures (the variance \eqn{v_g} is their Poisson variance);
#' the gamma interval is conservative (Fay and Feuer 1997) and the
#' log-normal ratio interval asymptotic.
#'
#' Errors: a group with two rows for one stratum, or none for a stratum of
#' positive weight; `std` negative, all 0, or not matching the strata; and
#' the errors of [grprr()] for the counts and exposures.
#'
#' A directly standardised rate lies between the smallest and the largest
#' stratum rate: `proof("dastd")`.
#'
#' With the strata's shares in the whole population as the standard, \eqn{y_g}
#' is the adjustment formula of Barocas, Hardt and Narayanan (2023, ch. 5), the
#' rate when group is set to g, if the strata are the parents of the group in
#' the causal graph.
#'
#' @param strat The stratum of each row: labels.
#' @param std The standard population (or weights) of each stratum:
#'   numbers from 0 with a positive sum, named by stratum or in the order of
#'   the strata (a factor's levels, or the sorted labels).
#' @param grp `NULL` (one group) or the group of each row: labels. Each
#'   group has one row per stratum.
#' @param n The exposure of each row: positive numbers.
#' @inheritParams grprr
#' @return An object of class `dastd`, a list: `rates` (`group`, `x` the
#'   events, `rate`, `lo`, `hi`, `var` the variance of the rate), `cmp` (one
#'   row per group but the reference: `group`, `ratio`, `lo`, `hi`, `diff`,
#'   `dlo`, `dhi`), `ref`, `per` and `level`.
#' @references
#'   Fay, M. P. and Feuer, E. J. (1997). Confidence intervals for directly
#'   standardized rates: a method based on the gamma distribution.
#'   *Statistics in Medicine*, 16(7), 791-801.
#'   \doi{10.1002/(SICI)1097-0258(19970415)16:7<791::AID-SIM500>3.0.CO;2-#}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [grprr()], [sirex()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(age = rep(c("18-29", "30-49", "50+"), 2),
#'                 grp = rep(c("A", "B"), each = 3),
#'                 x = c(30, 22, 5, 41, 30, 12),
#'                 n = c(5000, 9000, 6000, 3000, 8000, 7000))
#' dastd(d$x, d$n, d$age, d$grp, std = c(30, 45, 25), per = 1e4)
#' @export
dastd <- function(
  x,
  n,
  strat,
  grp = NULL,
  std,
  ref = NULL,
  per = 1,
  level = 0.95
) {
  if (inherits(x, "clpre")) {
    return(.prep(dastd, x, match.call(), parent.frame()))
  }
  .Call(C_clab_r_dastd, x, n, strat, grp, std, ref, per, level)
}

#' Indirect standardisation: standardised ratios with shrinkage
#'
#' The events observed in each group (an area, a police service) against
#' those expected from stratum rates, the standardised incidence ratio
#' (SIR) with its exact Poisson interval, funnel-plot limits for a ratio of
#' 1 at its expected count, and the ratio shrunk towards the overall one by
#' the empirical Bayes estimate of Marshall (a gamma prior fitted by
#' moments), so that groups with little exposure are not ranked on noise.
#'
#' Expected counts found elsewhere (from another standard or an earlier
#' period) are taken as they are with one stratum and a rate of 1:
#' `sirex(obs, expd, rep(1,` `length(obs)), area, rates =` `1)` gives each
#' area's ratio, its exact interval, the funnel limits at its expected count
#' and the shrunk ratio.
#'
#' With \eqn{\rho_s}{rho_s} the rate of stratum \eqn{s} (`rates`, or the events
#' over the exposure of the stratum pooled over every group), group
#' \eqn{g} has the expected count \eqn{E_g = \sum_s n_{gs} \rho_s}{E_g = sum_s
#' n_gs rho_s} and the
#' ratio \eqn{\mathrm{SIR}_g = O_g / E_g}{SIR_g = O_g / E_g}, \eqn{O_g} its
#' events. The exact interval is Garwood's Poisson interval of \eqn{O_g}
#' over \eqn{E_g}; the funnel limits are the \eqn{\alpha/2}{alpha/2} and
#' \eqn{1 - \alpha/2}{1 - alpha/2} quantiles of a Poisson count of mean
#' \eqn{E_g} over
#' \eqn{E_g}, and `out` marks a ratio outside them. Marshall's moment
#' estimates of the gamma prior are
#' \deqn{\mu = \frac{\sum_g O_g}{\sum_g E_g}, \qquad
#'   \sigma^2 = \frac{\sum_g E_g (\mathrm{SIR}_g - \mu)^2}{\sum_g E_g} -
#'   \frac{\mu}{\bar E},}{mu = sum O / sum E, sigma^2 = sum E_g (SIR_g -
#'   mu)^2 / sum E - mu / Ebar,}
#' with \eqn{\bar E}{Ebar} the mean expected count; and, with
#' \eqn{a = \mu / \sigma^2}{a = mu / sigma^2} and \eqn{\nu = \mu^2 /
#' \sigma^2}{nu = mu^2 / sigma^2}, the shrunk
#' ratio is \eqn{(O_g + \nu) / (E_g + a)}{(O_g + nu) / (E_g + a)}, of which the
#' share
#' \eqn{a / (E_g + a)} (`shr`) is the prior's. When
#' \eqn{\sigma^2 \le 0}{sigma^2 <= 0} every shrunk ratio is \eqn{\mu}{mu} and
#' `shr` is 1.
#'
#' Notation: \eqn{O_g}, \eqn{E_g}, \eqn{n_{gs}}{n_gs} and
#' \eqn{\rho_s}{rho_s} as above, \eqn{G} groups, \eqn{\bar E = G^{-1}
#' \sum_g E_g}{Ebar = sum E / G}. Algorithm: one pass for the stratum
#' rates and the expected counts, closed forms for the moment estimates,
#' gamma and Poisson quantiles for the intervals and limits; no
#' iteration. Assumptions: \eqn{O_g} Poisson with mean \eqn{\theta_g
#' E_g}{theta_g E_g}, the \eqn{\theta_g}{theta_g} drawn from one gamma
#' distribution
#' (exchangeable groups), the stratum rates taken as known (pooled rates
#' are estimated from the same data, which the intervals ignore).
#'
#' A ratio above 1 or outside the funnel marks a group with more recorded
#' events than the strata predict; it is a reason to look, not a finding
#' about the group's conduct or about anyone in it.
#'
#' Errors: `grp` missing; a group with an expected count of 0 (a stratum
#' rate of 0, or no exposure); `rates` negative or not matching the
#' strata; and the errors of [grprr()] for the counts and exposures.
#'
#' The empirical Bayes ratio is a weighted mean of the observed ratio and the
#' prior mean: `proof("sirex")`.
#'
#' @param rates `NULL` for the stratum rates pooled over all groups, or the
#'   reference rate of each stratum: numbers from 0, named by stratum or in
#'   the order of the strata.
#' @param grp The group of each row: labels.
#' @inheritParams dastd
#' @return An object of class `sirex`, a list: `sir`, a data frame (`group`,
#'   `obs`, `expd`, `sir`, `lo`, `hi`, `eb` the shrunk ratio, `shr` the
#'   share of the prior in it, `flo`, `fhi` the funnel limits, `out`
#'   `TRUE` outside them); `prior`, the prior's mean and variance (a
#'   variance of 0 when the ratios vary no more than chance, and then every
#'   `eb` is the mean); and `level`.
#' @references
#'   Marshall, R. J. (1991). Mapping disease and mortality rates using
#'   empirical Bayes estimators. *Journal of the Royal Statistical Society,
#'   Series C*, 40(2), 283-294. \doi{10.2307/2347593}
#'
#'   Spiegelhalter, D. J. (2005). Funnel plots for comparing institutional
#'   performance. *Statistics in Medicine*, 24(8), 1185-1202.
#'   \doi{10.1002/sim.1970}
#'
#'   Breslow, N. E. and Day, N. E. (1987). *Statistical Methods in Cancer
#'   Research, Volume II: The Design and Analysis of Cohort Studies*. IARC
#'   Scientific Publications No. 82. International Agency for Research on
#'   Cancer, Lyon. Chapter 2, standardised ratios.
#' @seealso [dastd()], [grprr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(area = rep(c("N", "S", "E"), each = 2),
#'                 age = rep(c("young", "old"), 3),
#'                 x = c(12, 3, 30, 9, 4, 1),
#'                 n = c(4000, 2000, 8000, 3000, 1500, 900))
#' sirex(d$x, d$n, d$age, d$area)
#' @export
sirex <- function(x, n, strat, grp, rates = NULL, level = 0.95) {
  if (inherits(x, "clpre")) {
    return(.prep(sirex, x, match.call(), parent.frame()))
  }
  .Call(C_clab_r_sirex, x, n, strat, grp, rates, level)
}

#' @export
print.grprr <- function(x, ...) {
  cat(
    "grprr: ",
    if (x[["type"]] == "rate") "rates" else "proportions",
    if (x[["per"]] != 1) paste(" per", format(x[["per"]])),
    ", ",
    format(100 * x[["level"]]),
    "% intervals\n",
    sep = ""
  )
  print(x[["rates"]], row.names = FALSE)
  if (nrow(x[["cmp"]]) > 0L) {
    cat("against ", x[["ref"]], ":\n", sep = "")
    print(x[["cmp"]], row.names = FALSE)
  }
  invisible(x)
}

#' @export
print.dastd <- function(x, ...) {
  cat(
    "dastd: standardised rates",
    if (x[["per"]] != 1) paste(" per", format(x[["per"]])),
    "\n",
    sep = ""
  )
  print(x[["rates"]], row.names = FALSE)
  if (nrow(x[["cmp"]]) > 0L) {
    cat("against ", x[["ref"]], ":\n", sep = "")
    print(x[["cmp"]], row.names = FALSE)
  }
  invisible(x)
}

#' @export
print.sirex <- function(x, ...) {
  cat(
    "sirex: observed over expected, ",
    format(100 * x[["level"]]),
    "% intervals and funnel limits\n",
    sep = ""
  )
  print(x[["sir"]], row.names = FALSE)
  invisible(x)
}
