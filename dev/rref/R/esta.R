# Estimators of effects, counts and intervals: small-sample intervals of a
# proportion, a count or a rate; the sensitivity of a mean to outcomes
# missing not at random; weighting, augmented weighting and matching
# estimators of a treatment effect from given scores; and negative
# binomial regression. The command line and the other languages compute
# the same in C++ (cli/jesta.inc).

#' Small-sample intervals for a proportion, a count or a rate
#'
#' Confidence intervals for small counts: for a proportion of `x` events
#' in `n` trials, and for a count `x` of events, or the rate `x / expo`
#' when an exposure (person-years, a population) is given. The exact
#' intervals, `"cp"` and `"garwood"`, cover at least as often as the
#' level says; the others are approximate, their coverage near the level
#' but below it at some values of the proportion or the mean. The usual
#' interval, the estimate plus and minus
#' a multiple of its standard error, covers far less often than it claims
#' when `x` is small or near `n` (Brown, Cai and DasGupta 2001); a few
#' deaths in custody, the escapes of one year or the complaints against one
#' unit are such counts. Every argument is vectorised.
#'
#' \strong{Setting and notation.} For a proportion, \eqn{x} is the
#' observed value of \eqn{X \sim \mathrm{Bin}(n, p)}{X ~ Bin(n, p)} with
#' \eqn{n} fixed and \eqn{p} the estimand; for a count, of
#' \eqn{X \sim \mathrm{Poisson}(\mu)}{X ~ Poisson(mu)} with \eqn{\mu}{mu}
#' the estimand, and with an exposure \eqn{E} (`expo`) the rate
#' \eqn{\lambda = \mu / E}{lambda = mu / E}, \eqn{E} fixed. The estimate
#' `est` is \eqn{\hat p \cdot}{p_hat *} `per`, \eqn{x}, or
#' \eqn{x \cdot}{x *} `per` \eqn{/ E}{/ E}; the limits are those below on
#' the same scale.
#'
#' With \eqn{\alpha = 1 - }{alpha = 1 -} `level`, \eqn{z} the normal quantile at
#' \eqn{1 - \alpha / 2}{1 - alpha / 2}, \eqn{\hat p = x / n}{p_hat = x / n} and
#' \eqn{B(q; a, b)} the
#' \eqn{q} quantile of the beta distribution, the methods for a
#' proportion:
#' * `"wilson"` (the default with `n`): the score interval of Wilson (1927),
#'   \deqn{\frac{\hat p + z^2 / (2n) \pm z \sqrt{\hat p (1 - \hat p) / n +
#'   z^2 / (4 n^2)}}{1 + z^2 / n};}{((p_hat + z^2 / (2n) +/- z sqrt(p_hat (1 -
#' p_hat) / n + z^2 / (4 n^2))) / (1 + z^2 / n));}
#' * `"cp"`: the exact interval of Clopper and Pearson (1934),
#'   \eqn{B(\alpha / 2; x, n - x + 1)}{B(alpha / 2; x, n - x + 1)} to \eqn{B(1 -
#' \alpha / 2; x + 1,
#'   n - x)}{B(1 - alpha / 2; x + 1, n - x)}, 0 below when \eqn{x = 0} and 1
#' above when \eqn{x = n};
#' * `"ac"`: the interval of Agresti and Coull (1998), the Wald interval
#'   at \eqn{\tilde n = n + z^2}{n_tilde = n + z^2} and \eqn{\tilde p = (x + z^2
#' / 2) /
#'   \tilde n}{p_tilde = (x + z^2 / 2) / n_tilde}, \eqn{\tilde p \pm z
#' \sqrt{\tilde p (1 - \tilde p) /
#'   \tilde n}}{p_tilde +/- z sqrt(p_tilde (1 - p_tilde) / n_tilde)}, kept
#' within 0 and 1;
#' * `"jeffreys"`: the quantiles of the Jeffreys posterior,
#'   \eqn{B(\alpha / 2; x + 1/2, n - x + 1/2)}{B(alpha / 2; x + 1/2, n - x +
#' 1/2)} to
#'   \eqn{B(1 - \alpha / 2; x + 1/2, n - x + 1/2)}{B(1 - alpha / 2; x + 1/2, n -
#' x + 1/2)}, with the lower end 0
#'   when \eqn{x = 0} and the upper end 1 when \eqn{x = n}, as Brown, Cai
#'   and DasGupta (2001) set it;
#' * `"midp"`: the mid-p interval (Berry and Armitage 1995), the
#'   proportions \eqn{p} at which \eqn{P(X > x) + P(X = x) / 2} and
#'   \eqn{P(X < x) + P(X = x) / 2}, for \eqn{X} binomial on \eqn{n} and
#'   \eqn{p}, equal \eqn{\alpha / 2}{alpha / 2}: the exact interval with half
#' the
#'   chance of the count observed, less conservative than `"cp"`. Each end
#'   is found by bisection on \eqn{[0, 1]} until the halves meet in the
#'   last digit of a double.
#'
#' For a count, without `n`:
#' * `"garwood"` (the default without `n`): the exact interval of Garwood
#'   (1936), \eqn{G(\alpha / 2; x)}{G(alpha / 2; x)} to \eqn{G(1 - \alpha / 2; x
#' + 1)}{G(1 - alpha / 2; x + 1)},
#'   \eqn{G(q; a)} the \eqn{q} quantile of the gamma distribution of shape
#'   \eqn{a} (half the chi-square quantiles on \eqn{2x} and \eqn{2x + 2}
#'   degrees of freedom), 0 below when \eqn{x = 0};
#' * `"byar"`: Byar's approximation to it, as Rothman and Boice (1979)
#'   give it and the SEER*Stat help of the National Cancer Institute
#'   writes it out,
#'   \deqn{x \left(1 - \frac{1}{9x} - \frac{z}{3 \sqrt x}\right)^3
#'   \quad\textrm{to}\quad (x + 1) \left(1 - \frac{1}{9(x + 1)} +
#'   \frac{z}{3 \sqrt{x + 1}}\right)^3,}{x (1 - (1 / (9x)) - (z / (3
#' sqrt(x))))^3 to (x + 1) (1 - (1 / (9(x + 1))) + (z / (3 sqrt(x + 1))))^3,}
#'   the lower end 0 when \eqn{x = 0} (and when the cube would be below 0,
#'   at a level far above 0.99).
#'
#' With `expo` the count's interval is divided by the exposure and
#' multiplied by `per`: the rate per `per` units of exposure (1e5 for a
#' rate per 100,000). A proportion is multiplied by `per` too (100 for a
#' percentage). [grprr()] gives the Wilson and Clopper-Pearson intervals
#' of proportions and the exact interval of rates for groups, with their
#' ratios; [svypci()] gives the intervals of a proportion estimated from a
#' complex survey; the Wilson and Clopper-Pearson intervals here are
#' computed by the same code as those of [svypci()], at the sample size.
#'
#' \strong{Assumptions.} Independent trials with one success chance
#' \eqn{p} (binomial), or events from a Poisson process whose mean is
#' proportional to the exposure; the exposure is known without error.
#' With overdispersion (clustered events, a rate that varies over the
#' exposure) every interval here is too narrow; a count in a period
#' chosen because it was high is not a sample from \eqn{\mu}{mu} at all.
#'
#' An interval describes the uncertainty of a count as a sample of a
#' process; it says nothing about why the events happened.
#'
#' Errors: `x` not whole numbers from 0; `n` not whole numbers from 1, or
#' an `x` above its `n`; `expo` not positive, or given with `n`; a method
#' for a proportion without `n`, or one for a count with `n`; `method` not
#' one of the seven; `level` outside (0, 1); `per` not one positive
#' number; arguments of different lengths (a length of 1 is repeated).
#'
#' Kaye (2020, ch. 2, Tables 2.1 and 2.4) gives Wilson intervals for an allele
#' proportion and for a false positive probability.
#'
#' Barocas, Hardt and Narayanan (2023, ch. 9, Figure 9.2) show accuracies on new
#' test sets with 95 per cent Clopper-Pearson intervals.
#'
#' @param x The events: whole numbers from 0; `NA` allowed.
#' @param n `NULL` for a count, or the trials of a proportion: whole
#'   numbers from 1, none below its `x`.
#' @param expo `NULL`, or the exposure of each count (person-years, a
#'   population): positive numbers. Not with `n`.
#' @param method `NULL` (`"wilson"` with `n`, `"garwood"` without), or
#'   one of `"wilson"`, `"cp"`, `"ac"`, `"jeffreys"`, `"midp"` (with `n`),
#'   `"garwood"`, `"byar"` (without).
#' @inheritParams cmprk
#' @param per The scale of a rate or a proportion: one positive number.
#'   Default `1`.
#' @return A data frame with a row per count: `x`, `est` (the proportion,
#'   the count or the rate) and the interval `lo`, `hi`, on the scale of
#'   `est`. `NA` where an input is missing.
#' @references
#'   Wilson, E. B. (1927). Probable inference, the law of succession, and
#'   statistical inference. *Journal of the American Statistical
#'   Association*, 22(158), 209-212.
#'   \doi{10.1080/01621459.1927.10502953}
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#'
#'   Garwood, F. (1936). Fiducial limits for the Poisson distribution.
#'   *Biometrika*, 28(3-4), 437-442. \doi{10.1093/biomet/28.3-4.437}
#'
#'   Agresti, A. and Coull, B. A. (1998). Approximate is better than
#'   "exact" for interval estimation of binomial proportions. *The
#'   American Statistician*, 52(2), 119-126.
#'   \doi{10.1080/00031305.1998.10480550}
#'
#'   Brown, L. D., Cai, T. T. and DasGupta, A. (2001). Interval estimation
#'   for a binomial proportion. *Statistical Science*, 16(2), 101-133.
#'   \doi{10.1214/ss/1009213286}
#'
#'   Berry, G. and Armitage, P. (1995). Mid-P confidence intervals: a
#'   brief review. *The Statistician*, 44(4), 417-423.
#'   \doi{10.2307/2348891}
#'
#'   Rothman, K. J. and Boice, J. D. Jr. (1979). *Epidemiologic Analysis
#'   with a Programmable Calculator*. NIH Publication 79-1649. US
#'   Government Printing Office.
#'
#'   National Cancer Institute. SEER*Stat help: Byar approximate
#'   confidence limits for the standardized incidence ratio.
#'
#'   Kaye, D. H. (2020). Frequentist methods for statistical inference. In
#'   Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 2. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-2}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [grprr()] for rates and proportions of groups and their
#'   ratios; [svypci()] for a proportion from a complex survey;
#'   [exptrnd()] for the Cochran-Armitage test of a trend in proportions
#'   across ordered groups.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 2 escapes in 40 transfers: five intervals
#' for (m in c("wilson", "cp", "ac", "jeffreys", "midp")) {
#'   print(smlci(2, 40, method = m))
#' }
#' # as percentages, for several units at once
#' smlci(c(0, 3, 12), c(25, 25, 60), per = 100)
#' # 4 deaths in custody over 18,250 person-years, per 100,000
#' smlci(4, expo = 18250, per = 1e5)
#' smlci(4, expo = 18250, per = 1e5, method = "byar")
#' try(smlci(5, 4))
#' @export
smlci <- function(
  x,
  n = NULL,
  expo = NULL,
  method = NULL,
  level = 0.95,
  per = 1
) {
  fn <- "smlci"
  ms <- c("wilson", "cp", "ac", "jeffreys", "midp", "garwood", "byar")
  if (is.null(method)) {
    method <- if (is.null(n)) "garwood" else "wilson"
  }
  method <- .ckarg(method, ms, "method", fn)
  bin <- method %in% ms[1:5]
  if (bin && is.null(n)) {
    .ckstop(fn, "method \"%s\" is for a proportion: give `n`", method)
  }
  if (!bin && !is.null(n)) {
    .ckstop(fn, "method \"%s\" is for a count: leave `n` out", method)
  }
  a <- 1 - .eslev(level, fn)
  .esper(per, fn)
  v <- .essml(x, n, expo, fn)
  ci <- if (bin) .esbin(method, v[["x"]], v[["n"]], a) else
    .espoi(method, v[["x"]], a)
  sc <- if (bin) per else if (is.null(expo)) 1 else per / v[["e"]]
  est <- if (bin) v[["x"]] / v[["n"]] else v[["x"]]
  data.frame(
    x = v[["x"]], est = est * sc, lo = ci[[1L]] * sc, hi = ci[[2L]] * sc
  )
}

#' Sensitivity of a mean to outcomes missing not at random
#'
#' How far the outcomes that are missing would have to differ from those
#' observed before the conclusion about a mean, or about the difference in
#' means between two arms, changes. A follow-up that loses the people who
#' reoffended, or a survey that loses the victims who were hurt worst, is
#' missing not at random: the observed mean is then biased, and no test on
#' the observed data can tell by how much. The analysis here assumes a
#' difference and shows what it does.
#'
#' \strong{Setting and notation.} Units \eqn{i = 1, \dots, n}{i = 1,
#' ..., n} of an arm (or of the one sample), the outcome \eqn{Y_i} and
#' \eqn{R_i = 1} when it is observed; the estimand is the arm's mean
#' \eqn{\mu = E[Y]}{mu = E[Y]} over all its units, observed or not, and
#' with `d` the difference \eqn{\mu_1 - \mu_0}{mu_1 - mu_0} of the treated
#' and the control arm. The pattern-mixture assumption indexed by the
#' fixed, chosen \eqn{\delta}{delta} is
#' \deqn{E[Y \mid R = 0] = E[Y \mid R = 1] + \delta.}{E[Y | R = 0] =
#' E[Y | R = 1] + delta.}
#'
#' The delta adjustment of a pattern-mixture model (Rubin 1977; Little
#' 1993; National Research Council 2010; Cro et al. 2020): the
#' missing outcomes of an arm are taken to have the mean of its observed
#' outcomes shifted by \eqn{\delta}{delta}; \eqn{\delta = 0}{delta = 0} is
#' missing at
#' random. With \eqn{n} units, \eqn{r} of them observed, \eqn{\pi = r /
#' n}{pi = r / n}, observed mean \eqn{\bar y}{ybar} and variance \eqn{s^2}, the
#' mean of the
#' arm is
#' \deqn{\mu(\delta) = \bar y + (1 - \pi)\,\delta,}{mu(delta) = ybar + (1 - pi)
#' delta,}
#' with the variance \eqn{s^2 / r + \delta^2 \pi (1 - \pi) / n}{s^2 / r +
#' delta^2 pi (1 - pi) / n} by the
#' delta method (\eqn{\delta}{delta} fixed, the share observed estimated). It is
#' the estimate that delta-adjusted imputation without covariates
#' approaches as the imputations grow. With `d`, the estimate is the
#' difference of the two arms' means, \eqn{\delta}{delta} shifting the treated
#' arm, the control arm, or both by the same amount (`arm`), and the
#' variances add. The interval is normal.
#'
#' \strong{Algorithm.} Closed form, no iteration. For the difference,
#' \eqn{e = \bar y_1 - \bar y_0}{e = ybar_1 - ybar_0},
#' \eqn{V = s_1^2 / r_1 + s_0^2 / r_0}{V = s_1^2 / r_1 + s_0^2 / r_0},
#' \eqn{C = w_1 (1 - \pi_1) - w_0 (1 - \pi_0)}{C = w_1 (1 - pi_1) -
#' w_0 (1 - pi_0)} and
#' \eqn{Q = w_1 \pi_1 (1 - \pi_1) / n_1 + w_0 \pi_0 (1 - \pi_0) / n_0}{Q =
#' w_1 pi_1 (1 - pi_1) / n_1 + w_0 pi_0 (1 - pi_0) / n_0}, with
#' \eqn{(w_1, w_0)}{(w_1, w_0)} = (1, 0), (0, 1) or (1, 1) for `arm` =
#' `"treated"`, `"control"`, `"both"`; for one mean \eqn{e = \bar y}{e =
#' ybar}, \eqn{V = s^2 / r}, \eqn{C = 1 - \pi}{C = 1 - pi},
#' \eqn{Q = \pi (1 - \pi) / n}{Q = pi (1 - pi) / n}. Each row is
#' \eqn{e + C\delta \pm z \sqrt{V + Q\delta^2}}{e + C delta +/- z sqrt(V +
#' Q delta^2)}. The default `delta` uses the standard deviation of all
#' observed outcomes, both arms pooled.
#'
#' The tipping points are the shifts nearest 0, below (`down`) and above
#' (`up`), at which an end of the interval reaches `null`: where the
#' interval starts or stops excluding it. With the estimate
#' \eqn{e + C\delta}{e + C delta} and the variance \eqn{V + Q\delta^2}{V + Q
#' delta^2} they are the roots of \eqn{(e - m + C\delta)^2 = z^2 (V +
#' Q\delta^2)}{(e - m + C delta)^2 = z^2 (V + Q delta^2)}, \eqn{m} the null and
#' \eqn{z} the normal quantile; `NA` where there is none (no missing outcomes,
#' say). The quadratic \eqn{A\delta^2 + B\delta + K = 0}{A delta^2 +
#' B delta + K = 0}, \eqn{A = C^2 - z^2 Q}{A = C^2 - z^2 Q},
#' \eqn{B = 2C(e - m)}{B = 2 C (e - m)}, \eqn{K = (e - m)^2 - z^2 V}{K =
#' (e - m)^2 - z^2 V}, is solved directly (as a line when \eqn{A = 0});
#' `down` is the largest negative root and `up` the smallest positive
#' one, so a root at exactly 0 is not reported.
#'
#' With `lim`, the known least and greatest outcome (0 and 1 for a
#' reoffence), the worst-case bounds of Manski (1990): each arm's mean lies
#' between \eqn{\pi \bar y + (1 - \pi) L}{pi ybar + (1 - pi) L} and \eqn{\pi
#' \bar y + (1 - \pi)
#' U}{pi ybar + (1 - pi) U}, whatever the missing outcomes are, computed by
#' [mtrbnd()] with no
#' assumption on the observed and the missing as its two groups; the
#' difference lies between the lower bound of the treated less the upper
#' of the controls and the upper less the lower. The bounds are estimates,
#' without sampling error.
#'
#' How it relates to the other functions: [mcartst()] tests whether the
#' values are missing completely at random, which, when rejected, says the
#' complete cases mislead, but not by how much; [mipmm()] imputes under
#' missing at random given covariates, the \eqn{\delta = 0}{delta = 0} case of
#' an
#' analysis with covariates; this function asks how wrong missing at
#' random may be before it matters, without covariates. [misrd()] is about
#' a group recorded wrongly, not about a value missing.
#'
#' The result is a sensitivity analysis: it shows which assumptions about
#' the missing outcomes support a conclusion, not which assumption holds.
#'
#' Errors: `y` not numeric, or infinite where observed; `d` not 0 or 1,
#' one per value of `y`; fewer than two observed outcomes (in each arm,
#' with `d`); `delta` not finite numbers; `lim` not two numbers, the lower
#' below the upper, or an observed outcome outside it; `null` not one
#' number; `level` outside (0, 1); `arm` not one of the three.
#'
#' Such an analysis assumes a range for what is not observed; as Kleinberg et
#' al. (2018, sec. I, note 11) point out, the true size of an unmeasured
#' influence is not known, so a conclusion that holds over the range considered
#' may fail outside it.
#'
#' @param y The outcomes, `NA` where missing.
#' @param d `NULL` for one mean, or the arm of each unit: 0 or 1 (or
#'   `FALSE`, `TRUE`), none missing.
#' @param delta The shifts of the missing outcomes' mean, on the scale of
#'   `y`: finite numbers; `NULL` for nine shifts from minus to plus the
#'   standard deviation of the observed outcomes, by quarters (a choice of
#'   display, not a recommendation).
#' @param arm With `d`, the arm whose missing outcomes are shifted:
#'   `"treated"` (the default), `"control"` or `"both"`.
#' @param lim `NULL`, or the least and the greatest possible outcome, for
#'   the worst-case bounds.
#' @param null The value of the mean or the difference against which the
#'   conclusion is drawn: one number. Default `0`.
#' @inheritParams cmprk
#' @return A list: `tab`, a data frame with a row per shift (`delta`,
#'   `est`, `se`, `lo`, `hi`); `tip`, the tipping points (`down`, `up`);
#'   `bounds`, the worst-case bounds (`lower`, `upper`; `NA` without
#'   `lim`); and `pobs`, the share observed (`all`, or `treated` and
#'   `control`).
#' @references
#'   Rubin, D. B. (1977). Formalizing subjective notions about the effect
#'   of nonrespondents in sample surveys. *Journal of the American
#'   Statistical Association*, 72(359), 538-543.
#'   \doi{10.1080/01621459.1977.10480610}
#'
#'   Little, R. J. A. (1993). Pattern-mixture models for multivariate
#'   incomplete data. *Journal of the American Statistical Association*,
#'   88(421), 125-134. \doi{10.1080/01621459.1993.10594302}
#'
#'   Manski, C. F. (1990). Nonparametric bounds on treatment effects.
#'   *American Economic Review*, 80(2), 319-323.
#'
#'   National Research Council (2010). *The Prevention and Treatment of
#'   Missing Data in Clinical Trials*. National Academies Press.
#'   ISBN 978-0-309-15814-5. \doi{10.17226/12955}
#'
#'   Cro, S., Morris, T. P., Kenward, M. G. and Carpenter, J. R. (2020).
#'   Sensitivity analysis for clinical trials with missing continuous
#'   outcome data using controlled multiple imputation: a practical guide.
#'   *Statistics in Medicine*, 39(21), 2815-2842. \doi{10.1002/sim.8569}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S.
#'   (2018). Human decisions and machine predictions. *The Quarterly Journal of
#'   Economics*, 133(1), 237-293. \doi{10.1093/qje/qjx032}
#' @seealso [mcartst()] to test missing completely at random; [mipmm()]
#'   to impute under missing at random; [mtrbnd()] for bounds on
#'   treatment effects.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # days to rearrest in two arms, some lost to follow-up
#' y <- c(40, 55, NA, 62, 38, NA, 70, 51, 45, NA,
#'        30, 35, 41, NA, 28, 33, NA, 39, 36, 31)
#' d <- rep(c(1, 0), each = 10)
#' r <- mnarsn(y, d)
#' r$tab
#' r$tip
#' # the shift of both arms at which the difference loses significance
#' mnarsn(y, d, delta = c(-10, 0, 10), arm = "both")$tip
#' # a reoffence, 0 or 1: the worst-case bounds as well
#' mnarsn(c(1, 0, 0, NA, 1, NA, 0, 0), lim = c(0, 1))$bounds
#' try(mnarsn(c(1, NA, NA)))
#' @export
mnarsn <- function(
  y,
  d = NULL,
  delta = NULL,
  arm = c("treated", "control", "both"),
  lim = NULL,
  null = 0,
  level = 0.95
) {
  fn <- "mnarsn"
  arm <- .ckmarg("arm", fn)
  g <- .esmy(y, d, fn)
  z <- stats::qnorm(1 - (1 - .eslev(level, fn)) / 2)
  if (!.esok(null)) {
    .ckstop(fn, "`null` must be one number")
  }
  if (is.null(delta)) {
    delta <- stats::sd(y, na.rm = TRUE) * seq(-1, 1, by = 0.25)
  }
  if (!is.numeric(delta) || !length(delta) || !all(is.finite(delta))) {
    .ckstop(fn, "`delta` must be finite numbers")
  }
  delta <- as.numeric(delta)
  .eslim(lim, y, fn)
  k <- .esco(g, arm)
  se <- sqrt(k[["v"]] + k[["q"]] * delta^2)
  est <- k[["e"]] + k[["c"]] * delta
  b <- if (is.null(lim)) c(NA_real_, NA_real_) else .esbnd(g, lim)
  list(
    tab = data.frame(
      delta = delta, est = est, se = se, lo = est - z * se, hi = est + z * se
    ),
    tip = .estip(k, z, null),
    bounds = c(lower = b[[1L]], upper = b[[2L]]),
    pobs = vapply(g, function(v) mean(!is.na(v)), 0)
  )
}

#' Horvitz-Thompson and Hajek weighting estimators side by side
#'
#' The inverse-probability-weighted means of the two arms and the effect
#' of a 0/1 treatment, from propensity scores (or weights) the user
#' supplies, by the two weighting estimators at once: Horvitz-Thompson,
#' each weighted sum divided by the number of units, and Hajek, each
#' divided by the sum of its weights, with standard errors from the
#' influence function. [cbatt()] (`est = "ipw"`) gives either estimate on
#' its own, with the same numbers from the same `ps`: Hajek by default,
#' Horvitz-Thompson with `norm = FALSE`, and this standard error with
#' `se = "if"` (a bootstrap one by default); it also fits the scores from
#' covariates when `ps` is not given. This function gives both estimates
#' and the two arm means side by side from given scores.
#'
#' \strong{Setting and notation.} Units \eqn{i = 1, \dots, n}{i = 1,
#' ..., n}, the treatment \eqn{d_i \in \{0, 1\}}{d_i in \{0, 1\}},
#' \eqn{n_1 = \sum_i d_i}{n_1 = sum_i d_i}, the potential outcomes
#' \eqn{Y_i(1)}, \eqn{Y_i(0)} and the score \eqn{e_i = P(D_i = 1 \mid
#' X_i)}{e_i = P(D_i = 1 | X_i)}, taken as known. The estimands are
#' \eqn{\mu_a = E[Y(a)]}{mu_a = E[Y(a)]} and \eqn{\tau = \mu_1 - \mu_0}{tau
#' = mu_1 - mu_0} (`"ate"`), or \eqn{\mu_a = E[Y(a) \mid D = 1]}{mu_a =
#' E[Y(a) | D = 1]} and their difference (`"att"`); the rows are named
#' `mu1`, `mu0` and `ate` or `att`.
#'
#' With \eqn{n} units, the treatment \eqn{d_i}, the outcome \eqn{y_i} and
#' the score \eqn{e_i} kept within `trim` of 0 and 1, the weights are
#' those of [cipw()], \eqn{w_i = 1 / e_i} for the treated and \eqn{1 / (1
#' - e_i)} for the controls. For the average effect (`"ate"`), with
#' \eqn{a_i = d_i w_i} for the treated arm and \eqn{(1 - d_i) w_i} for the
#' controls, Horvitz-Thompson (Horvitz and Thompson 1952) is
#' \eqn{\hat\mu = \sum a_i y_i / n}{mu = sum a_i y_i / n} and Hajek (1971)
#' \eqn{\hat\mu = \sum a_i y_i / \sum a_i}{mu = sum a_i y_i / sum a_i}. For the
#' effect on the treated (`"att"`), the treated mean is \eqn{\sum d_i y_i /
#' n_1}{sum d_i y_i / n_1}
#' and the controls are weighted by \eqn{e_i / (1 - e_i)}, the weight less 1:
#' divided by \eqn{n_1} (Horvitz-Thompson) or by the sum of those weights
#' (Hajek). The effect is the treated mean less the control mean.
#'
#' The standard errors are \eqn{\sqrt{\sum_i \phi_i^2} / n}{sqrt(sum_i phi_i^2)
#' / n}, with the
#' influence function \eqn{\phi_i = a_i y_i - \hat\mu}{phi_i = a_i y_i - mu}
#' (Horvitz-Thompson) or \eqn{a_i (y_i - \hat\mu)}{a_i (y_i - mu)} (Hajek),
#' divided by the share treated for the effect on the treated, where
#' Horvitz-Thompson's is \eqn{(a_i y_i - d_i \hat\mu) / (n_1 / n)}{(a_i y_i -
#' d_i mu) / (n_1 / n)}; the effect's \eqn{\phi}{phi} is the treated arm's less
#' the
#' controls' (Lunceford and Davidian 2004). The scores are treated as known. For
#' the average effect, scores estimated by a correct parametric model make the
#' weighting estimators more precise than known ones would (Hirano, Imbens and
#' Ridder 2003; Lunceford and Davidian 2004), so these errors are then
#' conservative; for the effect on the treated there is no such guarantee.
#' Intervals are normal.
#'
#' \strong{Algorithm.} Closed form, no iteration: the scores are kept
#' within \eqn{[t, 1 - t]}{[t, 1 - t]}, \eqn{t} = `trim`, by [cipw()]
#' (given weights `w` are used as they are); the six estimates and their
#' influence functions are computed as above; each interval is
#' \eqn{\hat\mu \pm z\,\mathrm{se}}{mu +/- z se}, \eqn{z} the normal
#' quantile at \eqn{1 - \alpha/2}{1 - alpha/2}.
#'
#' \strong{Assumptions.} Consistency and no interference between units
#' (SUTVA); unconfoundedness, \eqn{Y(a) \perp D \mid X}{Y(a) indep. D |
#' X}; overlap, \eqn{0 < e_i < 1}{0 < e_i < 1} (for `"att"`, \eqn{e_i < 1}
#' suffices); and correct scores. Scores near 0 or 1 give weights that
#' make the estimate rest on a few units; `trim` caps that and, by
#' changing the weights, the estimand too.
#'
#' The estimate is that of a causal effect only if the scores hold every
#' common cause of treatment and outcome; it is a weighted comparison,
#' not a finding about any one person.
#'
#' Errors: `y` not finite numbers; `d` not 0 or 1, one per unit; fewer than
#' two units in an arm; neither or both of `ps` and `w`; `ps` outside 0 to
#' 1 or missing, or with every score 0 or 1 (no unit with any overlap: the
#' clamping by `trim` would answer from weights that rest on none); `w`
#' below 1; `trim` not one number in (0, 0.5); `tgt` not
#' `"ate"` or `"att"`; `level` outside (0, 1).
#'
#' @inheritParams cmprk
#' @inheritParams cbatt
#' @param d The treatment: 0 or 1 (or `FALSE`, `TRUE`), one per unit,
#'   two units in each arm at least.
#' @param ps The propensity score of each unit, from 0 to 1; or `NULL`
#'   with `w`.
#' @param w The inverse probability weights of the average effect, `1 /
#'   e` for the treated and `1 / (1 - e)` for the controls (as [cipw()]
#'   gives them), each at least 1; or `NULL` with `ps`. Used as they are,
#'   without `trim`.
#' @param tgt `"ate"` (the default), the average effect, or `"att"`, the
#'   effect on the treated.
#' @param trim The scores are kept within `trim` of 0 and 1 (as
#'   [cipw()] does): one number in (0, 0.5). Default `0.01`.
#' @return A data frame of six rows, `method` (`"ht"`, `"hajek"`) by
#'   `term` (`"mu1"`, `"mu0"`, and `"ate"` or `"att"`): `est`, `se`, `lo`,
#'   `hi`.
#' @section Worked example:
#'   See the Golub Capital Social Impact Lab (2023, secs. 3.5 and 3.7) for a
#'   worked example of inverse probability weighting and its diagnostics.
#' @references
#'   Horvitz, D. G. and Thompson, D. J. (1952). A generalization of
#'   sampling without replacement from a finite universe. *Journal of the
#'   American Statistical Association*, 47(260), 663-685.
#'   \doi{10.1080/01621459.1952.10483446}
#'
#'   \enc{Hájek}{Hajek}, J. (1971). Comment on a paper by D. Basu. In V. P.
#'   Godambe and D. A. Sprott (eds.), *Foundations of Statistical
#'   Inference*, p. 236. Holt, Rinehart and Winston, Toronto.
#'
#'   Lunceford, J. K. and Davidian, M. (2004). Stratification and weighting
#'   via the propensity score in estimation of causal treatment effects: a
#'   comparative study. *Statistics in Medicine*, 23(19), 2937-2960.
#'   \doi{10.1002/sim.1903}
#'
#'   Hirano, K., Imbens, G. W. and Ridder, G. (2003). Efficient estimation
#'   of average treatment effects using the estimated propensity score.
#'   *Econometrica*, 71(4), 1161-1189. \doi{10.1111/1468-0262.00442}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [cbatt()] for the Hajek estimate with the scores fitted and a
#'   bootstrap; [cipw()] for the weights; [aipwx()] for the augmented
#'   estimator; [smdbal()] for the balance the weights give.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' n <- 400
#' x <- rnorm(n)
#' ps <- plogis(0.5 * x)
#' d <- rbinom(n, 1, ps)
#' y <- 1 + 2 * d + x + rnorm(n)
#' hjkipw(y, d, ps)
#' hjkipw(y, d, ps, tgt = "att")
#' # the same from the weights
#' hjkipw(y, d, w = cipw(d, ps))[1:3, ]
#' try(hjkipw(y, d))
#' @export
hjkipw <- function(
  y,
  d,
  ps = NULL,
  w = NULL,
  tgt = c("ate", "att"),
  trim = 0.01,
  level = 0.95
) {
  fn <- "hjkipw"
  tgt <- .ckmarg("tgt", fn)
  v <- .esyd(y, d, fn)
  y <- v[["y"]]
  d <- v[["d"]]
  w <- .esw(ps, w, d, trim, fn)
  z <- stats::qnorm(1 - (1 - .eslev(level, fn)) / 2)
  n <- length(y)
  att <- tgt == "att"
  a1 <- if (att) d else d * w
  a0 <- if (att) (1 - d) * (w - 1) else (1 - d) * w
  b <- if (att) d else rep(1, n)
  pd <- if (att) sum(d) / n else 1
  den <- if (att) sum(d) else n
  r <- lapply(c(FALSE, TRUE), function(hj) {
    m1 <- .eshj(a1, b, y, pd, den, hj)
    m0 <- .eshj(a0, b, y, pd, den, hj)
    list(m1, m0, list(est = m1[["est"]] - m0[["est"]],
                      phi = m1[["phi"]] - m0[["phi"]]))
  })
  r <- c(r[[1L]], r[[2L]])
  est <- vapply(r, function(u) u[["est"]], 0)
  se <- vapply(r, function(u) sqrt(sum(u[["phi"]]^2)) / n, 0)
  data.frame(
    method = rep(c("ht", "hajek"), each = 3L),
    term = rep(c("mu1", "mu0", tgt), 2L),
    est = est, se = se, lo = est - z * se, hi = est + z * se
  )
}

#' Augmented inverse probability weighting without cross-fitting
#'
#' The doubly robust estimate of the average effect of a 0/1 treatment:
#' the outcome models' predicted difference, corrected by the weighted
#' residuals, consistent when either the propensity scores or the two
#' outcome models are right (Robins, Rotnitzky and Zhao 1994; Bang and
#' Robins 2005; Glynn and Quinn 2010). The scores and the predictions are
#' the user's, or are fitted here on the whole sample from covariates
#' `x`. [dmlx()] (`model = "aipw"`) computes the same score from
#' nuisances learned out of fold (cross-fitting) by flexible learners, and
#' with the predictions given (`pred`, `fold = NULL`, `arm = TRUE`) the
#' same estimates and standard errors as here; this function also fits
#' the parametric nuisances (a logistic and a linear model) itself.
#' Prefer cross-fitting when the nuisances are learned by machine learning
#' or with many covariates, where fitting and evaluating on the same units
#' biases the estimate.
#'
#' \strong{Setting and notation.} As in [hjkipw()]: units \eqn{i = 1,
#' \dots, n}{i = 1, ..., n}, the treatment \eqn{d_i}, the outcome
#' \eqn{y_i}, the potential outcomes \eqn{Y(1)}, \eqn{Y(0)}, the score
#' \eqn{e_i = P(D_i = 1 \mid X_i)}{e_i = P(D_i = 1 | X_i)}, and the
#' outcome regressions \eqn{m_a(x) = E[Y \mid D = a, X = x]}{m_a(x) =
#' E[Y | D = a, X = x]}, \eqn{m_{ai} = m_a(X_i)}{m_ai = m_a(X_i)}. The
#' estimands are \eqn{\mu_a = E[Y(a)]}{mu_a = E[Y(a)]} and
#' \eqn{\tau = \mu_1 - \mu_0}{tau = mu_1 - mu_0}.
#'
#' With \eqn{w_i} the weights of [cipw()] (the score kept within `trim`
#' of 0 and 1), \eqn{m_1}, \eqn{m_0} the predicted outcomes under
#' treatment and control:
#' \deqn{\psi_{1i} = m_{1i} + d_i w_i (y_i - m_{1i}), \quad
#'   \psi_{0i} = m_{0i} + (1 - d_i) w_i (y_i - m_{0i}),}{psi_1i = m_1i + d_i w_i
#' (y_i - m_1i), psi_0i = m_0i + (1 - d_i) w_i (y_i - m_0i),}
#' the arm means are the means of \eqn{\psi_1}{psi_1} and \eqn{\psi_0}{psi_0}
#' and the
#' effect the mean of \eqn{\psi_1 - \psi_0}{psi_1 - psi_0}, the score of
#' [dmlx()] with
#' `model = "aipw"`. Each standard error is the standard deviation of its
#' \eqn{\psi}{psi} over \eqn{\sqrt n}{sqrt(n)} (the influence function, with the
#' \eqn{n - 1} divisor of the 'AIPW' package and of [dmlx()]); intervals
#' are normal. The default `trim`, 0.025, is that of [dmlx()] for
#' `"aipw"`.
#'
#' What is not given is fitted from `x`: the score by the logistic
#' regression of `d` on `x` ([lgtreg()]); `m1` and `m0` by least squares
#' of `y` on `x` among the treated and among the controls (`fam =
#' "gaussian"`) or by logistic regression (`"binomial"`), predicted for
#' every unit. The nuisances fitted are returned.
#'
#' \strong{Algorithm.} (1) Each nuisance not given is fitted once on
#' the whole sample: the logistic fits by [lgtreg()] (its Newton-Raphson
#' and its convergence rule), least squares by the Cholesky factor of
#' \eqn{X^\top X}{X'X} (with an intercept), refused when a pivot is not
#' above \eqn{10^{-10}}{1e-10} of its diagonal element. (2) The scores
#' are kept within \eqn{[t, 1 - t]}{[t, 1 - t]}, \eqn{t} = `trim`, by
#' [cipw()]; scores given are kept within it too. (3) The means and
#' \eqn{\mathrm{se} = \mathrm{sd}(\psi) / \sqrt n}{se = sd(psi) /
#' sqrt(n)}; intervals \eqn{\hat\mu \pm z\,\mathrm{se}}{mu +/- z se}.
#' The nuisances are not refitted out of fold and their estimation is
#' not added to the variance.
#'
#' \strong{Assumptions.} SUTVA, unconfoundedness given \eqn{X},
#' overlap, and either the score model or both outcome models correct
#' (double robustness); the standard error is valid when both are
#' correct, or under the conditions of the cross-fitted estimator
#' ([dmlx()]) when the nuisances converge fast enough.
#'
#' The estimate is that of a causal effect only if `x` holds every common
#' cause of treatment and outcome; it is an estimate, not a finding about
#' any one person.
#'
#' Errors: `y` not finite numbers (not 0 or 1 for `"binomial"`); `d` not 0
#' or 1, one per unit; fewer than two units in an arm; `ps` outside 0 to
#' 1, `m1` or `m0` not finite, one per unit; `x` missing where a nuisance
#' is to be fitted, or not numeric columns, one row per unit, or with
#' columns that the others explain; a logistic fit that fails; `trim` not
#' one number in (0, 0.5); `fam` not one of the two; `level` outside (0, 1).
#'
#' @inheritParams hjkipw
#' @param ps `NULL` (fitted from `x`) or the propensity score of each
#'   unit, from 0 to 1.
#' @param m1,m0 `NULL` (fitted from `x`) or the predicted outcome of each
#'   unit under treatment and under control.
#' @param x `NULL`, or the covariates: a numeric vector, matrix or data
#'   frame of numeric columns, one row per unit; needed for every nuisance
#'   not given.
#' @param fam The outcome models fitted from `x`: `"gaussian"` (least
#'   squares) or `"binomial"` (logistic, for an outcome of 0 and 1).
#'   Default `"gaussian"`.
#' @param trim The scores are kept within `trim` of 0 and 1: one number in
#'   (0, 0.5). Default `0.025`.
#' @return A list: `tab`, a data frame with rows `mu1`, `mu0`, `ate`
#'   (`term`, `est`, `se`, `lo`, `hi`); and `ps`, `m1`, `m0`, the
#'   nuisances used (`ps` before trimming).
#' @section Worked example:
#'   The tutorial of the Golub Capital Social Impact Lab (2023, ch. 3, sec. 3.6)
#'   derives this estimator step by step on public data; its cross-fitted
#'   version is [dmlx()] with `model = "aipw"`, whose help compares the two
#'   results.
#' @references
#'   Robins, J. M., Rotnitzky, A. and Zhao, L. P. (1994). Estimation of
#'   regression coefficients when some regressors are not always
#'   observed. *Journal of the American Statistical Association*, 89(427),
#'   846-866. \doi{10.1080/01621459.1994.10476818}
#'
#'   Bang, H. and Robins, J. M. (2005). Doubly robust estimation in
#'   missing data and causal inference models. *Biometrics*, 61(4),
#'   962-973. \doi{10.1111/j.1541-0420.2005.00377.x}
#'
#'   Glynn, A. N. and Quinn, K. M. (2010). An introduction to the augmented
#'   inverse propensity weighted estimator. *Political Analysis*, 18(1),
#'   36-56. \doi{10.1093/pan/mpp036}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [dmlx()] for the cross-fitted estimate; [hjkipw()] for
#'   weighting alone; [rcttml()] for a randomised trial.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' n <- 500
#' x <- cbind(age = rnorm(n), prior = rpois(n, 2))
#' d <- rbinom(n, 1, plogis(0.4 * x[, 1]))
#' y <- 1 + 1.5 * d + x[, 1] + 0.3 * x[, 2] + rnorm(n)
#' aipwx(y, d, x = x)$tab
#' # a binary outcome
#' r <- rbinom(n, 1, plogis(-1 + 0.8 * d + 0.5 * x[, 1]))
#' aipwx(r, d, x = x, fam = "binomial")$tab
#' try(aipwx(y, d))
#' @export
aipwx <- function(
  y,
  d,
  ps = NULL,
  m1 = NULL,
  m0 = NULL,
  x = NULL,
  fam = c("gaussian", "binomial"),
  trim = 0.025,
  level = 0.95
) {
  fn <- "aipwx"
  fam <- .ckmarg("fam", fn)
  v <- .esyd(y, d, fn)
  y <- v[["y"]]
  d <- v[["d"]]
  if (fam == "binomial" && !all(y %in% c(0, 1))) {
    .ckstop(fn, "`y` must be 0 or 1 for fam \"binomial\"")
  }
  .estrim(trim, fn)
  z <- stats::qnorm(1 - (1 - .eslev(level, fn)) / 2)
  need <- c(ps = is.null(ps), m1 = is.null(m1), m0 = is.null(m0))
  xm <- if (any(need)) .esxm(x, length(y), fn, names(need)[need][[1L]])
  ps <- if (need[[1L]]) .eslgp(xm, d, fn) else .esvec(ps, "ps", y, fn, TRUE)
  m1 <- if (need[[2L]]) .esfit(xm, y, d == 1, fam, fn) else
    .esvec(m1, "m1", y, fn)
  m0 <- if (need[[3L]]) .esfit(xm, y, d == 0, fam, fn) else
    .esvec(m0, "m0", y, fn)
  # the score of dmlx(model = "aipw") (src/dml.cpp, score()), which gives
  # the same numbers with `pred`, `fold = NULL` and `arm = TRUE`
  w <- cipw(d, ps, trim, 1 - trim)
  p1 <- m1 + d * w * (y - m1)
  p0 <- m0 + (1 - d) * w * (y - m0)
  s <- list(p1, p0, p1 - p0)
  est <- vapply(s, mean, 0)
  se <- vapply(s, stats::sd, 0) / sqrt(length(y))
  list(
    tab = data.frame(
      term = c("mu1", "mu0", "ate"),
      est = est, se = se, lo = est - z * se, hi = est + z * se
    ),
    ps = ps, m1 = m1, m0 = m0
  )
}

#' Propensity-score matching with replacement
#'
#' Each treated unit is matched to the `k` controls nearest to it on the
#' logit of the propensity score, with replacement (a control may serve
#' several treated units), within an optional caliper, and the effect on
#' the treated is estimated with the standard error of Abadie and Imbens
#' (2006), which accounts for the controls used more than once. [cbatt()]
#' (`est = "psm"`) matches greedily without replacement on the score by
#' default; with `tgt = "att", repl = TRUE, calsc = "logit"` (and the same
#' `k`) it gives this estimate and standard error, without the `pairs`
#' table and the weights returned here. Check the balance of the matched
#' sample with [smdbal()] and the weights `w`.
#'
#' \strong{Setting and notation.} Units \eqn{i = 1, \dots, n}{i = 1,
#' ..., n}, the treatment \eqn{d_i}, the score \eqn{e_i \in (0, 1)}{e_i
#' in (0, 1)} taken as known, \eqn{l_i = \log(e_i / (1 - e_i))}{l_i =
#' log(e_i / (1 - e_i))}, the outcome \eqn{y_i}; the estimand is the
#' effect on the treated, \eqn{\tau = E[Y(1) - Y(0) \mid D = 1]}{tau =
#' E[Y(1) - Y(0) | D = 1]}, among the treated that are matched.
#'
#' With \eqn{l_i} the logit of the score, the distance of a treated unit
#' \eqn{i} from a control \eqn{j} is \eqn{|l_i - l_j|}; \eqn{i} takes the
#' `k` nearest controls (ties by the lower row), only those within
#' `calip` times the standard deviation of \eqn{l} over all units when
#' `calip` is given. Austin (2011) recommends a caliper of 0.2 standard
#' deviations of the logit (`calip = 0.2`); a treated unit with no control
#' within it is dropped (Rosenbaum and Rubin 1983; Stuart 2010). With
#' \eqn{J(i)} the \eqn{k_i} controls of \eqn{i}, \eqn{\hat y_i(0)}{yhat_i(0)}
#' their mean and \eqn{N_1} the treated matched, the effect is \eqn{\hat\tau =
#' \sum_i (y_i - \hat y_i(0)) / N_1}{tau = sum_i (y_i - yhat_i(0)) / N_1}.
#'
#' The variance is the estimator of Abadie and Imbens (2006) for the
#' effect on the treated in the population,
#' \deqn{\hat V = \frac{1}{N_1^2} \left[\sum_i (y_i - \hat y_i(0) -
#'   \hat\tau)^2 + \sum_j (K_j^2 - K'_j) \hat\sigma_j^2\right],}{
#'   V = [sum_i (y_i - yhat_i(0) - tau)^2 + sum_j (K_j^2 - K'_j) sigma_j^2] /
#'   N_1^2,}
#' with \eqn{K_j = \sum_i 1\{j \in J(i)\} / k_i}{K_j = sum_i 1{j in J(i)} / k_i}
#' the weight of control
#' \eqn{j}, \eqn{K'_j = \sum_i 1\{j \in J(i)\} / k_i^2}{K'_j = sum_i 1{j in
#' J(i)} / k_i^2} (with every
#' \eqn{k_i = M}, \eqn{K_j^2 - K'_j = K_M(j)(K_M(j) - 1) / M^2}, their
#' form), and \eqn{\hat\sigma_j^2 = (y_j - y_{l})^2 / 2}{sigma_j^2 = (y_j -
#' y_l)^2 / 2} from the control \eqn{l} nearest to \eqn{j} (their estimator with
#' one match). The scores are treated as known (Abadie and Imbens 2016 adjust
#' for estimated ones; not done here), and their theory does not cover a
#' caliper. The interval is normal.
#'
#' \strong{Algorithm.} Exact search, no iteration: for each treated
#' unit the absolute logit distances to all controls are sorted (stable,
#' so ties go to the lower row) and the first \eqn{\min(k, \cdot)}{min(k,
#' .)} within the caliper width \eqn{c\,\mathrm{sd}(l)}{c sd(l)} (the
#' standard deviation over all units, divisor \eqn{n - 1}) are kept, so
#' \eqn{k_i \le k}{k_i <= k}; controls tied with the \eqn{k}-th are
#' dropped, where Abadie and Imbens (2006) keep them all. The weights `w`
#' are 1 for each treated unit matched and \eqn{K_j} for each control.
#' \eqn{\hat\sigma_j^2}{sigma_j^2} uses the nearest other control in
#' \eqn{l} (the lower row on a tie) and enters only where
#' \eqn{K_j^2 - K'_j > 0}{K_j^2 - K'_j > 0}. Work \eqn{O(n_1 n_0 \log
#' n_0)}{O(n_1 n_0 log n_0)}.
#'
#' \strong{Assumptions.} SUTVA, unconfoundedness of \eqn{Y(0)} given the
#' score, \eqn{e_i < 1} for the treated (controls near every treated
#' score), and correct scores. With a caliper the estimand is the effect
#' on the treated that have a match, not on all treated (`nun` counts
#' those dropped).
#'
#' The estimate is that of a causal effect only if the scores hold every
#' common cause of treatment and outcome; matching compares like with
#' like on the score, nothing more.
#'
#' Errors: `d` not 0 or 1; fewer than one treated unit or two controls;
#' `ps` not strictly between 0 and 1, one per unit; `y` not finite
#' numbers, one per unit; `k` not a whole number from 1 to the number of
#' controls; `calip` not one positive number; no treated unit matched;
#' `level` outside (0, 1).
#'
#' @param d The treatment: 0 or 1 (or `FALSE`, `TRUE`), one per unit.
#' @param ps The propensity score of each unit, strictly between 0 and 1.
#' @param y `NULL` (the matching only) or the outcome: finite numbers, one
#'   per unit.
#' @param k The controls matched to each treated unit: a whole number from
#'   1. Default `1`.
#' @param calip `NULL` (no caliper) or the caliper in standard deviations
#'   of the logit of the score: one positive number.
#' @inheritParams hjkipw
#' @return A list: `res`, one row (`est`, `se`, `lo`, `hi`, `n1` the
#'   treated matched, `n0` the controls used, `nun` the treated left
#'   unmatched; `est` to `hi` are `NA` without `y`); `pairs`, a data frame
#'   of the matches (`treated` and `control`, rows of the input, and
#'   `dist`, on the logit scale); `w`, the weight of each unit (1 for a
#'   treated unit matched, \eqn{K_j} for a control, 0 otherwise); `keep`,
#'   `w > 0`; and `width`, the caliper on the logit scale (`NA` without
#'   `calip`).
#' @references
#'   Rosenbaum, P. R. and Rubin, D. B. (1983). The central role of the
#'   propensity score in observational studies for causal effects.
#'   *Biometrika*, 70(1), 41-55. \doi{10.1093/biomet/70.1.41}
#'
#'   Abadie, A. and Imbens, G. W. (2006). Large sample properties of
#'   matching estimators for average treatment effects. *Econometrica*,
#'   74(1), 235-267. \doi{10.1111/j.1468-0262.2006.00655.x}
#'
#'   Abadie, A. and Imbens, G. W. (2016). Matching on the estimated
#'   propensity score. *Econometrica*, 84(2), 781-807.
#'   \doi{10.3982/ECTA11293}
#'
#'   Austin, P. C. (2011). Optimal caliper widths for propensity-score
#'   matching when estimating differences in means and differences in
#'   proportions in observational studies. *Pharmaceutical Statistics*,
#'   10(2), 150-161. \doi{10.1002/pst.433}
#'
#'   Stuart, E. A. (2010). Matching methods for causal inference: a review
#'   and a look forward. *Statistical Science*, 25(1), 1-21.
#'   \doi{10.1214/09-STS313}
#' @seealso [cbatt()] for greedy matching without replacement;
#'   [smdbal()] for the balance of the matched sample; [cemtch()] for
#'   coarsened exact matching.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' n <- 300
#' x <- rnorm(n)
#' ps <- plogis(-0.8 + 0.7 * x)
#' d <- rbinom(n, 1, ps)
#' y <- 2 * d + x + rnorm(n)
#' m <- psmtch(d, ps, y, k = 2, calip = 0.2)
#' m$res
#' head(m$pairs)
#' smdbal(data.frame(x = x), d, w = m$w)$tab
#' try(psmtch(d, ps, y, k = 0))
#' @export
psmtch <- function(d, ps, y = NULL, k = 1, calip = NULL, level = 0.95) {
  fn <- "psmtch"
  d <- .esd(d, NULL, fn)
  if (sum(d) < 1 || sum(1 - d) < 2) {
    .ckstop(fn, "`d` needs one treated unit and two controls at least")
  }
  ps <- .esvec(ps, "ps", d, fn, TRUE, open = TRUE)
  if (!is.null(y)) y <- .esvec(y, "y", d, fn)
  if (!.esok(k, 1, sum(1 - d), whole = TRUE)) {
    .ckstop(fn, "`k` must be one whole number from 1 to the controls, %d",
            as.integer(sum(1 - d)))
  }
  if (!is.null(calip) && !.esok(calip, 0, Inf, open = TRUE)) {
    .ckstop(fn, "`calip` must be one positive number")
  }
  z <- stats::qnorm(1 - (1 - .eslev(level, fn)) / 2)
  l <- log(ps / (1 - ps))
  wd <- if (is.null(calip)) NA_real_ else calip * stats::sd(l)
  p <- .espair(l, d, k, wd)
  if (!nrow(p)) {
    .ckstop(fn, "no treated unit has a control within the caliper")
  }
  k <- .esmw(p, length(d))
  w <- k[["w"]]
  r <- if (is.null(y)) c(NA_real_, NA_real_) else
    .esai(p, k[["kk"]], l, y, d, k[["kq"]])
  n1 <- sum(w[d == 1] > 0)
  list(
    res = data.frame(
      est = r[[1L]], se = r[[2L]], lo = r[[1L]] - z * r[[2L]],
      hi = r[[1L]] + z * r[[2L]], n1 = n1, n0 = sum(w[d == 0] > 0),
      nun = sum(d) - n1
    ),
    pairs = p, w = w, keep = w > 0, width = wd
  )
}

#' Negative binomial regression
#'
#' The NB2 regression of a count on covariates, with a log link and an
#' optional exposure, by maximum likelihood: every coefficient with its
#' standard error, z statistic and rate ratio, the dispersion with its
#' standard error, the log-likelihood, and the likelihood-ratio test of
#' the negative binomial against the Poisson model. Counts of offences by
#' area or by person are nearly always overdispersed, the Poisson standard
#' errors too small for them (Osgood 2000). [cntreg()] fits the same model
#' for rate ratios between the groups of a table, with clusters and GEE,
#' and needs a group; prefer this function for a regression on numeric
#' covariates and the full table of coefficients, and [cntreg()] for rate
#' ratios between groups and cluster-robust errors.
#'
#' \strong{Setting and notation.} Counts \eqn{y_i}, \eqn{i = 1, \dots,
#' n}{i = 1, ..., n}, independent given the covariate row \eqn{x_i}
#' (with a leading 1 for the intercept) and the exposure \eqn{E_i}
#' (1 without `expo`), both fixed; \eqn{\beta}{beta} the log rate ratios,
#' \eqn{\alpha \ge 0}{alpha >= 0} the NB2 dispersion.
#'
#' The mean is \eqn{\mu_i = \exp(x_i'\beta) E_i}{mu_i = exp(x_i'beta) E_i},
#' \eqn{E_i} the exposure, and the variance \eqn{\mu_i + \alpha \mu_i^2}{mu_i +
#' alpha mu_i^2}
#' (Cameron and Trivedi 2013; Hilbe 2011); \eqn{\theta = 1 / \alpha}{theta = 1 /
#' alpha}. The
#' log-likelihood is \deqn{\ell = \sum_i \log\Gamma(y_i + \theta) -
#'   \log\Gamma(\theta) - \log y_i! + \theta \log\frac{\theta}{\theta + \mu_i} +
#'   y_i \log\frac{\mu_i}{\theta + \mu_i}.}{
#'   l = sum_i log Gamma(y_i + theta) - log Gamma(theta) - log y_i! + theta
#'   log(theta / (theta + mu_i)) + y_i log(mu_i / (theta + mu_i)).}
#' The fit, the same in every language: the Poisson model by iteratively
#' reweighted least squares from \eqn{\mu = y + 0.1}{mu = y + 0.1}; then, from
#' the
#' moment estimate \eqn{\alpha = \sum((y - \mu)^2 - y) / \sum \mu^2}{alpha =
#' sum((y - mu)^2 - y) / sum mu^2},
#' alternate one reweighted least-squares step for \eqn{\beta}{beta} (weights
#' \eqn{\mu / (1 + \alpha\mu)}{mu / (1 + alpha mu)}) and one Newton step for
#' \eqn{\log \alpha}{log alpha}, halved until the likelihood does not fall,
#' until no
#' coefficient moves by more than `tol` \eqn{(1 + |\beta|)}{(1 + |beta|)} and
#' \eqn{\log\alpha}{log(alpha)} by more than `tol`. The standard errors of
#' \eqn{\beta}{beta} are those of the expected information, as
#' `MASS::glm.nb()` reports them; that of \eqn{\theta}{theta} comes from the
#' observed information.
#'
#' The likelihood ratio \eqn{LR = 2(\ell_{NB} - \ell_P)}{LR = 2(l_NB - l_P)}
#' tests
#' \eqn{\alpha = 0}{alpha = 0}, a value on the boundary of the parameter space:
#' its
#' p-value is half the chi-square tail on 1 degree of freedom (Lawless
#' 1987; Cameron and Trivedi 2013; the general result is Self and Liang
#' 1987). When the Poisson score of \eqn{\alpha}{alpha}
#' at 0, \eqn{\sum((y - \mu)^2 - y)}{sum((y - mu)^2 - y)}, is not positive the
#' data show no
#' overdispersion: \eqn{\alpha}{alpha} is 0, the fit is the Poisson one and the
#' p-value 1.
#'
#' The Wald statistic is \eqn{z_j = \hat\beta_j / \mathrm{se}_j}{z_j =
#' b_j / se_j} with the two-sided normal p-value; the rate ratio is
#' \eqn{\exp(\hat\beta_j)}{exp(b_j)} with the interval
#' \eqn{\exp(\hat\beta_j \pm z\,\mathrm{se}_j)}{exp(b_j +/- z se_j)};
#' \eqn{\mathrm{se}(\hat\alpha) =
#' \hat\alpha\,\mathrm{se}(\log\hat\alpha)}{se(alpha) = alpha se(log
#' alpha)} and \eqn{\mathrm{se}(\hat\theta) =
#' \hat\theta\,\mathrm{se}(\log\hat\alpha)}{se(theta) = theta se(log
#' alpha)} by the delta method. A fit that reaches `maxit` steps is
#' returned with `conv = FALSE`.
#'
#' \strong{Assumptions.} The log-linear mean is right, the counts are
#' independent (no clustering; see [cntreg()] for it), and the variance
#' is quadratic in the mean with one \eqn{\alpha}{alpha} for all counts. Excess
#' zeros beyond those of the negative binomial are not modelled. The
#' standard errors of \eqn{\beta}{beta} are model-based, not robust.
#'
#' Rate ratios describe associations in the data; a count regression is
#' not by itself a causal model.
#'
#' Errors: `y` not whole numbers from 0, or all 0; `x` not numeric columns
#' with one row per count, or with columns that the others explain;
#' `expo` not positive, one per count; `tol` not one positive number;
#' `maxit` not a whole number from 1; `level` outside (0, 1); a fit that
#' leaves the finite range.
#'
#' @param y The counts: whole numbers from 0, not all 0, for `nbreg()`.
#' @param x `NULL` (an intercept only) or the covariates: a numeric
#'   vector, matrix or data frame of numeric columns, one row per count;
#'   an intercept is always added.
#' @param expo `NULL` or the exposure of each count (population,
#'   person-years): positive numbers; its logarithm is the offset.
#' @param tol The convergence threshold: one positive number. Default `1e-10`.
#' @param maxit The most steps of each stage: a whole number from 1.
#'   Default `100`.
#' @inheritParams hjkipw
#' @return A list: `coef`, a data frame with a row per term (`term`,
#'   `est`, `se`, `z`, `p`, `irr` the rate ratio, `lo`, `hi` its
#'   interval); `alpha` and `sealpha`; `theta` and `setheta` (with no
#'   overdispersion `alpha` is 0, `theta` is `Inf` and both standard
#'   errors are `NA`); `loglik`
#'   and `llpois`, the log-likelihoods of the two models; `lr` and `plr`,
#'   the test; `iter`, the steps taken; `conv`, `TRUE` when the fit met
#'   `tol`; and `n`.
#' @references
#'   Cameron, A. C. and Trivedi, P. K. (2013). *Regression Analysis of
#'   Count Data*, 2nd ed. Cambridge University Press.
#'   ISBN 978-1-107-01416-9. \doi{10.1017/CBO9781139013567}
#'
#'   Hilbe, J. M. (2011). *Negative Binomial Regression*, 2nd ed.
#'   Cambridge University Press. ISBN 978-0-521-19815-8.
#'   \doi{10.1017/CBO9780511973420}
#'
#'   Lawless, J. F. (1987). Negative binomial and mixed Poisson
#'   regression. *Canadian Journal of Statistics*, 15(3), 209-225.
#'   \doi{10.2307/3314912}
#'
#'   Osgood, D. W. (2000). Poisson-based regression analysis of aggregate
#'   crime rates. *Journal of Quantitative Criminology*, 16(1), 21-43.
#'   \doi{10.1023/A:1007521427059}
#'
#'   Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
#'   likelihood estimators and likelihood ratio tests under nonstandard
#'   conditions. *Journal of the American Statistical Association*,
#'   82(398), 605-610. \doi{10.1080/01621459.1987.10478472}
#' @seealso [cntreg()] for rate ratios between groups; [grprr()] for
#'   rates of groups without a model.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # burglaries in 20 areas by deprivation and a policing scheme,
#' # households in thousands as the exposure
#' d <- data.frame(
#'   n = c(0, 15, 1, 22, 0, 2, 12, 1, 0, 5, 9, 2, 0, 7, 4, 1, 6, 0, 3, 3),
#'   scheme = rep(c(0, 1), 10),
#'   dep = c(2, 5, 1, 9, 3, 4, 12, 2, 1, 8, 7, 6, 3, 11, 5, 4, 9, 2, 13,
#'           6) / 30,
#'   hh = c(1.2, 0.8, 1, 1.5, 0.9, 1.1, 2, 0.7, 1, 1.3, 1.4, 0.9, 0.6, 1.8,
#'          1, 0.8, 1.2, 0.5, 2.2, 1)
#' )
#' r <- nbreg(d$n, d[c("scheme", "dep")], expo = d$hh)
#' r$coef
#' c(theta = r$theta, lr = r$lr, p = r$plr)
#' try(nbreg(c(0, 0, 0)))
#' @export
nbreg <- function(
  y,
  x = NULL,
  expo = NULL,
  level = 0.95,
  tol = 1e-10,
  maxit = 100
) {
  fn <- "nbreg"
  y <- .esvec(y, "y", NULL, fn)
  if (any(y < 0 | y != floor(y))) {
    .ckstop(fn, "`y` must be whole numbers from 0")
  }
  if (!any(y > 0)) .ckstop(fn, "`y` has no events: every count is 0")
  n <- length(y)
  xm <- if (is.null(x)) matrix(0, n, 0L) else .esxm(x, n, fn, "x")
  off <- if (is.null(expo)) rep(0, n) else log(.esexpo(expo, y, fn))
  if (!.esok(tol, 0, Inf, open = TRUE)) {
    .ckstop(fn, "`tol` must be one positive number")
  }
  if (!.esok(maxit, 1, Inf, whole = TRUE)) {
    .ckstop(fn, "`maxit` must be one whole number from 1")
  }
  z <- stats::qnorm(1 - (1 - .eslev(level, fn)) / 2)
  f <- .esnbf(y, cbind(1, xm), off, tol, maxit, fn)
  cn <- colnames(xm)
  if (is.null(cn)) cn <- if (ncol(xm)) paste0("x", seq_len(ncol(xm)))
  .esnbo(f, c("(Intercept)", cn), z, n)
}

#' One level, checked; the level itself.
#' @noRd
.eslev <- function(level, fn) {
  if (!.esok(level, 0, 1, open = TRUE)) {
    .ckstop(fn, "`level` must be one number in (0, 1)")
  }
  level
}

#' TRUE when v is one finite number from lo to hi (open: strictly between;
#' whole: a whole number).
#' @noRd
.esok <- function(v, lo = -Inf, hi = Inf, open = FALSE, whole = FALSE) {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) {
    return(FALSE)
  }
  inr <- if (open) v > lo && v < hi else v >= lo && v <= hi
  inr && (!whole || v == floor(v))
}

#' One positive number as `per`, or the refusal.
#' @noRd
.esper <- function(per, fn) {
  if (!.esok(per, 0, Inf, open = TRUE)) {
    .ckstop(fn, "`per` must be one positive number")
  }
  invisible(per)
}

#' Numbers or NA, at least one, none infinite.
#' @noRd
.esnv <- function(v, what, fn) {
  # NA alone is logical: a missing number all the same
  if (is.logical(v) && length(v) && all(is.na(v))) {
    v <- as.numeric(v)
  }
  if (!is.numeric(v)) {
    .ckstop(fn, "`%s` must be numeric", what)
  }
  if (!length(v)) {
    .ckstop(fn, "`%s` must have at least one value", what)
  }
  v <- as.numeric(v)
  if (any(is.infinite(v))) {
    .ckstop(fn, "`%s` must be finite numbers or NA", what)
  }
  v
}

#' The counts, trials and exposures of smlci() checked, at one length.
#' @noRd
.essml <- function(x, n, e, fn) {
  x <- .esnv(x, "x", fn)
  if (any(x < 0 | x != floor(x), na.rm = TRUE)) {
    .ckstop(fn, "`x` must be whole numbers from 0")
  }
  a <- list(x = x)
  if (!is.null(n)) {
    n <- .esnv(n, "n", fn)
    if (any(n < 1 | n != floor(n), na.rm = TRUE)) {
      .ckstop(fn, "`n` must be whole numbers from 1")
    }
    a[["n"]] <- n
  }
  if (!is.null(e)) {
    if (!is.null(n)) {
      .ckstop(fn, "give `n` (a proportion) or `expo` (a rate), not both")
    }
    e <- .esnv(e, "expo", fn)
    if (any(e <= 0, na.rm = TRUE)) {
      .ckstop(fn, "`expo` must be positive numbers")
    }
    a[["e"]] <- e
  }
  len <- lengths(a)
  if (!all(len %in% c(1L, max(len)))) {
    .ckstop(fn, "the arguments must have one length, or length 1")
  }
  a <- lapply(a, rep_len, max(len))
  if (!is.null(n) && any(a[["x"]] > a[["n"]], na.rm = TRUE)) {
    .ckstop(fn, "`x` must not be above `n`")
  }
  a
}

#' The limits of a proportion by method: the lower, the upper.
#' @noRd
.esbin <- function(method, x, n, a) {
  z <- stats::qnorm(1 - a / 2)
  switch(
    method,
    wilson = {
      # the limits the formula gives at 0 and n, up to rounding
      r <- .svyint("wilson", x / n, NA_real_, n, NA_real_, a)
      r[[1L]][which(x == 0)] <- 0
      r[[2L]][which(x == n)] <- 1
      r
    },
    cp = .svyint("beta", x / n, NA_real_, n, NA_real_, a),
    ac = {
      nt <- n + z^2
      pt <- (x + z^2 / 2) / nt
      h <- z * sqrt(pt * (1 - pt) / nt)
      list(pmax(0, pt - h), pmin(1, pt + h))
    },
    jeffreys = list(
      ifelse(x > 0, suppressWarnings(stats::qbeta(a / 2, x + 0.5,
                                                  n - x + 0.5)), 0),
      ifelse(x < n, suppressWarnings(stats::qbeta(1 - a / 2, x + 0.5,
                                                  n - x + 0.5)), 1)
    ),
    list(
      vapply(seq_along(x), function(i) .esend(x[[i]], n[[i]], a, TRUE), 0),
      vapply(seq_along(x), function(i) .esend(x[[i]], n[[i]], a, FALSE), 0)
    )
  )
}

#' One end of the mid-p interval of x of n (low: the lower).
#' @noRd
.esend <- function(x, n, a, low) {
  if (is.na(x) || is.na(n)) {
    return(NA_real_)
  }
  if (x == (if (low) 0 else n)) {
    return(if (low) 0 else 1)
  }
  .esbis(x, n, a, low)
}

#' The bisection of .esend() on \[0, 1\], until the halves meet.
#' @noRd
.esbis <- function(x, n, a, low) {
  l <- 0
  h <- 1
  for (k in seq_len(200L)) {
    m <- (l + h) / 2
    if (m <= l || m >= h) {
      break
    }
    if (low == (.esmf(x, n, m, low) < a / 2)) l <- m else h <- m
  }
  (l + h) / 2
}

#' The mid-p tail at p: above x (low) or below it, with half the chance
#' of x.
#' @noRd
.esmf <- function(x, n, p, low) {
  if (low) {
    return(0.5 * stats::dbinom(x, n, p) +
             stats::pbinom(x, n, p, lower.tail = FALSE))
  }
  stats::pbinom(x - 1, n, p) + 0.5 * stats::dbinom(x, n, p)
}

#' The limits of a count by method: the lower, the upper.
#' @noRd
.espoi <- function(method, x, a) {
  if (method == "garwood") {
    return(list(
      ifelse(x > 0, stats::qgamma(a / 2, x), 0),
      stats::qgamma(1 - a / 2, x + 1)
    ))
  }
  z <- stats::qnorm(1 - a / 2)
  x1 <- x + 1
  lo <- x * (1 - 1 / (9 * x) - z / (3 * sqrt(x)))^3
  list(
    ifelse(x > 0, pmax(0, lo), 0),
    x1 * (1 - 1 / (9 * x1) + z / (3 * sqrt(x1)))^3
  )
}

#' The outcomes of mnarsn() checked, as a list of arms: all, or treated
#' and control.
#' @noRd
.esmy <- function(y, d, fn) {
  if (!is.numeric(y) || !length(y)) {
    .ckstop(fn, "`y` must be numeric")
  }
  y <- as.numeric(y)
  if (any(is.infinite(y))) {
    .ckstop(fn, "`y` must be finite where observed")
  }
  if (is.null(d)) {
    if (sum(!is.na(y)) < 2L) {
      .ckstop(fn, "`y` needs two observed values at least")
    }
    return(list(all = y))
  }
  d <- .esd(d, length(y), fn)
  g <- list(treated = y[d == 1], control = y[d == 0])
  if (any(vapply(g, function(v) sum(!is.na(v)), 0L) < 2L)) {
    .ckstop(fn, "each arm needs two observed values at least")
  }
  g
}

#' The limits of the outcome checked (NULL passes).
#' @noRd
.eslim <- function(lim, y, fn) {
  if (is.null(lim)) {
    return(invisible(NULL))
  }
  if (
    !is.numeric(lim) || length(lim) != 2L || !all(is.finite(lim)) ||
      lim[[1L]] >= lim[[2L]]
  ) {
    .ckstop(fn, "`lim` must be two numbers, the lower below the upper")
  }
  if (any(y < lim[[1L]] | y > lim[[2L]], na.rm = TRUE)) {
    .ckstop(fn, "`y` must lie within `lim`")
  }
  invisible(NULL)
}

#' The estimate e + c delta and the variance v + q delta^2 of mnarsn(),
#' from the arms g.
#' @noRd
.esco <- function(g, arm) {
  s <- lapply(g, function(v) {
    o <- v[!is.na(v)]
    p <- length(o) / length(v)
    c(m = mean(o), v = stats::var(o) / length(o),
      q = p * (1 - p) / length(v), c = 1 - p)
  })
  if (length(s) == 1L) {
    return(as.list(c(e = s[[1L]][["m"]], s[[1L]][c("v", "q", "c")])))
  }
  t1 <- s[["treated"]]
  t0 <- s[["control"]]
  w <- switch(arm, treated = c(1, 0), control = c(0, 1), c(1, 1))
  list(
    e = t1[["m"]] - t0[["m"]],
    v = t1[["v"]] + t0[["v"]],
    q = w[[1L]] * t1[["q"]] + w[[2L]] * t0[["q"]],
    c = w[[1L]] * t1[["c"]] - w[[2L]] * t0[["c"]]
  )
}

#' The tipping points: the roots nearest 0 of (e - m + c delta)^2 =
#' z^2 (v + q delta^2), below and above.
#' @noRd
.estip <- function(k, z, null) {
  u <- k[["e"]] - null
  a <- k[["c"]]^2 - z^2 * k[["q"]]
  b <- 2 * k[["c"]] * u
  cc <- u^2 - z^2 * k[["v"]]
  r <- numeric(0)
  if (a == 0) {
    if (b != 0) r <- -cc / b
  } else {
    dis <- b^2 - 4 * a * cc
    if (dis >= 0) r <- c(-b - sqrt(dis), -b + sqrt(dis)) / (2 * a)
  }
  dn <- r[r < 0]
  up <- r[r > 0]
  c(
    down = if (length(dn)) max(dn) else NA_real_,
    up = if (length(up)) min(up) else NA_real_
  )
}

#' The worst-case bounds of the mean (or the difference) by mtrbnd():
#' the observed and the missing as two groups, no assumption.
#' @noRd
.esbnd <- function(g, lim) {
  b <- lapply(g, function(v) {
    if (!anyNA(v)) {
      return(c(mean(v), mean(v)))
    }
    z <- factor(ifelse(is.na(v), "mis", "obs"), c("mis", "obs"))
    yv <- ifelse(is.na(v), lim[[1L]], v)
    r <- mtrbnd(yv, z, lim[[1L]], lim[[2L]], "none")[["bnd"]]
    c(r[["lower"]][[2L]], r[["upper"]][[2L]])
  })
  if (length(b) == 1L) {
    return(b[[1L]])
  }
  c(b[[1L]][[1L]] - b[[2L]][[2L]], b[[1L]][[2L]] - b[[2L]][[1L]])
}

#' Finite numbers, one per value of ref (any length from 1 when ref is
#' NULL); prob: from 0 to 1 (open: strictly between).
#' @noRd
.esvec <- function(v, what, ref, fn, prob = FALSE, open = FALSE) {
  n <- if (is.null(ref)) max(1L, length(v)) else length(ref)
  if (!is.numeric(v) || length(v) != n || !all(is.finite(v))) {
    .ckstop(fn, "`%s` must be finite numbers, one per unit", what)
  }
  v <- as.numeric(v)
  if (prob) .esprob(v, what, fn, open)
  v
}

#' Propensities from 0 to 1 (open: strictly between), or the refusal.
#' @noRd
.esprob <- function(v, what, fn, open) {
  if (open && any(v <= 0 | v >= 1)) {
    .ckstop(fn, "`%s` must be propensities strictly between 0 and 1", what)
  }
  if (any(v < 0 | v > 1)) {
    .ckstop(fn, "`%s` must be propensities from 0 to 1", what)
  }
  invisible(v)
}

#' A 0/1 treatment, n of them (any number from 1 when n is NULL).
#' @noRd
.esd <- function(d, n, fn) {
  n <- if (is.null(n)) max(1L, length(d)) else n
  if (!(is.numeric(d) || is.logical(d)) || length(d) != n ||
        !all(d %in% c(0, 1))) {
    .ckstop(fn, "`d` must be 0 or 1 (or FALSE or TRUE), one per unit")
  }
  as.numeric(d)
}

#' The outcome and the treatment, two units in each arm at least.
#' @noRd
.esyd <- function(y, d, fn) {
  y <- .esvec(y, "y", NULL, fn)
  d <- .esd(d, length(y), fn)
  if (sum(d) < 2 || sum(1 - d) < 2) {
    .ckstop(fn, "each arm needs two units at least")
  }
  list(y = y, d = d)
}

#' One trim in (0, 0.5), or the refusal.
#' @noRd
.estrim <- function(trim, fn) {
  if (!.esok(trim, 0, 0.5, open = TRUE)) {
    .ckstop(fn, "`trim` must be one number in (0, 0.5)")
  }
  invisible(trim)
}

#' The inverse probability weights of hjkipw(): w as given, or cipw() of
#' the scores kept within trim of 0 and 1.
#' @noRd
.esw <- function(ps, w, d, trim, fn) {
  .estrim(trim, fn)
  if (is.null(ps) == is.null(w)) {
    .ckstop(fn, "give `ps` or `w`, one of the two")
  }
  if (!is.null(w)) {
    w <- .esvec(w, "w", d, fn)
    if (any(w < 1)) {
      .ckstop(fn, "`w` must be inverse probability weights, from 1")
    }
    return(w)
  }
  ps <- .esvec(ps, "ps", d, fn, TRUE)
  # clamped to trim, scores of only 0 and 1 would answer with weights that
  # rest on no overlap at all
  if (all(ps == 0 | ps == 1)) {
    .ckstop(fn, paste("`ps` must have a score strictly between 0 and 1:",
                      "all are 0 or 1"))
  }
  cipw(d, ps, trim, 1 - trim)
}

#' One weighted mean of hjkipw() and its influence function: a the
#' weights of the arm, b the units its normaliser counts, pd the share
#' they are, den their number; hj: Hajek, else Horvitz-Thompson.
#' @noRd
.eshj <- function(a, b, y, pd, den, hj) {
  s <- sum(a * y)
  if (hj) {
    mu <- s / sum(a)
    return(list(est = mu, phi = a * (y - mu) / pd))
  }
  mu <- s / den
  list(est = mu, phi = (a * y - b * mu) / pd)
}

#' Covariates as a numeric matrix, n rows; NULL is refused, naming the
#' nuisance that needs them.
#' @noRd
.esxm <- function(x, n, fn, what) {
  if (is.null(x)) {
    .ckstop(fn, "`x` is needed to fit `%s`", what)
  }
  m <- .esmat(x)
  if (!is.matrix(m) || !is.numeric(m) || nrow(m) != n ||
        !all(is.finite(m))) {
    .ckstop(
      fn, "`x` must be numeric columns of finite values, one row per unit"
    )
  }
  storage.mode(m) <- "double"
  m
}

#' A data frame of numeric columns or a vector as a matrix; anything
#' else as it is.
#' @noRd
.esmat <- function(m) {
  if (is.data.frame(m) && all(vapply(m, is.numeric, NA))) m <- as.matrix(m)
  if (is.numeric(m) && is.null(dim(m))) m <- matrix(m, ncol = 1L)
  m
}

#' `b[1] + x b[-1]`, column by column.
#' @noRd
.eslin <- function(x, b, off = 0) {
  eta <- off + b[[1L]]
  for (j in seq_len(ncol(x))) {
    eta <- eta + x[, j] * b[[j + 1L]]
  }
  eta
}

#' The propensity of aipwx(): lgtreg() of d on x, predicted.
#' @noRd
.eslgp <- function(x, d, fn) {
  b <- .clas(fn, lgtreg(x, d))[["coef"]]
  1 / (1 + exp(-.eslin(x, b)))
}

#' An outcome model of aipwx() fitted on the rows a, predicted for all:
#' least squares or lgtreg().
#' @noRd
.esfit <- function(x, y, a, fam, fn) {
  xa <- x[a, , drop = FALSE]
  if (fam == "binomial") {
    b <- .clas(fn, lgtreg(xa, y[a]))[["coef"]]
    return(1 / (1 + exp(-.eslin(x, b))))
  }
  xx <- cbind(1, xa)
  l <- .eschol(crossprod(xx))
  if (is.null(l)) {
    .ckstop(fn, "`x` has columns that the others explain (collinear)")
  }
  .eslin(x, .essol(l, crossprod(xx, y[a])))
}

#' The lower Cholesky factor of a, or NULL when a pivot is not above
#' 1e-10 of its diagonal element (columns the others explain).
#' @noRd
.eschol <- function(a) {
  p <- nrow(a)
  l <- matrix(0, p, p)
  for (j in seq_len(p)) {
    h <- seq_len(j - 1L)
    s <- a[j, j] - sum(l[j, h]^2)
    if (is.na(s) || s <= 1e-10 * a[j, j]) {
      return(NULL)
    }
    l[j, j] <- sqrt(s)
    for (i in seq_len(p - j) + j) {
      l[i, j] <- (a[i, j] - sum(l[i, h] * l[j, h])) / l[j, j]
    }
  }
  l
}

#' The solution of (l l') x = b.
#' @noRd
.essol <- function(l, b) {
  as.vector(backsolve(t(l), forwardsolve(l, b)))
}

#' The matches of psmtch(): each treated unit (in row order) and its k
#' nearest controls on l within wd (NA: none), ties by the lower row.
#' @noRd
.espair <- function(l, d, k, wd) {
  co <- which(d == 0)
  r <- lapply(which(d == 1), function(i) {
    dd <- abs(l[co] - l[[i]])
    o <- order(dd)
    if (!is.na(wd)) o <- o[dd[o] <= wd]
    o <- o[seq_len(min(k, length(o)))]
    list(rep(i, length(o)), co[o], dd[o])
  })
  data.frame(
    treated = unlist(lapply(r, `[[`, 1L)),
    control = unlist(lapply(r, `[[`, 2L)),
    dist = as.numeric(unlist(lapply(r, `[[`, 3L)))
  )
}

#' The weights of the matches p over n units: 1 for a treated unit
#' matched, K = sum 1 / k_i for a control; kk the k_i of each pair; kq
#' K^2 - K' of each unit.
#' @noRd
.esmw <- function(p, n) {
  kk <- tabulate(p[["treated"]], n)[p[["treated"]]]
  kw <- k2 <- numeric(n)
  for (q in seq_along(kk)) {
    j <- p[["control"]][[q]]
    kw[[j]] <- kw[[j]] + 1 / kk[[q]]
    k2[[j]] <- k2[[j]] + 1 / kk[[q]]^2
  }
  list(w = as.numeric(tabulate(p[["treated"]], n) > 0) + kw, kk = kk,
       kq = kw^2 - k2)
}

#' The effect on the treated of the matches p and its Abadie-Imbens
#' standard error; kk the matches of each pair's treated unit, kq the
#' K^2 - K' of each unit.
#' @noRd
.esai <- function(p, kk, l, y, d, kq) {
  tr <- unique(p[["treated"]])
  yh <- vapply(tr, function(i) {
    mean(y[p[["control"]][p[["treated"]] == i]])
  }, 0)
  dif <- y[tr] - yh
  tau <- mean(dif)
  co <- which(d == 0)
  v <- sum((dif - tau)^2)
  for (j in co[kq[co] > 0]) {
    dd <- abs(l[co] - l[[j]])
    dd[co == j] <- Inf
    v <- v + kq[[j]] * (y[[j]] - y[[co[which.min(dd)]]])^2 / 2
  }
  c(tau, sqrt(v) / length(tr))
}

#' The exposures of nbreg(): positive, one per count.
#' @noRd
.esexpo <- function(e, y, fn) {
  e <- .esvec(e, "expo", y, fn)
  if (any(e <= 0)) .ckstop(fn, "`expo` must be positive numbers")
  e
}

#' The NB2 log-likelihood at t = log(alpha).
#' @noRd
.esnbll <- function(t, y, mu) {
  th <- exp(-t)
  sum(lgamma(y + th) - lgamma(th) - lgamma(y + 1) +
        th * log(th / (th + mu)) + y * log(mu / (th + mu)))
}

#' The first and second derivatives of the NB2 log-likelihood in t.
#' @noRd
.esnbg <- function(t, y, mu) {
  th <- exp(-t)
  g <- sum(digamma(y + th) - digamma(th) + log(th) + 1 - log(th + mu) -
             (y + th) / (th + mu))
  h <- sum(trigamma(y + th) - trigamma(th) + 1 / th - 2 / (th + mu) +
             (y + th) / (th + mu)^2)
  c(-th * g, th^2 * h + th * g)
}

#' One Newton step on t, halved until the likelihood does not fall. A
#' fall within the rounding of the sum (1e-10 of it) is none: near the
#' maximum the gain of a step is below the last digits of the likelihood,
#' and halving there would stop the search short of the maximum.
#' @noRd
.esnbt <- function(t, y, mu) {
  gh <- .esnbg(t, y, mu)
  st <- if (gh[[2L]] < 0) -gh[[1L]] / gh[[2L]] else sign(gh[[1L]])
  l0 <- .esnbll(t, y, mu)
  l0 <- l0 - 1e-10 * (1 + abs(l0))
  for (j in seq_len(31L)) {
    if (isTRUE(.esnbll(t + st, y, mu) >= l0)) break
    st <- st / 2
  }
  t + st
}

#' One reweighted least-squares step of the log-linear model at mu, with
#' the weights mu / (1 + a mu): the coefficients and the factor of X'WX.
#' @noRd
.esnbs <- function(x, y, off, mu, a, fn, first = TRUE) {
  wt <- mu / (1 + a * mu)
  l <- .eschol(crossprod(x * wt, x))
  if (is.null(l) && first) {
    .ckstop(fn, "`x` has columns that the others explain (collinear)")
  }
  # after the first step: weights gone to 0 where the means diverge
  if (is.null(l)) {
    .ckstop(fn, "no finite fit (a covariate separates the zero counts)")
  }
  eta <- log(mu)
  list(b = .essol(l, crossprod(x, wt * (eta - off + (y - mu) / mu))),
       l = l)
}

#' The means of the coefficients b, or the refusal when not finite.
#' @noRd
.esnbm <- function(x, b, off, fn) {
  mu <- exp(.eslin(x[, -1L, drop = FALSE], b, off))
  if (!all(is.finite(mu)) || any(mu <= 0)) {
    .ckstop(fn, "no fit: the estimates leave the finite range")
  }
  mu
}

#' Steps of .esnbs() at alpha a (a NULL: alpha by .esnbt() between them,
#' from t) from mu, until they settle or maxit.
#' @noRd
.esnbi <- function(x, y, off, mu, t, tol, maxit, fn) {
  b <- rep(NA_real_, ncol(x))
  cv <- FALSE
  it <- 0L
  while (!cv && it < maxit) {
    it <- it + 1L
    s <- .esnbs(x, y, off, mu, if (is.null(t)) 0 else exp(t), fn,
                it == 1L && is.null(t))
    mu <- .esnbm(x, s[["b"]], off, fn)
    tn <- if (is.null(t)) NULL else .esnbt(t, y, mu)
    cv <- all(abs(s[["b"]] - b) <= tol * (1 + abs(b))) &&
      (is.null(t) || abs(tn - t) <= tol)
    cv <- isTRUE(cv)
    b <- s[["b"]]
    t <- tn
  }
  list(b = b, mu = mu, t = t, it = it, cv = cv)
}

#' The result of nbreg() from the fit f, the term names and the quantile.
#' @noRd
.esnbo <- function(f, cn, z, n) {
  b <- f[["b"]]
  se <- f[["se"]]
  lr <- max(0, 2 * (f[["ll"]] - f[["llp"]]))
  c(
    list(coef = data.frame(
      term = cn, est = b, se = se, z = b / se,
      p = 2 * stats::pnorm(-abs(b / se)), irr = exp(b),
      lo = exp(b - z * se), hi = exp(b + z * se)
    )),
    f[c("alpha", "sealpha", "theta", "setheta")],
    list(loglik = f[["ll"]], llpois = f[["llp"]], lr = lr,
         plr = if (lr > 0) 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE)
         else 1,
         iter = f[["iter"]], conv = f[["conv"]], n = n)
  )
}

#' The NB2 fit of nbreg(): Poisson, then the NB stage from the moment
#' estimate of alpha (none when the data show no overdispersion).
#' @noRd
.esnbf <- function(y, x, off, tol, maxit, fn) {
  f <- .esnbi(x, y, off, y + 0.1, NULL, tol, maxit, fn)
  llp <- sum(y * log(f[["mu"]]) - f[["mu"]] - lgamma(y + 1))
  s0 <- sum((y - f[["mu"]])^2 - y)
  cv <- f[["cv"]]
  it <- f[["it"]]
  if (s0 > 0) {
    g <- .esnbi(x, y, off, f[["mu"]], log(s0 / sum(f[["mu"]]^2)), tol,
                maxit, fn)
    f <- g
    cv <- cv && g[["cv"]]
    it <- it + g[["it"]]
  }
  a <- if (s0 > 0) exp(f[["t"]]) else 0
  mu <- f[["mu"]]
  l <- .eschol(crossprod(x * (mu / (1 + a * mu)), x))
  se <- sqrt(diag(chol2inv(t(l))))
  h <- if (s0 > 0) .esnbg(f[["t"]], y, mu)[[2L]] else NA_real_
  st <- if (!is.na(h) && h < 0) 1 / sqrt(-h) else NA_real_
  list(
    b = f[["b"]], se = se, alpha = a, sealpha = a * st,
    theta = 1 / a, setheta = st / a,
    ll = if (s0 > 0) .esnbll(f[["t"]], y, mu) else llp, llp = llp,
    iter = it, conv = cv
  )
}
