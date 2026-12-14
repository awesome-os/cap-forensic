#' Differences between groups in a risk tool's decisions
#'
#' How the share of cases a tool flags (predicts positive) differs between
#' groups, as a difference and as a ratio against a base group, each with
#' an interval; with the outcomes, how its true and false positive rates
#' differ; and the bias amplification score, the largest parity gap times
#' the Gini coefficient of the groups' shares.
#'
#' `fair()` reports each group's rates and their ratios; `fairdf()` reports
#' the comparisons the fairness literature names. The parity gap `dp` is a
#' group's share flagged minus the base group's (demographic parity holds
#' when every gap is 0), with Newcombe's (1998) hybrid score interval. The
#' ratio `di` is the disparate impact ratio, with the log interval of Katz
#' et al. (1978); under the four-fifths rule a ratio below 0.8 against the
#' group with the highest selection rate is the usual sign of adverse
#' impact, so by default that group is the base. With the outcomes `y`,
#' `dtpr` and `dfpr` are the gaps in true and false positive rates (both 0
#' is equalized odds), `aod` their mean (the average odds difference) with
#' the interval of Zou and Donner (2008) built from the two Newcombe
#' intervals, and `eo` the larger of the two gaps in size. Also with `y`,
#' `ppv` and `npv` are the predictive values and `dppv`, `dnpv` their gaps
#' to the base group, each with Newcombe's interval: both gaps 0 is the
#' forecasting accuracy equality of Berk (2019, sec. 7.3; conditional use
#' accuracy equality in Berk et al. 2021). The bias
#' amplification score of Barman and Barman (2026) is large only when a
#' sizeable gap comes with unequal shares across all the groups; its
#' bootstrap interval, and the Gini coefficient's, are percentile intervals
#' from redrawing each group's decisions with replacement (Efron and
#' Tibshirani 1993), the base group held.
#'
#' With \eqn{x_g} of the \eqn{n_g} cases of group \eqn{g} flagged,
#' \eqn{p_g = x_g / n_g} and base group \eqn{b},
#' \deqn{dp_g = p_g - p_b, \qquad di_g = p_g / p_b, \qquad
#'   \exp\Big(\log di_g \pm z \sqrt{\frac{1}{x_g} - \frac{1}{n_g} +
#'   \frac{1}{x_b} - \frac{1}{n_b}}\Big)}{dp_g = p_g - p_b, di_g = p_g /
#'   p_b, exp(log di_g +- z sqrt(1/x_g - 1/n_g + 1/x_b - 1/n_b))}
#' the Katz interval of `di`. With \eqn{TP_g} the flagged cases with
#' \eqn{y = 1} and \eqn{TN_g} the unflagged cases with \eqn{y = 0},
#' \deqn{ppv_g = \frac{TP_g}{x_g}, \quad npv_g = \frac{TN_g}{n_g - x_g},
#'   \quad dppv_g = ppv_g - ppv_b, \quad dnpv_g = npv_g - npv_b,}{ppv_g =
#'   TP_g / x_g, npv_g = TN_g / (n_g - x_g), dppv_g = ppv_g - ppv_b,
#'   dnpv_g = npv_g - npv_b,}
#' and the interval of a gap \eqn{p_1 - p_2} of independent proportions
#' with Wilson intervals \eqn{(l_1, u_1)}, \eqn{(l_2, u_2)} is Newcombe's
#' hybrid
#' \deqn{\Big(p_1 - p_2 - \sqrt{(p_1 - l_1)^2 + (u_2 - p_2)^2},\;
#'   p_1 - p_2 + \sqrt{(u_1 - p_1)^2 + (p_2 - l_2)^2}\Big).}{(p1 - p2 -
#'   sqrt((p1 - l1)^2 + (u2 - p2)^2), p1 - p2 + sqrt((u1 - p1)^2 + (p2 -
#'   l2)^2)).}
#' The predictive values condition on the decision, so their denominators
#' are themselves random; the interval treats them as fixed, as for the
#' rates. The score is
#' \eqn{\mathrm{bas} = dp^* \cdot G(p_1, \dots, p_k)}{bas = dp* G(p_1,
#' ..., p_k)}, \eqn{dp^*}{dp*} the signed gap \eqn{dp_g} of largest
#' absolute value (the first on ties; negative when that group is flagged
#' less than the base) and \eqn{G} the Gini coefficient of the groups'
#' shares flagged, each group counted once.
#'
#' These numbers describe what the tool did to each group. They do not say
#' why: a gap in shares flagged can come from a gap in the outcomes the
#' tool was built to predict, from how those outcomes were recorded, or
#' from the tool; and when the groups' base rates differ, equal error rates
#' and equal predictive values cannot all hold at once (Chouldechova 2017,
#' see [impfpr()]). A ratio's interval is `NaN` when either share is 0, and
#' a ratio against a base group with no case flagged is `Inf` (or `NaN` for
#' 0 over 0).
#'
#' Berk (2019, sec. 7.3, Tables 7.6 and 7.7) tabulates such rates by race for a
#' juvenile risk tool and shows that reweighting the groups to one base rate
#' brings their error rates and forecasting accuracy together, but only through
#' very different cost ratios and at a large loss of accuracy.
#'
#' Leaving a protected attribute out of the predictors does not keep it out of
#' the forecasts, which can carry it through proxy predictors (Berk and Hyatt
#' 2015, sec. V); `grp` is separate from the decisions, so the comparison by
#' group does not depend on which predictors were used.
#'
#' `di` against the group with the largest share flagged (the default `base`) is
#' the ratio form of independence that Barocas, Hardt and Narayanan (2023, ch.
#' 3) relate to the four-fifths rule (ch. 6); `dtpr` and `dfpr` both 0 is
#' separation, called equalized odds there, and `dtpr` alone 0 the relaxation
#' called equal opportunity (Table 3.5).
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with decision \eqn{\hat
#' y_i \in \{0, 1\}}{pred_i in {0, 1}} (`pred`), outcome \eqn{y_i}
#' (`y`, when given) and group \eqn{g = 1, \dots, G}{g = 1, ..., G}
#' (`grp`, in its order); \eqn{n_g}, \eqn{x_g}, \eqn{p_g}, \eqn{TP_g},
#' \eqn{TN_g} as above, \eqn{b} the base group, \eqn{z = z_{1-\alpha/2}}{z
#' = z_(1 - alpha/2)} with \eqn{1 - \alpha = }{1 - alpha = } `conf`, and
#' \eqn{k} the number of groups in the Gini coefficient. The decisions
#' are taken as fixed; the intervals treat each group's cases as a
#' binomial sample of its population.
#'
#' @section Algorithm:
#' Closed forms for every rate, gap, ratio and interval (Wilson, Newcombe,
#' Katz). The bootstrap redraws the \eqn{n_g} decisions of every group
#' with replacement (a count of \eqn{\mathrm{Bin}(n_g, p_g)}{Bin(n_g,
#' p_g)} flagged) `nboot` times from the package's generator seeded by
#' `seed`, the base group kept as chosen, recomputes `gini` and `bas`,
#' and takes the type 7 quantiles at \eqn{\alpha/2}{alpha/2} and
#' \eqn{1 - \alpha/2}{1 - alpha/2}.
#'
#' @section Assumptions:
#' Independent cases within and between groups (binomial sampling); the
#' intervals are large-sample (Wilson, Newcombe, Katz are good down to
#' moderate counts; Katz needs \eqn{x_g > 0}{x_g > 0}). The bootstrap
#' keeps the choice of base group fixed, so the uncertainty of that
#' choice is not in the intervals of `gini` and `bas`.
#'
#' @param pred The tool's decisions: 1 (or `TRUE`) for a case it flags, 0
#'   (or `FALSE`) otherwise, one per case.
#'   A `clpre` list from [clprep()] is taken too: its elements fill the
#'   arguments by name.
#' @param y `NULL`, or the outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.
#' @param base The base group: `NULL` for the group with the largest share
#'   flagged (the first in order on ties), its label, or its position from 1.
#' @param nboot The bootstrap replicates for the intervals of the Gini
#'   coefficient and the score: a whole number from 0 (none) to 33554432
#'   (2^25; two values are kept for each). Default `0`.
#' @param seed `NULL` to draw the seed of the bootstrap (or the permutations)
#'   from R's generator, so that [set.seed()] fixes it, or one whole number
#'   from 0.
#' @inheritParams fair
#' @return A list: `tab`, a data frame with one row per group (in the order
#'   of `grp`): `group`, `n`, `npos` (cases flagged), `ppos` (their share)
#'   with `lo` and `hi`, `dp` with `dplo` and `dphi`, `di` with `dilo` and
#'   `dihi`, and with `y` also `tpr`, `fpr`, `dtpr` (`dtprlo`, `dtprhi`),
#'   `dfpr` (`dfprlo`, `dfprhi`), `aod` (`aodlo`, `aodhi`), `eo`, `ppv`,
#'   `npv`, `dppv` (`dppvlo`, `dppvhi`) and `dnpv` (`dnpvlo`, `dnpvhi`); the
#'   base group's own intervals are `NaN`. `sum`, a named vector: `di` (the
#'   smallest finite ratio of another group), `dp` (the gap of largest size,
#'   signed), `gini`, `bas`, `ginilo`, `ginihi`, `baslo`, `bashi` (`NaN` when
#'   `nboot` is 0) and with `y` also `aod` and `eo` (those of largest size,
#'   signed). `base`, the base group's label.
#' @references Newcombe, R. G. (1998). Interval estimation for the
#'   difference between independent proportions: comparison of eleven
#'   methods. *Statistics in Medicine*, 17(8), 873-890.
#'   \doi{10.1002/(SICI)1097-0258(19980430)17:8<873::AID-SIM779>3.0.CO;2-I}
#'
#'   Katz, D., Baptista, J., Azen, S. P. and Pike, M. C. (1978). Obtaining
#'   confidence intervals for the risk ratio in cohort studies.
#'   *Biometrics*, 34(3), 469-474. \doi{10.2307/2530610}
#'
#'   Zou, G. Y. and Donner, A. (2008). Construction of confidence limits
#'   about effect measures: a general approach. *Statistics in Medicine*,
#'   27(10), 1693-1702. \doi{10.1002/sim.3095}
#'
#'   Barman, P. K. and Barman, P. K. (2026). Spatial disparities in
#'   simulated patrol detection: a reproducible generative-model audit
#'   across Baltimore and Chicago. \doi{10.48550/arXiv.2603.18987}
#'
#'   Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
#'   Bootstrap*. New York: Chapman and Hall.
#'   \doi{10.1007/978-1-4899-4541-9}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Berk, R., Heidari, H., Jabbari, S., Kearns, M. and Roth, A. (2021).
#'   Fairness in criminal justice risk assessments: the state of the art.
#'   *Sociological Methods & Research*, 50(1), 3-44.
#'   \doi{10.1177/0049124118782533}
#'
#'   Berk, R. A. and Hyatt, J. M. (2015). Machine learning forecasts of risk to
#'   inform sentencing decisions. *Federal Sentencing Reporter*, 27(4), 222-228.
#'   \doi{10.1525/fsr.2015.27.4.222}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' g <- rep(c("a", "b"), each = 200)
#' y <- rbinom(400, 1, 0.3)
#' p <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.25))
#' r <- fairdf(p, g, y, nboot = 199, seed = 1)
#' r$tab[, c("group", "ppos", "dp", "dplo", "dphi", "di", "dilo", "dihi")]
#' r$sum
#' @export
fairdf <- function(pred, grp = NULL, y = NULL, base = NULL, conf = 0.95,
                   nboot = 0, seed = NULL) {
  if (inherits(pred, "clpre")) {
    return(.prep(fairdf, pred, match.call(), parent.frame()))
  }
  .Call(C_clab_r_fairdf, pred, grp, y, base, conf, nboot, seed)
}

#' Disparity metrics over time and place
#'
#' The disparate impact ratio, the parity gap, the Gini coefficient of the
#' groups' shares flagged and the bias amplification score of [fairdf()],
#' for every city and period, and how far each city's ratio moves over the
#' periods (after Barman and Barman 2026).
#'
#' A cell (one city in one period) is audited when it holds at least two
#' groups and the base group; otherwise it is reported and skipped. The
#' base group is the same in every cell: by default the group with the
#' largest share flagged over all the data. For each city, the means of the
#' four values over its audited cells (finite values only), the smallest
#' and largest ratio, their range, and how many periods have a ratio
#' above 1. A ratio that moves a lot from one period to the next says that one
#' audit at one time describes that time only; a spread between cities
#' says the same tool can treat groups differently in different places.
#' Neither says why. For intervals on one cell, call [fairdf()] on it.
#'
#' @details
#' \strong{Per cell.} In cell \eqn{c} (one city and period), with
#' \eqn{n_{gc}} cases and \eqn{x_{gc}} flagged in group \eqn{g}, the
#' groups present \eqn{\mathcal G_c = \{g : n_{gc} > 0\}}{G_c = {g :
#' n_gc > 0}} and \eqn{p_{gc} = x_{gc} / n_{gc}}{p_gc = x_gc / n_gc}, a
#' cell is audited when \eqn{|\mathcal G_c| \ge 2}{|G_c| >= 2} and the
#' base \eqn{b \in \mathcal G_c}{b in G_c}; then
#' \deqn{\mathrm{di}_c = \min_{g \ne b} \frac{p_{gc}}{p_{bc}}, \quad
#' \mathrm{dp}_c = p_{g^*c} - p_{bc},\ g^* = \arg\max_{g \ne b} |p_{gc} -
#' p_{bc}|, \quad \mathrm{bas}_c = \mathrm{dp}_c \cdot
#' \mathrm{gini}_c,}{di_c = min over g != b of p_gc / p_bc, dp_c = p_g*c -
#' p_bc with g* the group of largest |p_gc - p_bc|, bas_c = dp_c gini_c,}
#' the minimum over finite ratios only (`NaN` when \eqn{p_{bc} = 0}{p_bc =
#' 0}), \eqn{g^*}{g*} the first group on ties, and
#' \deqn{\mathrm{gini}_c = \frac{2 \sum_{i=1}^k i\, p_{(i)}}{k \sum_i
#' p_{(i)}} - \frac{k + 1}{k}}{gini_c = 2 sum_i i p_(i) / (k sum_i p_(i))
#' - (k + 1) / k}
#' over the \eqn{k = |\mathcal G_c|}{k = |G_c|} rates sorted increasingly
#' (0 when they are all 0), each group weighted equally whatever its
#' size. `dp` and `bas` are signed: with the default base, the group
#' flagged most overall, they are usually negative. The base \eqn{b} is
#' `base`, or the group with the largest pooled share \eqn{\sum_c x_{gc} /
#' \sum_c n_{gc}}{sum_c x_gc / sum_c n_gc} (the first on ties).
#'
#' \strong{Per city.} Over its audited cells: the means of the finite
#' `di`, `dp`, `gini` and `bas`; `dimin`, `dimax` the extremes of the
#' finite `di`, `dirng` \eqn{=}{=} `dimax - dimin`, and `ngt1` the number
#' of cells with `di` \eqn{> 1}{> 1}. No interval, test or weighting by
#' cell size is applied; a cell of few cases moves the means as much as a
#' large one.
#'
#' @section Setting and notation:
#' Cases with decision \eqn{\hat y_i}{pred_i}, group \eqn{g}, period and
#' city; a cell \eqn{c} is one city in one period; \eqn{n_{gc}},
#' \eqn{x_{gc}}, \eqn{p_{gc}}, \eqn{\mathcal G_c}{G_c}, \eqn{b} and
#' \eqn{k} as in the details.
#'
#' @section Algorithm:
#' One pass to count \eqn{n_{gc}} and \eqn{x_{gc}}; the base from the
#' pooled shares; then the closed forms of the details for each cell and
#' the summaries for each city. No iteration, no randomness.
#'
#' @section Assumptions:
#' None for the numbers, which describe the data; reading a change of
#' `di` over periods as a change in the tool's treatment assumes the cases
#' of each cell are comparable across periods and cities.
#'
#' @param period The period of each case: labels (text, numbers or a
#'   factor), sorted as [fair()] sorts groups; ISO dates as text sort in
#'   time order. The default `NULL` is refused unless `pred` is a `clpre`
#'   list from [clprep()] that holds `period`.
#' @param city `NULL` (one place, labelled `"all"`), or the city of each
#'   case: labels.
#' @inheritParams fairdf
#' @return A list: `cells`, a data frame with one row per city and period
#'   that occurs: `city`, `period`, `n`, `ok` (`TRUE` when audited), `di`,
#'   `dp`, `gini` and `bas` (`NaN` when skipped); `cities`, one row per
#'   city: `city`, `ncell` (cells audited), `di`, `dp`, `gini`, `bas` (their
#'   means), `dimin`, `dimax`, `dirng` and `ngt1`; `sum`, `rng` (the largest
#'   range) and `spread` (largest minus smallest mean ratio of the cities;
#'   `NaN` with fewer than two); `base`.
#' @references
#'   Barman, P. K. and Barman, P. K. (2026). Spatial disparities in
#'   simulated patrol detection: a reproducible generative-model audit
#'   across Baltimore and Chicago. \doi{10.48550/arXiv.2603.18987}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' n <- 600
#' g <- sample(c("a", "b"), n, TRUE)
#' per <- sample(c("2024-1", "2024-2", "2024-3"), n, TRUE)
#' cty <- sample(c("north", "south"), n, TRUE)
#' pr <- c(south = 0.2, north = 0.3)[cty]
#' pr[g == "a"] <- 0.4
#' p <- rbinom(n, 1, pr)
#' tmpaud(p, g, per, cty)$cities
#' @export
tmpaud <- function(pred, grp = NULL, period = NULL, city = NULL,
                   base = NULL) {
  if (inherits(pred, "clpre")) {
    return(.prep(tmpaud, pred, match.call(), parent.frame()))
  }
  .Call(C_clab_r_tmpaud, pred, grp, period, city, base)
}

#' Individual fairness: a Lipschitz audit
#'
#' Dwork et al. (2012) ask that similar individuals be treated similarly:
#' that the gap between two people's scores be at most `lip` times the
#' distance between them, for a distance that says who is alike for the
#' task. `lipaud()` checks the given pairs against that rule and reports
#' the smallest constant the scores satisfy on them.
#'
#' A pair at distance 0 is two people the distance cannot tell apart: any
#' gap between their scores breaks the rule, and no constant repairs it
#' (its ratio is `Inf`). The audit is only as good as the distance: it says
#' whether the scores treat alike those the distance calls alike, not
#' whether the distance is the right one.
#'
#' This is the similarity criterion of individual fairness discussed in Barocas,
#' Hardt and Narayanan (2023, ch. 4).
#'
#' @details
#' For each audited pair \eqn{k = (i, j)} with distance \eqn{d_k \ge 0}{d_k
#' >= 0} and scores \eqn{h_i, h_j},
#' \deqn{\mathrm{gap}_k = |h_i - h_j|, \qquad \mathrm{ratio}_k =
#' \begin{cases} \mathrm{gap}_k / d_k & d_k > 0 \\ \infty & d_k = 0,\
#' \mathrm{gap}_k > 0 \\ 0 & d_k = 0,\ \mathrm{gap}_k = 0
#' \end{cases}}{gap_k = |h_i - h_j|, ratio_k = gap_k / d_k (d_k > 0), Inf
#' (d_k = 0 < gap_k), 0 (both 0),}
#' \eqn{\mathrm{viol}_k = \mathbf{1}\{\mathrm{gap}_k > L\, d_k\}}{viol_k =
#' [gap_k > L d_k]} (strict), \eqn{L} = `lip`, and
#' \deqn{\mathrm{lreq} = \max_k \mathrm{ratio}_k, \quad \mathrm{nviol} =
#' \sum_k \mathrm{viol}_k, \quad \mathrm{rate} = \mathrm{nviol} / m,}{lreq
#' = max ratio_k, nviol = sum viol_k, rate = nviol / m,}
#' over the \eqn{m} pairs, so the scores satisfy \eqn{|h_i - h_j| \le L
#' d_{ij}}{|h_i - h_j| <= L d_ij} on them exactly when \eqn{L \ge}{L >=}
#' `lreq`. With `pairs` `NULL` every pair \eqn{i < j} is audited, in the
#' order \eqn{(1, 2), (1, 3), \dots, (n - 1, n)}{(1, 2), (1, 3), ..., (n
#' - 1, n)}. `worst` is the first pair of largest ratio and `maxgap` the
#' largest gap. The audit is exact on the pairs given and says nothing
#' about pairs left out; no statistical uncertainty is attached (the
#' scores are taken as fixed).
#'
#' @section Setting and notation:
#' People \eqn{i = 1, \dots, n}{i = 1, ..., n} with scores \eqn{h_i}; a
#' distance \eqn{d_{ij}}{d_ij} between people \eqn{i} and \eqn{j} (or one
#' \eqn{d_k} per audited pair \eqn{k = 1, \dots, m}{k = 1, ..., m}); the
#' Lipschitz constant \eqn{L} (`lip`).
#'
#' @section Algorithm:
#' A closed form for each pair, then a maximum and a count over the
#' \eqn{m} pairs: \eqn{O(m)}, \eqn{m = n (n - 1) / 2}{m = n (n - 1) / 2}
#' with all pairs.
#'
#' @section Assumptions:
#' The scores and distances are taken as fixed and exact; the result is
#' a statement about them, not an estimate. That the distance measures
#' who should be treated alike is the assumption the criterion rests on
#' and is not checked.
#'
#' @param h The scores: finite numbers, one per person.
#' @param d The distances: with `pairs` `NULL`, a [stats::dist()] object or
#'   a symmetric matrix between all the people (every pair is audited);
#'   with `pairs`, `NULL` (all 1) or one number from 0 per pair.
#' @param pairs `NULL`, or the pairs to audit: a matrix of two columns of
#'   person numbers from 1.
#' @param lip The constant: one number from 0. Default `1`.
#' @return A list: `lreq` (the smallest constant the scores satisfy on these
#'   pairs), `nviol` and `rate` (the pairs breaking the rule at `lip`, and
#'   their share), `ok` (`TRUE` when none does), `maxgap` (the largest
#'   gap), `worst` (the first pair with the largest ratio), and `pairs`, a
#'   data frame with one row per pair: `i`, `j`, `d`, `gap`, `ratio` and
#'   `viol`.
#' @references Dwork, C., Hardt, M., Pitassi, T., Reingold, O. and Zemel,
#'   R. (2012). Fairness through awareness. *Proceedings of the 3rd
#'   Innovations in Theoretical Computer Science Conference*, 214-226.
#'   \doi{10.1145/2090236.2090255}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- c(1, 2, 2.5, 6)
#' h <- c(0.10, 0.20, 0.60, 0.65)
#' # scores on a scale of 0 to 1 against distances in years
#' lipaud(h, dist(x), lip = 0.2)
#' @export
lipaud <- function(h, d = NULL, pairs = NULL, lip = 1) {
  .Call(C_clab_r_lipaud, h, d, pairs, lip)
}
