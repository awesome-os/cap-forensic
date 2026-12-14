#' Calibration audit of a predictive-policing ranking
#'
#' Does the order in which an algorithm ranks areas by predicted risk match
#' the order of what was later recorded there, and does the disagreement
#' follow the areas' demographic make-up? `calaud()` ranks the areas both
#' ways, measures the agreement by Spearman's correlation, and gives each
#' group the mean gap between its areas' two ranks, with a permutation
#' test. It generalises the district-level analysis of the SciencesPo
#' predictive-policing study of Chicago (Lacherade et al. 2021) to any
#' place: the five columns of the audit are `area`, `risk`, `outcome`,
#' `group` and `population`.
#'
#' Records are rolled up to areas first: an area's risk is the mean over
#' its records, its rate the mean outcome (or, with `population`, the
#' summed outcome per head), and its group the most frequent label among
#' its records (the first in order on ties). One record per area is the
#' per-area audit itself. Rank 1 is the highest; tied values share the mean
#' of their ranks. An area's gap is its outcome rank minus its risk rank:
#' positive when the algorithm ranks it as riskier than its recorded
#' outcome warrants, negative when less risky.
#'
#' Spearman's rho is Pearson's correlation of the two rankings (Spearman
#' 1904). `pex` is its two-sided p-value by algorithm AS 89 (Best and
#' Roberts 1975): exact for nine areas or fewer, from the Edgeworth series
#' up to 1289, and `NA` when either ranking has ties; `pt` is the
#' large-sample one from the t distribution, as [stats::cor.test()] gives
#' them. A group's mean gap is tested against shuffling the groups across
#' the areas, `nperm` times; `between` tests all groups at once by the
#' between-group sum of squares of the gaps (the gaps sum to 0).
#'
#' Errors: neither a data frame of the columns nor `risk`, `outcome` and
#' `group`; a data frame without the four columns; no record; arguments
#' of different lengths, or `risk` or `outcome` not finite; fewer than
#' three areas; `population` not positive, not one value within an area,
#' not one per record or per area, naming an area twice or missing one;
#' `nperm` not a whole number from 0; `seed` out of range.
#'
#' @section Setting and notation:
#' Records are rolled up to areas \eqn{j = 1, \dots, m}{j = 1, ..., m};
#' groups \eqn{h}{h}; \eqn{B}{B} permutations.
#' With \eqn{R_j} and \eqn{Q_j} the risk and outcome ranks of area
#' \eqn{j} of \eqn{m}, the gap is \eqn{g_j = Q_j - R_j}, Spearman's
#' statistic \eqn{S = \sum_j (R_j - Q_j)^2}{S = sum_j (R_j - Q_j)^2},
#' \eqn{\rho}{rho} the Pearson
#' correlation of the ranks (equal to \eqn{1 - 6 S / (m^3 - m)} without
#' ties; with ties, mid-ranks, \eqn{S} still the sum of squared gaps and
#' \eqn{\rho}{rho} the tie-corrected form, so `stats::cor.test(method =
#' "spearman")`, which reports \eqn{(m^3 - m)(1 - \rho) / 6}{(m^3 - m)(1 -
#' rho) / 6} as its S, differs there) and \eqn{t = \rho \sqrt{(m - 2) / (1 -
#' \rho^2)}}{t = rho sqrt((m
#' - 2) / (1 - rho^2))} on \eqn{m - 2} degrees of freedom. With \eqn{m_h}
#' the areas of group \eqn{h} and \eqn{\bar g_h}{gbar_h} their mean gap,
#' `between` is \eqn{SS = \sum_h m_h \bar g_h^2}{SS = sum_h m_h
#' gbar_h^2}. A group's `p` is \eqn{(1 + G) / (1 + B)}, \eqn{B} = `nperm`
#' and \eqn{G} the permutations whose group sum of gaps is at least the
#' observed one in absolute value; `between`'s `p` is the same with
#' \eqn{SS}.
#'
#' @section Algorithm:
#' (1) Roll-up by area as above. (2) Ranks by `rank()` of the negated
#' values (ties averaged). (3) \eqn{\rho}{rho}, `pex` by AS 89 and `pt`.
#' (4) The group sums of the gaps; then \eqn{B}{B} times the group labels
#' of the areas are shuffled (a permutation of the \eqn{m}{m} labels,
#' drawn at `seed`) and the sums and \eqn{SS}{SS}
#' recomputed; values within rounding of the observed one count as at
#' least as large. \eqn{O(B m)}{O(B m)}.
#'
#' @section Assumptions:
#' The permutation test treats the areas' group labels as exchangeable
#' under the null of no association between group and gap; areas that are
#' spatially correlated (neighbours alike in group and gap) make it too
#' liberal. The ranking comparison ignores how much the values differ:
#' two areas a rank apart may be nearly equal.
#'
#' The audit compares the algorithm with the records, not with crime: a
#' recorded outcome follows where the police looked as well as what
#' happened, so a group's areas can look over-predicted because their
#' incidents were recorded less, or under-predicted because they were
#' recorded more (see [fairsim()]). A gap says the two orders disagree for
#' that group's areas; it does not say which order is right or why.
#'
#' @param area The area of each record: labels; or a data frame with
#'   columns `area`, `risk`, `outcome`, `group` and optionally
#'   `population`, the other arguments then left out.
#'   A `clpre` list from [clprep()] is taken too: its elements fill the
#'   arguments by name.
#' @param risk The risk the algorithm predicts for each record: finite
#'   numbers (`NULL` when `area` is a data frame or a `clpre` list).
#' @param outcome The recorded outcome of each record (a 0 or 1, or a
#'   count): finite numbers.
#' @param group The group of each record (or area): labels.
#' @param population `NULL` (an area's rate is its mean outcome), or the
#'   population of each area: positive, one per record (the same within an
#'   area) or one per area named by area.
#' @param nperm The number of permutations: a whole number from 0 (none).
#'   Default `999`.
#' @inheritParams fairdf
#' @return A list: `areas`, a data frame with one row per area (sorted by
#'   label): `area`, `n` (records), `risk`, `rate`, `group`, `riskrk`,
#'   `raterk` and `gap`; `groups`, one row per group: `group`, `n` (areas),
#'   `gap` (mean) and `p` (`NaN` without areas or permutations); `spear`, a
#'   named vector: `rho`, `s` (Spearman's statistic, the sum of squared
#'   rank differences), `pex`, `t` and `pt`; `ties` (`TRUE` when either
#'   ranking has ties); `between`, `ss` and `p`; and `nperm`.
#' @references Spearman, C. (1904). The proof and measurement of
#'   association between two things. *American Journal of Psychology*,
#'   15(1), 72-101. \doi{10.2307/1412159}
#'
#'   Best, D. J. and Roberts, D. E. (1975). Algorithm AS 89: the upper tail
#'   probabilities of Spearman's rho. *Journal of the Royal Statistical
#'   Society, Series C (Applied Statistics)*, 24(3), 377-379.
#'   \doi{10.2307/2347111}
#'
#'   Lacherade, P., Szabo, B., Krikava, J. and Aeby, M. (2021).
#'   Predictive policing in the City of Chicago. Group project, Decoding
#'   Biases in AI, Sciences Po.
#'   <https://github.com/marquito95/Predictive-policing-Chicago>
#' @seealso [scrdsp()] for the spread of the scores themselves,
#'   [fairsim()] for recorded outcomes that follow enforcement, and
#'   [stats::cor.test()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)
#' # the recorded outcome is `det`: the incidents that were detected
#' r <- calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)
#' r$groups
#' r$spear
#' @export
calaud <- function(area, risk = NULL, outcome = NULL, group = NULL,
                   population = NULL, nperm = 999, seed = NULL) {
  if (inherits(area, "clpre")) {
    return(.prep(calaud, area, match.call(), parent.frame()))
  }
  .Call(C_clab_r_calaud, area, risk, outcome, group, population, nperm, seed)
}

#' A risk score's spread across groups
#'
#' Each group's number of cases, mean, median and standard deviation of a
#' score, each mean's gap to a reference group with its interval, and the
#' one-way analysis of variance of the score on group, with Welch's (1951)
#' test, which does not assume equal variances.
#'
#' The analysis of variance is the standard one ([stats::anova()] of
#' [stats::lm()]): a group with one case adds to the between-group sum of
#' squares and nothing to the within-group one. The gaps' intervals use the
#' pooled within-group variance on its degrees of freedom. Welch's test
#' needs two or more cases and some spread in every group, and is `NaN`
#' otherwise.
#'
#' With \eqn{k} groups, \eqn{n_h} cases, means \eqn{\bar x_h}{xbar_h} and
#' variances \eqn{s_h^2} in group \eqn{h}, \eqn{n} cases in all and the
#' pooled variance \eqn{s_p^2 = \sum_h (n_h - 1) s_h^2 / (n - k)}{s_p^2 =
#' sum_h (n_h - 1) s_h^2 / (n - k)}, a gap to the reference \eqn{r} has
#' interval \eqn{\bar x_h - \bar x_r \pm t_{n - k}\, s_p \sqrt{1/n_h +
#' 1/n_r}}{xbar_h - xbar_r +- t_(n - k) s_p sqrt(1/n_h + 1/n_r)}. Welch's
#' statistic, with \eqn{w_h = n_h / s_h^2}, \eqn{W = \sum_h w_h}{W = sum_h
#' w_h}, \eqn{\tilde x = \sum_h w_h \bar x_h / W}{xtilde = sum_h w_h
#' xbar_h / W} and \eqn{\Lambda = \sum_h (1 - w_h / W)^2 / (n_h - 1)}{
#' Lambda = sum_h (1 - w_h / W)^2 / (n_h - 1)}, is
#' \deqn{F_W = \frac{\sum_h w_h (\bar x_h - \tilde x)^2 / (k - 1)}{1 + 2
#'   (k - 2) \Lambda / (k^2 - 1)}}{F_W = [sum_h w_h (xbar_h - xtilde)^2 /
#'   (k - 1)] / [1 + 2 (k - 2) Lambda / (k^2 - 1)]}
#' on \eqn{k - 1} and \eqn{(k^2 - 1) / (3 \Lambda)}{(k^2 - 1) / (3
#' Lambda)} degrees of freedom, as [stats::oneway.test()] gives it.
#'
#' @section Setting and notation:
#' Cases \eqn{i}{i} with score \eqn{x_i}{x_i} in groups \eqn{h = 1,
#' \dots, k}{h = 1, ..., k}; the symbols are those above, and
#' \eqn{t_{n-k}}{t_(n - k)} is the \eqn{(1 + \mathrm{conf}) / 2}{(1 +
#' conf) / 2} quantile of Student's t on \eqn{n - k}{n - k} degrees of
#' freedom; `se` is \eqn{s_p \sqrt{1/n_h + 1/n_r}}{s_p sqrt(1/n_h +
#' 1/n_r)}.
#'
#' @section Algorithm:
#' Group counts, means, medians and standard deviations (divisor \eqn{n_h
#' - 1}{n_h - 1}); the pooled variance and the gaps; the one-way analysis
#' of variance \eqn{F = [\sum_h n_h (\bar x_h - \bar x)^2 / (k - 1)] /
#' s_p^2}{F = [sum_h n_h (xbar_h - xbar)^2 / (k - 1)] / s_p^2} on \eqn{k
#' - 1}{k - 1} and \eqn{n - k}{n - k} degrees of freedom; Welch's
#' statistic as above. Closed forms.
#'
#' @section Assumptions:
#' The analysis of variance and the gaps' intervals assume independent
#' cases with normal scores of equal variance in every group (the
#' intervals are robust to non-normality in large groups, not to unequal
#' variances with unequal sizes); Welch's test drops the equal variance.
#' Scores bounded in \[0, 1\] and skewed make the normal reference rough in
#' small groups.
#'
#' A gap in mean scores is not by itself a sign of bias: a score built to
#' predict an outcome differs between groups whose rates of that outcome
#' differ. Read it with [calaud()], which compares the scores with what was
#' recorded, or [fair()], which compares them with outcomes case by case.
#'
#' Run on the cases with y = 1 (or y = 0) only, the gaps in mean score measure
#' balance for the positive (negative) class, a relaxation of separation
#' (Barocas, Hardt and Narayanan 2023, Table 3.5).
#'
#' @param score The scores: finite numbers, one per case.
#'   A `clpre` list from [clprep()] is taken too: its elements fill the
#'   arguments by name.
#' @param group The group of each case: labels.
#' @param ref The reference group: `NULL` for the group with the lowest mean
#'   (the first on ties), its label, or its position from 1.
#' @inheritParams fair
#' @return A list: `tab`, a data frame with one row per group: `group`, `n`,
#'   `mean`, `median`, `sd` (`NaN` for one case), `gap`, `se`, `lo` and `hi`
#'   (`NaN` for the reference); `anova` and `welch`, named vectors `f`,
#'   `df1`, `df2` and `p`; `spread` (the largest mean minus the smallest);
#'   `ref`.
#' @seealso [calaud()], [fair()], [stats::oneway.test()].
#' @references Welch, B. L. (1951). On the comparison of several mean
#'   values: an alternative approach. *Biometrika*, 38(3-4), 330-336.
#'   \doi{10.1093/biomet/38.3-4.330}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' g <- rep(c("x", "y", "z"), c(40, 40, 20))
#' s <- rnorm(100, c(x = 0, y = 0.5, z = 1)[g])
#' scrdsp(s, g)
#' @export
scrdsp <- function(score, group = NULL, ref = NULL, conf = 0.95) {
  if (inherits(score, "clpre")) {
    return(.prep(scrdsp, score, match.call(), parent.frame()))
  }
  .Call(C_clab_r_scrdsp, score, group, ref, conf)
}
