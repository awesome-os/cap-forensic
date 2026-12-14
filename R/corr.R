#' Incapacitation: crime rate, share prevented and the marginal year
#'
#' An offender commits crimes at rate `lam` a year while free, and each crime
#' leads to a custodial sentence of `s` years with probability `q`. Over a
#' career the crime rate is `lam / (1 + lam q s)`: the share of offending
#' prevented, `lam q s / (1 + lam q s)`, never reaches 1, longer or surer
#' sentences lower the rate, and one more year of sentence prevents
#' `lam^2 q / ((1 + lam q s) (1 + lam q (s + 1)))` crimes a year, less
#' for each year added. A sentence uniform across offenders prevents a larger
#' share of the offending of those with the higher rate. The model holds
#' the rate fixed over the career and replaces nobody; see [incapr()] for
#' both. See `proof("incap")`.
#'
#' @section Setting and notation:
#' With \eqn{\lambda}{lambda} = `lam`, \eqn{q} = `q` and \eqn{s} = `s`:
#' \deqn{\mathrm{rate} = \frac{\lambda}{1 + \lambda q s}, \qquad
#'   \mathrm{prev} = \frac{\lambda q s}{1 + \lambda q s}, \qquad
#'   \mathrm{marg} = \frac{\lambda^2 q}{(1 + \lambda q s)(1 + \lambda q
#'   (s + 1))},}{rate = lam / (1 + lam q s), prev = lam q s / (1 + lam q
#'   s), marg = lam^2 q / ((1 + lam q s)(1 + lam q (s + 1))),}
#' `marg` being the fall in `rate` from \eqn{s} to \eqn{s + 1}. With
#' shares \eqn{\pi_g}{pi_g}, the `all` row holds \eqn{\sum_g \pi_g
#' \lambda_g}{sum pi_g lam_g}, \eqn{\sum_g \pi_g \mathrm{rate}_g}{sum
#' pi_g rate_g} and one minus their ratio. The rates are those of a
#' model with assumed inputs; the result is a projection, not a measured
#' effect of sentencing.
#'
#' @section Algorithm:
#' Closed forms per group (arguments recycled and matched by name), then
#' the weighted row. No iteration.
#'
#' @section Assumptions:
#' The Avi-Itzhak and Shinnar model: crimes a Poisson process of constant
#' rate \eqn{\lambda}{lambda} while free, each leading to custody with
#' probability \eqn{q}{q} independently, a fixed sentence \eqn{s}{s}, no
#' offending in custody, no career end, no replacement and no deterrent or
#' criminogenic effect of the sentence. Each departure (desistance,
#' replacement) lowers the crimes prevented below these values.
#'
#' @param lam Offending rates while free (crimes a year): positive numbers,
#'   one per group, as a numeric vector, a 1-d table, a list of single
#'   numbers or a one-row data frame.
#' @param q The chance a crime leads to a custodial sentence: numbers in the
#'   interval from 0 (excluded) to 1, recycled to the length of `lam`; one
#'   per group, in the forms of `lam` and matched to it by name when both are
#'   named (unnamed, by position: only names protect against a mismatch).
#' @param s Sentence lengths in years: non-negative numbers, recycled; one
#'   per group, in the forms of `lam`, matched by name.
#' @param share `NULL` (no `all` row), or one non-negative population
#'   share per group, summing to 1, in the forms of `lam`, matched by
#'   name.
#' @return A data frame with one row per group: `group`, `lam`, `q`, `s`,
#'   `rate` (the long-run crime rate), `prev` (the share prevented) and
#'   `marg` (the crimes a year one more year of sentence prevents). With
#'   `share`, a last row `all` holds the weighted free rate in `lam`, the
#'   weighted rate in `rate` and the share of all offending prevented in
#'   `prev` (`q`, `s` and `marg` are `NA` there).
#' @references Avi-Itzhak, B. and Shinnar, R. (1973). Quantitative models in
#'   crime control. *Journal of Criminal Justice*, 1(3), 185-217.
#'   \doi{10.1016/0047-2352(73)90061-5}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' incap(lam = c(low = 2, high = 10), q = 0.1, s = 1, share = c(0.8, 0.2))
#' @export
incap <- function(lam, q, s, share = NULL) {
  .Call(C_clab_r_incap, lam, q, s, share)
}

#' Incapacitation under desistance and replacement
#'
#' Crimes prevented by a sentence of `s` periods served from career age
#' `t0`, when the offending rate falls with career age and a share `r` of
#' the crimes prevented is committed by someone else instead. The count is
#' at most `s` times the rate at the start of the sentence and at least `s`
#' times the rate at its end; the same sentence served one period later
#' prevents no more; and, net of replacement, the estimate from the rate at
#' the start is still an upper bound. The usual constant-rate estimate
#' therefore overstates what a sentence buys under both assumptions. See
#' `proof("incapr")`.
#'
#' @section Setting and notation:
#' With \eqn{\lambda_t}{lambda_t} the rate at career age \eqn{t} (`lam[t + 1]`),
#' \deqn{\mathrm{prev} = \sum_{j=0}^{s-1} \lambda_{t_0 + j}, \qquad
#'   \mathrm{net} = (1 - r)\, \mathrm{prev}, \qquad s \lambda_{t_0 + s}
#'   \le \mathrm{prev} \le s \lambda_{t_0},}{prev = sum_(j = 0)^(s - 1)
#'   lam_(t0 + j), net = (1 - r) prev, s lam_(t0 + s) <= prev <= s
#'   lam_t0,}
#' and `later` is the same sum from \eqn{t_0 + 1}{t0 + 1}.
#'
#' @section Algorithm:
#' Sums of the given rates; the non-increase of `lam` is checked, since
#' the bounds rest on it. No iteration.
#'
#' @section Assumptions:
#' The rates by career age are those of the person sentenced had he been
#' free (no effect of the sentence on later offending), offending in
#' custody is 0, and a fixed share \eqn{r}{r} of the prevented crimes is
#' replaced.
#'
#' @param lam Offending rates by career age, `lam[1]` at age 0: non-negative
#'   numbers that never increase.
#' @param t0 The career age at which the sentence starts: a whole number
#'   from 0, with `t0 + s` at most `length(lam) - 1`.
#' @param s The sentence in periods: a whole number from 1.
#' @param r The replacement share: one number from 0 to 1. Default `0`.
#' @return A named numeric vector: `prev` (crimes prevented), `net` (net of
#'   replacement), `upper` (`s * lam` at age `t0`), `lower` (`s * lam` at age
#'   `t0 + s`) and `later` (crimes prevented by the same sentence from age
#'   `t0 + 1`).
#' @references Shinnar, S. and Shinnar, R. (1975). The effects of the
#'   criminal justice system on the control of crime: a quantitative
#'   approach. *Law and Society Review*, 9(4), 581-611.
#'   \doi{10.2307/3053340}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' incapr(lam = c(12, 10, 8, 6, 5, 4, 3, 2, 2, 1), t0 = 2, s = 3, r = 0.25)
#' @export
incapr <- function(lam, t0, s, r = 0) {
  .Call(C_clab_r_incapr, lam, t0, s, r)
}

#' Evaluating a release rule from the released alone
#'
#' Failures (a missed court date, a new arrest) are seen only for the
#' defendants a judge released. A proposed rule that releases only people
#' the judge released is scored exactly from their outcomes; one that
#' releases people the judge detained has a failure rate known only up to
#' the worst and best cases for them, an interval whose width is the share
#' of the rule's releases the judge detained. Both ends can occur. The
#' naive score on the rule's observed releases alone always lies inside the
#' interval, but reports one point of it as if it were known. See
#' `proof("sellab")`.
#'
#' @section Setting and notation:
#' With weights \eqn{w_i}, \eqn{R} the rule's releases, \eqn{J} the
#' judge's, \eqn{W_R = \sum_{i \in R} w_i}{W_R = sum over R of w_i} and
#' \eqn{F = \sum_{i \in R \cap J} w_i y_i}{F = sum over R and J of w_i
#' y_i}, the rule's failure rate lies in
#' \deqn{\Big[\frac{F}{W_R},\ \frac{F + \sum_{i \in R \setminus J}
#'   w_i}{W_R}\Big],}{[F / W_R, (F + sum over R not J of w_i) / W_R],}
#' the lower end if every unobserved release would succeed and the upper
#' if every one would fail.
#'
#' Rules that release different shares of the defendants are compared per
#' defendant heard, not per release (Kleinberg et al. 2018, section IV.C):
#' with `per = "all"` and \eqn{W = \sum_i w_i}{W = sum of w_i},
#' `lower`, `upper` and `width` are \eqn{F / W}, \eqn{(F + \sum_{i \in R
#' \setminus J} w_i) / W}{(F + sum over R not J of w_i) / W} and their
#' difference, and `obs` is the judge's failures over \eqn{W}; `unobs`
#' and `naive` stay as they are. Each bound is the per-release one times
#' \eqn{W_R / W}{W_R / W}, so the interval says the same thing in other
#' units.
#'
#' `upper` is the worst case of Kleinberg et al. (2018, sec. IV.C), in which
#' everyone the judge detained would fail. They narrow it by imputing, for the
#' detained up to the release rate of the most lenient judge in the cell, the
#' failure rate of comparable released defendants, and a multiple
#' \eqn{\alpha}{alpha} of it (at most 1) beyond.
#'
#' Barocas, Hardt and Narayanan (2023, ch. 7) set out the selective labels
#' problem: error rates measured only on those who received the favourable
#' decision suffer from selection bias, and the way around it, an experiment, is
#' row 9 of their Table 7.1.
#'
#' @section Algorithm:
#' Weighted sums over \eqn{R \cap J}{R and J} and \eqn{R \setminus J}{R
#' not J}; closed forms. `naive` is \eqn{F / \sum_{i \in R \cap J}
#' w_i}{F / sum over R and J of w_i}.
#'
#' @section Assumptions:
#' None about the detained beyond their outcome being 0 or 1: the bounds
#' are sharp under that alone. Narrower bounds need assumptions (that the
#' judge's detained resemble released defendants with the same
#' observables, or a bound on their failure rate), which are not made.
#'
#' @param y Failures: 1 or 0 for each released defendant; values for
#'   detained defendants are ignored and may be `NA`.
#' @param rel Released by the judge: `TRUE` or `FALSE` for each defendant.
#'   When `y`, `rel`, `rule` (and `w`) are all named with unique names, they
#'   are matched by name; otherwise by position.
#' @param rule Released by the rule: `TRUE` or `FALSE`, same length.
#' @param w `NULL` for equal weights, or one non-negative weight per
#'   defendant.
#' @param per `"released"` (the default), the rates per release, or
#'   `"all"`, per defendant heard.
#' @return A named numeric vector: `obs` (the failure rate among the judge's
#'   releases), `unobs` (the share of the rule's releases the judge
#'   detained), `lower` and `upper` (the bounds on the rule's failure rate),
#'   `width` (`upper - lower`, equal to `unobs`) and `naive` (the failure
#'   rate on the rule's releases that were observed; `NaN` when none were).
#' @references Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2017). The selective labels problem: evaluating
#'   algorithmic predictions in the presence of unobservables. *Proceedings of
#'   the 23rd ACM SIGKDD International Conference on Knowledge Discovery and
#'   Data Mining*, 275-284. \doi{10.1145/3097983.3098066}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' risk <- runif(500)
#' y <- rbinom(500, 1, risk)
#' sellab(y, rel = risk < 0.7, rule = risk < 0.8)
#' # per defendant heard
#' sellab(y, rel = risk < 0.7, rule = risk < 0.8, per = "all")
#' @export
sellab <- function(y, rel, rule, w = NULL, per = c("released", "all")) {
  per <- .ckmarg("per", "sellab")
  .Call(C_clab_r_sellab, y, rel, rule, w, per == "all")
}

#' Mean time in custody from completed and current stays
#'
#' The mean length of stay of the people released (or of the cases
#' disposed) leaves out everyone still inside. Their elapsed time is a
#' lower bound on their stay, so the mean over everyone admitted is at
#' least `lower`, the mean of the completed stays and the elapsed times
#' together; the released-only mean falls short of it by
#' `m / (n + m)` times the excess of the mean elapsed time over the
#' released mean, and understates the truth for certain when that excess is
#' positive. No upper bound exists without a cap on how long the current
#' stays will last. See `proof("losbnd")`.
#'
#' @section Setting and notation:
#' With \eqn{n} completed stays \eqn{t_i} and \eqn{m} open stays of
#' elapsed time \eqn{a_j},
#' \deqn{\mathrm{lower} = \frac{\sum_i t_i + \sum_j a_j}{n + m}, \qquad
#'   \mathrm{bias} = \frac{m}{n + m} (\bar a - \bar t).}{lower = (sum t +
#'   sum a) / (n + m), bias = m / (n + m) (abar - tbar).}
#'
#' @section Algorithm:
#' Means and the two closed forms. No iteration.
#'
#' @section Assumptions:
#' The completed and open stays are all the stays of one admission cohort
#' (or a census of a period's admissions); an open stay will last at least
#' its elapsed time. Stays begun before the observation window and ended
#' within it (left truncation) are not accounted for.
#'
#' @param done Completed stays: non-negative numbers.
#' @param open Elapsed time of the stays still open: non-negative numbers.
#' @return A named numeric vector: `mean` (of the completed stays), `age`
#'   (the mean elapsed time of the open ones), `lower` (the lower bound on
#'   the mean over all) and `bias` (`lower - mean`, the least by which the
#'   completed mean understates when it is positive).
#' @references Manski, C. F. (2003). *Partial Identification of Probability
#'   Distributions*. New York: Springer. \doi{10.1007/b97478}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' losbnd(done = c(30, 45, 60, 90, 120), open = c(100, 150, 200))
#' @export
losbnd <- function(done, open) {
  .Call(C_clab_r_losbnd, done, open)
}

#' Bounds on a sentence's effect without assumptions
#'
#' Each person receives one of two sentences and shows the outcome (say,
#' reconviction) under that one only. With no assumption about who receives
#' which, the chance of the outcome under a sentence is known only up to an
#' interval whose width is the share who received the other sentence, and
#' the effect of one sentence against the other lies in an interval of
#' width exactly 1 that always contains 0: observational data alone cannot
#' even sign it. See `proof("sntbnd")`.
#'
#' @section Setting and notation:
#' With \eqn{P(z = k)} the weighted share given sentence \eqn{k} and
#' \eqn{p_k} the observed rate among them, the outcome rate under
#' sentence \eqn{k} for everyone lies in
#' \deqn{[p_k P(z = k),\ p_k P(z = k) + 1 - P(z = k)]}{[p_k P(z = k), p_k
#'   P(z = k) + 1 - P(z = k)]}
#' (Manski and Nagin 1998), and the effect, treatment minus comparison,
#' in the difference of the two intervals, of width 1.
#'
#' @section Algorithm:
#' Weighted shares and rates per sentence, the two intervals, and the
#' effect interval \eqn{[L_1 - U_0, U_1 - L_0]}{[L1 - U0, U1 - L0]}. Closed
#' forms.
#'
#' @section Assumptions:
#' Only that the outcome is binary: the bounds are the worst-case
#' (no-assumption) bounds of Manski. Narrower bounds need assumptions on
#' selection into sentences (monotone treatment response or selection, an
#' instrument), which are not made here.
#'
#' @param y Outcomes: 0 or 1 for each person.
#' @param z Sentences: a vector with exactly two distinct values, same
#'   length: character, numbers, logical or a factor (its labels; level order
#'   and whether it is ordered are ignored), not dates nor a labelled vector
#'   of codes. When `y`, `z` (and `w`) are all named with unique names, they
#'   are matched by name.
#' @param treat The value of `z` taken as the treatment, matched exactly.
#'   `NULL` is allowed only where the treatment is explicit in `z`: `TRUE`
#'   for a logical `z`, `1` for a `z` of 0 and 1; otherwise it must be given,
#'   since a treatment chosen by sorting the values would be arbitrary.
#' @param w `NULL` for equal weights, or one non-negative weight per person
#'   with a positive total.
#' @return A data frame with three rows, the comparison sentence, the
#'   treatment and `effect` (treatment minus comparison): `term`, `share`
#'   (the weighted share sentenced; `NA` for the effect), `lower`, `upper`
#'   and `observed` (the observed rate under each sentence and their
#'   difference).
#' @references Manski, C. F. and Nagin, D. S. (1998). Bounding disagreements
#'   about treatment effects: a case study of sentencing and recidivism.
#'   *Sociological Methodology*, 28(1), 99-137.
#'   \doi{10.1111/0081-1750.00043}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' z <- sample(c("community", "custody"), 500, TRUE, c(0.6, 0.4))
#' y <- rbinom(500, 1, ifelse(z == "custody", 0.55, 0.35))
#' sntbnd(y, z, treat = "custody")
#' @export
sntbnd <- function(y, z, treat = NULL, w = NULL) {
  .Call(C_clab_r_sntbnd, y, z, treat, w)
}

#' Period-two hazards after selective depletion
#'
#' A share `s` of a cohort is at high risk of reconviction, `h` a period,
#' and the rest at low risk, `l`. If a programme changes who survives the
#' first period without reconviction, the period-two hazard among the
#' survivors is a weighted average of `h` and `l` with weight the share of
#' high-risk survivors, and it rises with that share. An arm that keeps
#' more of its high-risk people out of reconviction in period one therefore
#' shows the higher period-two hazard even if it has no effect on anyone in
#' period two: a period-by-period hazard ratio is not a causal contrast; a
#' risk difference at a fixed follow-up is. See `proof("hzdsel")`.
#'
#' @section Setting and notation:
#' With \eqn{a_k} and \eqn{b_k} the period-one survival of the high- and
#' low-risk types in arm \eqn{k}, the high-risk share among the survivors
#' and the period-two hazard are
#' \deqn{\sigma_k = \frac{s a_k}{s a_k + (1 - s) b_k}, \qquad \eta_k =
#'   \sigma_k h + (1 - \sigma_k) l,}{share_k = s a_k / (s a_k + (1 - s)
#'   b_k), haz_k = share_k h + (1 - share_k) l,}
#' and `ratio` is \eqn{\eta_1 / \eta_0}{haz1 / haz0}.
#'
#' @section Algorithm:
#' Closed forms for the two arms. No iteration.
#'
#' @section Assumptions:
#' Two latent types with constant hazards \eqn{h}{h} and \eqn{l}{l} in
#' period two, the same in both arms (no effect of the programme in period
#' two), and a common starting share \eqn{s}{s} (randomised arms). The
#' result illustrates the selection; it is not an estimator.
#'
#' @param s The high-risk share at the start, strictly between 0 and 1.
#' @param h The period hazard of the high-risk type: at most 1.
#' @param l The period hazard of the low-risk type: from 0, below `h`.
#' @param surh Period-one survival of the high-risk type in the control and
#'   treated arms: two numbers above 0 and at most 1, the control arm first,
#'   or named `control` and `treated` in either order (with `surl` named
#'   too). A list of single numbers or a one-row data frame is accepted.
#' @param surl Period-one survival of the low-risk type, the same way;
#'   named inputs are matched to `surh` by name.
#' @return A named numeric vector: `share0`, `share1` (the high-risk share
#'   among the survivors of each arm), `haz0`, `haz1` (the period-two hazard
#'   in each arm) and `ratio` (`haz1 / haz0`).
#' @references Hernan, M. A. (2010). The hazards of hazard ratios.
#'   *Epidemiology*, 21(1), 13-15. \doi{10.1097/EDE.0b013e3181c1ea43}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' hzdsel(s = 0.5, h = 0.5, l = 0.1, surh = c(0.5, 0.8), surl = c(0.9, 0.9))
#' @export
hzdsel <- function(s, h, l, surh, surl) {
  .Call(C_clab_r_hzdsel, s, h, l, surh, surl)
}
