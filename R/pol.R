#' Clearance-rate decomposition and Simpson's paradox
#'
#' Splits the change in an aggregate clearance rate between two periods,
#' areas or services (A and B) into a rate effect, from each offence type
#' clearing more or less, and a mix effect, from the workload moving between
#' types that clear at different rates (Kitagawa's decomposition). The two
#' always add up to the change. When every type clears better in B and the
#' aggregate still falls, the fall is all mix: Simpson's paradox, and the
#' reason an aggregate clearance rate cannot be read as performance without
#' the split by type. See `proof("clrsmp")`.
#'
#' With \eqn{r_{Ak}}{r_Ak} and \eqn{r_{Bk}}{r_Bk} the clearance rates of
#' type \eqn{k} (cleared over recorded), \eqn{w_{Ak}}{w_Ak} and
#' \eqn{w_{Bk}}{w_Bk} its shares of the recorded workload, \eqn{R_A} and
#' \eqn{R_B} the aggregate rates and \eqn{\bar R = (R_A + R_B) / 2}{Rbar =
#' (R_A + R_B) / 2}, \deqn{\mathrm{rateeff}_k = \frac{w_{Ak} + w_{Bk}}{2}
#' (r_{Bk} - r_{Ak}), \quad \mathrm{mixeff}_k = \Big(\frac{r_{Ak} +
#' r_{Bk}}{2} - \bar R\Big) (w_{Bk} - w_{Ak}),}{
#' rateeff_k = (w_Ak + w_Bk) / 2 (r_Bk - r_Ak),
#' mixeff_k = ((r_Ak + r_Bk) / 2 - Rbar) (w_Bk - w_Ak),}
#' and \eqn{R_B - R_A = \sum_k \mathrm{rateeff}_k + \sum_k
#' \mathrm{mixeff}_k}{R_B - R_A = sum_k rateeff_k + sum_k mixeff_k}
#' exactly. Each part's mix term is measured from the mean of the two
#' aggregate rates, so a part's term is negative when work moved toward a
#' part that clears below average; the centre changes how the mix effect
#' is shared among the parts, never its total (the shares sum to 1 in
#' each period). `rateeff` and `mixeff` are Kitagawa's split with
#' midpoint weights, not the natural direct and indirect effects of a
#' causal model: for those, see [medpth()].
#'
#' \strong{Notation and algorithm.} Types \eqn{k = 1, \dots, K}{k = 1,
#' ..., K} with cleared counts \eqn{c_{Ak}}{c_Ak}, \eqn{c_{Bk}}{c_Bk} and
#' recorded counts \eqn{n_{Ak}}{n_Ak}, \eqn{n_{Bk}}{n_Bk}: \eqn{r_{Ak} =
#' c_{Ak} / n_{Ak}}{r_Ak = c_Ak / n_Ak}, \eqn{w_{Ak} = n_{Ak} / \sum_l
#' n_{Al}}{w_Ak = n_Ak / sum_l n_Al}, \eqn{R_A = \sum_k c_{Ak} / \sum_k
#' n_{Ak} = \sum_k w_{Ak} r_{Ak}}{R_A = sum_k c_Ak / sum_k n_Ak = sum_k
#' w_Ak r_Ak}, likewise for B. `up` and `down` count the types with
#' \eqn{r_{Bk} > r_{Ak}}{r_Bk > r_Ak} and \eqn{r_{Bk} < r_{Ak}}{r_Bk <
#' r_Ak}. Closed form, one pass; nothing is estimated, so the parts carry
#' no sampling error. The split assumes the same types in both periods;
#' a type absent from one cannot enter.
#'
#' A clearance rate counts what the police recorded as cleared; a rise
#' can come from changes in recording or charging practice as well as
#' from more cases solved.
#'
#' Errors: a cleared count below 0 or a recorded count not above 0,
#' inputs that do not match by name or length.
#'
#' With the 1973 Berkeley admissions of Barocas, Hardt and Narayanan (2023,
#' Table 5.1) (men as A, women as B, departments as types, admissions as
#' clearances) it gives aggregate rates 0.4365 and 0.3033, a positive rate
#' effect and `simpson = 1`.
#'
#' @param clra Offences cleared in A, by type: non-negative numbers, as a
#'   numeric vector, a 1-d table, a list of single numbers or a one-row data
#'   frame.
#' @param reca Offences recorded in A, by type: positive numbers, in the
#'   forms of `clra`; named inputs are matched to `clra` by name, unnamed ones
#'   by position (only names protect against a mismatch).
#' @param clrb Offences cleared in B, by type: non-negative numbers, in the
#'   forms of `clra`, matched by name.
#' @param recb Offences recorded in B, by type: positive numbers, in the
#'   forms of `clra`, matched by name.
#' @return A list. `parts`, a data frame with one row per type, in the order
#'   of `clra`: `part`,
#'   `ratea`, `rateb` (clearance rates), `sharea`, `shareb` (shares of the
#'   recorded workload), `rateeff` and `mixeff`. `total`, a named numeric
#'   vector: `ratea`, `rateb` (aggregate rates), `change`, `rateeff`,
#'   `mixeff` (with `change = rateeff + mixeff`), `up` and `down` (types
#'   whose rate rose or fell) and `simpson`: 2 when every type moved one way
#'   and the aggregate the other, 1 when the aggregate change and the rate
#'   effect differ in sign, 0 otherwise.
#' @references Kitagawa, E. M. (1955). Components of a difference between
#'   two rates. *Journal of the American Statistical Association*, 50(272),
#'   1168-1194. \doi{10.1080/01621459.1955.10501299}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # both types clear better in B, yet the aggregate falls
#' clrsmp(clra = c(minor = 90, serious = 20), reca = c(100, 50),
#'        clrb = c(19, 60), recb = c(20, 140))
#' @export
clrsmp <- function(clra, reca, clrb, recb) {
  .Call(C_clab_r_clrsmp, clra, reca, clrb, recb)
}

#' Rates and disparities when exposure is measured by a proxy
#'
#' Recorded counts (stops, searches, uses of force) are rates per unit of
#' exposure to police, and exposure is seldom observed. If each group's true
#' exposure lies within a factor `gamma` of an observed proxy (residents,
#' drivers on the road, calls for service), each group's true rate lies
#' within a factor `gamma` of its proxy rate, and the ratio of two groups'
#' true rates within a factor `gamma^2` of the proxy ratio. The direction of
#' a disparity is settled only when the proxy ratio lies outside that band.
#' With \eqn{y_g} the count and \eqn{m_g} the proxy of group \eqn{g}, and
#' \eqn{\gamma}{gamma} = `gamma`, \deqn{\frac{y_g}{\gamma m_g} \le
#' \mathrm{rate}_g \le \frac{\gamma\, y_g}{m_g}, \qquad
#' \frac{\rho_g}{\gamma^2} \le \mathrm{ratio}_g \le \gamma^2 \rho_g,
#' \quad \rho_g = \frac{y_g / m_g}{y_{ref} / m_{ref}},}{
#' y_g / (gamma m_g) <= rate_g <= gamma y_g / m_g,
#' rho_g / gamma^2 <= ratio_g <= gamma^2 rho_g, rho_g = (y_g / m_g) /
#' (y_ref / m_ref),}
#' and `sign` is 1 when \eqn{\rho_g / \gamma^2 > 1}{rho_g / gamma^2 > 1},
#' -1 when \eqn{\gamma^2 \rho_g < 1}{gamma^2 rho_g < 1}. See
#' `proof("expbnd")`. The counts are taken as exact; the bound says
#' nothing about whether the recorded encounters themselves were selected
#' by bias, the point of Knox, Lowe and Mummolo (2020).
#'
#' Notation: groups \eqn{g} with counts \eqn{y_g}, proxies \eqn{m_g} and
#' unknown true exposures \eqn{e_g} with \eqn{m_g / \gamma \le e_g \le
#' \gamma m_g}{m_g / gamma <= e_g <= gamma m_g} (the assumption, one
#' \eqn{\gamma}{gamma} for all groups); \eqn{\mathrm{rate}_g = y_g /
#' e_g}{rate_g = y_g / e_g}. The bounds are closed forms (the extremes of
#' a ratio of monotone terms), sharp, and computed in one pass.
#'
#' Errors: a count or proxy not above 0, `gamma` below 1, a `ref` that
#' names no group, inputs that do not match.
#'
#' @param y Recorded counts by group: positive numbers, as a numeric vector,
#'   a 1-d table, a list of single numbers or a one-row data frame.
#' @param m The exposure proxy by group: positive numbers, in the forms of
#'   `y`; named inputs are matched to `y` by name, unnamed ones by position
#'   (only names protect against a mismatch).
#' @param ref The reference group, by name (matched exactly, case included;
#'   a factor by its label) or by position in `y` as given. Default 1.
#' @param gamma The factor within which true exposure lies around the
#'   proxy: one number, at least 1.
#' @return A data frame with one row per group, in the order of `y`:
#'   `group`, `ref` (`TRUE` for the reference group), `rate` (`y / m`),
#'   `lo` and `hi` (the bounds on the true rate), `ratio` (the proxy rate
#'   against the reference group), `rlo` and `rhi` (the bounds on the true
#'   ratio; every end is reached by some admissible exposure), and `sign`: 1
#'   when the true ratio exceeds 1 for every admissible exposure, -1 when it
#'   is below 1 for every one, 0 when the data leave it open.
#' @references Knox, D., Lowe, W. and Mummolo, J. (2020). Administrative
#'   records mask racially biased policing. *American Political Science
#'   Review*, 114(3), 619-637. \doi{10.1017/S0003055420000039}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' expbnd(y = c(white = 100, black = 300), m = c(1000, 1000), gamma = 1.5)
#' @export
expbnd <- function(y, m, gamma, ref = 1) {
  .Call(C_clab_r_expbnd, y, m, gamma, ref)
}

#' Risk difference when group membership is misrecorded
#'
#' When the group a person is recorded in (an officer's perception of race,
#' say) differs at random from the true one, with the same error rates
#' whatever the outcome, the measured groups are mixtures of the true ones.
#' With \eqn{p} the true share in group 1 and \eqn{d_1 = p\,\mathrm{se} +
#' (1 - p)(1 - \mathrm{sp})}{d1 = p se + (1 - p)(1 - sp)} and \eqn{d_0 =
#' 1 - d_1}{d0 = 1 - d1} the shares recorded in each group, the measured
#' risk difference is the true one times a factor, \deqn{m_1 - m_0 =
#' (r_1 - r_0) \frac{(\mathrm{se} + \mathrm{sp} - 1)\, p (1 - p)}{d_1
#' d_0},}{m1 - m0 = (r1 - r0) (se + sp - 1) p (1 - p) / (d1 d0),} with
#' \eqn{m_1 = (p\,\mathrm{se}\, r_1 + (1 - p)(1 - \mathrm{sp})\, r_0) /
#' d_1}{m1 = (p se r1 + (1 - p)(1 - sp) r0) / d1} the risk among those
#' recorded in group 1, and \eqn{m_0} likewise. For any sensitivity and
#' specificity it is never
#' larger in size than the true difference, so a disparity in recorded data
#' understates the true one; with `se + sp >= 1` it never has the opposite
#' sign, while with `se + sp < 1` a difference other than 0 has it. See
#' `proof("misrd")`. The result assumes the error rates are the same
#' whatever the outcome; when officers' perception depends on the
#' encounter (a stop that ends in a search), the bias can go either way.
#'
#' Notation: \eqn{G \in \{0, 1\}}{G in {0, 1}} the true group,
#' \eqn{\tilde G}{G~} the recorded one, \eqn{Y} the outcome; \eqn{p = P(G
#' = 1)}{p = P(G = 1)}, \eqn{r_g = P(Y = 1 \mid G = g)}{r_g = P(Y = 1 | G
#' = g)}, \eqn{\mathrm{se} = P(\tilde G = 1 \mid G = 1)}{se = P(G~ = 1 |
#' G = 1)}, \eqn{\mathrm{sp} = P(\tilde G = 0 \mid G = 0)}{sp = P(G~ = 0
#' | G = 0)}, and \eqn{m_g = P(Y = 1 \mid \tilde G = g)}{m_g = P(Y = 1 |
#' G~ = g)}, with \eqn{m_0 = (p (1 - \mathrm{se}) r_1 + (1 - p)
#' \mathrm{sp}\, r_0) / d_0}{m0 = (p (1 - se) r1 + (1 - p) sp r0) / d0}.
#' The assumption is nondifferential misclassification: \eqn{\tilde G}{G~}
#' independent of \eqn{Y} given \eqn{G}. Closed form; `factor` is `NaN`
#' when `true` is 0.
#'
#' Errors: a risk, `se` or `sp` outside 0 to 1, `prev` not strictly
#' between 0 and 1, rates that leave a recorded group empty.
#'
#' @param r1 The true risk in group 1: one number from 0 to 1.
#' @param r0 The true risk in group 0: one number from 0 to 1.
#' @param prev The true share in group 1, strictly between 0 and 1.
#' @param se Sensitivity: the chance a member of group 1 is recorded in
#'   group 1, from 0 to 1.
#' @param sp Specificity: the chance a member of group 0 is recorded in
#'   group 0, from 0 to 1.
#' @return A named numeric vector: `true` (`r1 - r0`), `measured` (the
#'   difference between the recorded groups), `factor` (`measured / true`
#'   whenever `true` is not 0), `d1` and `d0`.
#' @references Bross, I. (1954). Misclassification in 2 x 2 tables.
#'   *Biometrics*, 10(4), 478-486. \doi{10.2307/3001619}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' misrd(r1 = 0.3, r0 = 0.1, prev = 0.4, se = 0.8, sp = 0.9)
#' @export
misrd <- function(r1, r0, prev, se, sp) {
  .Call(C_clab_r_misrd, r1, r0, prev, se, sp)
}

#' Regression to the mean at selected hot spots
#'
#' Places chosen because their count in a first period exceeds a cut show a
#' fall in the next period even with no treatment and no trend: if the two
#' periods are exchangeable, the selected places' mean change is never
#' positive, and places chosen for being low never fall on average. This
#' reports the change at the selected places next to the same statistic on
#' the data together with its period-swapped copy, which is exchangeable by
#' construction and so never positive; the excess of the first over the
#' second is the part of the fall that selection alone does not explain. A
#' treatment effect needs a control group selected the same way. See
#' `proof("rtmhs")`. With \eqn{w_i} the weights, \eqn{\delta_i = x_{2i} -
#' x_{1i}}{delta_i = x2_i - x1_i} and \eqn{c} the cut,
#' \deqn{\mathrm{change} = \frac{\sum_{x_{1i} > c} w_i \delta_i}{\sum_{x_{1i}
#' > c} w_i}, \quad \mathrm{sym} = \frac{\sum_{x_{1i} > c} w_i \delta_i -
#' \sum_{x_{2i} > c} w_i \delta_i}{\sum_{x_{1i} > c} w_i + \sum_{x_{2i} > c}
#' w_i},}{
#' change = sum_(x1_i > c) w_i delta_i / sum_(x1_i > c) w_i,
#' sym = (sum_(x1_i > c) w_i delta_i - sum_(x2_i > c) w_i delta_i) /
#'       (sum_(x1_i > c) w_i + sum_(x2_i > c) w_i),}
#' the second the selection on the first period applied to the data and
#' its swapped copy together; `low` and `lowsym` are the same with
#' \eqn{x < c}. Places exactly at the cut are in neither group.
#'
#' Notation: places \eqn{i} with counts \eqn{x_{1i}}{x1_i},
#' \eqn{x_{2i}}{x2_i} and weights \eqn{w_i} (1 without `w`); `nsel`
#' \eqn{= \sum_{x_{1i} > c} w_i}{= sum_(x1_i > c) w_i}, `mirror` \eqn{=
#' \sum_{x_{2i} > c} w_i (x_{1i} - x_{2i}) / \sum_{x_{2i} > c} w_i}{=
#' sum_(x2_i > c) w_i (x1_i - x2_i) / sum_(x2_i > c) w_i}, `excess` \eqn{=}
#' `change` \eqn{-} `sym`. The assumption behind "never positive" is
#' exchangeability of the two periods (no trend, no treatment); the
#' statistics are closed forms with no variance. One pass.
#'
#' Errors: non-finite counts or cut, a negative weight, lengths or names
#' that do not match, no place with weight above the cut.
#'
#' @param x1 Counts by place in the first period: finite numbers.
#' @param x2 Counts by place in the second period: same length; when `x1`,
#'   `x2` (and `w`) are all named with unique names, they are matched by name.
#' @param cut The selection cut: places with `x1 > cut` are selected.
#' @param w `NULL` for equal weights, or one non-negative weight per place.
#' @return A named numeric vector: `nsel` (the weight selected), `change`
#'   (the weighted mean of `x2 - x1` at the selected places), `mirror` (the
#'   mean of `x1 - x2` at places with `x2 > cut`), `sym` (the change in the
#'   data with its swapped copy; never positive), `excess` (`change - sym`),
#'   `low` (the mean change at places with `x1 < cut`) and `lowsym` (its
#'   swapped-copy version; never negative). `mirror`, `low` and `lowsym`
#'   are `NaN` when no place qualifies for them.
#' @references Barnett, A. G., van der Pols, J. C. and Dobson, A. J. (2005).
#'   Regression to the mean: what it is and how to deal with it.
#'   *International Journal of Epidemiology*, 34(1), 215-220.
#'   \doi{10.1093/ije/dyh299}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' mu <- rgamma(300, 2, 0.5)
#' x1 <- rpois(300, mu)
#' x2 <- rpois(300, mu)
#' rtmhs(x1, x2, cut = quantile(x1, 0.9))
#' @export
rtmhs <- function(x1, x2, cut, w = NULL) {
  .Call(C_clab_r_rtmhs, x1, x2, cut, w)
}
