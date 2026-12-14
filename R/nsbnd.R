#' A true base rate behind a noisily recorded one
#'
#' A recorded outcome is often a proxy: a rearrest for a reoffence, a
#' recorded crime for one committed. With false-positive noise `a`, the
#' chance a case without the outcome is recorded with it, and
#' false-negative noise `b`, the chance a case with it is not, a true base
#' rate \eqn{p} is recorded as \deqn{p_{obs} = p (1 - b) + (1 - p)
#' a.}{pobs = p (1 - b) + (1 - p) a.} Given only the boxes \eqn{[a_{lo},
#' a_{hi}]}{[alo, ahi]} and \eqn{[b_{lo}, b_{hi}]}{[blo, bhi]} the noise
#' rates lie in, `nsbnd()` gives the interval of true rates consistent with each
#' recorded rate, and says for each pair of groups whether the order of
#' their true rates follows from the records whatever the noise.
#'
#' The true rate \eqn{p = (p_{obs} - a) / (1 - a - b)}{p = (pobs - a) / (1
#' - a - b)} falls as `a` grows and rises as `b` grows, so its ends are
#' reached at corners of the boxes: \deqn{\mathrm{lo} = \frac{p_{obs} -
#' a^*}{1 - a^* - b_{lo}}, \quad \mathrm{hi} = \frac{p_{obs} - a_{lo}}{1 -
#' a_{lo} - b^*}, \quad a^* = \min(a_{hi}, p_{obs}), \quad b^* =
#' \min(b_{hi}, 1 - p_{obs}),}{
#' lo = (pobs - a*) / (1 - a* - blo), hi = (pobs - alo) / (1 - alo - b*),
#' a* = min(ahi, pobs), b* = min(bhi, 1 - pobs),}
#' the lower end at the largest `a` (capped at `pobs`) and
#' smallest `b`, the upper at the smallest `a` and largest `b` (capped at
#' `1 - pobs`). Both ends are
#' attained, so no narrower interval follows from the boxes alone; with
#' known noise rates (each box one point) the interval is the one true
#' rate. A recorded rate that no admissible noise can produce (below the
#' smallest `a`, or above 1 minus the smallest `b`) has no interval (`NaN`).
#'
#' Two groups' true rates are ordered whatever the noise exactly when their
#' intervals do not overlap; when they overlap there is admissible noise
#' under which either is the larger. `bd` is the largest upper end of the
#' `b` box, `a` held, at which the lower recorded rate's interval stays
#' below the other's: how much under-recording the order survives. With
#' \eqn{l} the group of the lower recorded rate and \eqn{u} the other,
#' \deqn{\mathrm{bd} = \min\Big(1 - a_{lo} - \frac{p_{obs,l} -
#' a_{lo}}{\mathrm{lo}_u}, \; 1 - a_{hi}\Big),}{bd = min(1 - alo -
#' (pobs_l - alo) / lo_u, 1 - ahi),} given only when it exceeds
#' \eqn{b_{lo}}{blo} (the cap keeps the boxes admissible). The
#' boxes are the analyst's claim about how the records were made; the
#' bounds are only as good as that claim. See `proof("nsbnd")`.
#' Notation: groups \eqn{g} with recorded rates \eqn{p_{obs,g}}{pobs_g};
#' \eqn{a}, \eqn{b} the same for every group. Algorithm: closed forms at
#' the box corners, every pair compared once. Assumptions: the noise is
#' nondifferential (the same boxes for every group) and does not depend
#' on anything else about the case; the recorded rates are taken as
#' exact (no sampling error).
#'
#' Errors: a recorded rate outside 0 to 1 or missing, a box with an end
#' below 0 or its ends reversed, upper ends of `a` and `b` adding to 1 or more.
#'
#' Berk (2019, sec. 6.2) reports the claim that counts of prior arrests are
#' inflated by over-policing, one source of such recording error, and treats
#' better data as the first remedy (sec. 6.5).
#'
#' @param pobs Recorded rates: numbers from 0 to 1, named or not.
#' @param a The box of the false-positive noise rate: one number `a` (the
#'   box from 0 to `a`) or two, its ends; from 0.
#' @param b The box of the false-negative noise rate, in the same way. The
#'   upper ends of `a` and `b` must add to less than 1.
#' @return A list: `bnd`, a data frame with one row per rate: `rate` (its
#'   name, or its position), `pobs`, `lo`, `hi` and `width`; `pairs`, one
#'   row per pair `i` before `j`: `i`, `j`, `ord` (`"lower"`: `i`'s true
#'   rate is below `j`'s for every admissible noise; `"higher"`;
#'   `"undecided"`; `NA` when either has no interval) and `bd` (`NA` when
#'   the rates are equal or no box keeps them ordered).
#' @seealso [impfpr()], [rnkres()].
#' @references Fogliato, R., Chouldechova, A. and G'Sell, M. (2020).
#'   Fairness evaluation in presence of biased noisy labels. *Proceedings
#'   of the 23rd International Conference on Artificial Intelligence and
#'   Statistics*, PMLR 108, 2325-2336. The DOI is that of the arXiv
#'   version. \doi{10.48550/arXiv.2003.13808}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
#'   Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # rearrest rates of two groups; up to 10% false positives, 20% missed
#' nsbnd(c(a = 0.35, b = 0.55), a = 0.10, b = 0.20)
#' # with up to 40% missed, the order is no longer identified
#' nsbnd(c(a = 0.35, b = 0.55), a = 0.05, b = 0.40)$pairs
#' # known noise rates give the true rate itself
#' nsbnd(0.4 * 0.8 + 0.6 * 0.1, a = c(0.1, 0.1), b = c(0.2, 0.2))$bnd
#' @export
nsbnd <- function(pobs, a, b) {
  .Call(C_clab_r_nsbnd, pobs, a, b)
}

#' The false positive rate the other rates imply
#'
#' Chouldechova's (2017) identity: in any confusion table, the false
#' positive rate is \deqn{\mathrm{fpr} = \frac{p}{1 - p} \cdot \frac{1 -
#' \mathrm{ppv}}{\mathrm{ppv}} \cdot (1 - \mathrm{fnr}),}{fpr = p / (1 - p)
#' * (1 - ppv) / ppv * (1 - fnr),} from the base rate \eqn{p} (the share
#' with the outcome), the positive predictive value `ppv` (the share of
#' those flagged who have the outcome) and the false negative rate `fnr`
#' (the share of those with the outcome who are not flagged). So two
#' groups whose scores are equally calibrated (the same
#' `ppv`) and miss equally (the same `fnr`) but whose base rates differ
#' must have different false positive rates: no score, however it is
#' built, can equalise all three. The identity is arithmetic, true of any
#' tool on any data; it says which equalities cannot hold together, not
#' which one should give way. See `proof("impfpr")`. Notation as above,
#' one triple \eqn{(p, \mathrm{ppv}, \mathrm{fnr})}{(p, ppv, fnr)} per
#' group. Algorithm: the closed form. Assumptions: none beyond the
#' definitions of the rates (population or sample values alike).
#'
#' Errors: a base rate not strictly between 0 and 1, a `ppv` not above 0
#' or above 1, an `fnr` below 0 or not below 1, lengths that do not match.
#'
#' Berk (2019, sec. 6.4) gives the practical reading: except in very improbable
#' settings, equal false positive and false negative rates across groups and
#' equal forecasting accuracy cannot both hold.
#'
#' Barocas, Hardt and Narayanan (2023, ch. 3, Proposition 5) prove the conflict
#' between separation and sufficiency for a binary classifier with a non-zero
#' false positive rate from \eqn{\mathrm{ppv} = (1 - \mathrm{fnr})\, p / ((1 -
#' \mathrm{fnr})\, p + \mathrm{fpr} (1 - p))}{ppv = (1 - fnr) p / ((1 - fnr) p +
#' fpr (1 - p))}, which solved for `fpr` is the identity above.
#'
#' @param p Base rates, strictly between 0 and 1.
#' @param ppv Positive predictive values, above 0 and at most 1.
#' @param fnr False negative rates, from 0 and below 1. The three have one
#'   length (or length 1); named ones are matched by name.
#' @return The false positive rates, one per triple.
#' @references Chouldechova, A. (2017). Fair prediction with disparate
#'   impact: a study of bias in recidivism prediction instruments. *Big
#'   Data*, 5(2), 153-163. \doi{10.1089/big.2016.0047}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
#'   Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # the same ppv and fnr, different base rates: different fpr
#' impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)
#' @export
impfpr <- function(p, ppv, fnr) {
  .Call(C_clab_r_impfpr, p, ppv, fnr)
}

#' Which pairs a noisy ranking orders
#'
#' People (or areas, or courts) ranked by estimated scores are ordered
#' correctly whatever the noise only when their estimates differ by more
#' than their two interval half-widths together, \deqn{|\hat\theta_i -
#' \hat\theta_j| > h_i + h_j,}{|est_i - est_j| > hw_i + hw_j,} with
#' \eqn{\hat\theta_i}{est_i} the estimate and \eqn{h_i}{hw_i} the
#' half-width of unit \eqn{i}: below that, admissible errors can reverse
#' them, above it none can. `rnkres()` says which pairs
#' that holds for, and the share it fails for; the resolution of the
#' ranking is twice the largest half-width. A league table whose intervals
#' are wide orders few of its pairs (Goldstein and Spiegelhalter 1996).
#' See `proof("rnkres")`. The half-widths are read as hard bounds on the
#' error. Two 95 per cent confidence intervals that overlap do not by themselves
#' mean the two estimates differ by chance: for that question test the
#' difference, which has a narrower interval than the two together.
#' Notation: units \eqn{i, j}. Algorithm: every pair once,
#' \eqn{O(n^2)}{O(n^2)}. Assumption: the true values lie in their
#' intervals (the half-widths as hard bounds).
#'
#' Errors: fewer than two estimates, a non-finite estimate, a negative
#' half-width, `hw` of another length.
#'
#' @param est The estimates: finite numbers, named or not, at least two.
#' @param hw The half-width of each estimate's interval: one number from 0,
#'   or one per estimate.
#' @return A list: `id`, a logical matrix, `TRUE` where the pair's order is
#'   identified (`NA` on the diagonal), with the estimates' names; `npair`,
#'   `nunid` (the pairs not identified), `share` (their share) and `res`.
#' @references Goldstein, H. and Spiegelhalter, D. J. (1996). League tables
#'   and their limitations: statistical issues in comparisons of
#'   institutional performance. *Journal of the Royal Statistical Society,
#'   Series A*, 159(3), 385-443. \doi{10.2307/2983325}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' rnkres(c(a = 0.2, b = 0.35, c = 0.8), hw = c(0.1, 0.1, 0.05))
#' @export
rnkres <- function(est, hw) {
  .Call(C_clab_r_rnkres, est, hw)
}
