# Experiments and trials: randomisation tests, Latin squares, two-level
# factorials, blinding indices and covariate adjustment. The command line
# and the other languages compute the same in C++ (cli/jtrl.inc).

#' Randomisation test and interval for two arms
#'
#' The randomisation test of a two-arm experiment that was completely
#' randomised, paired or randomised in blocks, with the interval for a
#' constant effect that the test gives when inverted. [blkprm()] runs the
#' same test on a data frame: with every assignment enumerated, its
#' `stat = "strat"` and `"rank"` with `ci = TRUE` give the statistic and
#' interval of `stat = "diff"` and `"rank"` here, and twice the smaller of
#' its `pone` is the two-sided `p` here; its own `p` counts
#' \eqn{|T^*| \ge |T|}{|T^(*)| >= |T|}, and it draws assignments with another
#' generator.
#'
#' The test of Fisher (1935) and Pitman (1937) for an experiment that
#' assigned a treatment at random: the statistic is recomputed for every
#' assignment the design could have made, and the observed value is
#' compared with them. Nothing is assumed about the outcome's distribution;
#' the randomisation itself is the basis of the inference (Ernst 2004;
#' Taback 2022, ch. 3).
#' The interval inverts the test under a constant additive effect: it
#' holds the effects \eqn{\tau}{tau} for which the outcomes with \eqn{\tau}{tau}
#' taken from the treated, \eqn{y_i - \tau z_i}{y_i - tau z_i}, are not rejected
#' (Rosenbaum 2002, ch. 2).
#'
#' The design is read from `block`: none, a completely randomised
#' experiment (`"complete"`); blocks of two units with one treated each,
#' a paired one (`"paired"`); other blocks, a randomised block design
#' (`"blocked"`). The assignments kept are those that leave each block
#' with its number of treated units. With \eqn{m_b} units in block
#' \eqn{b}, \eqn{n_{1b}} of them treated, \eqn{n_{0b} = m_b - n_{1b}} and
#' \eqn{N} units in all, the statistic of an assignment \eqn{z} and of
#' values \eqn{v} is the block-weighted difference in means
#' \deqn{T(z, v) = \sum_b \frac{m_b}{N} \left( \frac{1}{n_{1b}}
#'   \sum_{i \in b} z_i v_i - \frac{1}{n_{0b}} \sum_{i \in b}
#'   (1 - z_i) v_i \right),}{T(z, v) = sum_b (m_b / N) ((1 / n_1b) sum_(i in b)
#' z_i v_i - (1 / n_0b) sum_(i in b) (1 - z_i) v_i),}
#' the difference in means of the two arms without blocks, the mean of the
#' pairs' differences with pairs. `stat = "diff"` takes \eqn{v = y};
#' `"rank"` takes the aligned ranks of Hodges and Lehmann (1962): the
#' ranks over all units of \eqn{y} less its block's mean (the plain ranks,
#' and the Wilcoxon rank-sum test, without blocks).
#'
#' When the design has at most `nperm` assignments
#' (\eqn{\prod_b \binom{m_b}{n_{1b}}}{prod_b choose(m_b, n_1b)}) all are
#' enumerated and the p-value
#' is the share at least as extreme as the observed one, the observed
#' assignment included. Otherwise `nperm` assignments are drawn, block by
#' block the units with the smallest of uniforms from [cunif()] at `seed`
#' (the same draws in every language), and
#' \eqn{p = (1 + k) / (1 + nperm)} with \eqn{k} of them at least as
#' extreme (Phipson and Smyth 2010). Values within
#' \eqn{10^{-9}(|T| + \max|v|)}{10^(-9)(|T| + max|v|)} of the observed one count
#' as at least as
#' extreme. The two-sided p-value is twice the smaller one-sided one, at
#' most 1.
#'
#' With `stat = "diff"` the statistic of \eqn{y - \tau z}{y - tau z} under an
#' assignment \eqn{\pi}{pi} is \eqn{a_\pi - \tau b_\pi}{a_pi - tau b_pi}, with
#' \eqn{a_\pi = T(\pi, y)}{a_pi = T(pi, y)} and \eqn{b_\pi = T(\pi, z) \le
#' 1}{b_pi = T(pi, z) <= 1}, so each
#' one-sided p-value is a step function of \eqn{\tau}{tau} that jumps at
#' \eqn{\tau_\pi = (a_\pi - T_0) / (b_\pi - 1)}{tau_pi = (a_pi - T_0) / (b_pi -
#' 1)}: the ends of the interval
#' are order statistics of the \eqn{\tau_\pi}{tau_pi}, exactly. With
#' `stat = "rank"` they are found by 60 bisections between
#' \eqn{\pm 2 (\max y - \min y)}{+/- 2 (max y - min y)}. The interval at `level`
#' is two-sided for
#' `alt = "two.sided"` or `"abs"` (each end at \eqn{(1 - level) / 2})
#' and one-sided otherwise.
#'
#' `alt = "abs"` counts the assignments whose statistic is at least as
#' large in absolute value as the observed one,
#' \deqn{p = \frac{c + \#\{\pi : |T_\pi| \ge |T_0|\}}{N + c},}{p = (c +
#' #{pi : |T_pi| >= |T_0|}) / (N + c),}
#' \eqn{N} the assignments used and \eqn{c} 1 for random draws, 0 for
#' complete enumeration; `"two.sided"` is twice the smaller one-sided
#' p-value. The two agree when the distribution of the statistic is
#' symmetric about 0 and every assignment is enumerated (\eqn{c = 0}); with
#' random draws (\eqn{c = 1}) `"abs"` is the Monte Carlo estimate above,
#' with its +1 in numerator and denominator, and need not equal the
#' two-sided value. `"abs"` is the count of Kaye (2020, sec. 2.8.2),
#' whose glass data give 0.4462 by complete enumeration (the book's 0.44
#' is from 9,999 random permutations); `"two.sided"` gives 0.4888. It is
#' not offered for `stat = "ratio"`. When too few assignments exist to
#' reject anything, an end is infinite.
#'
#' Errors: `y` not finite numbers; `tr` not 0 or 1, one per value of `y`;
#' `block` not labels, one per value; an arm, or a block's arm, empty;
#' `level` not strictly between 0 and 1; `nperm` not a whole number from 1
#' to 1000000, or `nperm` times the units above 10000000; `seed` not a
#' whole number from 0 to 2147483647; with `stat = "ratio"`, `y` not 0 or
#' 1 or `block` not pairs.
#'
#' @details
#' \strong{Notation.} Units \eqn{i = 1, \dots, N}{i = 1, ..., N},
#' outcome \eqn{y_i}, arm \eqn{z_i \in \{0, 1\}}{z_i in {0, 1}}, blocks
#' \eqn{b}; \eqn{T_0 = T(z, v)} the observed statistic; \eqn{\pi}{pi}
#' an assignment of the design.
#'
#' \strong{Algorithm.} Enumeration or Monte Carlo as stated above; the
#' interval ends exactly from the jump points (`"diff"`) or by 60
#' bisections (`"rank"`).
#'
#' \strong{Assumptions.} The assignment was randomised as the design
#' says; the test is exact for the sharp null of no effect for any unit,
#' and the interval assumes a constant additive effect.
#'
#' @section Matched pairs with a binary outcome (`stat = "ratio"`):
#' For a paired audit or correspondence study (two testers who differ in
#' the treatment apply to the same employer or landlord; `y` is 1 for a
#' callback), `stat = "ratio"` reports the ratio of the callback rates of
#' the two arms, `est` \eqn{= \sum_i y_{1i} / \sum_i y_{0i}}{= sum_i y_1i /
#' sum_i y_0i} (the arms have one unit per pair), and the exact McNemar
#' test (McNemar 1947). With \eqn{n_{10}}{n10} the pairs where only the
#' treated unit has a callback and \eqn{n_{01}}{n01} those where only the
#' control has one, the concordant pairs add the same to both arms under
#' every assignment, so the randomisation distribution of the statistic
#' under no effect is that of \eqn{n_{10}}{n10} given \eqn{n_d = n_{10} +
#' n_{01}}{nd = n10 + n01}: binomial with size \eqn{n_d}{nd} and chance 1/2.
#' `p` is \eqn{\Pr(X \ge n_{10})}{Pr(X >= n10)} for `"greater"`,
#' \eqn{\Pr(X \le n_{10})}{Pr(X <= n10)} for `"less"`, and twice the
#' smaller, at most 1, for `"two.sided"`, exactly, whatever `nperm`.
#' `stat` is \eqn{\hat\psi = n_{10} / n_{01}}{psi = n10 / n01}, the ratio
#' of the two kinds of discordant pairs (the conditional odds ratio of
#' matched pairs), and `lo`, `hi` the interval for \eqn{\psi = \pi / (1 -
#' \pi)}{psi = pi / (1 - pi)} that inverts the same test for every
#' \eqn{\pi}{pi}, the chance that a discordant pair favours the treated unit:
#' the Clopper and Pearson (1934) interval for \eqn{\pi}{pi},
#' \eqn{[B_{\alpha/2}(n_{10}, n_{01} + 1), B_{1 - \alpha/2}(n_{10} + 1,
#' n_{01})]}{(B_(alpha / 2)(n10, n01 + 1), B_(1 - alpha / 2)(n10 + 1,
#' n01))} with \eqn{B_q} the beta quantile (one-sided at \eqn{\alpha}{alpha} for
#' the one-sided alternatives), mapped to \eqn{\psi}{psi}. It is not an
#' interval for the ratio of callback rates: that ratio,
#' \eqn{(p_{11} + p_{10}) / (p_{11} + p_{01})}{(p11 + p10) / (p11 + p01)},
#' depends on the concordant pairs too, and no interval is given for it.
#' `dist` holds the null probabilities of \eqn{n_{10} = 0, \dots,
#' n_d}{n10 = 0, ..., nd}, `nassign` the \eqn{2^{\text{pairs}}}{2^pairs}
#' assignments the binomial sums over, and `exact` is `TRUE`.
#'
#' For paired audit and correspondence studies, see Barocas, Hardt and Narayanan
#' (2023, ch. 7).
#'
#' @inheritParams cbatt
#' @param tr The treatment of each unit: 0 or 1 (or `FALSE`, `TRUE`).
#' @param block `NULL` (a completely randomised experiment) or the block
#'   (or pair) of each unit: labels.
#' @param stat `"diff"` (the difference in means), `"rank"` (in aligned
#'   ranks) or `"ratio"` (matched pairs with a 0/1 outcome: the exact
#'   McNemar test; see below). Default `"diff"`.
#' @param alt The alternative: `"two.sided"` (twice the smaller one-sided
#'   p-value), `"greater"` (the treated higher), `"less"`, or `"abs"` (the
#'   share of assignments with \eqn{|T| \ge |T_0|}{|T| >= |T_0|}).
#'   Default `"two.sided"`.
#' @inheritParams pwrsim
#' @param level The level of the interval for a constant effect: one
#'   number strictly between 0 and 1 (default 0.95).
#' @param nperm The most assignments enumerated, and the number drawn when
#'   there are more: a whole number from 1 to 1000000 (default 2000).
#' @param seed `NULL` (drawn from R's generator, so [set.seed()] fixes it)
#'   or a whole number from 0 to 2147483647; not used when every
#'   assignment is enumerated.
#' @return A list: `tab`, one row: `est` (the block-weighted difference in
#'   means of `y`), `stat` (the observed statistic), `p`, `lo` and `hi`
#'   (the interval for a constant effect, in the units of `y`); `design`;
#'   `stat`; `alt`; `level`; `exact` (`TRUE` when every assignment was
#'   enumerated); `nassign` (the assignments used); `seed` (`NA` with
#'   `exact`); and `dist`, the statistic under each assignment used.
#' @references
#'   Fisher, R. A. (1935). *The Design of Experiments*. Oliver and Boyd.
#'   \doi{10.2134/agronj1935.00021962002700120010x}
#'
#'   Pitman, E. J. G. (1937). Significance tests which may be applied to
#'   samples from any populations. *Supplement to the Journal of the Royal
#'   Statistical Society*, 4(1), 119-130. \doi{10.2307/2984124}
#'
#'   Hodges, J. L. and Lehmann, E. L. (1962). Rank methods for combination
#'   of independent experiments in analysis of variance. *The Annals of
#'   Mathematical Statistics*, 33(2), 482-497. \doi{10.1214/aoms/1177704575}
#'
#'   Rosenbaum, P. R. (2002). *Observational Studies*, 2nd ed. Springer.
#'   \doi{10.1007/978-1-4757-3692-2}
#'
#'   Ernst, M. D. (2004). Permutation methods: a basis for exact inference.
#'   *Statistical Science*, 19(4), 676-685.
#'   \doi{10.1214/088342304000000396}
#'
#'   Phipson, B. and Smyth, G. K. (2010). Permutation p-values should never
#'   be zero: calculating exact p-values when permutations are randomly
#'   drawn. *Statistical Applications in Genetics and Molecular Biology*,
#'   9(1), 39. \doi{10.2202/1544-6115.1585}
#'
#'   Taback, N. (2022). *Design and Analysis of Experiments and
#'   Observational Studies using R*, ch. 3. Chapman and Hall/CRC.
#'   \doi{10.1201/9781003033691}
#'
#'   McNemar, Q. (1947). Note on the sampling error of the difference
#'   between correlated proportions or percentages. *Psychometrika*,
#'   12(2), 153-157. \doi{10.1007/BF02295996}
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [blkprm()] for the test within blocks with its own draws;
#'   [rndalc()] for the randomisation lists; [pwrsim()] for power.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # ten units, five treated: 252 assignments, all enumerated
#' y <- c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6)
#' tr <- c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0)
#' rndtst(y, tr)$tab
#' # six pairs (64 assignments)
#' rndtst(c(5, 3, 6, 4, 9, 6, 4, 4, 7, 5, 8, 5), rep(c(1, 0), 6),
#'        block = rep(1:6, each = 2), stat = "rank")$tab
#' # more assignments than nperm: drawn
#' set.seed(2)
#' z <- rep(0:1, 20)
#' rndtst(rnorm(40) + 0.5 * z, z, nperm = 999, seed = 3)$tab
#' try(rndtst(y, rep(1, 10)))
#' # a paired audit: callbacks of 40 pairs of testers
#' cb <- c(rep(c(1, 1), 8), rep(c(1, 0), 20), rep(c(0, 1), 8),
#'         rep(c(0, 0), 4))
#' rndtst(cb, rep(c(1, 0), 40), block = rep(1:40, each = 2),
#'        stat = "ratio")$tab
#' @export
rndtst <- function(
  y,
  tr,
  block = NULL,
  stat = c("diff", "rank", "ratio"),
  alt = c("two.sided", "greater", "less", "abs"),
  level = 0.95,
  nperm = 2000,
  seed = NULL
) {
  f <- "rndtst"
  y <- .cknum(y, "y", f, scalar = FALSE)
  n <- length(y)
  tr <- .trl01(tr, n, "y", f)
  b <- .trlblk(block, tr, n, f)
  stat <- .ckmarg("stat", f)
  alt <- .ckmarg("alt", f)
  level <- .xpopen(level, "level", f)
  nperm <- .cknum(nperm, "nperm", f, min = 1, max = 1e6, whole = TRUE)
  if (n * nperm > 1e7) {
    .ckstop(f, "`nperm` times the number of units must be at most 10000000")
  }
  if (stat == "ratio" && alt == "abs") {
    .ckstop(f, "`alt = \"abs\"` is for `stat = \"diff\"` or `\"rank\"`")
  }
  if (stat == "ratio") return(.trlrat(y, tr, b, block, alt, level, f))
  # note: "abs" changes the p-value only; its interval is the two-sided one
  ia <- if (alt == "abs") "two.sided" else alt
  exact <- prod(choose(b$m, b$n1)) <= nperm
  if (exact) {
    seed <- NA_real_
    z <- .trlenum(b)
  } else {
    seed <- .xpseed(seed, f)
    z <- .trlmc(b, nperm, seed)
  }
  w <- .trlwts(b, n)
  v <- if (stat == "diff") y else .trlrk(y, b$c)
  a <- .trlT(z, v, w)
  t0 <- .trlT(tr == 1, v, w)
  cc <- if (exact) 0 else 1
  p <- .trlp(a, t0, max(abs(v)), cc, alt)
  ci <- if (stat == "diff") {
    .trlcid(a, .trlT(z, tr, w), colSums(z != (tr == 1)) == 0, t0, ia,
            level, cc)
  } else {
    .trlcir(y, tr, b$c, z, w, ia, level, cc)
  }
  des <- if (length(b$m) == 1L) "complete" else if (all(b$m == 2L)) {
    "paired"
  } else {
    "blocked"
  }
  list(tab = data.frame(est = .trlT(tr == 1, y, w), stat = t0, p = p,
                        lo = ci[[1L]], hi = ci[[2L]]),
       design = des, stat = stat, alt = alt, level = level, exact = exact,
       nassign = ncol(z), seed = seed, dist = a)
}

#' Latin and Graeco-Latin squares
#'
#' Builds a randomised Latin square, or a Graeco-Latin square, for an
#' experiment with two blocking factors (rows and columns: officers and
#' shifts, districts and months), and analyses one that was run. In a
#' Latin square of order \eqn{k} each of \eqn{k} treatments appears once
#' in every row and every column; a Graeco-Latin square adds a second set
#' of \eqn{k} symbols (a third blocking factor, written in lower case),
#' each once in every row and column and once with every treatment
#' (Montgomery 2013, ch. 4; Taback 2022, ch. 5).
#'
#' To build one, give `k`. The square starts as the cyclic square
#' \eqn{L_{ij} = (i + j) \bmod k}{L_ij = (i + j) mod k}; its rows, columns and
#' symbols are then permuted at random (the orders of uniforms from [cunif()] at
#' `seed`: rows, columns, Latin symbols, Greek symbols, \eqn{k} each). The
#' result is a random square isotopic to the cyclic one, the usual practical
#' randomisation; for \eqn{k \ge 4}{k >= 4} it is not a uniform draw from all
#' the
#' Latin squares of order \eqn{k} (at \eqn{k = 4}, the 144 squares of the
#' Klein group are never drawn; Fisher and Yates 1934 enumerate the
#' squares of order 6). A Graeco-Latin square needs two
#' orthogonal squares. For odd \eqn{k} they are \eqn{(i + j)} and
#' \eqn{(2i + j) \bmod k}{(2i + j) mod k}; for \eqn{k = 2^a}, \eqn{a \ge 2}{a >=
#' 2}, \eqn{i + j} and
#' \eqn{\alpha i + j}{alpha i + j} in the field of \eqn{2^a} elements
#' (\eqn{\alpha}{alpha} the
#' class of \eqn{x}); for \eqn{k = 2^a o} the product of the two. These
#' cover every order from 3 to 26 that is odd or a multiple of 4. No pair
#' exists of order 2 or 6; pairs exist of every other order (Bose,
#' Shrikhande and Parker 1960), but those of orders 10, 14, 18, 22 and 26
#' need constructions not built here.
#'
#' To analyse one, give `y` with its `row`, `col` and `trt` (and `greek`).
#' With \eqn{\bar y}{ybar} the grand mean and \eqn{\bar y_{r}}{ybar_r},
#' \eqn{\bar y_{c}}{ybar_c},
#' \eqn{\bar y_{t}}{ybar_t} the means of a row, a column and a treatment, each
#' factor's sum of squares is \eqn{k \sum (\bar y_{\cdot} - \bar y)^2}{k sum
#' (ybar_(.) - ybar)^2} on
#' \eqn{k - 1} degrees of freedom, and the error is what is left of the
#' total, on \eqn{(k - 1)(k - 2)} degrees of freedom
#' (\eqn{(k - 1)(k - 3)} with Greek symbols). Each factor is tested by
#' \eqn{F = MS / MS_E}. Tukey's intervals for every pair of treatments
#' (Montgomery 2013, ch. 3) are
#' \eqn{\bar y_{t'} - \bar y_t \pm q_{1 - \alpha; k, \nu}
#' \sqrt{MS_E / k}}{ybar_t' - ybar_t +/- q_(1 - alpha; k, nu) sqrt(MS_E / k)},
#' with \eqn{q} the quantile of the studentised range
#' and \eqn{\nu}{nu} the error's degrees of freedom; the adjusted p-value is
#' the upper tail of the range at \eqn{|\bar y_{t'} - \bar y_t| /
#' \sqrt{MS_E / k}}{|ybar_t' - ybar_t| / sqrt(MS_E / k)}. The distribution of
#' the range is computed here by
#' Gauss-Legendre quadrature of its double integral (16 points on each of
#' 16 panels of \eqn{[-8, 8]} for the normal range, 32 panels for the
#' scale), and its quantile by 60 bisections, so that every language gives
#' the same numbers; they agree with [stats::ptukey()] to about
#' \eqn{10^{-6}}, the accuracy of that function, and with a quadrature on
#' four times as many points to about \eqn{10^{-12}}.
#'
#' Errors: neither `k` nor `y`; `k` not a whole number from 2 to 26;
#' `graeco` not `TRUE` or `FALSE`, or a Graeco-Latin square asked of an
#' order without one here; `y` not finite numbers whose count is a square
#' from 9 (16 with `greek`); `row`, `col`, `trt` or `greek` not labels, one
#' per value, or not \eqn{k} distinct ones; data that are not a Latin (or
#' Graeco-Latin) square; `level` not strictly between 0 and 1.
#'
#' @details
#' \strong{Notation.} Order \eqn{k}; rows \eqn{r}, columns \eqn{c},
#' treatments \eqn{t} (and Greek symbols); \eqn{\nu}{nu} the error
#' degrees of freedom.
#'
#' \strong{Algorithm.} Building: the cyclic or orthogonal squares
#' permuted as above. Analysis: closed-form sums of squares; the
#' studentised range by the quadrature stated above.
#'
#' \strong{Assumptions.} Additive effects of rows, columns and treatments
#' (no interactions), independent normal errors of one variance.
#'
#' @param k The order of the square to build: a whole number from 2 to 26;
#'   `NULL` (default) when `y` is given.
#' @param y `NULL` to build a square, or the outcome of each cell of one
#'   that was run: finite numbers.
#' @param row,col,trt The row, the column and the treatment of each value
#'   of `y`: labels (default `NULL`; needed with `y`).
#' @param greek `NULL` (default; a Latin square) or the Greek symbol of
#'   each value of `y`: labels.
#' @param graeco `TRUE` to build a Graeco-Latin square (default `FALSE`).
#' @param level The level of Tukey's intervals: one number strictly
#'   between 0 and 1 (default 0.95).
#' @param seed `NULL` (drawn from R's generator, so [set.seed()] fixes it)
#'   or a whole number from 0 to 2147483647; used only to build a square.
#' @return To build: a list with `sq`, the square of treatments (capital
#'   letters, a matrix), `gk`, the square of Greek symbols (lower-case
#'   letters; `NULL` without `graeco`), `design`, a data frame with a row
#'   per cell (`row`, `col`, `trt` and `greek`), and `seed`. To analyse: a
#'   list with `tab`, the analysis of variance (`source`, `df`, `ss`, `ms`,
#'   `f`, `p`); `means`, the treatment means (`trt`, `mean`); `hsd`,
#'   Tukey's intervals for every pair (`pair`, `diff`, `lo`, `hi`, `p`);
#'   `k`; and `level`.
#' @references
#'   Fisher, R. A. and Yates, F. (1934). The 6 x 6 Latin squares.
#'   *Mathematical Proceedings of the Cambridge Philosophical Society*,
#'   30(4), 492-507. \doi{10.1017/S0305004100012731}
#'
#'   Bose, R. C., Shrikhande, S. S. and Parker, E. T. (1960). Further
#'   results on the construction of mutually orthogonal Latin squares and
#'   the falsity of Euler's conjecture. *Canadian Journal of Mathematics*,
#'   12, 189-203. \doi{10.4153/CJM-1960-016-5}
#'
#'   Montgomery, D. C. (2013). *Design and Analysis of Experiments*, 8th
#'   ed. Wiley. ISBN 978-1-118-14692-7.
#'
#'   Taback, N. (2022). *Design and Analysis of Experiments and
#'   Observational Studies using R*, ch. 5. Chapman and Hall/CRC.
#'   \doi{10.1201/9781003033691}
#' @seealso [rndalc()] for randomisation lists; [fct2k()] for factorial designs.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- ltnsq(5, seed = 1)
#' s$sq
#' ltnsq(4, graeco = TRUE, seed = 2)$gk
#' # analyse the square that was built, with made-up outcomes
#' d <- s$design
#' set.seed(3)
#' d$y <- 10 + match(d$trt, LETTERS) + rnorm(25)
#' a <- ltnsq(y = d$y, row = d$row, col = d$col, trt = d$trt)
#' a$tab
#' a$hsd
#' try(ltnsq(6, graeco = TRUE))
#' @export
ltnsq <- function(
  k = NULL,
  y = NULL,
  row = NULL,
  col = NULL,
  trt = NULL,
  greek = NULL,
  graeco = FALSE,
  level = 0.95,
  seed = NULL
) {
  f <- "ltnsq"
  if (!is.null(y)) {
    return(.trlanv(y, list(row = row, col = col, trt = trt, greek = greek),
                   level, f))
  }
  if (is.null(k)) {
    .ckstop(f, "give `k` to build a square, or `y` to analyse one")
  }
  k <- .cknum(k, "k", f, min = 2, max = 26, whole = TRUE)
  graeco <- .ckflag(graeco, "graeco", f)
  if (graeco) {
    .trlgok(k, f)
  }
  seed <- .xpseed(seed, f)
  u <- cunif(4 * k, seed)
  p <- lapply(0:3, function(j) order(u[j * k + seq_len(k)]))
  b <- .trlsq(k, graeco)
  i <- rep(p[[1L]], k)
  j <- rep(p[[2L]], each = k)
  cell <- (j - 1L) * k + i
  sq <- matrix(LETTERS[p[[3L]][b$l1[cell] + 1L]], k)
  gk <- if (graeco) matrix(letters[p[[4L]][b$l2[cell] + 1L]], k)
  d <- data.frame(row = rep(seq_len(k), k), col = rep(seq_len(k), each = k),
                  trt = as.vector(sq))
  if (graeco) {
    d$greek <- as.vector(gk)
  }
  list(sq = sq, gk = gk, design = d, seed = seed)
}

#' Two-level factorial designs and their effects
#'
#' Builds the \eqn{2^k} factorial design, or the \eqn{2^{k-p}} fraction
#' given its generators, with its defining relation, aliases and
#' resolution, and estimates the main effects and interactions from the
#' responses (Box, Hunter and Hunter 2005, ch. 5-6; Taback 2022, ch. 6).
#'
#' The factors are named `A`, `B`, ... and coded -1 and +1; the runs are
#' in standard (Yates) order, `A` changing fastest. A fraction keeps the
#' first \eqn{k - p} factors as a full factorial and sets each added
#' factor to the product of a word of them (`gen`, one word per added
#' factor, such as `"ABC"` or `"E = -ABD"`). The words of the generators
#' and all their products form the defining relation \eqn{I = \ldots}{I = ...};
#' its shortest word is the design's resolution, and each estimable
#' effect is aliased with its products with every word.
#'
#' With responses `y` (the runs in standard order, then again for each
#' replicate), the effect of a column \eqn{x} of \eqn{\pm 1}{+/- 1} is
#' \eqn{\hat\theta = \frac{2}{N} \sum_i x_i y_i}{theta = (2 / N) sum_i x_i y_i},
#' the mean response at +1 less the mean at -1 (\eqn{N} observations); it equals
#' twice the least-squares coefficient of the coded column. With \eqn{r \ge 2}{r
#' >= 2}
#' replicates of each of \eqn{R} runs, the standard error is
#' \eqn{2 s / \sqrt{N}}{2 s / sqrt(N)} with \eqn{s^2} the pooled variance within
#' runs on
#' \eqn{R (r - 1)} degrees of freedom, and each effect has a t test.
#' Without replicates the \eqn{m = R - 1} effects are judged by Lenth's
#' (1989) pseudo standard error: \eqn{s_0 = 1.5 \, \mathrm{median}
#' |\hat\theta_j|}{s0 = 1.5 median |theta_j|}, \eqn{PSE = 1.5 \, \mathrm{median}
#' \{ |\hat\theta_j| : |\hat\theta_j| < 2.5 s_0 \}}{PSE = 1.5 median {|theta_j|
#' : |theta_j| < 2.5 s0}}, the margin of error \eqn{ME = t_{1 - (1 - level) / 2,
#' m / 3} PSE} and the simultaneous margin \eqn{SME = t_{\gamma, m / 3} PSE}{SME
#' = t_(gamma, m / 3) PSE}
#' with \eqn{\gamma = (1 + level^{1/m}) / 2}{gamma = (1 + level^(1/m)) / 2}; an
#' effect beyond \eqn{ME} is
#' active, one beyond \eqn{SME} active with all the others considered
#' together. Daniel's (1959) half-normal plot of the effects is the
#' graphical form of the same judgement.
#'
#' Errors: `k` not a whole number from 2 to 15; `gen` not words of the
#' first \eqn{k - p} factors, at most \eqn{k - 2} of them, or one naming
#' the wrong added factor; `y` not finite numbers whose count is a
#' multiple of the runs; `level` not strictly between 0 and 1.
#'
#' @details
#' \strong{Notation.} Factors \eqn{A, B, \dots}{A, B, ...}, runs \eqn{R = 2^{k -
#' p}}{R = 2^(k - p)}, replicates \eqn{r}, \eqn{N = R r}{N = R r}
#' observations, effects \eqn{\hat\theta_j}{theta_j}.
#'
#' \strong{Algorithm.} Closed form: the design by the Yates order and the
#' generators, the defining relation as all products of the generator
#' words, each effect as the contrast above.
#'
#' \strong{Assumptions.} Independent errors of one variance; with
#' Lenth's method, effect sparsity (most effects null); aliased effects
#' cannot be told apart.
#'
#' @param k The number of factors: a whole number from 2 to 15.
#' @param gen `NULL` (the full factorial) or the generators of a fraction:
#'   one word per added factor (the last factors), in the letters of the
#'   first ones, optionally signed and named (`"D = -ABC"`).
#' @param y `NULL` (default; the design only), or the responses: one per
#'   run in standard order, then
#'   one per run for each further replicate.
#' @param level The level of the margins of error: one number strictly
#'   between 0 and 1 (default 0.95).
#' @return A list: `design`, the runs (a data frame of -1 and +1, one
#'   column per factor); `gen`, the generators as words; `defrel`, the
#'   defining relation (`""` for a full factorial); `res`, the resolution
#'   (`NA` for a full factorial); `alias`, a data frame with the estimable
#'   `effect`s and their `alias` chains; and with `y` also `eff`, a data
#'   frame (`effect`, `est`, `se`, `t`, `p`; `se` is Lenth's pseudo
#'   standard error and `p` is `NA` without replicates), `mean`, `df`
#'   (\eqn{R (r - 1)}, or \eqn{m / 3} for Lenth's method), `method`
#'   (`"replicates"` or `"lenth"`), `me` and `sme` (`NA` with replicates).
#' @references
#'   Box, G. E. P., Hunter, J. S. and Hunter, W. G. (2005). *Statistics
#'   for Experimenters: Design, Innovation, and Discovery*, 2nd ed. Wiley,
#'   Hoboken, NJ. ISBN 978-0-471-71813-0.
#'
#'   Daniel, C. (1959). Use of half-normal plots in interpreting factorial
#'   two-level experiments. *Technometrics*, 1(4), 311-341.
#'   \doi{10.1080/00401706.1959.10489866}
#'
#'   Lenth, R. V. (1989). Quick and easy analysis of unreplicated
#'   factorials. *Technometrics*, 31(4), 469-473.
#'   \doi{10.1080/00401706.1989.10488595}
#'
#'   Taback, N. (2022). *Design and Analysis of Experiments and
#'   Observational Studies using R*, ch. 6. Chapman and Hall/CRC.
#'   \doi{10.1201/9781003033691}
#' @seealso [ltnsq()] for Latin squares; [pwranv()] for the power of an
#'   analysis of variance.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' fct2k(3)$design
#' # a half fraction of five factors, resolution V
#' f <- fct2k(5, gen = "E = ABCD")
#' f$defrel
#' f$res
#' head(f$alias)
#' # an unreplicated 2^4 (filtration rates)
#' y <- c(45, 71, 48, 65, 68, 60, 80, 65, 43, 100, 45, 104, 75, 86, 70, 96)
#' e <- fct2k(4, y = y)
#' e$eff[abs(e$eff$est) > e$me, ]
#' try(fct2k(4, gen = "AE"))
#' @export
fct2k <- function(k, gen = NULL, y = NULL, level = 0.95) {
  f <- "fct2k"
  k <- .cknum(k, "k", f, min = 2, max = 15, whole = TRUE)
  g <- .trlgen2(gen, k, f)
  p <- length(g$m)
  kb <- k - p
  nr <- 2^kb
  b <- vapply(seq_len(kb), function(j) {
    ifelse(bitwAnd(seq_len(nr) - 1L, 2L^(j - 1L)) > 0L, 1, -1)
  }, numeric(nr))
  x <- cbind(b, vapply(seq_len(p), function(i) {
    g$s[[i]] * .trlcol(b, g$w[[i]])
  }, numeric(nr)))
  colnames(x) <- LETTERS[seq_len(k)]
  dg <- .trldg(g, k)
  al <- .trlals(nr, dg, k)
  out <- list(design = as.data.frame(x), gen = g$txt, defrel = "",
              res = NA_integer_, alias = al)
  if (p > 0L) {
    out$defrel <- paste("I =", paste(dg$txt, collapse = " = "))
    out$res <- min(.trlbits(dg$m))
  }
  if (is.null(y)) {
    return(out)
  }
  y <- .cknum(y, "y", f, scalar = FALSE)
  if (length(y) %% nr != 0) {
    .ckstop(f, paste("`y` must hold one response per run (%d), or one",
                     "per run of each replicate"), nr)
  }
  level <- .xpopen(level, "level", f)
  c(out, .trleff(b, y, al$effect, level))
}

#' Blinding indices of a blinded trial
#'
#' How well a trial kept its participants (or its assessors) from knowing
#' their arm, from their answers to "which treatment do you think you
#' received?": James' index for the whole trial and Bang's index for each
#' arm. Blinding is part of the design that the CONSORT statement asks
#' trials to report (Schulz, Altman and Moher 2010, item 11) and one of
#' the main techniques of ICH E9 against bias (1998, sec. 2.3.1).
#'
#' `x` is the table of counts with one row per arm (treatment, then
#' control) and one column per guess (treatment, control, don't know).
#' With \eqn{P_{gj}} the share of all participants who guessed \eqn{g} in
#' arm \eqn{j}, \eqn{P_{g+}} the share who guessed \eqn{g},
#' \eqn{Q_j = \sum_g P_{gj}}{Q_j = sum_g P_gj} the share of all participants who
#' are in arm
#' \eqn{j} and gave a guess, \eqn{P_{dk}} the
#' share who did not know, and weights \eqn{w_{gj}} of 0 for a correct and
#' 1/2 for a wrong guess, James, Bloch, Lee, Kraemer and Fuller (1996)
#' compare the observed and expected disagreement among those who guessed,
#' \deqn{P_o = \sum w_{gj} P_{gj} / (1 - P_{dk}), \quad
#'   P_e = \sum w_{gj} P_{g+} Q_j / (1 - P_{dk})^2, \quad
#'   \kappa = (P_o - P_e) / P_e,}{P_o = sum w_gj P_gj / (1 - P_dk), P_e = sum
#' w_gj P_(g+) Q_j / (1 - P_dk)^2, kappa = (P_o - P_e) / P_e,}
#' and the index is \eqn{BI = (1 + P_{dk} + (1 - P_{dk}) \kappa) / 2}{BI = (1 +
#' P_dk + (1 - P_dk) kappa) / 2}, with
#' the large-sample variance of their paper. It runs from 0 (every guess
#' right) through 0.5 (guesses no better than chance) to 1 (no one knows);
#' James et al. read a value whose upper confidence limit is below 0.5 as
#' a lack of blinding. When every answer is "don't know" the index is 1
#' with standard error 0.
#'
#' Bang, Ni and Davis (2004) give an index per arm: with \eqn{n} in the
#' arm, \eqn{p_c} the share who guessed their arm and \eqn{p_w} the share
#' who guessed the other, \eqn{BI = p_c - p_w} and
#' \eqn{se^2 = (p_c (1 - p_c) + p_w (1 - p_w) + 2 p_c p_w) / n}. It reads
#' 0 as guessing at random (or not knowing), 1 as everyone right
#' (unblinded) and -1 as everyone wrong (unblinded in the opposite
#' direction, sometimes a sign of a strong placebo response). Intervals
#' are normal, two-sided at `level`.
#'
#' The numbers agree with the 'BI' package (version 1.2.0) of M. Schwartz,
#' which writes the table with guesses as rows. They describe beliefs
#' about the assignment, not whether the effect estimate is biased.
#'
#' Errors: `x` not a 2 x 3 table of whole counts from 0 with at least one
#' answer; `level` not strictly between 0 and 1.
#'
#' @details
#' \strong{Notation.} The \eqn{2 \times 3}{2 x 3} table of counts, its
#' shares \eqn{P_{gj}}{P_gj} and the weights \eqn{w_{gj}}{w_gj} as above.
#'
#' \strong{Algorithm.} Closed form.
#'
#' \strong{Assumptions.} Participants answer independently; the normal
#' intervals are asymptotic and poor in small arms.
#'
#' @param x The counts: a 2 x 3 matrix (or table), rows the arms
#'   (treatment, control), columns the guesses (treatment, control, don't know).
#' @inheritParams plntfx
#' @return A data frame with three rows, `index` (`"james"`, `"bang"`,
#'   `"bang"`) and `arm` (`"all"`, `"treatment"`, `"control"`): `est`,
#'   `se`, `lo`, `hi` and `n`, the participants it is computed on. `NA`
#'   where an arm has no participant.
#' @references
#'   James, K. E., Bloch, D. A., Lee, K. K., Kraemer, H. C. and Fuller,
#'   R. K. (1996). An index for assessing blindness in a multi-centre
#'   clinical trial: disulfiram for alcohol cessation, a VA cooperative
#'   study. *Statistics in Medicine*, 15(13), 1421-1434.
#'   \doi{10.1002/(SICI)1097-0258(19960715)15:13<1421::AID-SIM266>3.0.CO;2-H}
#'
#'   Bang, H., Ni, L. and Davis, C. E. (2004). Assessment of blinding in
#'   clinical trials. *Controlled Clinical Trials*, 25(2), 143-156.
#'   \doi{10.1016/j.cct.2003.10.016}
#'
#'   Schulz, K. F., Altman, D. G. and Moher, D. (2010). CONSORT 2010
#'   statement: updated guidelines for reporting parallel group randomised
#'   trials. *BMJ*, 340, c332. \doi{10.1136/bmj.c332}
#'
#'   International Conference on Harmonisation (1998). *Statistical
#'   Principles for Clinical Trials E9*. ICH Harmonised Tripartite
#'   Guideline, Step 4, 5 February 1998.
#' @seealso [rndalc()] for the randomisation lists; [rctanc()] for the effect.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # the CRISP trial (Bang et al. 2004, table 7)
#' x <- matrix(c(82, 29, 170, 27, 25, 83), 2, byrow = TRUE,
#'             dimnames = list(c("treatment", "control"),
#'                             c("treatment", "control", "dk")))
#' blndix(x)
#' try(blndix(x[, 1:2]))
#' @export
blndix <- function(x, level = 0.95) {
  f <- "blndix"
  x <- .trlbtab(x, f)
  level <- .xpopen(level, "level", f)
  z <- stats::qnorm(1 - (1 - level) / 2)
  j <- .trljm(x)
  b <- t(vapply(1:2, function(a) .trlbng(x[a, ], a), numeric(2)))
  est <- c(j[[1L]], b[, 1L])
  se <- c(j[[2L]], b[, 2L])
  n <- rowSums(x)
  est[is.nan(est)] <- NA_real_
  se[is.nan(se)] <- NA_real_
  data.frame(index = c("james", "bang", "bang"),
             arm = c("all", "treatment", "control"), est = est, se = se,
             lo = est - z * se, hi = est + z * se, n = c(sum(n), n))
}

#' Covariate-adjusted effect of a randomised trial
#'
#' The average effect of a two-arm randomised trial adjusted for baseline
#' covariates in closed form: Lin's regression with treatment-by-covariate
#' interactions and HC2 standard errors, with the unadjusted difference in
#' means beside it, and for a 0/1 outcome the risk difference by
#' standardisation. [rcttml()] with `inter = TRUE, se = "hc2"` gives the
#' same Lin estimate and HC2 error in its `gcomp` row, beside the targeted
#' maximum likelihood estimate; `rctanc()` gives it in closed form without
#' fitting that estimate, as the regulators' guidance describes (FDA
#' 2023), and [cbatt()] with `est = "gcomp"` gives Lin's point estimate
#' with a bootstrap standard error.
#'
#' Lin (2013) answers Freedman's (2008) critique of regression adjustment
#' in experiments: with \eqn{x} centred at its mean over all participants,
#' the least-squares fit of
#' \deqn{y_i = a + \tau z_i + x_i' b + z_i x_i' c + e_i}{y_i = a + tau z_i +
#' x_i' b + z_i x_i' c + e_i}
#' (\eqn{z_i} the arm `tr`) gives in \eqn{\hat\tau}{tau} an estimate of the
#' average effect that is consistent, and never less precise
#' asymptotically than the difference
#' in means, whatever the true model; its standard error is the HC2
#' sandwich (MacKinnon and White 1985) with hat values \eqn{h_i},
#' \deqn{\widehat{V}(\hat\tau) = \sum_i a_i^2 \hat e_i^2 / (1 - h_i),}{
#'   V(tau) = sum_i a_i^2 e_i^2 / (1 - h_i),}
#' \eqn{a_i} the element for \eqn{\tau}{tau} of \eqn{(Z'Z)^{-1} Z_i},
#' \eqn{Z} the design matrix of the fit and \eqn{Z_i} its \eqn{i}th row.
#' Without covariates it is Neyman's (Samii and Aronow 2012). The unadjusted row
#' is the difference in means with Neyman's standard error
#' \eqn{\sqrt{s_1^2 / n_1 + s_0^2 / n_0}}{sqrt(s_1^2 / n_1 + s_0^2 / n_0)}.
#'
#' With `fam = "binomial"` a third row standardises a logistic model of
#' \eqn{y} on \eqn{z} and \eqn{x} (fitted by [lgtreg()]): with
#' \eqn{\hat m_1(x)}{m_hat_1(x)} and \eqn{\hat m_0(x)}{m_hat_0(x)} its
#' predictions for every
#' participant as treated and as control, the risk difference is
#' \eqn{\hat\Delta = \frac{1}{n} \sum (\hat m_1(x_i) - \hat m_0(x_i))}{Delta =
#' sum (m1(x_i) - m0(x_i)) / n} (Tsiatis, Davidian, Zhang and Lu 2008; Ye, Shao,
#' Yi and Zhao 2023), and its standard error is \eqn{\sqrt{\sum \phi_i^2} /
#' n}{sqrt(sum phi_i^2) / n}
#' with the influence function
#' \deqn{\phi_i = \frac{z_i}{\pi} (y_i - \hat m_1) + \hat m_1 -
#'   \frac{1 - z_i}{1 - \pi} (y_i - \hat m_0) - \hat m_0 - \hat\Delta,}{
#'   phi_i = z_i / pi (y_i - m1) + m1 - (1 - z_i) / (1 - pi) (y_i - m0) - m0 -
#'   Delta,}
#' \eqn{\pi = n_1 / n}{pi = n_1 / n}. The rows of Lin and of the difference in
#' means are
#' then risk differences too. Intervals and p-values are normal.
#'
#' The adjustment is pre-specified in a trial, covariates measured before
#' randomisation (ICH E9(R1) 2019 on the estimand; FDA 2023).
#'
#' Errors: `y` not finite numbers, or not 0 and 1 (both) for
#' `"binomial"`; `tr` not 0 or 1, one per value of `y`; `x` not numeric
#' covariates, one row per value of `y`, or collinear; an arm with fewer
#' than the covariates plus two participants; the logistic model not
#' fitted; `level` not strictly between 0 and 1.
#'
#' @details
#' \strong{Notation.} Participants \eqn{i = 1, \dots, n}{i = 1, ..., n},
#' arm \eqn{z_i}, outcome \eqn{y_i}, centred covariates \eqn{x_i}; the
#' estimand is \eqn{\tau = E[Y(1) - Y(0)]}{tau = E[Y(1) - Y(0)]}.
#'
#' \strong{Algorithm.} Closed-form least squares and the HC2 sandwich;
#' the logistic model of the binomial row by [lgtreg()]'s iteratively
#' reweighted least squares.
#'
#' \strong{Assumptions.} Simple randomisation of the arm independent of
#' the covariates and of the potential outcomes; independent
#' participants; covariates measured before randomisation. The
#' intervals are asymptotic.
#'
#' @param y The outcome: finite numbers (0 or 1 for `"binomial"`).
#' @param tr The arm of each participant: 0 or 1 (or `FALSE`, `TRUE`).
#' @param x `NULL` or the baseline covariates: a numeric vector, matrix or
#'   data frame of numeric columns, one row per participant. With `NULL`
#'   (default) the `lin` row is the difference in means with Neyman's
#'   standard error.
#' @param fam `"gaussian"` or `"binomial"` (a 0/1 outcome).
#'   Default `"gaussian"`.
#' @inheritParams plntfx
#' @return A list: `tab`, a data frame with rows `lin`, `unadj` (and
#'   `gcomp` for `"binomial"`): `method`, `est`, `se`, `lo`, `hi` and `p`;
#'   `n1`; `n0`; `fam`; and `level`.
#' @section Worked example:
#'   The unadjusted row is the difference-in-means estimator of the Golub
#'   Capital Social Impact Lab (2023, sec. 3.2).
#' @references
#'   Lin, W. (2013). Agnostic notes on regression adjustments to
#'   experimental data: reexamining Freedman's critique. *The Annals of
#'   Applied Statistics*, 7(1), 295-318. \doi{10.1214/12-AOAS583}
#'
#'   Freedman, D. A. (2008). On regression adjustments to experimental
#'   data. *Advances in Applied Mathematics*, 40(2), 180-193.
#'   \doi{10.1016/j.aam.2006.12.003}
#'
#'   MacKinnon, J. G. and White, H. (1985). Some
#'   heteroskedasticity-consistent covariance matrix estimators with
#'   improved finite sample properties. *Journal of Econometrics*, 29(3),
#'   305-325. \doi{10.1016/0304-4076(85)90158-7}
#'
#'   Samii, C. and Aronow, P. M. (2012). On equivalencies between
#'   design-based and regression-based variance estimators for randomized
#'   experiments. *Statistics & Probability Letters*, 82(2), 365-370.
#'   \doi{10.1016/j.spl.2011.10.024}
#'
#'   Tsiatis, A. A., Davidian, M., Zhang, M. and Lu, X. (2008). Covariate
#'   adjustment for two-sample treatment comparisons in randomized
#'   clinical trials: a principled yet flexible approach. *Statistics in
#'   Medicine*, 27(23), 4658-4677. \doi{10.1002/sim.3113}
#'
#'   Ye, T., Shao, J., Yi, Y. and Zhao, Q. (2023). Toward better practice
#'   of covariate adjustment in analyzing randomized clinical trials.
#'   *Journal of the American Statistical Association*, 118(544),
#'   2370-2382. \doi{10.1080/01621459.2022.2049278}
#'
#'   U.S. Food and Drug Administration (2023). *Adjusting for Covariates
#'   in Randomized Clinical Trials for Drugs and Biological Products*.
#'   Guidance for Industry, May 2023 (docket FDA-2019-D-0934).
#'
#'   International Council for Harmonisation (2019). *Addendum on
#'   Estimands and Sensitivity Analysis in Clinical Trials to the
#'   Guideline on Statistical Principles for Clinical Trials E9(R1)*.
#'   Adopted 20 November 2019.
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [rcttml()] for targeted maximum likelihood; [cbatt()] for
#'   g-computation with bootstrap errors; [blndix()] for blinding.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(age = rnorm(120, 30, 8), prior = rpois(120, 2))
#' tr <- rep(0:1, 60)
#' y <- 5 + 2 * tr + 0.1 * x[, 1] - 0.5 * x[, 2] + rnorm(120)
#' rctanc(y, tr, x)$tab
#' yb <- rbinom(120, 1, plogis(-1 + tr + 0.3 * x[, 2]))
#' rctanc(yb, tr, x, fam = "binomial")$tab
#' try(rctanc(y, tr, cbind(x, x[, 1])))
#' @export
rctanc <- function(
  y,
  tr,
  x = NULL,
  fam = c("gaussian", "binomial"),
  level = 0.95
) {
  f <- "rctanc"
  y <- .cknum(y, "y", f, scalar = FALSE)
  n <- length(y)
  tr <- .trl01(tr, n, "y", f)
  x <- .trlx(x, n, f)
  fam <- .ckmarg("fam", f)
  level <- .xpopen(level, "level", f)
  n1 <- sum(tr)
  if (min(n1, n - n1) < ncol(x) + 2) {
    .ckstop(f, paste("each arm needs at least %d participants (the",
                     "covariates plus two)"), ncol(x) + 2L)
  }
  if (fam == "binomial" && !(all(y %in% c(0, 1)) && length(unique(y)) == 2L)) {
    .ckstop(f, "with `fam = \"binomial\"`, `y` must be 0 or 1, both present")
  }
  r <- rbind(.trllin(y, tr, x, f), .trlney(y, tr))
  if (fam == "binomial") {
    r <- rbind(r, .trlgc(y, tr, x, f))
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  tab <- data.frame(method = c("lin", "unadj", "gcomp")[seq_len(nrow(r))],
                    est = r[, 1L], se = r[, 2L], lo = r[, 1L] - z * r[, 2L],
                    hi = r[, 1L] + z * r[, 2L],
                    p = 2 * stats::pnorm(-abs(r[, 1L] / r[, 2L])))
  list(tab = tab, n1 = n1, n0 = n - n1, fam = fam, level = level)
}

#' rndtst(stat = "ratio"): matched pairs with a 0/1 outcome, the exact
#' McNemar test and the interval for the ratio of discordant pairs.
#' @noRd
.trlrat <- function(y, tr, b, block, alt, level, f) {
  if (!all(y %in% c(0, 1))) {
    .ckstop(f, paste("with `stat = \"ratio\"`, `y` must be 0 or 1 (a",
                     "callback or not)"))
  }
  if (is.null(block) || !all(b$m == 2L)) {
    .ckstop(f, paste("with `stat = \"ratio\"`, `block` must make pairs: two",
                     "units each, one treated"))
  }
  t1 <- y[tr == 1][order(b$c[tr == 1])]
  t0 <- y[tr == 0][order(b$c[tr == 0])]
  n10 <- sum(t1 == 1 & t0 == 0)
  n01 <- sum(t1 == 0 & t0 == 1)
  nd <- n10 + n01
  pg <- stats::pbinom(n10 - 1, nd, 0.5, lower.tail = FALSE)
  pl <- stats::pbinom(n10, nd, 0.5)
  p <- switch(alt, greater = pg, less = pl, min(1, 2 * min(pg, pl)))
  a <- if (alt == "two.sided") (1 - level) / 2 else 1 - level
  lo <- if (alt == "less" || n10 == 0) 0 else stats::qbeta(a, n10, n01 + 1)
  hi <- if (alt == "greater" || n01 == 0) {
    1
  } else {
    stats::qbeta(1 - a, n10 + 1, n01)
  }
  list(tab = data.frame(est = sum(y[tr == 1]) / sum(y[tr == 0]),
                        stat = n10 / n01, p = p, lo = lo / (1 - lo),
                        hi = hi / (1 - hi)),
       design = "paired", stat = "ratio", alt = alt, level = level,
       exact = TRUE, nassign = 2^length(b$m), seed = NA_real_,
       dist = stats::dbinom(0:nd, nd, 0.5))
}

# 0 or 1 (or FALSE, TRUE) treatments, n of them, as doubles.
.trl01 <- function(tr, n, what, f) {
  ok <- (is.numeric(tr) || is.logical(tr)) && length(tr) == n &&
    !anyNA(tr) && all(tr %in% c(0, 1))
  if (!ok) {
    .ckstop(f, "`tr` must be 0 or 1 (or FALSE, TRUE), one per value of `%s`",
            what)
  }
  as.numeric(tr)
}

# Labels, n of them and none missing, as codes from 1 in the order of the
# sorted distinct labels (by bytes, as in every language).
.trllab <- function(x, what, n, f) {
  ok <- (is.numeric(x) || is.character(x) || is.factor(x) ||
           is.logical(x)) && length(x) == n && !anyNA(x)
  if (!ok) {
    .ckstop(f, "`%s` must be labels, one per value of `y`, none missing",
            what)
  }
  s <- as.character(x)
  lev <- sort(unique(s), method = "radix")
  list(c = match(s, lev), lev = lev)
}

# The blocks: codes c, sizes m and treated n1; every block with both arms.
.trlblk <- function(block, tr, n, f) {
  cd <- if (is.null(block)) rep(1L, n) else .trllab(block, "block", n, f)$c
  m <- tabulate(cd)
  n1 <- tabulate(cd[tr == 1], length(m))
  if (any(n1 == 0L | n1 == m)) {
    .ckstop(f, if (is.null(block)) {
      "`tr` must hold treated and control units"
    } else {
      "every block must hold treated and control units"
    })
  }
  list(c = cd, m = m, n1 = n1)
}

# Every assignment that keeps each block's number of treated: an N x M
# logical matrix, block 1's choice varying fastest, each block's choices
# in the order of combn().
.trlenum <- function(b) {
  ix <- lapply(seq_along(b$m), function(k) which(b$c == k))
  cm <- lapply(seq_along(b$m), function(k) {
    utils::combn(b$m[[k]], b$n1[[k]])
  })
  g <- expand.grid(lapply(cm, function(x) seq_len(ncol(x))))
  z <- matrix(FALSE, length(b$c), nrow(g))
  for (k in seq_along(ix)) {
    r <- ix[[k]][cm[[k]][, g[[k]]]]
    z[cbind(r, rep(seq_len(nrow(g)), each = b$n1[[k]]))] <- TRUE
  }
  z
}

# nperm assignments drawn: in draw j, in each block, the units with the
# n1 smallest of the uniforms (j - 1) N + 1 to j N of cunif(N nperm, seed)
# (ties by position).
.trlmc <- function(b, nperm, seed) {
  n <- length(b$c)
  u <- matrix(cunif(n * nperm, seed), n)
  z <- matrix(FALSE, n, nperm)
  for (k in seq_along(b$m)) {
    ib <- which(b$c == k)
    ub <- u[ib, , drop = FALSE]
    o <- order(col(ub), ub)
    r <- (o - 1L) %% length(ib) + 1L
    pick <- rep(seq_along(ib) <= b$n1[[k]], nperm)
    zb <- matrix(FALSE, length(ib), nperm)
    zb[cbind(r[pick], rep(seq_len(nperm), each = b$n1[[k]]))] <- TRUE
    z[ib, ] <- zb
  }
  z
}

# The weights of T(): a = w1 + w0 and w0, with w1 = m_b / (N n1_b) and
# w0 = m_b / (N n0_b), so that T(z, v) = sum(z a v) - sum(w0 v).
.trlwts <- function(b, n) {
  m <- b$m[b$c]
  w0 <- m / (n * (m - b$n1[b$c]))
  list(a = m / (n * b$n1[b$c]) + w0, w0 = w0)
}

# T() of each column of z (a logical matrix or vector) for the values v.
.trlT <- function(z, v, w) {
  colSums(as.matrix(z) * (w$a * v)) - sum(w$w0 * v)
}

# The aligned ranks: the ranks over all units of v less its block's mean
# (the plain ranks with one block).
.trlrk <- function(v, cd) {
  if (all(cd == 1L)) {
    return(rank(v))
  }
  mu <- vapply(seq_len(max(cd)), function(k) sum(v[cd == k]), 0) /
    tabulate(cd)
  rank(v - mu[cd])
}

# The one-sided p-values c(greater, less) of t0 among a (cc = 1: a drawn,
# the observed counted once more); without alt, else the p-value of alt.
.trlp <- function(a, t0, vmax, cc, alt = NULL) {
  tol <- 1e-9 * (abs(t0) + vmax)
  m <- length(a) + cc
  p <- c((cc + sum(a >= t0 - tol)) / m, (cc + sum(a <= t0 + tol)) / m)
  if (is.null(alt)) {
    return(p)
  }
  if (alt == "abs") {
    return((cc + sum(abs(a) >= abs(t0) - tol)) / m)
  }
  switch(alt, greater = p[[1L]], less = p[[2L]], min(1, 2 * min(p)))
}

# The share of each tail of the interval.
.trlal <- function(alt, level) {
  if (alt == "two.sided") (1 - level) / 2 else 1 - level
}

# The interval of the difference in means: the ends are order statistics
# of (a - t0) / (b - 1) over the assignments other than the observed one.
.trlcid <- function(a, bb, same, t0, alt, level, cc) {
  al <- .trlal(alt, level)
  d <- sort((a[!same] - t0) / (bb[!same] - 1))
  j <- floor(al * (length(a) + cc) - cc - sum(same)) + 1
  lo <- if (j <= 0) -Inf else d[[j]]
  hi <- if (j <= 0) Inf else d[[length(d) + 1L - j]]
  c(if (alt == "less") -Inf else lo, if (alt == "greater") Inf else hi)
}

# The interval of the aligned-rank statistic, by bisection.
.trlcir <- function(y, tr, cd, z, w, alt, level, cc) {
  al <- .trlal(alt, level)
  r <- max(y) - min(y)
  h <- 2 * (if (r > 0) r else 1)
  pk <- function(d, k) {
    v <- .trlrk(y - d * tr, cd)
    .trlp(.trlT(z, v, w), .trlT(tr == 1, v, w), max(abs(v)), cc)[[k]]
  }
  lo <- if (alt == "less") {
    -Inf
  } else {
    .trlbis(function(d) pk(d, 1L) > al, -h, h, -Inf)
  }
  hi <- if (alt == "greater") {
    Inf
  } else {
    .trlbis(function(d) pk(d, 2L) <= al, -h, h, Inf)
  }
  c(lo, hi)
}

# Where ok() turns from FALSE to TRUE between a and b, by 60 bisections;
# out when it does not (ok(a) already, or not ok(b)).
.trlbis <- function(ok, a, b, out) {
  if (ok(a) || !ok(b)) {
    return(out)
  }
  for (i in seq_len(60L)) {
    m <- (a + b) / 2
    if (ok(m)) b <- m else a <- m
  }
  (a + b) / 2
}

# An order with a Graeco-Latin square built here.
.trlgok <- function(k, f) {
  if (k == 2 || k == 6) {
    .ckstop(f, "no Graeco-Latin square of order %d exists", k)
  }
  if (k %% 4 == 2) {
    .ckstop(f, paste(
      "Graeco-Latin squares of order %d exist (Bose, Shrikhande and Parker",
      "1960) but are not built here: give an order that is odd or a",
      "multiple of 4"
    ), k)
  }
}

# The two base squares (codes from 0, column-major): l1 = i + j and
# l2 = alpha i + j, in GF(q) x Z_o with k = q o, q the power of 2 in k
# (q = 1 without graeco: the cyclic square).
.trlsq <- function(k, graeco) {
  q <- 1L
  while (graeco && k %% (2L * q) == 0L) {
    q <- 2L * q
  }
  o <- k %/% q
  i <- rep(0:(k - 1L), k)
  j <- rep(0:(k - 1L), each = k)
  i1 <- i %/% o
  i2 <- i %% o
  j1 <- j %/% o
  j2 <- j %% o
  list(l1 = bitwXor(i1, j1) * o + (i2 + j2) %% o,
       l2 = bitwXor(.trlgf2(i1, q), j1) * o + (2L * i2 + j2) %% o)
}

# alpha v in GF(q), alpha the class of x, modulo x^2 + x + 1, x^3 + x + 1
# or x^4 + x + 1.
.trlgf2 <- function(v, q) {
  w <- 2L * v
  if (q > 2L) {
    big <- w >= q
    w[big] <- bitwXor(w[big], c(7L, 11L, 19L)[[log2(q) - 1L]])
  }
  w
}

# The analysis of a Latin (Graeco-Latin with greek) square.
.trlanv <- function(y, fac, level, f) {
  y <- .cknum(y, "y", f, scalar = FALSE)
  n <- length(y)
  gr <- !is.null(fac$greek)
  k <- round(sqrt(n))
  if (k * k != n || k < 3 + gr) {
    .ckstop(f, "`y` must hold k^2 values of a square of order k, k from %d",
            3L + gr)
  }
  if (!gr) {
    fac$greek <- NULL
  }
  cd <- .trlsqok(fac, n, k, f)
  level <- .xpopen(level, "level", f)
  gm <- sum(y) / n
  mu <- lapply(cd, function(x) {
    vapply(seq_len(k), function(j) sum(y[x$c == j]), 0) / k
  })
  ss <- vapply(mu, function(m) k * sum((m - gm)^2), 0)
  ss <- c(ss, max(sum((y - gm)^2) - sum(ss), 0))
  df <- c(rep(k - 1, length(cd)), (k - 1) * (k - 2 - gr))
  ms <- ss / df
  fv <- ms / ms[[length(ms)]]
  fv[[length(fv)]] <- NA_real_
  tab <- data.frame(source = c(names(cd), "resid"), df = df, ss = ss,
                    ms = ms, f = fv,
                    p = stats::pf(fv, k - 1, df[[length(df)]],
                                  lower.tail = FALSE))
  mt <- mu[["trt"]]
  list(tab = tab, means = data.frame(trt = cd$trt$lev, mean = mt),
       hsd = .trlhsd(mt, cd$trt$lev, ms[[length(ms)]], k, df[[length(df)]],
                     level),
       k = k, level = level)
}

# The labels of a square, coded, with k of each, checked to make one.
.trlsqok <- function(fac, n, k, f) {
  cd <- lapply(names(fac), function(nm) {
    x <- .trllab(fac[[nm]], nm, n, f)
    if (length(x$lev) != k) {
      .ckstop(f, "`%s` must hold %d distinct labels", nm, k)
    }
    x
  })
  names(cd) <- names(fac)
  one <- function(a, b) all(tabulate((a$c - 1L) * k + b$c, k * k) == 1L)
  pr <- utils::combn(length(cd), 2L)
  ok <- all(vapply(seq_len(ncol(pr)), function(j) {
    one(cd[[pr[1L, j]]], cd[[pr[2L, j]]])
  }, TRUE))
  if (!ok) {
    .ckstop(f, if (length(cd) == 3L) {
      paste("the data are not a Latin square: each cell once, each",
            "treatment once in every row and every column")
    } else {
      paste("the data are not a Graeco-Latin square: each cell once, each",
            "treatment and Greek symbol once in every row and every column,",
            "and each pair of them once")
    })
  }
  cd
}

# Tukey's intervals for every pair of the k means m (lev their labels).
.trlhsd <- function(m, lev, mse, k, nu, level) {
  pr <- utils::combn(k, 2L)
  d <- m[pr[2L, ]] - m[pr[1L, ]]
  s <- sqrt(mse / k)
  hw <- .trlqtk(level, k, nu) * s
  p <- vapply(abs(d) / s, function(q) 1 - .trlptk(q, k, nu), 0)
  data.frame(pair = paste(lev[pr[2L, ]], lev[pr[1L, ]], sep = "-"),
             diff = d, lo = d - hw, hi = d + hw, p = pmin(pmax(p, 0), 1))
}

# Gauss-Legendre nodes and weights of n points on [-1, 1]: Newton's
# method on the Legendre polynomial from Tricomi's starting values.
.trlgl <- function(n = 16L) {
  x <- w <- numeric(n)
  for (i in seq_len(n %/% 2L)) {
    z <- cos(pi * (i - 0.25) / (n + 0.5))
    for (it in seq_len(100L)) {
      p1 <- 1
      p2 <- 0
      for (j in seq_len(n)) {
        p3 <- p2
        p2 <- p1
        p1 <- ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
      }
      pp <- n * (z * p1 - p2) / (z * z - 1)
      z1 <- z
      z <- z1 - p1 / pp
      if (abs(z - z1) < 1e-15) break
    }
    x[[i]] <- -z
    x[[n + 1L - i]] <- z
    w[[i]] <- w[[n + 1L - i]] <- 2 / ((1 - z * z) * pp * pp)
  }
  list(x = x, w = w)
}

# The distribution function of the studentised range of k means with nu
# degrees of freedom at q, by Gauss-Legendre quadrature: the range of k
# normals at q s (z over 16 panels of [-8, 8]) integrated against the
# density of s = chi_nu / sqrt(nu) (32 panels of 1 -/+ 8 / sqrt(nu)).
.trlptk <- function(q, k, nu) {
  gl <- .trlgl()
  z <- rep(-8 + 0:15, each = 16L) + 0.5 * (gl$x + 1)
  wz <- rep(0.5 * gl$w, 16L) * exp(-0.5 * z * z) / sqrt(2 * pi)
  lo <- max(0, 1 - 8 / sqrt(nu))
  h <- (1 + 8 / sqrt(nu) - lo) / 32
  s <- rep(lo + h * 0:31, each = 16L) + 0.5 * h * (gl$x + 1)
  ld <- (nu / 2) * log(nu) - lgamma(nu / 2) - (nu / 2 - 1) * log(2) +
    (nu - 1) * log(s) - nu * s * s / 2
  ws <- rep(0.5 * h * gl$w, 32L) * exp(ld)
  r <- stats::pnorm(z) - stats::pnorm(outer(z, q * s, "-"))
  sum(ws * k * colSums(wz * r^(k - 1)))
}

# The quantile at level of the studentised range: 60 bisections of
# [0, 1000].
.trlqtk <- function(level, k, nu) {
  a <- 0
  b <- 1000
  for (i in seq_len(60L)) {
    m <- (a + b) / 2
    if (.trlptk(m, k, nu) < level) a <- m else b <- m
  }
  (a + b) / 2
}

# The generators of a fraction: for each added factor its full word m
# (bit j for factor j + 1), its word w in the first factors, its sign s
# and its text.
.trlgen2 <- function(gen, k, f) {
  if (is.null(gen)) {
    return(list(m = integer(), w = integer(), s = numeric(),
                txt = character()))
  }
  .cktxt(gen, "gen", f)
  p <- length(gen)
  if (!is.character(gen) || anyNA(gen) || p < 1L || p > k - 2) {
    .ckstop(f, paste("`gen` must hold one word per added factor, from 1",
                     "to k - 2 of them"))
  }
  kb <- k - p
  w <- lapply(seq_len(p), function(i) {
    .trlword(gen[[i]], LETTERS[[kb + i]], kb, f)
  })
  wm <- vapply(w, function(x) x$w, 0L)
  list(m = bitwOr(wm, 2L^(kb + seq_len(p) - 1L)), w = wm,
       s = vapply(w, function(x) x$s, 0), txt = vapply(w, function(x) x$txt,
                                                         ""))
}

# One generator: "ABC", "-ABC" or "D = -ABC" (spaces ignored) for the
# added factor lhs, in the letters of the first kb factors.
.trlword <- function(s, lhs, kb, f) {
  s <- gsub(" ", "", s, fixed = TRUE)
  if (grepl("=", s, fixed = TRUE)) {
    pt <- strsplit(s, "=", fixed = TRUE)[[1L]]
    if (length(pt) != 2L || pt[[1L]] != lhs) {
      .ckstop(f, "the word of `gen` for factor %s must read \"%s = ...\"",
              lhs, lhs)
    }
    s <- pt[[2L]]
  }
  sg <- if (startsWith(s, "-")) -1 else 1
  ch <- strsplit(sub("^[-+]", "", s), "", fixed = TRUE)[[1L]]
  ix <- match(ch, LETTERS[seq_len(kb)])
  if (!length(ch) || anyNA(ix) || anyDuplicated(ix)) {
    .ckstop(f, paste("the word of `gen` for factor %s must hold distinct",
                     "letters of %s"), lhs,
            paste(LETTERS[seq_len(kb)], collapse = ""))
  }
  list(w = as.integer(sum(2L^(ix - 1L))), s = sg,
       txt = paste0(lhs, " = ", if (sg < 0) "-", .trlwd(sum(2L^(ix - 1L)))))
}

# The letters of a word (bit j for factor j + 1).
.trlwd <- function(m) {
  paste(LETTERS[which(bitwAnd(m, 2L^(0:14)) > 0L)], collapse = "")
}

# The number of letters of each word.
.trlbits <- function(m) {
  vapply(m, function(x) sum(bitwAnd(x, 2L^(0:14)) > 0L), 0L)
}

# The product of the columns of b that the word w names (1 for none).
.trlcol <- function(b, w) {
  x <- rep(1, nrow(b))
  for (j in which(bitwAnd(w, 2L^(seq_len(ncol(b)) - 1L)) > 0L)) {
    x <- x * b[, j]
  }
  x
}

# The defining relation: every product of the generators, its sign and
# text, the products in the order of the binary count of the subsets.
.trldg <- function(g, k) {
  p <- length(g$m)
  if (p == 0L) {
    return(list(m = integer(), s = numeric(), txt = character()))
  }
  sub <- seq_len(2L^p - 1L)
  m <- vapply(sub, function(u) {
    Reduce(bitwXor, g$m[bitwAnd(u, 2L^(seq_len(p) - 1L)) > 0L], 0L)
  }, 0L)
  s <- vapply(sub, function(u) {
    prod(g$s[bitwAnd(u, 2L^(seq_len(p) - 1L)) > 0L])
  }, 0)
  list(m = m, s = s, txt = paste0(ifelse(s < 0, "-", ""),
                                  vapply(m, .trlwd, "")))
}

# The estimable effects (the words of the first factors in standard
# order) and their alias chains.
.trlals <- function(nr, dg, k) {
  e <- seq_len(nr - 1L)
  al <- vapply(e, function(x) {
    if (!length(dg$m)) {
      return("")
    }
    paste0(ifelse(dg$s < 0, "-", ""), vapply(bitwXor(x, dg$m), .trlwd, ""),
           collapse = " = ")
  }, "")
  data.frame(effect = vapply(e, .trlwd, ""), alias = al)
}

# The effects of the responses y over the runs of the first factors b,
# with replicates or by Lenth's pseudo standard error.
.trleff <- function(b, y, lab, level) {
  nr <- nrow(b)
  n <- length(y)
  est <- .trlwht(rowSums(matrix(y, nr)), n)
  r <- if (n > nr) .trlrep(y, nr, est, level) else .trllen(est, level)
  c(list(eff = data.frame(effect = lab, est = est, se = r$se,
                          t = est / r$se, p = r$p),
         mean = sum(y) / n), r[c("df", "method", "me", "sme")])
}

# The effects 2 / n sum(x_m y) of the columns m = 1, ..., nr - 1 of the
# design (x_m the product of the factors that m names) from the totals s
# of the runs, by the fast Walsh-Hadamard transform (Yates's algorithm):
# x_m is (-1)^(bits of m) times row m of the Hadamard matrix, so no
# column is built.
.trlwht <- function(s, n) {
  nr <- length(s)
  h <- 1L
  while (h < nr) {
    i <- which(bitwAnd(seq_len(nr) - 1L, h) == 0L)
    a <- s[i]
    s[i] <- a + s[i + h]
    s[i + h] <- a - s[i + h]
    h <- 2L * h
  }
  m <- seq_len(nr - 1L)
  2 * ifelse(.trlbits(m) %% 2L == 1L, -1, 1) * s[m + 1L] / n
}

# The standard error of the effects from the replicates.
.trlrep <- function(y, nr, est, level) {
  n <- length(y)
  run <- rep(seq_len(nr), n / nr)
  mu <- vapply(seq_len(nr), function(j) sum(y[run == j]), 0) / (n / nr)
  df <- n - nr
  se <- 2 * sqrt(sum((y - mu[run])^2) / df) / sqrt(n)
  list(se = rep(se, length(est)),
       p = 2 * stats::pt(-abs(est / se), df), df = df,
       method = "replicates",
       me = stats::qt(1 - (1 - level) / 2, df) * se, sme = NA_real_)
}

# Lenth's pseudo standard error, margin and simultaneous margin.
.trllen <- function(est, level) {
  m <- length(est)
  a <- abs(est)
  s0 <- 1.5 * stats::median(a)
  a <- a[a < 2.5 * s0]
  pse <- if (length(a)) 1.5 * stats::median(a) else NA_real_
  d <- m / 3
  list(se = rep(pse, m), p = rep(NA_real_, m), df = d, method = "lenth",
       me = stats::qt(1 - (1 - level) / 2, d) * pse,
       sme = stats::qt((1 + level^(1 / m)) / 2, d) * pse)
}

# The table of blndix() as a 2 x 3 matrix of numbers, or the refusal: a
# matrix or table of numbers; 2 x 3 with none missing; whole counts from
# 0 with one answer at least.
.trlbtab <- function(x, f) {
  ok <- (is.matrix(x) || is.table(x)) && is.numeric(x)
  ok <- ok && identical(as.integer(dim(x)), c(2L, 3L)) && !anyNA(x)
  ok <- ok && all(is.finite(x)) && all(x >= 0)
  ok <- ok && all(x == round(x)) && sum(x) > 0
  if (!ok) {
    .ckstop(f, paste("`x` must be a 2 x 3 table of counts: arms (treatment,",
                     "control) by guesses (treatment, control, don't know)"))
  }
  matrix(as.numeric(x), 2L)
}

# James' index and its standard error from the arms-by-guesses table x.
.trljm <- function(x) {
  n <- sum(x)
  if (all(x[, 1:2] == 0)) {
    return(c(1, 0))
  }
  p <- t(x[, 1:2]) / n
  pdk <- sum(x[, 3L]) / n
  w <- matrix(c(0, 0.5, 0.5, 0), 2L)
  pg <- rowSums(p)
  q <- colSums(p)
  e <- sum(w * outer(pg, q))
  po <- sum(w * p) / (1 - pdk)
  pe <- e / (1 - pdk)^2
  kd <- (po - pe) / pe
  # extra_gj = sum_r (w_rj P_r+ + w_gr Q_r)
  ex <- matrix(rep(colSums(w * pg), each = 2L), 2L) +
    matrix(rep(colSums(t(w) * q), 2L), 2L)
  v1 <- sum(p * (1 - pdk)^2 * ((1 - pdk) * w - (1 + kd) * ex)^2) /
    (4 * e^2)
  v2 <- pdk * (1 - pdk) - (1 - pdk) * (1 + kd) *
    (pdk + (1 - pdk) * (1 + kd) / 4)
  c((1 + pdk + (1 - pdk) * kd) / 2, sqrt((v1 + v2) / n))
}

# Bang's index and its standard error for arm a (1 treatment, 2
# control) from its row r of counts.
.trlbng <- function(r, a) {
  n <- sum(r)
  pc <- r[[a]] / n
  pw <- r[[3L - a]] / n
  c(pc - pw, sqrt((pc * (1 - pc) + pw * (1 - pw) + 2 * pc * pw) / n))
}

# Covariates as a numeric n x p matrix (n x 0 for NULL).
.trlx <- function(x, n, f) {
  if (is.null(x)) {
    return(matrix(0, n, 0L))
  }
  if (is.data.frame(x) || is.list(x)) {
    ok <- all(vapply(x, function(v) is.numeric(v) && !is.factor(v), TRUE))
    x <- if (ok && length(x)) do.call(cbind, lapply(x, as.numeric))
  }
  ok <- is.numeric(x) && length(x) > 0L && all(is.finite(x)) &&
    (if (is.matrix(x)) nrow(x) else length(x)) == n
  if (!ok) {
    .ckstop(f, paste("`x` must be NULL or finite numeric covariates (a",
                     "vector, matrix or data frame), one row per value of",
                     "`y`"))
  }
  matrix(as.numeric(x), n)
}

# The inverse of the symmetric matrix a by Cholesky's factor; collinear
# columns (a pivot below 1e-10 of its diagonal) are refused.
.trlchi <- function(a, f) {
  q <- nrow(a)
  l <- matrix(0, q, q)
  for (j in seq_len(q)) {
    h <- seq_len(j - 1L)
    s <- a[j, j] - sum(l[j, h]^2)
    if (is.na(s) || s <= 1e-10 * a[j, j]) {
      .ckstop(f, "the covariates are collinear, over both arms or within one")
    }
    l[j, j] <- sqrt(s)
    for (i in seq_len(q)[-seq_len(j)]) {
      l[i, j] <- (a[i, j] - sum(l[i, h] * l[j, h])) / l[j, j]
    }
  }
  chol2inv(t(l))
}

# Lin's interacted regression: the effect and its HC2 standard error.
.trllin <- function(y, tr, x, f) {
  n <- length(y)
  xc <- x - rep(colSums(x) / n, each = n)
  z <- cbind(1, tr, xc, tr * xc)
  g <- .trlchi(crossprod(z), f)
  b <- g %*% crossprod(z, y)
  e <- drop(y - z %*% b)
  a <- z %*% g
  h <- rowSums(a * z)
  se <- if (any(h > 1 - 1e-10)) {
    NA_real_
  } else {
    sqrt(sum(a[, 2L]^2 * e^2 / (1 - h)))
  }
  c(b[[2L]], se)
}

# The difference in means with Neyman's standard error.
.trlney <- function(y, tr) {
  a <- y[tr == 1]
  b <- y[tr == 0]
  c(sum(a) / length(a) - sum(b) / length(b),
    sqrt(stats::var(a) / length(a) + stats::var(b) / length(b)))
}

# The risk difference standardised over a logistic model, with the
# standard error of its influence function.
.trlgc <- function(y, tr, x, f) {
  fit <- tryCatch(lgtreg(cbind(tr, x), y), error = function(e) NULL)
  if (is.null(fit)) {
    .ckstop(f, paste("the logistic model cannot be fitted: collinear",
                     "covariates, or outcomes they separate"))
  }
  cf <- unname(fit$coef)
  n <- length(y)
  e0 <- cf[[1L]] + drop(x %*% cf[-(1:2)])
  m0 <- 1 / (1 + exp(-e0))
  m1 <- 1 / (1 + exp(-(e0 + cf[[2L]])))
  d <- sum(m1) / n - sum(m0) / n
  p1 <- sum(tr) / n
  phi <- tr / p1 * (y - m1) + m1 - (1 - tr) / (1 - p1) * (y - m0) - m0 - d
  c(d, sqrt(sum(phi^2)) / n)
}
