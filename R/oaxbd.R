#' Oaxaca-Blinder decomposition of a gap between two groups
#'
#' Splits the gap in mean outcome between two groups (a sentence length
#' between two groups of defendants, say) into the part their covariates'
#' means account for and the part they do not, by least squares in each
#' group (Oaxaca 1973; Blinder 1973), with delta-method standard errors
#' (Jann 2008).
#'
#' With \eqn{\bar x_A}{xbar_A} and \eqn{\bar x_B}{xbar_B} the covariate
#' means of the two groups (the constant first), \eqn{b_A} and \eqn{b_B}
#' their least squares coefficients, \eqn{D = \bar x_A - \bar x_B}{D =
#' xbar_A - xbar_B} and \eqn{\Delta = b_A - b_B}{Delta = b_A - b_B}, the
#' gap in mean outcome \eqn{\bar y_A - \bar y_B = \bar x_A' b_A - \bar x_B'
#' b_B}{ybar_A - ybar_B = xbar_A'b_A - xbar_B'b_B} is exactly
#' \deqn{\bar y_A - \bar y_B = \underbrace{D' b_B}_{\mathrm{exp}} +
#' \underbrace{\bar x_A' \Delta}_{\mathrm{unexp}} =
#' \underbrace{D' b_A}_{\mathrm{expa}} + \underbrace{\bar x_B'
#' \Delta}_{\mathrm{unexpa}} = \underbrace{D' b_B}_{\mathrm{endow}} +
#' \underbrace{\bar x_B' \Delta}_{\mathrm{coef}} + \underbrace{D'
#' \Delta}_{\mathrm{inter}}:}{
#' gap = D'b_B + xbar_A'Delta (exp + unexp)
#'     = D'b_A + xbar_B'Delta (expa + unexpa)
#'     = D'b_B + xbar_B'Delta + D'Delta (endow + coef + inter):}
#' explained at B's coefficients and unexplained, the same with the roles
#' swapped, and endowments, coefficients and their interaction. The two
#' explained parts differ by
#' exactly the interaction, so how much of a gap is "explained" depends on
#' which group's coefficients are taken as the standard: `oaxbd()` reports
#' both. `by` splits the first decomposition by covariate \eqn{j}, into
#' \eqn{D_j b_{B,j}}{D_j b_B,j} (`exp`) and \eqn{\bar x_{A,j} \Delta_j}{xbar_A,j
#' Delta_j} (`unexp`), with `shift` \eqn{= \Delta_j}{= Delta_j}; its unexplained
#' lines are not identified one by one: moving a covariate's origin by `c`
#' for everyone moves `c` times its `shift` between that line and the
#' constant's, leaving the total alone (Oaxaca and Ransom 1999), and for a
#' factor coded as indicators the split depends on the category left out.
#' See `proof("oaxbd")`.
#'
#' For a part \eqn{u'w} built from two independent estimates \eqn{u} and
#' \eqn{w} with covariance matrices \eqn{V_u} and \eqn{V_w}, the variance
#' is taken as \deqn{\mathrm{Var}(u'w) \approx w' V_u w + u' V_w u,}{Var(u'w)
#' ~ w' V_u w + u' V_w u,} with \eqn{V(\bar x)}{V(xbar)} the covariance of
#' the covariates over the group's size, \eqn{V(D)} the sum of the two
#' groups' and \eqn{V(\Delta)}{V(Delta)} the sum of the two coefficient
#' covariances (classical least squares variances); the gap's own standard
#' error is \eqn{\sqrt{s_A^2 / n_A + s_B^2 / n_B}}{sqrt(s_A^2 / n_A + s_B^2 /
#' n_B)}, with \eqn{s^2} and \eqn{n} each group's outcome variance and
#' size. The intervals are `est` \eqn{\pm z \cdot}{+/- z} `se`, with
#' \eqn{z} the normal quantile at `conf`.
#'
#' \strong{Setting and notation.} Cases \eqn{i = 1, \dots, n}{i = 1,
#' ..., n} in groups \eqn{g \in \{A, B\}}{g in {A, B}} of sizes
#' \eqn{n_g}, \eqn{X_g} the \eqn{n_g \times (p + 1)}{n_g x (p + 1)}
#' design of group \eqn{g} with a constant first and \eqn{y_g} its
#' outcomes. Then \eqn{b_g = (X_g^\top X_g)^{-1} X_g^\top y_g}{b_g =
#' (X_g'X_g)^-1 X_g'y_g}, \eqn{V_g = \hat\sigma^2_g (X_g^\top
#' X_g)^{-1}}{V_g = sigma2_g (X_g'X_g)^-1} with \eqn{\hat\sigma^2_g =
#' \lVert y_g - X_g b_g \rVert^2 / (n_g - p - 1)}{sigma2_g = ||y_g - X_g
#' b_g||^2 / (n_g - p - 1)}, \eqn{V(\bar x_g) = S_g / n_g}{V(xbar_g) = S_g
#' / n_g} with \eqn{S_g} the sample covariance of the covariates
#' (divisor \eqn{n_g - 1}; row and column of the constant 0),
#' \eqn{V(D) = V(\bar x_A) + V(\bar x_B)}{V(D) = V(xbar_A) + V(xbar_B)}
#' and \eqn{V(\Delta) = V_A + V_B}{V(Delta) = V_A + V_B}. So
#' \eqn{\mathrm{se}(\mathrm{exp})^2 = b_B^\top V(D) b_B + D^\top V_B
#' D}{se(exp)^2 = b_B' V(D) b_B + D' V_B D}, and likewise for each part
#' with its own pair; on a line of `by` the variance is \eqn{D_j^2
#' [V_B]_{jj} + b_{B,j}^2 [V(D)]_{jj}}{D_j^2 [V_B]_jj + b_B,j^2 [V(D)]_jj}
#' (`expse`) and \eqn{\bar x_{A,j}^2 [V(\Delta)]_{jj} + \Delta_j^2
#' [V(\bar x_A)]_{jj}}{xbar_A,j^2 [V(Delta)]_jj + Delta_j^2
#' [V(xbar_A)]_jj} (`unexpse`). The gap's \eqn{s_g^2} has divisor
#' \eqn{n_g - 1}.
#'
#' \strong{Algorithm.} Each group's least squares fit is a Householder
#' QR factorisation in closed form (no iteration), means and sums with
#' compensated summation; a column whose remaining norm is below
#' \eqn{10^{-9}}{1e-9} of its norm (collinear covariates within a group,
#' or a covariate constant in a group) is refused. \eqn{O(n p^2)}{O(n
#' p^2)}.
#'
#' \strong{Assumptions.} The parts are exact identities of the fitted
#' means; reading them as effects assumes the linear model holds in each
#' group with the same covariates. The standard errors treat the two
#' groups, and the means and coefficients within each, as independent,
#' and leave out the term
#' \eqn{\mathrm{tr}(V_u V_w)}{tr(V_u V_w)} of smaller order, as Jann (2008)
#' does. The unexplained part is what the model's covariates do
#' not account for. It is not a measure of discrimination: it holds every
#' influence the covariates miss, and the covariates can themselves carry
#' earlier unequal treatment.
#'
#' Errors: outcomes or covariates not finite, a factor or text column in
#' `x`, rows of `x` not matching `y`, `grp` without exactly two groups, a
#' group with no more cases than coefficients, a `ref` that names neither
#' group, `conf` outside (0, 1).
#'
#' A regression of the outcome on group given qualifications, of which the
#' unexplained part is one form, is the test of conditional demographic parity
#' in Barocas, Hardt and Narayanan (2023, Table 7.1, row 6); the table notes its
#' weak moral justification.
#'
#' @param y The outcomes: finite numbers, one per case.
#' @param x The covariates: `NULL` (the constant only), a numeric vector, a
#'   numeric matrix with one row per case, or a data frame of numeric
#'   columns; a constant is added. Factors are refused: code them as
#'   indicator columns.
#' @param grp The group of each case: labels, exactly two groups, each
#'   with more cases than coefficients.
#' @param ref Group B, whose coefficients price the explained part of the
#'   first decomposition: its label, or its position from 1 among the two
#'   (in the order of `grp`); the other is group A. Default 1.
#' @inheritParams fair
#' @return A list: `groups`, the labels of `a` and `b`; `means`, a data
#'   frame with one row per term (`const` first): `term`, `a`, `b`; `coef`:
#'   `term`, `a`, `ase`, `b`, `bse`; `dec`, one row per part (`gap`, `exp`,
#'   `unexp`, `expa`, `unexpa`, `endow`, `coef`, `inter`): `part`, `est`,
#'   `se` and the normal interval `lo`, `hi`; `by`: `term`, `exp`, `expse`,
#'   `unexp`, `unexpse` and `shift`.
#' @references Oaxaca, R. (1973). Male-female wage differentials in urban
#'   labor markets. *International Economic Review*, 14(3), 693-709.
#'   \doi{10.2307/2525981}
#'
#'   Blinder, A. S. (1973). Wage discrimination: reduced form and
#'   structural estimates. *Journal of Human Resources*, 8(4), 436-455.
#'   \doi{10.2307/144855}
#'
#'   Oaxaca, R. L. and Ransom, M. R. (1999). Identification in detailed
#'   wage decompositions. *Review of Economics and Statistics*, 81(1),
#'   154-157. \doi{10.1162/003465399767923908}
#'
#'   Jann, B. (2008). The Blinder-Oaxaca decomposition for linear
#'   regression models. *The Stata Journal*, 8(4), 453-479.
#'   \doi{10.1177/1536867X0800800401}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' g <- rep(c("a", "b"), each = 200)
#' sev <- rnorm(400, ifelse(g == "a", 5, 4))
#' pri <- rpois(400, ifelse(g == "a", 2, 1))
#' len <- 2 + 0.8 * sev + 0.5 * pri + (g == "a") + rnorm(400)
#' r <- oaxbd(len, data.frame(sev, pri), g, ref = "b")
#' r$dec
#' @export
oaxbd <- function(y, x, grp, ref = 1, conf = 0.95) {
  .Call(C_clab_r_oaxbd, y, x, grp, ref, conf)
}
