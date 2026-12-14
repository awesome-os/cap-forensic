#' Elastic net by coordinate descent, with cross-validation
#'
#' Fits a regression that shrinks coefficients towards zero, and sets
#' some exactly to zero, so that a model with many candidate predictors
#' stays stable and keeps only those that help prediction. It fits the
#' lasso, ridge and elastic net path by cyclical coordinate
#' descent, for a numeric (gaussian) or a 0/1 (binomial) outcome, and
#' cross-validates it over folds the caller supplies. The objective, the
#' standardisation of the columns and the scale of `lambda` are those of
#' 'glmnet', so that with the same `lambda` and the same folds the two give
#' the same coefficients, up to their convergence thresholds: the gaussian
#' family minimises \deqn{\frac{1}{2n} \sum_i (y_i - a_0 - x_i' b)^2 +
#' \lambda P(b),}{(1 / 2n) sum_i (y_i - a0 - x_i'b)^2 + lambda P(b),} the
#' binomial family \deqn{-\frac{1}{n} \sum_i \big[y_i \eta_i - \log(1 +
#' e^{\eta_i})\big] + \lambda P(b), \quad \eta_i = a_0 + x_i' b,}{
#' -(1 / n) sum_i (y_i eta_i - log(1 + exp(eta_i))) + lambda P(b),
#' eta_i = a0 + x_i'b,}
#' with \deqn{P(b) = \sum_j \Big[\frac{1 - \alpha}{2} (s_j
#' b_j)^2 + \alpha |s_j b_j|\Big],}{P(b) = sum_j ((1 - alpha) / 2 (s_j
#' b_j)^2 + alpha |s_j b_j|),} \eqn{s_j} the population standard deviation
#' of column \eqn{j} and \eqn{\alpha}{alpha} the mixing parameter `alpha`.
#' For the gaussian family
#' the outcome is scaled to unit variance while fitting, as 'glmnet' does.
#' The intercept is never penalised; a constant column keeps a zero coefficient.
#'
#' Speed against accuracy: `tol` and `maxit` set how far the descent
#' goes. The default `tol = 1e-7` is glmnet's; `tol = 1e-20, maxit = 1e7`
#' is the exact setting, which reproduces glmnet run at the same threshold
#' to 1e-8 in every coefficient (tests). Between the two, the penalised
#' objective at each penalty differs by less than 1e-6 of its value
#' (tested on the gaussian and binomial paths). `nlam` and `lmr` set the
#' length and the end of a path chosen here, and `scr` the screening of a
#' binomial path.
#'
#' Each coordinate step is the minimiser of its one-dimensional objective,
#' by soft-thresholding, the proximal map of the absolute value: see
#' `proof("enpath")`. In the standardised gaussian problem, with
#' \eqn{z_j} the inner product of column \eqn{j} with the partial residual
#' over \eqn{n}, \deqn{b_j \leftarrow \frac{S(z_j, \lambda \alpha)}{1 +
#' \lambda (1 - \alpha)}, \quad S(z, \gamma) = \mathrm{sign}(z) (|z| -
#' \gamma)_+.}{b_j <- S(z_j, lambda alpha) / (1 + lambda (1 - alpha)),
#' S(z, g) = sign(z) max(|z| - g, 0).}
#'
#' @section Case weights:
#' With case weights \eqn{w_i > 0} (`w`), each fit (the path, and the
#' path of each fold) uses its rows' shares \eqn{v_i = w_i / \sum_k w_k}{v_i
#' = w_i / sum_k w_k} of the weight in place of \eqn{1/n}{1/n}: the
#' column means and population standard deviations \eqn{\bar x_j =
#' \sum_i v_i x_{ij}}{xbar_j = sum_i v_i x_ij} and \eqn{s_j^2 = \sum_i
#' v_i (x_{ij} - \bar x_j)^2}{s_j^2 = sum_i v_i (x_ij - xbar_j)^2} (and
#' the mean and standard deviation of a gaussian outcome), and the losses
#' \deqn{\frac{1}{2} \sum_i v_i (y_i - a_0 - x_i' b)^2 \quad
#' \mathrm{and} \quad -\sum_i v_i \big[y_i \eta_i - \log(1 +
#' e^{\eta_i})\big],}{(1/2) sum_i v_i (y_i - a0 - x_i'b)^2 and -sum_i v_i
#' (y_i eta_i - log(1 + exp(eta_i))),}
#' so that the largest penalty of a path is \eqn{\max_j |\sum_i v_i
#' (x_{ij} - \bar x_j)(y_i - \bar y)| / (s_j \alpha)}{max_j |sum_i v_i
#' (x_ij - xbar_j)(y_i - ybar)| / (s_j alpha)} (over \eqn{\alpha}{alpha}
#' at least 0.001). A fold's held-out loss is the weighted mean
#' \eqn{L_f = \sum_{i \in f} w_i \ell_i / W_f}{L_f = sum_(i in f) w_i l_i /
#' W_f}, \eqn{W_f = \sum_{i \in f} w_i}{W_f = sum_(i in f) w_i}, and
#' \deqn{\mathrm{cvm} = \frac{\sum_f W_f L_f}{\sum_f W_f}, \qquad
#' \mathrm{cvsd} = \sqrt{\frac{\sum_f W_f (L_f - \mathrm{cvm})^2}{(F - 1)
#' \sum_f W_f}},}{cvm = sum_f W_f L_f / sum_f W_f, cvsd = sqrt(sum_f W_f
#' (L_f - cvm)^2 / ((F - 1) sum_f W_f)),}
#' with \eqn{F} folds. This is `glmnet(weights = w)` and
#' `cv.glmnet(weights = w)` (tests: to 1e-8 at the exact setting); without
#' `w` every row weighs 1 and the formulas above are those of the
#' unweighted fit. Only the ratios of the weights matter. A whole-number
#' weight is that many copies of the row, the copies in the row's fold
#' (tests). The weights are taken as given: they are not a sampling
#' design, and no variance is computed from them.
#'
#' The coefficients at a penalty chosen by cross-validation are for
#' prediction; they are biased towards zero and come with no standard
#' errors, and a predictor left at zero is not shown to have no effect.
#' A risk score built on records inherits what the records leave out.
#'
#' The binomial fit is a proximal Newton method: iteratively reweighted
#' least squares around coordinate descent over the active columns, with
#' the optimality conditions checked over every column before a `lambda`
#' is left. The gaussian fit updates the
#' gradient through the column inner products, formed only for the
#' columns that enter the model.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with predictors \eqn{x_i \in
#' \mathbb{R}^p}{x_i} and outcome \eqn{y_i}; case weights \eqn{w_i};
#' \eqn{\beta_0}{b0}, \eqn{\beta}{b} the coefficients, \eqn{\lambda}{lambda}
#' the penalty and \eqn{\alpha}{alpha} the mixing parameter of the elastic
#' net penalty \eqn{\lambda[(1 - \alpha) \lVert\beta\rVert_2^2 / 2 +
#' \alpha \lVert\beta\rVert_1]}{lambda ((1 - alpha) |b|_2^2 / 2 + alpha
#' |b|_1)}.
#'
#' @section Assumptions:
#' The penalised fit is an algorithm, defined for any data. Its use for
#' prediction assumes new rows like the old;
#' the coefficients are not effects (see below), and no standard errors
#' or tests are given.
#'
#' @param x The predictors: a numeric matrix, one row per observation,
#'   with no missing values.
#' @param y The outcome: one finite number per row of `x`; 0 or 1 for the
#'   binomial family.
#' @inheritParams mlpfit
#' @param alpha The mixing parameter, from 0 (ridge) to 1 (lasso). Default `1`.
#' @param lambda `NULL` (the default) for a path chosen here (see `nlam`
#'   and `lmr`), or the penalties to fit: non-negative numbers in
#'   decreasing order.
#' @param nlam When `lambda` is `NULL`, the number of penalties on the
#'   path: one whole number from 1 to 67108864 (2^26). Default `100`.
#' @param lmr When `lambda` is `NULL`, the smallest penalty as a share of
#'   the largest: one number strictly between 0 and 1, or `NULL` for 1e-4
#'   when `x` has more rows than columns and 0.01 otherwise. The path runs
#'   from the smallest penalty that zeroes every coefficient down to `lmr`
#'   times it, evenly spaced on the log scale, and stops early as 'glmnet'
#'   does: from the fifth penalty on, once the share of the deviance
#'   explained grows by less than 1e-5 of itself or exceeds 0.999.
#' @param fold `NULL` (the default) for no cross-validation, or the fold
#'   of each row: whole numbers from 1 to the number of folds (at least
#'   2), each fold used.
#' @param tol The convergence threshold: a pass that moves no standardised
#'   coefficient by more than `sqrt(tol)` (weighted by the curvature, for
#'   the binomial family) ends the descent. One positive number.
#'   Default `1e-07`.
#' @param maxit The most passes over the columns, in all: one whole number.
#'   Default `1e5`.
#' @param scr `TRUE` to screen the columns of a binomial path by the
#'   sequential strong rule of Tibshirani et al. (2012) before each penalty
#'   (faster; the optimality conditions are still checked over every
#'   column, so the solution does not change), `FALSE` to cycle over the
#'   active columns only. Ignored for the gaussian family. Default `TRUE`.
#' @param w `NULL` (every row 1), or the case weight of each row: positive
#'   finite numbers (see the section on case weights).
#' @return A list: `lambda`, the penalties fitted; `a0`, the intercepts;
#'   `beta`, a matrix of coefficients with one column per penalty and one
#'   row per column of `x`; and, when `fold` is given, `cvm` and `cvsd`, the
#'   mean held-out loss (squared error, or the binomial deviance with
#'   probabilities kept within 1e-5 of 0 and 1) and its standard error over
#'   folds, computed as 'glmnet' computes them, `lmin`, the penalty at the
#'   minimum, and `l1se`, the largest penalty within one standard error of
#'   it; these four are `NULL` without folds. The list has class `enpath`,
#'   whose `plot()` draws the coefficient paths against
#'   \eqn{\log\lambda}{log(lambda)} and, with folds, the cross-validated
#'   loss with one standard error either side and dashed and dotted lines
#'   at `lmin` and `l1se` (see [plotm]).
#' @seealso [lgtreg()] for an unpenalised logistic fit with standard errors.
#' @section Coefficients are not effects:
#'   The Golub Capital Social Impact Lab (2023, sec. 2.2.1) explains why
#'   coefficients selected by the lasso should not be read as effects: omitted
#'   variable bias, which refitting on the selected covariates does not remove.
#' @references Friedman, J., Hastie, T. and Tibshirani, R. (2010).
#'   Regularization paths for generalized linear models via coordinate
#'   descent. *Journal of Statistical Software*, 33(1), 1-22.
#'   \doi{10.18637/jss.v033.i01}
#'
#'   Tibshirani, R., Bien, J., Friedman, J., Hastie, T., Simon, N., Taylor,
#'   J. and Tibshirani, R. J. (2012). Strong rules for discarding predictors
#'   in lasso-type problems. *Journal of the Royal Statistical Society:
#'   Series B*, 74(2), 245-266. \doi{10.1111/j.1467-9868.2011.01004.x}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(200 * 5), 200)
#' y <- x[, 1] - 0.5 * x[, 2] + rnorm(200)
#' f <- enpath(x, y, nlam = 20, fold = rep(1:5, 40))
#' f$lmin
#' f$beta[, f$lambda == f$lmin]
#' @export
enpath <- function(x, y, fam = "gaussian", alpha = 1, lambda = NULL,
                  nlam = 100, lmr = NULL, fold = NULL, tol = 1e-7,
                  maxit = 1e5, scr = TRUE, w = NULL) {
  r <- .Call(C_clab_r_enpath, x, y, fam, alpha, lambda, nlam, lmr, fold, tol,
             maxit, scr, w)
  class(r) <- "enpath"
  r
}

#' Logistic regression
#'
#' How the chance of a 0/1 outcome (rearrest, say) moves with the
#' predictors, on the log-odds scale. Maximum likelihood for a 0/1
#' outcome and a logit link, \deqn{\Pr(y_i = 1) = \frac{1}{1 +
#' e^{-\eta_i}}, \quad \eta_i = \beta_0 + x_i' \beta, \quad \ell =
#' \sum_i \big[y_i \eta_i - \log(1 + e^{\eta_i})\big],}{
#' Pr(y_i = 1) = 1 / (1 + exp(-eta_i)), eta_i = b0 + x_i'b,
#' l = sum_i (y_i eta_i - log(1 + exp(eta_i))),}
#' by Newton's method on the design with centred columns,
#' the method `glm()` uses with `family = binomial()` when the columns are
#' not collinear. Each step solves \eqn{(Z' W Z) \delta = Z' (y -
#' \hat\pi)}{(Z'WZ) delta = Z'(y - pi)}, with \eqn{Z} the design,
#' \eqn{\hat\pi}{pi} the fitted chances and \eqn{W} the diagonal of
#' \eqn{\hat\pi (1 - \hat\pi)}{pi (1 - pi)}. Standard errors come from
#' the inverse Fisher information \eqn{(Z' W Z)^{-1}}{(Z'WZ)^(-1)}, and
#' `dev` is \eqn{-2 \ell}{-2 l}. A coefficient is a change in log-odds per
#' unit of its predictor, the others held; \eqn{e^{\beta}}{exp(b)} is the
#' odds ratio. A predictor that separates the outcomes perfectly has no
#' finite estimate: the fit then stops with an error (no convergence
#' within `maxit` steps), as it does for collinear columns.
#'
#' Case weights \eqn{w_i} (`w`) multiply each row's term:
#' \eqn{\ell = \sum_i w_i \big[y_i \eta_i - \log(1 + e^{\eta_i})\big]}{l =
#' sum_i w_i (y_i eta_i - log(1 + exp(eta_i)))}, \eqn{W} becomes the
#' diagonal of \eqn{w_i \hat\pi_i (1 - \hat\pi_i)}{w pi (1 - pi)}, the
#' columns are centred at their weighted means, and the step solves
#' \eqn{(Z' W Z) \delta = Z' \mathrm{diag}(w) (y - \hat\pi)}{(Z'WZ) delta
#' = Z' diag(w) (y - pi)}: the fit of `glm(..., weights = w)`. A weight
#' of \eqn{k} is \eqn{k} copies of the row, and so the standard errors
#' treat the weights as frequencies; for costs of errors (Berk 2019,
#' section 5.3: a weight for the positives and another for the negatives)
#' the coefficients are the cost-weighted fit, and those standard errors
#' are not those of a sample of the size of `x`.
#'
#' Kleinberg et al. (2018, sec. IV.A, Table II) compare such a logistic
#' regression with boosted trees on the same covariates: of the defendants in
#' the top percentile of predicted risk by the trees, 30.6 per cent are in the
#' top percentile by the logit, and those flagged by the logit alone have a
#' lower observed crime rate.
#'
#' Liu, Kafadar, Garrett and Yaffe (2020, ch. 21, sec. 21.3.4) review logistic
#' regression of eyewitness identification accuracy on system and estimator
#' variables.
#'
#' With a score (or its logit) and group indicators as columns, the group
#' coefficients give a logistic analogue of Cleary's criterion, a relaxation of
#' sufficiency; fitted within each group on the score alone it is the Platt
#' scaling by group of Barocas, Hardt and Narayanan (2023, ch. 3).
#'
#' @section Setting and notation:
#' Rows \eqn{i} with outcome \eqn{y_i \in \{0, 1\}}{y_i in {0, 1}},
#' predictors \eqn{x_i}, weights \eqn{w_i}, design \eqn{Z} (an intercept
#' and the predictors), \eqn{\eta_i = z_i'\beta}{eta_i = z_i'b},
#' \eqn{\hat\pi_i}{pi_i} the fitted chances, \eqn{\ell}{l} the log
#' likelihood.
#'
#' @section Algorithm:
#' Newton-Raphson as above, on centred columns, stopping when no
#' step moves a coefficient by more than `tol (1 + |coefficient|)` (or an
#' error after `maxit` steps).
#'
#' @section Assumptions:
#' Independent rows (given the predictors) with a logistic mean; the
#' standard errors are large-sample and model-based.
#'
#' @param x The predictors: a numeric matrix with more rows than columns
#'   plus one, with no missing values; an intercept is always added.
#' @param y The outcome: 0 or 1, one per row of `x`, both present.
#' @param tol Newton steps stop when none moves a coefficient by more than
#'   `tol (1 + |coefficient|)`: one positive number. Default `1e-10`.
#' @param maxit The most Newton steps: one whole number. Default `50`.
#' @param w `NULL` (every row 1), or the case weight of each row: positive
#'   numbers.
#' @return A list: `coef` and `se`, named numeric vectors with the
#'   intercept first, and `dev`, the residual deviance.
#' @references McCullagh, P. and Nelder, J. A. (1989). *Generalized Linear
#'   Models* (2nd ed.). Chapman and Hall. \doi{10.1007/978-1-4899-3242-6}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S.
#'   (2018). Human decisions and machine predictions. *The Quarterly Journal of
#'   Economics*, 133(1), 237-293. \doi{10.1093/qje/qjx032}
#'
#'   Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing new
#'   statistical approaches to eyewitness evidence. In Banks, D., Kafadar, K.,
#'   Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
#'   chapter 21. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-21}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(300 * 2), 300)
#' y <- rbinom(300, 1, plogis(0.5 + x[, 1] - x[, 2]))
#' lgtreg(x, y)$coef
#' @export
lgtreg <- function(x, y, tol = 1e-10, maxit = 50, w = NULL) {
  .Call(C_clab_r_lgtreg, x, y, tol, maxit, w)
}
