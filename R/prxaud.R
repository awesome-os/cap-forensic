#' Proxy audit: how far the predictors stand in for a protected attribute
#'
#' Leaving race out of a risk model does not keep it out of the
#' predictions when other predictors carry it (Berk and Hyatt 2015, V;
#' Kleinberg et al. 2018, V.A.2). `prxaud()` measures (a) how well the
#' predictors recover the attribute, as the cross-fitted area under the
#' ROC curve of a model of `grp` on `x`, and (b) what dropping each
#' predictor, or each set of predictors, costs in out-of-fold accuracy for
#' `y` and changes in the gaps between the groups at a cut. It reports the
#' trade; it does not choose, and it does not say whether a predictor
#' may lawfully be used. With `nperm` it tests whether the predictors
#' recover the attribute better than chance: the adversarial (information
#' flow) test of Barocas, Hardt and Narayanan (2023, ch. 7), by the
#' permutation test of Ojala and Garriga (2010).
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1..n} with predictors \eqn{x_i \in
#' \mathbb{R}^p}{x_i in R^p}, an outcome \eqn{y_i \in \{0, 1\}}{y_i = 0 or
#' 1} and a group \eqn{a_i \in \{0, 1\}}{a_i = 0 or 1} (`grp`: the
#' second label in sorted order is 1). The cases are cut into \eqn{K}
#' folds (`nfold`) of sizes differing by at most one;
#' \eqn{\hat f^{(-k)}}{f^(-k)} is the learner fitted without fold
#' \eqn{k}, and \eqn{\hat p_i = \hat f^{(-k(i))}(x_i)}{p_i =
#' f^(-k(i))(x_i)} the out-of-fold prediction.
#' Learners: `"logit"`, the logistic regression of [lgtreg()] (with an
#' intercept), \eqn{\hat p = 1 / (1 + e^{-x^\top \hat\beta})}{p = 1 / (1 +
#' exp(-x'b))}; `"forest"`, the regression forest of [rfor()] on the 0/1
#' outcome with `ntree` trees and its other defaults, seed `seed`.
#'
#' @section Quantities:
#' (a) `auc`: \eqn{\mathrm{AUC}(\hat q, a)}{AUC(q, a)} with \eqn{\hat q}{q}
#' the out-of-fold prediction of \eqn{a} from all of \eqn{x}; 0.5 is no
#' recovery, 1 perfect. (b) For the full model and each set \eqn{S}
#' dropped, from \eqn{\hat p}{p} fitted on the other columns:
#' \deqn{\mathrm{brier} = \frac1n \sum_i (\hat p_i - y_i)^2, \qquad
#'   \mathrm{auc} = \frac{\sum_{y_i = 1} \mathrm{rk}_i - n_1 (n_1 + 1) /
#'   2}{n_1 n_0},}{brier = sum_i (p_i - y_i)^2 / n, auc = (sum over y_i =
#'   1 of rk_i - n1 (n1 + 1) / 2) / (n1 n0),}
#' with \eqn{\mathrm{rk}}{rk} the midranks of \eqn{\hat p}{p} (ties count
#' one half), and at the cut \eqn{t} (`cut`; by default the share of
#' \eqn{y = 1}), with \eqn{f_i = 1(\hat p_i \ge t)}{f_i = 1(p_i >= t)},
#' the gaps group 1 less group 0 in the flagged share, the false positive
#' rate \eqn{P(f = 1 \mid y = 0)}{P(f = 1 | y = 0)} and the false negative
#' rate \eqn{P(f = 0 \mid y = 1)}{P(f = 0 | y = 1)} (`gflag`, `gfpr`,
#' `gfnr`; the measures of [fair()] and [fairdf()]); the `d` columns are
#' each row less the full model's.
#'
#' @section Test of recovery:
#' The null hypothesis is that \eqn{x} and \eqn{a} are independent
#' (within strata, with `strata`). The statistic is the cross-fitted
#' `auc` of (a). With `nperm` above 0, the labels \eqn{a} are permuted
#' at random among the cases of each stratum `nperm` times, the model of
#' \eqn{a} on \eqn{x} refitted on the same folds, and
#' \deqn{p = \frac{1 + \#\{b : \mathrm{AUC}^{(b)} \ge
#'   \mathrm{AUC}\}}{1 + \mathrm{nperm}}}{p = (1 + #(b : AUC(b) >=
#'   AUC)) / (1 + nperm)}
#' (Ojala and Garriga's test 1; ties within \eqn{10^{-9}}), one-sided and
#' exact in size as a randomisation test. Replicate \eqn{b} draws
#' `cunif(n, s_b)`, \eqn{s_b} from `cunif(nperm, seed)` as in [jdgbal()],
#' and gives the labels of each stratum, in row order, to its cases in
#' ascending order of their uniforms. Only two groups and the AUC are
#' handled (no multiclass accuracy). Cost: `nperm` times \eqn{K} fits.
#'
#' @section Variance and algorithm:
#' No standard errors: a change smaller than the fold-to-fold noise (try
#' another `seed`) is not a finding. The folds come from `cunif(n,
#' seed)`: the cases in ascending order of their uniforms are dealt to
#' folds 1, 2, ..., K, 1, 2, ... in turn, so the command line and Python
#' use the same folds. Cost: \eqn{K (2 + \#\mathrm{sets})}{K (2 +
#' number of sets)} fits.
#'
#' @section Assumptions:
#' Cross-fitting estimates the accuracy of the learner trained on
#' \eqn{(K - 1) / K} of the data. A low `auc` in (a) means these
#' predictors, with this learner, do not recover the attribute well; it
#' does not mean another learner could not.
#'
#' @section Edge cases:
#' Columns that are linear combinations of others (with the intercept)
#' are refused for `"logit"`, naming the column; a fold whose logistic fit
#' does not converge (separated outcomes) is refused, naming the model and
#' the fold (`"forest"` has no such failure). Missing values are refused
#' unless `narm = TRUE`. No case weights.
#'
#' @param x The predictors: a numeric matrix or a data frame of numbers,
#'   one row per case; column names are used for `drop`.
#' @param y The outcome: 0 or 1, one per case.
#' @param grp The protected attribute: labels, exactly two groups.
#' @param drop `NULL` (each column in turn), or the columns to drop: names
#'   or numbers, each dropped in turn, or a list of such sets.
#' @param lrn The learner: `"forest"` (the default) or `"logit"`.
#' @param nfold The folds: a whole number from 2 to `n`. Default 5.
#' @param cut `NULL` (the share of `y` equal to 1), or the cut: one number.
#' @param ntree The trees of the forest: a whole number from 1. Default 500.
#' @param seed The seed of the folds, the forest and the permutations: a
#'   whole number from 0. Default 1.
#' @param nperm The permutations of the test of recovery: a whole number
#'   from 0 (no test, the default).
#' @param strata `NULL`, or the strata within which `grp` is permuted
#'   (precinct, say): labels.
#' @inheritParams cntrct
#' @return A list of class `prxaud`: `auc`, the recovery of `grp`;
#'   `pperm`, its permutation p-value (`NA` without `nperm`); `nperm`;
#'   `tab`, a data frame with a row for the full model (`drop` `""`) and
#'   one per set dropped (`drop` the names joined by `+`, `brier`, `auc`,
#'   `gflag`, `gfpr`, `gfnr`, `dbrier`, `dauc`, `dflag`, `dfpr`, `dfnr`);
#'   `cut`, `lrn`, `nfold`, `seed`, `n`, `ndrop`.
#' @references Berk, R. A. and Hyatt, J. (2015). Machine learning
#'   forecasts of risk to inform sentencing decisions. *Federal Sentencing
#'   Reporter*, 27(4), 222-228. \doi{10.1525/fsr.2015.27.4.222}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#'
#'   Ojala, M. and Garriga, G. C. (2010). Permutation tests for studying
#'   classifier performance. *Journal of Machine Learning Research*, 11,
#'   1833-1863.
#'
#'   Datta, A., Tschantz, M. C. and Datta, A. (2015). Automated
#'   experiments on ad privacy settings. *Proceedings on Privacy Enhancing
#'   Technologies*, 2015(1), 92-112. \doi{10.1515/popets-2015-0007}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [fair()], [fairdf()], [suplrn()], [lgtreg()], [rfor()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' n <- 400
#' a <- rbinom(n, 1, 0.5)
#' x <- cbind(prior = rpois(n, 1 + a), age = rnorm(n, 30, 8),
#'            noise = rnorm(n))
#' y <- rbinom(n, 1, plogis(-1 + 0.5 * x[, "prior"] - 0.03 * x[, "age"]))
#' prxaud(x, y, a, lrn = "logit")
#' @export
prxaud <- function(x, y, grp, drop = NULL, lrn = "forest", nfold = 5,
                   cut = NULL, ntree = 500, seed = 1, nperm = 0,
                   strata = NULL, narm = FALSE) {
  fn <- "prxaud"
  x <- .j2x(x, fn)
  n <- nrow(x)
  y <- .j2ym(y, fn, n)
  if (ncol(y) != 1L) .ckstop(fn, "`y` must be one outcome")
  gl <- .j2l(grp, "grp", fn, n)
  st <- if (!is.null(strata)) .j2l(strata, "strata", fn, n)
  keep <- .j2keep(list(x = x, y = y, grp = gl, strata = st), narm, fn)
  x <- x[keep, , drop = FALSE]
  y <- y[keep, 1L]
  gl <- gl[keep]
  lev <- sort(unique(gl), method = "radix")
  if (length(lev) != 2L) .ckstop(fn, "`grp` must hold exactly two groups")
  a <- as.numeric(gl == lev[[2L]])
  if (length(unique(y)) != 2L) .ckstop(fn, "`y` must take both values")
  lrn <- .ckarg(lrn, c("forest", "logit"), "lrn", fn)
  nfold <- .cknum(nfold, "nfold", fn, min = 2, max = nrow(x), whole = TRUE)
  ntree <- .cknum(ntree, "ntree", fn, min = 1, max = 1e6, whole = TRUE)
  seed <- .cknum(seed, "seed", fn, min = 0, max = .Machine$integer.max,
                 whole = TRUE)
  cut <- if (is.null(cut)) mean(y) else .cknum(cut, "cut", fn)
  nperm <- .cknum(nperm, "nperm", fn, min = 0, max = 1e6, whole = TRUE)
  sets <- .j2sets(drop, colnames(x), fn)
  if (lrn == "logit") .j2coll(x, fn)
  fold <- .j2fold(nrow(x), nfold, seed)
  fit <- function(cols, out, what) {
    .j2oof(x[, cols, drop = FALSE], out, fold, lrn, ntree, seed, what, fn)
  }
  all <- seq_len(ncol(x))
  rows <- lapply(c(list(integer(0)), sets), function(s) {
    wh <- .j2wh(s, colnames(x))
    # note: with every column dropped the prediction is the share of 1s
    p <- if (length(setdiff(all, s))) fit(setdiff(all, s), y, wh) else
      rep(mean(y), length(y))
    .j2met(p, y, a, cut)
  })
  tab <- .j2dtab(do.call(rbind, rows), sets, colnames(x))
  ag <- .j2auc(fit(all, a, "of `grp`"), a)
  pp <- .j2pp(function(ap) .j2auc(fit(all, ap, "of permuted `grp`"), ap),
              a, if (!is.null(st)) st[keep], ag, nperm, seed)
  structure(list(auc = ag, pperm = pp, nperm = nperm, tab = tab,
                 cut = cut, lrn = lrn, nfold = nfold, seed = seed,
                 n = nrow(x), ndrop = sum(!keep)),
            class = "prxaud")
}

#' @export
print.prxaud <- function(x, ...) {
  cat(sprintf("prxaud: %d cases; the predictors recover `grp` with AUC %.4g\n",
              x[["n"]], x[["auc"]]))
  print(x[["tab"]], row.names = FALSE)
  invisible(x)
}

#' The words naming the prediction of `y` without the columns `s` of the
#' names `nm`, for the messages of prxaud().
#' @keywords internal
#' @noRd
.j2wh <- function(s, nm) {
  if (length(s)) {
    paste0("of `y` without ", .j2lab(s, nm))
  } else {
    "of `y`"
  }
}

#' The table of prxaud(): each set's change from the full set (`d` columns)
#' and the label of the columns dropped.
#' @keywords internal
#' @noRd
.j2dtab <- function(tab, sets, nm) {
  base <- tab[1L, ]
  for (k in c("brier", "auc", "gflag", "gfpr", "gfnr")) {
    tab[[paste0("d", sub("^g", "", k))]] <- tab[[k]] - base[[k]]
  }
  cbind(drop = c("", vapply(sets, .j2lab, "", nm)), tab)
}

#' The permutation p-value of the statistic t0 = stat(a): a permuted
#' within strata st (NULL: one), nperm times; NA without permutations.
#' @noRd
.j2pp <- function(stat, a, st, t0, nperm, seed) {
  if (nperm == 0) {
    return(NA_real_)
  }
  stc <- if (is.null(st)) rep(1L, length(a)) else
    match(st, sort(unique(st), method = "radix"))
  o0 <- order(stc)
  hit <- 0
  for (e in .j2each(nperm, seed)) {
    ap <- a
    ap[order(stc, cunif(length(a), e))] <- a[o0]
    tb <- stat(ap)
    if (is.finite(tb) && tb >= t0 - 1e-9) hit <- hit + 1
  }
  (1 + hit) / (1 + nperm)
}

#' The predictors as a numeric matrix with column names.
#' @noRd
.j2x <- function(x, fn) {
  if (is.data.frame(x)) {
    if (!all(vapply(x, is.numeric, TRUE))) {
      .ckstop(fn, "`x` must be numbers (a numeric matrix or data frame)")
    }
    x <- as.matrix(x)
  }
  if (!is.numeric(x) || !is.matrix(x) || !nrow(x) || !ncol(x)) {
    .ckstop(fn, "`x` must be numbers (a numeric matrix or data frame)")
  }
  if (any(is.infinite(x))) .ckstop(fn, "`x` must be finite")
  nm <- colnames(x)
  if (is.null(nm)) nm <- paste0("x", seq_len(ncol(x)))
  if (anyNA(nm) || anyDuplicated(nm) || !all(nzchar(nm))) {
    .ckstop(fn, "the columns of `x` must have distinct names")
  }
  storage.mode(x) <- "double"
  colnames(x) <- nm
  x
}

#' The sets of columns dropped, as lists of column numbers.
#' @noRd
.j2sets <- function(drop, nm, fn) {
  if (is.null(drop)) {
    return(as.list(seq_along(nm)))
  }
  if (!is.list(drop)) drop <- as.list(drop)
  lapply(drop, function(s) {
    j <- if (is.character(s)) match(s, nm) else
      if (is.numeric(s) && all(s == round(s))) as.integer(s) else NA
    if (!length(j) || anyNA(j) || any(j < 1L | j > length(nm))) {
      .ckstop(fn, "`drop` must name columns of `x` (names or numbers)")
    }
    sort(unique(j))
  })
}

#' The names of the columns of s joined by "+".
#' @noRd
.j2lab <- function(s, nm) {
  paste(nm[s], collapse = "+")
}

#' Refuses a column that is a linear combination of the intercept and
#' the columns before it.
#' @noRd
.j2coll <- function(x, fn) {
  z <- cbind(1, x)
  for (j in seq_len(ncol(x))) {
    if (qr(z[, seq_len(j + 1L), drop = FALSE])$rank < j + 1L) {
      .ckstop(fn, paste("column `%s` of `x` is a linear combination of the",
                        "intercept and the columns before it"),
              colnames(x)[[j]])
    }
  }
}

#' The fold of each case: in ascending order of cunif(n, seed), dealt to
#' folds 1..K in turn.
#' @noRd
.j2fold <- function(n, k, seed) {
  f <- integer(n)
  f[order(cunif(n, seed))] <- rep_len(seq_len(k), n)
  f
}

#' Out-of-fold predictions of out from x.
#' @noRd
.j2oof <- function(x, out, fold, lrn, ntree, seed, what, fn) {
  p <- numeric(length(out))
  for (k in sort(unique(fold))) {
    te <- fold == k
    xt <- x[!te, , drop = FALSE]
    yt <- out[!te]
    p[te] <- if (lrn == "logit") {
      b <- tryCatch(lgtreg(xt, yt)$coef, error = function(e) {
        if (.istl(e)) stop(e)
        .ckstop(fn, "the logistic fit %s found no fit in fold %d (%s)",
                what, k,
                sub("^lgtreg: ", "", sub("\\.$", "", conditionMessage(e))))
      })
      stats::plogis(drop(cbind(1, x[te, , drop = FALSE]) %*% b))
    } else {
      rfor(xt, yt, newx = x[te, , drop = FALSE], ntree = ntree,
           seed = seed)$pred
    }
  }
  p
}

#' Brier score, AUC and the gaps between the groups at the cut.
#' @noRd
.j2met <- function(p, y, a, cut) {
  f <- p >= cut
  gap <- function(s) mean(f[a == 1 & s]) - mean(f[a == 0 & s])
  data.frame(brier = mean((p - y)^2), auc = .j2auc(p, y),
             gflag = gap(rep(TRUE, length(y))), gfpr = gap(y == 0),
             gfnr = -gap(y == 1))
}
