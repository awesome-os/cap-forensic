#' Search for a less discriminatory alternative among candidate models
#'
#' Among candidate risk models scored on the same cases, those whose loss
#' is within `eps` of the best form a near-optimal set; `ldasrc()` reports
#' the member with the smallest disparity between groups (a less
#' discriminatory alternative, in the sense of disparate-impact law) and
#' how far the disparity ranges among models that predict equally well
#' (model multiplicity; Black, Raghavan and Barocas 2022).
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{y_i \in \{0,
#' 1\}}{y_i in
#' {0, 1}}, group \eqn{g_i} (base group \eqn{b}), and \eqn{J} candidate
#' models with predictions \eqn{p_{ij}} (column \eqn{j} of `pred`;
#' probabilities, or 0/1 decisions), decisions \eqn{\delta_{ij} = 1\{p_{ij}
#' \ge t\}}{dec_ij = 1{p_ij >= t}}, \eqn{t} = `cut`. The predictions
#' should be out of sample (held-out or cross-fitted): `ldasrc()` takes
#' them as given and does not refit anything.
#'
#' @section Estimator:
#' Loss of model \eqn{j}: `"brier"` \eqn{L_j = n^{-1}\sum_i (p_{ij} -
#' y_i)^2}{L_j = mean((p_ij - y_i)^2)}; `"err"` \eqn{n^{-1}\sum_i
#' 1\{\delta_{ij} \ne y_i\}}{mean(dec_ij != y_i)}; `"cost"`
#' \eqn{n^{-1}\sum_i (c_{fp} \delta_{ij}(1 - y_i) + c_{fn} (1 -
#' \delta_{ij}) y_i)}{mean(c_fp dec_ij (1 - y_i) + c_fn (1 - dec_ij) y_i)}.
#' Disparity of model \eqn{j} for group \eqn{g}: with \eqn{r_g} the share
#' flagged (`"dp"`, `"di"`), the true positive rate (`"dtpr"`) or the
#' false positive rate (`"dfpr"`) of group \eqn{g}, the gap \eqn{r_g - r_b}
#' or, for `"di"`, the ratio \eqn{r_g / r_b}; with more than two groups the
#' model's disparity \eqn{D_j} is the gap of largest size (for `"di"`, the
#' ratio farthest from 1 on the log scale), signed. The near-optimal set
#' \deqn{S_\varepsilon = \{j : L_j \le \min_k L_k + \varepsilon\},}{S_eps =
#'   {j : L_j <= min_k L_k + eps},}
#' the best model \eqn{j^* = \arg\min L_j}{j* = argmin L_j} (the first on
#' ties) and the alternative \eqn{j^\dagger = \arg\min_{j \in
#' S_\varepsilon} |D_j|}{jdag = argmin over S_eps of |D_j|} (\eqn{|\log
#' D_j|}{|log D_j|} for `"di"`; ties broken by the smaller loss, then the
#' first). `range` is the smallest and largest \eqn{D_j} over
#' \eqn{S_\varepsilon}{S_eps}.
#'
#' @section Variance:
#' With `nboot` \eqn{> 0}, cases are drawn with replacement (paired: the
#' same cases for every model) and `boot` gives, for the alternative
#' against the best model, the difference in loss `dloss` \eqn{=
#' L_{j^\dagger} - L_{j^*}}{= L_jdag - L_j*} and in disparity `ddisp`, with
#' the replicates' standard deviation, percentile interval and the normal
#' p-value of est / se. The models compared are those chosen on the full
#' data (the selection itself is not redone in each replicate, so the
#' interval does not account for it).
#'
#' @section Assumptions and what is not done:
#' The search covers only the candidates given: a model outside them may
#' be better on both counts. Whether an alternative is legally "less
#' discriminatory" and "equally effective" is a legal question the numbers
#' inform but do not settle. Losses on the data used to fit the models
#' favour overfitted ones.
#'
#' @section Edge cases:
#' A rate with an empty denominator (no case with \eqn{y = 0} in a group,
#' for `"dfpr"`) makes the disparity `NaN`; such a model is never the
#' alternative. Missing values: refused unless `narm = TRUE`. Groups are
#' sorted as [fair()] sorts them.
#'
#' @section Relation to other functions:
#' The disparities are the gaps `dp`, `dtpr`, `dfpr` and ratio `di` of
#' [fairdf()] (against a fixed base group).
#'
#' @section Algorithm:
#' The loss and disparity of every model in closed form (\eqn{O(n J)}{O(n
#' J)}), the set and the choices by the rules above; with `nboot`, each
#' replicate one draw of \eqn{n} case indices (from `seed`) applied to
#' both chosen models.
#'
#' @param pred The candidate models' predictions: a numeric matrix or data
#'   frame, one column per model, one row per case (probabilities from 0 to
#'   1, or 0/1).
#' @param y The outcomes: 0 or 1.
#' @inheritParams cfair
#' @inheritParams fdrep
#' @param eps The tolerance on the loss defining the near-optimal set.
#'   Default `0.01`.
#' @param loss `"brier"`, `"err"` or `"cost"`. Default `"brier"`.
#' @param disp `"dfpr"`, `"dtpr"`, `"dp"` or `"di"`. Default `"dfpr"`.
#' @param cut The cut: a case is flagged when its prediction is at least
#'   `cut`. Default `0.5`.
#' @param base The base group: `NULL` for the first, a label or a position.
#' @param cost The costs of a false positive and a false negative, for
#'   `loss = "cost"`: two numbers from 0 (named `fp`, `fn`, or in that
#'   order). Default `c(fp = 1, fn = 1)`.
#' @return An object of class `ldasrc`, a list: `tab`, one row per model:
#'   `model`, `loss`, `disp`, `near` (in the near-optimal set), `best`,
#'   `alt`; `best` and `alt`, the two models' names; `range`, the smallest
#'   and largest disparity in the near-optimal set; `gaps`, a matrix of the
#'   gaps (models by non-base groups); `boot` with `nboot`; `base`, `n`,
#'   `ndrop`.
#' @references Black, E., Raghavan, M. and Barocas, S. (2022). Model
#'   multiplicity: opportunities, concerns, and solutions. *Proceedings of
#'   the 2022 ACM Conference on Fairness, Accountability, and
#'   Transparency*, 850-863. \doi{10.1145/3531146.3533149}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [fairdf()], [suplrn()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' y <- c(1, 1, 0, 0, 1, 0, 1, 0)
#' g <- rep(c("a", "b"), each = 4)
#' p <- cbind(m1 = c(1, 1, 1, 0, 1, 1, 1, 0), m2 = c(1, 1, 0, 0, 1, 1, 0, 0),
#'            m3 = c(1, 0, 0, 0, 1, 1, 1, 1))
#' ldasrc(p, y, g, eps = 0, loss = "err")
#' @export
ldasrc <- function(pred, y, grp, eps = 0.01,
                   loss = c("brier", "err", "cost"),
                   disp = c("dfpr", "dtpr", "dp", "di"), cut = 0.5,
                   base = NULL, cost = c(fp = 1, fn = 1), nboot = 0,
                   seed = NULL, level = 0.95, narm = FALSE) {
  fn <- "ldasrc"
  loss <- .ckmarg("loss", fn)
  disp <- .ckmarg("disp", fn)
  eps <- .cknum(eps, "eps", fn, min = 0)
  cut <- .cknum(cut, "cut", fn)
  cn <- names(cost)
  cost <- .cknum(cost, "cost", fn, scalar = FALSE, min = 0)
  if (length(cost) != 2L) .ckstop(fn, "`cost` must be two numbers")
  if (!is.null(cn) && setequal(cn, c("fp", "fn"))) {
    cost <- cost[match(c("fp", "fn"), cn)]
  }
  nboot <- .fmnb(nboot, fn)
  level <- .fmlev(level, fn)
  d <- .ldin(pred, y, grp, base, .ckflag(narm, "narm", fn), fn)
  o <- list(loss = loss, disp = disp, cut = cut, cost = unname(cost))
  st <- .ldstat(d, seq_along(d$y), o)
  near <- st$loss <= min(st$loss) + eps
  jb <- which.min(st$loss)
  key <- if (disp == "di") abs(log(st$disp)) else abs(st$disp)
  cand <- which(near & is.finite(key))
  # the least disparity, then the least loss, then the first model; two
  # disparities (or losses) within 1e-12 relative of one another are a tie:
  # gaps of +0.25 and -0.25 between two groups are equal in size, and the
  # last bit of either must not choose the model
  ja <- .ldalt(key, cand, st$loss)
  nm <- colnames(d$P)
  tab <- data.frame(model = nm, loss = st$loss, disp = st$disp, near = near,
                    best = seq_along(nm) == jb,
                    alt = seq_along(nm) %in% ja)
  fin <- st$disp[near & is.finite(st$disp)]
  rg <- if (length(fin)) range(fin) else c(NaN, NaN)
  out <- list(tab = tab, best = nm[jb], alt = nm[ja], range = rg,
              gaps = st$gaps, base = levels(d$g)[d$b], n = length(d$y),
              ndrop = d$ndrop)
  if (nboot > 0 && !is.na(ja)) {
    out$boot <- .ldboot(d, o, st, ja, jb, nboot, seed, level, fn)
  }
  structure(out, class = "ldasrc")
}

#' @export
print.ldasrc <- function(x, digits = 4, ...) {
  cat(sprintf("ldasrc: %d models, %d cases; best %s, alternative %s\n",
              nrow(x$tab), x$n, x$best, x$alt))
  print(x$tab, digits = digits, row.names = FALSE)
  invisible(x)
}

#' Checked inputs of ldasrc().
#' @noRd
.ldin <- function(pred, y, grp, base, narm, fn) {
  n <- length(y)
  if (!n) .ckstop(fn, "`y` must have at least one value")
  y <- .fmnum(y, n, "y", fn)
  if (any(!y %in% c(0, 1) & !is.na(y))) .ckstop(fn, "`y` must be 0 or 1")
  P <- .fmmat(pred, n, "pred", fn)
  if (!ncol(P)) .ckstop(fn, "`pred` must have at least one column")
  g <- .fmlab(grp, n, "grp", fn)
  bad <- is.na(y) | is.na(g) | rowSums(is.na(P)) > 0
  if (any(bad) && !narm) {
    .ckstop(fn, "%d cases have missing values: `narm = TRUE` drops them",
            sum(bad))
  }
  g <- droplevels(g[!bad])
  if (nlevels(g) < 2L) .ckstop(fn, "`grp` must hold at least two groups")
  list(y = y[!bad], P = P[!bad, , drop = FALSE], g = g,
       b = .fmref(base, levels(g), "base", fn), ndrop = sum(bad))
}

#' Loss and disparity of every model on the cases i.
#' @noRd
.ldstat <- function(d, i, o) {
  y <- d$y[i]
  P <- d$P[i, , drop = FALSE]
  g <- d$g[i]
  dec <- (P >= o$cut) * 1
  loss <- switch(o$loss,
    brier = colMeans((P - y)^2),
    err = colMeans(dec != y),
    cost = colMeans(o$cost[1L] * dec * (1 - y) + o$cost[2L] * (1 - dec) * y)
  )
  sel <- switch(o$disp, dfpr = y == 0, dtpr = y == 1, rep(TRUE, length(y)))
  r <- vapply(levels(g), function(l) {
    k <- g == l & sel
    colSums(dec[k, , drop = FALSE]) / sum(k)
  }, numeric(ncol(P)))
  r <- matrix(r, ncol(P))
  gp <- if (o$disp == "di") r[, -d$b] / r[, d$b] else r[, -d$b] - r[, d$b]
  gp <- matrix(gp, ncol(P))
  colnames(gp) <- levels(g)[-d$b]
  rownames(gp) <- colnames(P)
  key <- if (o$disp == "di") abs(log(gp)) else abs(gp)
  dsp <- vapply(seq_len(nrow(gp)), function(j) {
    k <- key[j, ]
    if (anyNA(k)) return(NaN)
    gp[j, which.max(k)]
  }, 0)
  list(loss = unname(loss), disp = dsp, gaps = gp)
}

#' The alternative model: among the candidates `cand`, the least disparity
#' `key`, then the least loss, then the first; values within 1e-12 relative
#' of one another tie.
#' @noRd
.ldalt <- function(key, cand, loss) {
  if (!length(cand)) {
    return(NA_integer_)
  }
  k <- key[cand]
  c1 <- cand[k <= min(k) * (1 + 1e-12)]
  l <- loss[c1]
  c1[l <= min(l) + 1e-12 * abs(min(l))][1L]
}

#' The bootstrap of the loss and disparity differences between the
#' alternative `ja` and the best model `jb`: a data frame of the two.
#' @noRd
.ldboot <- function(d, o, st, ja, jb, nboot, seed, level, fn) {
  n <- length(d$y)
  rep <- .fmseed(seed, fn, t(vapply(seq_len(nboot), function(r) {
    s <- .ldstat(d, sample.int(n, n, replace = TRUE), o)
    c(s$loss[ja] - s$loss[jb], s$disp[ja] - s$disp[jb])
  }, numeric(2L))))
  data.frame(
    stat = c("dloss", "ddisp"),
    .fmpct(c(st$loss[ja] - st$loss[jb], st$disp[ja] - st$disp[jb]), rep,
           level)
  )
}
