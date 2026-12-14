#' Counterfactual fairness of a score under a linear causal model
#'
#' Whether a score would have been different for each person had their
#' group been different, with every quantity the group affects moved
#' accordingly: counterfactual fairness (Kusner et al. 2017) under a
#' stated linear structural causal model with additive noise, and its
#' path-specific form (Chiappa 2019), in which only the paths through
#' named variables carry the change.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} of `data`; \eqn{A} the group
#' (column `a`,
#' \eqn{K \ge 2}{K >= 2} levels, the first the reference of its indicators
#' \eqn{d(A)}); \eqn{V_1, \dots, V_J}{V_1, ..., V_J} the modelled variables (the
#' names of
#' `dag`), each numeric, with parents \eqn{\mathrm{pa}(j)}{pa(j)} among
#' \eqn{A}, the other modelled variables and observed root columns. The
#' structural causal model is
#' \deqn{V_j = \alpha_j + \sum_{k \in \mathrm{pa}(j)} \beta_{jk}\,
#'   \mathrm{pa}_k + U_j, \qquad j = 1, \dots, J,}{V_j = alpha_j + sum_{k in
#'   pa(j)} beta_jk pa_k + U_j,}
#' with \eqn{A} entering through \eqn{d(A)}, the graph acyclic, \eqn{A}
#' without parents (a root), the root columns fixed and the \eqn{U_j}
#' additive. The score is \eqn{\hat Y = f(V, A)}{Yhat = f(V, A)}: an R
#' function of the data frame, or coefficients \eqn{c} (named by columns,
#' `"(const)"` the constant) with \eqn{f = c_0 + \sum_v c_v v}{f = c0 + sum
#' c_v v} (`link = "identity"`) or its logistic transform (`"logit"`).
#'
#' @section Estimand:
#' For row \eqn{i} and target level \eqn{a'} (`to`; for two levels the
#' other one), the counterfactual \eqn{V_i(a')} by abduction, action and
#' prediction (Pearl 2009, sec. 7.1): \eqn{\hat U_{ij} = V_{ij} - \hat
#' V_{ij}}{U_ij = V_ij - fitted_ij}, then in topological order
#' \deqn{V_{ij}(a') = V_{ij} + \sum_{k \in \mathrm{pa}(j)} \hat\beta_{jk}
#'   \big(\mathrm{pa}_{ik}(a') - \mathrm{pa}_{ik}\big),}{V_ij(a') = V_ij +
#'   sum_{k in pa(j)} beta_jk (pa_ik(a') - pa_ik),}
#' the parent \eqn{A} moving from \eqn{d(a_i)} to \eqn{d(a')}. The row's
#' difference is \eqn{\Delta_i = f(V_i, a_i) - f(V_i(a'), a')}{D_i = f(V_i,
#' a_i) - f(V_i(a'), a')}; the score is counterfactually fair at row
#' \eqn{i} when \eqn{\Delta_i = 0}{D_i = 0}. Summaries over the rows not
#' already at \eqn{a'}, overall and by group: `mean` of \eqn{\Delta_i}{D_i}
#' (the counterfactual parity gap), `meanabs`, `maxabs`, and `share` with
#' \eqn{|\Delta_i| > }{|D_i| >} `tol`. With `paths`, a modelled variable
#' outside `paths` keeps its factual value (it is not recomputed), and
#' \eqn{A} reaches \eqn{f} directly only when `a` is in `paths`: the
#' change then travels only along directed paths from \eqn{A} to \eqn{f}
#' whose intermediate variables are all in `paths`, the path-specific
#' counterfactual of Chiappa (2019) for a linear model.
#'
#' @section Estimator and variance:
#' \eqn{\alpha_j, \beta_{jk}}{alpha_j, beta_jk} by least squares of each
#' \eqn{V_j} on its parents. No analytic variance: with `nboot` \eqn{> 0},
#' rows are drawn with replacement, the model refitted and the summaries
#' recomputed; `boot` gives the replicates' standard deviation and their
#' percentile interval for the overall `mean` and `meanabs`.
#'
#' @section Algorithm:
#' Kahn's topological sort (a cycle is refused), one QR fit per modelled
#' variable, one pass in topological order:
#' \eqn{O(n \sum_j |\mathrm{pa}(j)|^2)}{O(n sum_j |pa(j)|^2)} plus two
#' evaluations of \eqn{f}.
#'
#' @section Assumptions and what is not done:
#' The answer is a property of the model: the graph, linearity, additive
#' noise and the absence of hidden common causes of the modelled
#' variables are assumptions the data do not check. Abduction recovers
#' each \eqn{U_{ij}}{U_ij} exactly only under additive noise, so a 0/1 or
#' two-valued modelled variable is refused (a latent-variable model would
#' be needed; not implemented). Simulation from the fitted model is not
#' implemented. A group with parents is refused: the book (Barocas, Hardt
#' and Narayanan 2023, ch. 5) discusses why intervening on a social
#' category is itself a modelling choice. Changing only the group column,
#' as [xpcp()] does, is an attribute flip, not this counterfactual: it
#' misses every path through the variables the group affects.
#'
#' @section Edge cases:
#' Missing values in the columns used: refused unless `narm = TRUE` (rows
#' dropped, `ndrop`). Columns of `data` that are not modelled keep their
#' values. Levels of `a` are sorted as [fair()] sorts groups.
#'
#' @param data A data frame with the group, the modelled variables and
#'   their parents.
#' @param dag The model: a named list, one element per modelled variable
#'   (numeric column), giving the names of its parents (columns of `data`,
#'   `a` among them where the group is a parent).
#' @param a The name of the group column (labels).
#' @param f The score: a function taking a data frame like `data` and
#'   returning one number per row, or a named numeric vector of
#'   coefficients of numeric columns (`"(const)"` the constant).
#' @param to `NULL` (for two groups, each row moves to the other) or the
#'   target level.
#' @param paths `NULL` (every path), or the names (modelled variables and
#'   possibly `a`) whose paths carry the change.
#' @param link For coefficients `f`: `"identity"` (the default) or
#'   `"logit"`.
#' @param tol The size of a difference counted in `share`. Default `0.01`.
#' @param nboot,seed,level,narm As in [gelbd()].
#'   Defaults `nboot = 0`, `level = 0.95`, `narm = FALSE`.
#' @return An object of class `cfair`, a list: `rows`, one row per input
#'   row: `group`, `to`, `fact` and `cf` (the scores), `diff` (`NA` for
#'   rows already at `to`); `sum`, a data frame: `group` (`"all"` first),
#'   `n`, `mean`, `meanabs`, `maxabs`, `share`; `boot` (with `nboot`):
#'   `stat`, `est`, `se`, `lo`, `hi`; `coef`, a list of each modelled
#'   variable's coefficients; `cfdata`, the counterfactual data; `order`,
#'   the topological order; `ndrop`.
#' @references Kusner, M. J., Loftus, J. R., Russell, C. and Silva, R.
#'   (2017). Counterfactual fairness. *Advances in Neural Information
#'   Processing Systems 30*, 4069-4079.
#'
#'   Chiappa, S. (2019). Path-specific counterfactual fairness.
#'   *Proceedings of the AAAI Conference on Artificial Intelligence*, 33(01),
#'   7801-7808. \doi{10.1609/aaai.v33i01.33017801}
#'
#'   Pearl, J. (2009). *Causality: Models, Reasoning, and Inference* (2nd
#'   ed.). Cambridge: Cambridge University Press.
#'   \doi{10.1017/CBO9780511803161}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [medpth()], [dagcol()], [xpcp()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(g = rep(0:1, each = 3), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
#' # the score does not read g, yet it is not counterfactually fair
#' r <- cfair(d, list(x = "g"), "g", c("(const)" = -2, x = 1),
#'            link = "logit")
#' r$rows
#' r$sum
#' @export
cfair <- function(data, dag, a, f, to = NULL, paths = NULL,
                  link = c("identity", "logit"), tol = 0.01, nboot = 0,
                  seed = NULL, level = 0.95, narm = FALSE) {
  fn <- "cfair"
  link <- .ckmarg("link", fn)
  tol <- .cknum(tol, "tol", fn, min = 0)
  nboot <- .fmnb(nboot, fn)
  level <- .fmlev(level, fn)
  d <- .cfin(data, dag, a, f, to, paths, link, .ckflag(narm, "narm", fn), fn)
  r <- .cffit(d, d$data, fn)
  sm <- .cfsum(r$diff, d$g, d$tgt, tol)
  out <- list(
    rows = data.frame(group = as.character(d$g), to = d$tgt, fact = r$fact,
                      cf = r$cf, diff = r$diff, row.names = NULL),
    sum = sm, coef = r$coef, cfdata = r$cfd, order = d$ord, ndrop = d$ndrop
  )
  if (nboot > 0) {
    n <- nrow(d$data)
    rep <- .fmseed(seed, fn, t(vapply(seq_len(nboot), function(b) {
      i <- sample.int(n, n, replace = TRUE)
      e <- tryCatch(.cffit(d, d$data[i, , drop = FALSE], fn),
                    error = function(err) NULL)
      if (is.null(e)) return(c(NA_real_, NA_real_))
      c(mean(e$diff, na.rm = TRUE), mean(abs(e$diff), na.rm = TRUE))
    }, numeric(2L))))
    out$boot <- data.frame(stat = c("mean", "meanabs"),
                           .fmpct(c(sm$mean[1L], sm$meanabs[1L]), rep,
                                  level))
  }
  structure(out, class = "cfair")
}

#' @rdname cfair
#' @param x A result of [cfair()].
#' @param digits The significant digits of the summary table printed:
#'   default `4`.
#' @inheritParams adlas
#' @export
print.cfair <- function(x, digits = 4, ...) {
  cat(sprintf("cfair: %d rows, model order %s\n", nrow(x$rows),
              paste(x$order, collapse = " -> ")))
  print(x$sum, digits = digits, row.names = FALSE)
  invisible(x)
}

#' Checked inputs of cfair().
#' @noRd
.cfin <- function(data, dag, a, f, to, paths, link, narm, fn) {
  if (!is.data.frame(data) || !nrow(data)) {
    .ckstop(fn, "`data` must be a data frame with at least one row")
  }
  if (!is.character(a) || length(a) != 1L || !a %in% names(data)) {
    .ckstop(fn, "`a` must name a column of `data`")
  }
  if (!is.list(dag) || !length(dag) || is.null(names(dag)) ||
        !all(vapply(dag, is.character, TRUE))) {
    .ckstop(fn, "`dag` must be a named list of parent names")
  }
  vs <- names(dag)
  if (a %in% vs) {
    .ckstop(fn, "the group `%s` must have no parents (it is a root)", a)
  }
  miss <- setdiff(c(vs, unlist(dag)), names(data))
  if (length(miss)) .ckstop(fn, "`dag` names no column `%s`", miss[1L])
  ord <- .cftopo(dag, fn)
  if (is.function(f)) {
    cols <- character(0)
  } else {
    if (!is.numeric(f) || is.null(names(f)) || anyNA(f)) {
      .ckstop(fn, "`f` must be a function or named numeric coefficients")
    }
    cols <- setdiff(names(f), "(const)")
    bad <- setdiff(cols, names(data))
    if (length(bad)) .ckstop(fn, "`f` names no column `%s`", bad[1L])
  }
  use <- unique(c(a, vs, unlist(dag), cols))
  k <- .cfrows(data, a, vs, use, narm, fn)
  data <- k$data
  g <- .fmlab(data[[a]], nrow(data), "a", fn)
  if (nlevels(g) < 2L) .ckstop(fn, "`%s` must hold at least two groups", a)
  tgt <- .cftgt(g, to, a, fn)
  if (!is.null(paths)) {
    if (!is.character(paths)) .ckstop(fn, "`paths` must be names")
    pb <- setdiff(paths, c(a, vs))
    if (length(pb)) {
      .ckstop(fn, "`paths` names `%s`, neither `a` nor a modelled variable",
              pb[1L])
    }
  }
  list(data = data, dag = dag, a = a, f = f, link = link, g = g, tgt = tgt,
       paths = paths, ord = ord, ndrop = k$ndrop)
}

#' The rows of cfair(): columns `use` numeric, missing rows refused or
#' dropped (`narm`), each modelled variable with more than two values.
#' @keywords internal
#' @noRd
.cfrows <- function(data, a, vs, use, narm, fn) {
  for (v in setdiff(use, a)) {
    if (!is.numeric(data[[v]]) && !is.logical(data[[v]])) {
      .ckstop(fn, "column `%s` must be numeric", v)
    }
  }
  bad <- !stats::complete.cases(data[use])
  if (any(bad) && !narm) {
    .ckstop(fn, "%d rows have missing values: `narm = TRUE` drops them",
            sum(bad))
  }
  data <- data[!bad, , drop = FALSE]
  for (v in vs) {
    if (length(unique(data[[v]])) <= 2L) {
      .ckstop(fn, paste("`%s` takes two values or fewer: additive noise",
                        "cannot be recovered for it"), v)
    }
  }
  list(data = data, ndrop = sum(bad))
}

#' The target group of each row in cfair(): the other group of two, or
#' `to` for every row.
#' @keywords internal
#' @noRd
.cftgt <- function(g, to, a, fn) {
  if (is.null(to)) {
    if (nlevels(g) != 2L) {
      .ckstop(fn, "`to` must be given when `%s` has more than two groups", a)
    }
    return(levels(g)[3L - as.integer(g)])
  }
  tgt <- levels(g)[.fmref(to, levels(g), "to", fn)]
  rep(tgt, length(g))
}

#' Topological order of the modelled variables (Kahn); a cycle is refused.
#' @noRd
.cftopo <- function(dag, fn) {
  vs <- names(dag)
  pa <- lapply(dag, intersect, vs)
  ord <- character(0)
  while (length(ord) < length(vs)) {
    ready <- setdiff(vs[vapply(pa, function(p) all(p %in% ord), TRUE)], ord)
    if (!length(ready)) {
      .ckstop(fn, "`dag` has a cycle through %s",
              toString(paste0("`", setdiff(vs, ord), "`")))
    }
    ord <- c(ord, ready)
  }
  ord
}

#' Fit on dat, counterfactuals and scores for d's rows (d$data).
#' @noRd
.cffit <- function(d, dat, fn) {
  lv <- levels(d$g)
  des <- function(df, p) .cfdes(df, p, d$a, lv)
  cf <- d$data
  cf[[d$a]] <- .cfto(cf[[d$a]], d$tgt)
  coef <- list()
  for (v in d$ord) {
    X <- des(dat, d$dag[[v]])
    colnames(X) <- c("(const)", .cfnmp(d$dag[[v]], d$a, lv))
    b <- .fmols(as.numeric(dat[[v]]), X, rep(1, nrow(X)), fn)$b
    coef[[v]] <- b
    if (is.null(d$paths) || v %in% d$paths) {
      Xf <- des(d$data, d$dag[[v]])
      Xc <- des(cf, d$dag[[v]])
      cf[[v]] <- as.numeric(d$data[[v]]) + drop((Xc - Xf) %*% b)
    }
  }
  if (!is.null(d$paths) && !d$a %in% d$paths) cf[[d$a]] <- d$data[[d$a]]
  fa <- .cfsc(d$data, d$f, d$link, fn)
  fc <- .cfsc(cf, d$f, d$link, fn)
  df <- fa - fc
  df[as.character(d$g) == d$tgt] <- NA
  list(fact = fa, cf = fc, diff = df, coef = coef, cfd = cf)
}

#' The design of one structural equation in cfair(): a constant, then for
#' each parent in `p` its column, or for the group `a` one indicator per
#' level after the first of `lv`.
#' @keywords internal
#' @noRd
.cfdes <- function(df, p, a, lv) {
  dm <- function(x) {
    m <- vapply(lv[-1L], function(l) as.numeric(as.character(x) == l),
                numeric(length(x)))
    matrix(m, length(x))
  }
  X <- matrix(1, nrow(df), 1L)
  for (k in p) {
    X <- cbind(X, if (k == a) dm(df[[k]]) else as.numeric(df[[k]]))
  }
  X
}

#' The coefficient names of the parents `p` in cfair(), the group `a`
#' expanded to `a=level`.
#' @keywords internal
#' @noRd
.cfnmp <- function(p, a, lv) {
  unlist(lapply(p, function(k) {
    if (k == a) paste0(k, "=", lv[-1L]) else k
  }))
}

#' The group column `x` set to the target groups `tgt`, in the type of `x`.
#' @keywords internal
#' @noRd
.cfto <- function(x, tgt) {
  if (is.factor(x)) {
    factor(tgt, levels = levels(x))
  } else if (is.numeric(x)) {
    as.numeric(tgt)
  } else if (is.logical(x)) {
    as.logical(tgt)
  } else {
    tgt
  }
}

#' The score of each row of `df` in cfair(): `f` called, or the linear
#' score of the coefficients `f`, through the logistic for `link` "logit".
#' @keywords internal
#' @noRd
.cfsc <- function(df, f, link, fn) {
  if (is.function(f)) {
    v <- f(df)
    if (!is.numeric(v) || length(v) != nrow(df)) {
      .ckstop(fn, "`f` must return one number per row")
    }
    return(as.numeric(v))
  }
  k <- setdiff(names(f), "(const)")
  e <- sum(f[names(f) == "(const)"]) +
    drop(as.matrix(df[k]) %*% f[k])
  if (link == "logit") stats::plogis(e) else e
}

#' Summaries of the differences, overall and by group.
#' @noRd
.cfsum <- function(df, g, tgt, tol) {
  one <- function(x) {
    x <- x[!is.na(x)]
    if (!length(x)) return(c(0, NA, NA, NA, NA))
    c(length(x), mean(x), mean(abs(x)), max(abs(x)), mean(abs(x) > tol))
  }
  m <- rbind(one(df), t(vapply(levels(g), function(l) one(df[g == l]),
                               numeric(5L))))
  data.frame(group = c("all", levels(g)), n = as.integer(m[, 1L]),
             mean = m[, 2L], meanabs = m[, 3L], maxabs = m[, 4L],
             share = m[, 5L], row.names = NULL)
}
