#' Permutation importance of a prediction function
#'
#' How much worse a risk tool predicts when one of its inputs is made
#' useless: the column is shuffled across the rows, which keeps its
#' distribution but breaks its link with the outcome and with the other
#' columns, and the loss of the predictions against `y` is measured again
#' (Breiman 2001; Fisher, Rudin and Dominici 2019, who call the ratio the
#' model reliance). Each column is shuffled `nrep` times and the mean and
#' the standard deviation of the increases are reported.
#'
#' With \eqn{\ell(e) = e^2}{l(e) = e^2} (`"se"`) or \eqn{|e|} (`"ae"`), the loss
#' of predictions \eqn{\hat f}{f_hat} is \eqn{L = n^{-1} \sum_i \ell(y_i - \hat
#' f_i)}{L = mean of l(y_i - f_i)}. With \eqn{L_0} the loss at `x` and
#' \eqn{L_{jr}} after shuffle \eqn{r} of column \eqn{j}, each repetition
#' gives \eqn{L_{jr} - L_0} (or \eqn{L_{jr} / L_0} with `ratio`), and
#' `imp` and `sd` are their mean and standard deviation (divisor
#' \eqn{nrep - 1}) over the \eqn{nrep} shuffles. A large value means the
#' tool leans on the input; it does not mean the input causes the outcome,
#' and two correlated inputs can each look unimportant.
#'
#' `f` is the prediction function: an R function that takes a numeric
#' matrix with the columns of `x` and returns one prediction per row, or
#' the names of learners of the package, fitted to `x` and `y` by
#' [suplrn()] with the settings in `lctl` (one learner is that learner, as
#' [rfor()] or least squares; several are their stack). The function is
#' called once, on the rows of `x` followed by every shuffled copy, so a
#' learner is fitted once. With learners the loss is measured on the rows
#' they were fitted to; for the loss on new rows, give `f` as a function
#' and `x` and `y` as the new rows.
#'
#' With `loss = "ce"`, for a 0/1 outcome and predictions that are
#' probabilities of 1 (or 0/1 forecasts), the loss is the classification
#' error \eqn{\ell_i = 1\{1(\hat f_i > 1/2) \ne y_i\}}{l_i = 1(1(f_i > 1/2)
#' != y_i)}, so `imp` is the rise in the share misclassified (Berk 2019,
#' sec. 5.5.2: importance in units of forecasting accuracy). With `by`
#' (`by = y` for Berk's importance by outcome class) the same shuffles,
#' made over all the rows, are also scored within each group \eqn{h}:
#' \eqn{L^{(h)} = n_h^{-1} \sum_{i \in h} \ell_i}{L_h = mean over i in h of
#' l_i} before and after each shuffle, giving `byimp` and `bybase`; for
#' the class \eqn{y = 1} under `"ce"` it is the rise in the share of
#' failures forecast as successes. A cut other than 1/2 (Berk's costs):
#' give `f` as a function returning 0/1 forecasts at that cut.
#'
#' The shuffles are drawn in the compiled core from `seed`, the same on
#' every platform; `perm` returns them, so that every value can be checked.
#'
#' For a classification forest Berk (2019, sec. 5.5.2) computes this importance
#' on the out-of-bag rows as the increase in the share misclassified, separately
#' for each outcome class, and stresses that it measures a contribution to
#' classification accuracy, not causal importance.
#'
#' @details
#' \strong{Notation.} Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, inputs
#' \eqn{j}, outcome \eqn{y_i}, predictions \eqn{\hat f(x_i)}{f(x_i)},
#' shuffles \eqn{r = 1, \dots, nrep}{r = 1, ..., nrep}; \eqn{L_0} the loss
#' before shuffling.
#'
#' \strong{Algorithm.} For each input and shuffle, the column is permuted
#' (the compiled core's generator from `seed`), `f` predicts, and the
#' loss is recomputed: \eqn{p \cdot nrep}{p nrep} calls of `f`.
#'
#' \strong{Assumptions.} The explanation describes the prediction
#' function `f` on these rows, not the world: it is not causal, and where
#' inputs are correlated, setting one while holding the others makes rows
#' the data never contain.
#'
#' @inheritParams cemtch
#' @param x The rows at which to predict: a numeric matrix, its column
#'   names those `f` sees, no missing values; for `print()`, a result
#'   of `xpimp()`.
#' @param f The prediction function: a function of a numeric matrix
#'   returning one finite number per row, or the names of learners of
#'   [suplrn()] (`"glm"`, `"lasso"`, `"ridge"`, `"enet"`, `"forest"`).
#' @param y The outcome at the rows of `x`: one finite number per row.
#' @param nrep The shuffles of each column: one whole number from 1
#'   (default 10).
#' @param loss `"se"`, the squared error (the Brier score for a 0/1
#'   outcome), `"ae"`, the absolute error, or `"ce"`, the classification
#'   error at 1/2 (a 0/1 `y`). Default `"se"`.
#' @param by `NULL` (default; no groups), or a group for each row of `x`
#'   (labels, no missing values; `by = y` for the importance within each outcome
#'   class).
#' @param ratio `FALSE` for the increase of the loss, the loss after
#'   shuffling less the loss before; `TRUE` for their ratio (default `FALSE`).
#' @param seed The seed of the shuffles: one number, at least 0 (default 1).
#' @param lctl The settings of the learners named in `f`: a list named by
#'   arguments of [suplrn()] (`fam`, `nfold`, `fold`, `disc`, `alpha`,
#'   `nlam`, `nfin`, `ntree`, `mtry`, `seed`); empty for a function
#'   (default `list()`).
#' @return An object of class `xpimp`, a list: `imp`, a data frame with
#'   one row per column of `x` (`term`, `imp` the mean increase or ratio,
#'   `sd` its standard deviation over the shuffles); `base`, the loss
#'   before shuffling; `rep`, the increase or ratio of every shuffle (one
#'   row per column, one column per shuffle); `perm`, the shuffles (an
#'   array of `nrow(x)` rows, `nrep` columns and one slice per column of
#'   `x`: `perm[i, r, j]` is the row whose value of column `j` row `i`
#'   takes in shuffle `r`); `loss` and `ratio`; with `by` also `byimp` (one
#'   row per group and column: `grp`, `term`, `imp`, `sd`; groups in the
#'   order of a factor's levels, or sorted) and `bybase`, the loss before
#'   shuffling in each group.
#' @references
#'   Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
#'   \doi{10.1023/A:1010933404324}
#'
#'   Fisher, A., Rudin, C. and Dominici, F. (2019). All models are wrong,
#'   but many are useful: learning a variable's importance by studying an
#'   entire class of prediction models simultaneously. *Journal of Machine
#'   Learning Research*, 20(177), 1-81.
#'   <https://jmlr.org/papers/v20/18-760.html>
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
#'   Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#' @seealso [xppdp()], [xpale()], [xpcp()] and [xpshap()] for the shape of
#'   an input's effect; [fair()] and [calaud()] for the audit of a risk
#'   tool's scores.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(prior = rpois(200, 2), age = runif(200, 18, 60),
#'            noise = rnorm(200))
#' y <- 0.3 * x[, "prior"] - 0.02 * x[, "age"] + rnorm(200, sd = 0.5)
#' f <- function(m) 0.3 * m[, "prior"] - 0.02 * m[, "age"]
#' xpimp(x, f, y, nrep = 5)
#' xpimp(x, "glm", y, nrep = 5, lctl = list(nfold = 2))
#' @export
xpimp <- function(x, f, y, nrep = 10, loss = c("se", "ae", "ce"),
                  ratio = FALSE, seed = 1, lctl = list(), by = NULL) {
  fn <- "xpimp"
  a <- .xpck(x, f, y, lctl, fn)
  x <- a$x
  n <- nrow(x)
  p <- ncol(x)
  y <- .xpy(y, n, fn)
  nrep <- .cknum(nrep, "nrep", fn, min = 1, whole = TRUE)
  loss <- .ckarg(loss, c("se", "ae", "ce"), "loss", fn)
  seed <- .xpck2(y, loss, ratio, seed, by, n, fn)
  .xpbig(n * p * nrep, p, "nrep", fn)
  d <- .Call(C_clab_r_xpperm, x, nrep, seed)
  v <- .xpf(f, x, y, lctl, rbind(x, d$des), fn)
  # the classification error is the absolute error of 0/1 forecasts
  if (loss == "ce") v <- as.numeric(v > 0.5)
  lc <- if (loss == "se") 0L else 1L
  k <- .Call(C_clab_r_xpimp, y, v[seq_len(n)], v[-seq_len(n)], p, nrep, lc,
             ratio)
  rep <- k$rep
  dimnames(rep) <- list(a$nm, NULL)
  st <- k$st
  o <- list(imp = data.frame(term = a$nm, imp = st[1L + seq_len(p)],
                             sd = st[1L + p + seq_len(p)]),
            base = st[1L], rep = rep, perm = d$perm, loss = loss,
            ratio = ratio)
  if (!is.null(by)) o <- c(o, .xpby(by, y, v, n, p, nrep, lc, ratio, a$nm))
  structure(o, class = "xpimp")
}

#' @rdname xpimp
#' @export
print.xpimp <- function(x, ...) {
  cat("xpimp: permutation importance, ", ncol(x[["rep"]]),
      " shuffles per column; loss ", x[["loss"]],
      if (x[["ratio"]]) " (ratio)" else " (increase)", ", ",
      format(x[["base"]], digits = 4), " before shuffling\n", sep = "")
  i <- x[["imp"]]
  print(i[order(-i[["imp"]]), , drop = FALSE], row.names = FALSE)
  invisible(x)
}

#' Partial dependence of a prediction function on one input
#'
#' The average prediction when one input is set to a value for every row
#' and the others keep their values (Friedman 2001, sec. 8.2): at each
#' value `g` of a grid, the mean of the predictions with column `v` set to
#' `g` in every row. It is
#' the effect of the input averaged over the data, as a risk tool's user
#' would read it; where the input is correlated with the others it averages
#' over combinations the data never hold, which [xpale()] avoids:
#' \deqn{pd(g) = \frac{1}{n} \sum_{i=1}^n \hat f(x_{i,-v}, x_v = g).}{pd(g)
#'   = mean over i of f(x_i with column v set to g).}
#'
#' The grid is `grid` values of the column, evenly spaced from its minimum
#' to its maximum (`gtype = "even"`) or at its quantiles
#' (`gtype = "quant"`, `quantile()`'s default type 7, repeated values
#' dropped), or the values given. The rows are written in the compiled
#' core; `f` is called once on all of them.
#'
#' With `scale = "clogit"`, `f` returns the probability \eqn{p} of one of
#' two classes and each prediction is put on the centred logit scale of
#' Berk (2019, sec. 5.5.3) and of `randomForest::partialPlot()` before the
#' average: \eqn{\log p - (\log p + \log(1 - p)) / 2 = \mathrm{logit}(p) /
#' 2}{log p - (log p + log(1 - p)) / 2 = logit(p) / 2}, with \eqn{p} kept
#' within the machine epsilon of 0 and 1, so
#' \deqn{pd(g) = \frac{1}{n} \sum_{i=1}^n \frac{1}{2}
#'   \mathrm{logit}\,\hat f(x_{i,-v}, x_v = g).}{pd(g) = mean over i of
#'   logit(f(x_i with column v set to g)) / 2.}
#' More than two classes (the centring over all \eqn{K} logits) need the
#' vote shares of [rfcls()]: `predict(fit, z, "clogit")` gives that scale
#' for each class, and a function returning one column of it can be given
#' as `f` with the default `scale`.
#'
#' Berk (2019, sec. 5.5.3, eq. 5.6) draws the partial response of a
#' classification forest from the shares \eqn{p_k} of rows assigned to each of
#' \eqn{K} classes, on the centred-logit scale \eqn{f_k = \log p_k - K^{-1}
#' \sum_l \log p_l}{f_k = log p_k - mean over l of log p_l}, and warns that with
#' no model there is no causal reading.
#'
#' @details
#' \strong{Notation.} Input \eqn{v}, grid values \eqn{g}, the other
#' inputs \eqn{x_{i,-v}}{x_i,-v} of row \eqn{i}.
#'
#' \strong{Algorithm.} One call of `f` on the \eqn{n} rows with
#' \eqn{x_v = g}{x_v = g}, for each grid value; the mean of the
#' predictions (on the centred-logit scale with `"clogit"`).
#'
#' \strong{Assumptions.} The explanation describes the prediction
#' function `f` on these rows, not the world: it is not causal, and where
#' inputs are correlated, setting one while holding the others makes rows
#' the data never contain.
#'
#' @inheritParams xpimp
#' @param x The rows at which to predict: a numeric matrix, its column
#'   names those `f` sees, no missing values; for `print()`, a result
#'   of `xppdp()`.
#' @param v The input: the name or the number of one column of `x`.
#' @param y The outcome at the rows of `x`, needed only to fit the learners
#'   named in `f` (default `NULL`).
#' @param grid The number of grid points, one whole number from 2, or the
#'   values of the grid (at least two). Default 20.
#' @param gtype `"even"` for points evenly spaced over the column's range,
#'   `"quant"` for its quantiles (default `"even"`).
#' @param scale `"resp"`, the predictions as they are, or `"clogit"`,
#'   probabilities of one of two classes on the centred logit scale
#'   (default `"resp"`).
#' @return An object of class `xppdp`, a list: `pd`, a data frame with the
#'   grid (`grid`) and the partial dependence there (`pd`); `term`, the
#'   input's name; `n`, the rows averaged; and `scale`.
#' @references
#'   Friedman, J. H. (2001). Greedy function approximation: a gradient
#'   boosting machine. *Annals of Statistics*, 29(5), 1189-1232.
#'   \doi{10.1214/aos/1013203451}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
#'   Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#' @seealso [xpcp()] for the same curve for single rows, [xpale()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
#' f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
#' xppdp(x, f, "age", grid = 5)
#' @export
xppdp <- function(x, f, v, y = NULL, grid = 20, gtype = c("even", "quant"),
                  lctl = list(), scale = c("resp", "clogit")) {
  fn <- "xppdp"
  a <- .xpck(x, f, y, lctl, fn)
  x <- a$x
  j <- .xpv(v, a$nm, fn)
  g <- .xpg(x, j, grid, gtype, fn)
  scale <- .ckarg(scale, c("resp", "clogit"), "scale", fn)
  .xpbig(nrow(x) * length(g), ncol(x), "grid", fn)
  d <- .Call(C_clab_r_xpcpd, x, j, g)
  colnames(d) <- colnames(x)
  pr <- .xpf(f, x, y, lctl, d, fn)
  if (scale == "clogit") {
    if (any(pr < 0 | pr > 1)) {
      .ckstop(fn, "`scale = \"clogit\"` needs predictions from 0 to 1")
    }
    e <- .Machine$double.eps
    pr <- pmin(pmax(pr, e), 1 - e)
    pr <- 0.5 * (log(pr) - log1p(-pr))
  }
  pd <- .Call(C_clab_r_xppd, pr, nrow(x), length(g))
  structure(list(pd = data.frame(grid = g, pd = pd), term = a$nm[j],
                 n = nrow(x), scale = scale),
            class = "xppdp")
}

#' @rdname xppdp
#' @export
print.xppdp <- function(x, ...) {
  cat("xppdp: partial dependence on ", x[["term"]], ", averaged over ",
      x[["n"]], " rows\n", sep = "")
  print(x[["pd"]], row.names = FALSE)
  invisible(x)
}

#' Ceteris paribus profiles of single rows
#'
#' The prediction for one person as one input moves over a grid while the
#' person's other inputs stay as they are: what the risk tool would have
#' said had only that input been different. One profile per row of `newx`;
#' over all the rows of `x` the profiles are the individual conditional
#' expectation curves of Goldstein et al. (2015), and their mean is the
#' partial dependence of [xppdp()]. A steep profile on a protected or
#' proxy input is a decision that turns on that input alone.
#'
#' The grid is taken from the column of `x`, as in [xppdp()]. The rows are
#' written in the compiled core; `f` is called once on all of them.
#'
#' Changing the group column alone holds fixed the inputs the group affects, so
#' it is not a counterfactual of a structural causal model, in which the change
#' carries over to the group's consequences (Barocas, Hardt and Narayanan 2023,
#' ch. 5).
#'
#' In symbols, with \eqn{\hat f}{f_hat} the prediction function, \eqn{v} the
#' column profiled, grid \eqn{z_1, \dots, z_G}{z_1, ..., z_G} and
#' \eqn{x_r} a row of `newx`,
#' \deqn{\mathrm{prof}_{rg} = \hat f\big(x_r \text{ with } x_{rv} :=
#' z_g\big), \qquad \mathrm{pred}_r = \hat f(x_r),}{prof[r, g] = f(x_r
#' with x_rv set to z_g), pred_r = f(x_r),}
#' and \eqn{\frac1n \sum_{r} \mathrm{prof}_{rg}}{the mean over the rows
#' of x} is the partial dependence at \eqn{z_g}. A profile describes the
#' fitted function, not the world: grid values far from a row's other
#' inputs are extrapolation.
#'
#' @details
#' \strong{Notation.} As in the display above.
#'
#' \strong{Algorithm.} One call of `f` per grid value on the rows of
#' `newx`.
#'
#' \strong{Assumptions.} The explanation describes the prediction
#' function `f` on these rows, not the world: it is not causal, and where
#' inputs are correlated, setting one while holding the others makes rows
#' the data never contain.
#'
#' @inheritParams xppdp
#' @param x The rows at which to predict: a numeric matrix, its column
#'   names those `f` sees, no missing values; for `print()`, a result
#'   of `xpcp()`.
#' @param newx The rows to profile: a numeric matrix with the columns of
#'   `x` (by default its first row).
#' @return An object of class `xpcp`, a list: `prof`, the predictions (one
#'   row per row of `newx`, one column per grid value); `grid`; `pred`, the
#'   prediction at each row of `newx` as it is; and `term`.
#' @references
#'   Goldstein, A., Kapelner, A., Bleich, J. and Pitkin, E. (2015). Peeking
#'   inside the black box: visualizing statistical learning with plots of
#'   individual conditional expectation. *Journal of Computational and
#'   Graphical Statistics*, 24(1), 44-65.
#'   \doi{10.1080/10618600.2014.907095}
#'
#'   Biecek, P. and Burzykowski, T. (2021). *Explanatory Model Analysis*.
#'   Chapman and Hall/CRC, New York, ch. 10. \doi{10.1201/9780429027192}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
#' f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
#' xpcp(x, f, "prior", newx = x[1:2, ], grid = c(0, 2, 4, 6))
#' @export
xpcp <- function(x, f, v, newx = x[1L, , drop = FALSE], y = NULL, grid = 20,
                 gtype = c("even", "quant"), lctl = list()) {
  fn <- "xpcp"
  a <- .xpck(x, f, y, lctl, fn)
  x <- a$x
  j <- .xpv(v, a$nm, fn)
  newx <- .xpnew(newx, x, fn)
  g <- .xpg(x, j, grid, gtype, fn)
  ns <- nrow(newx)
  .xpbig(ns * (length(g) + 1), ncol(x), "grid", fn)
  d <- .Call(C_clab_r_xpcpd, newx, j, g)
  colnames(d) <- colnames(x)
  k <- .xpf(f, x, y, lctl, rbind(d, newx), fn)
  prof <- matrix(k[seq_len(ns * length(g))], ns, length(g))
  structure(list(prof = prof, grid = g, pred = k[-seq_len(ns * length(g))],
                 term = a$nm[j]),
            class = "xpcp")
}

#' @rdname xpcp
#' @export
print.xpcp <- function(x, ...) {
  r <- apply(x[["prof"]], 1L, range)
  cat("xpcp: ceteris paribus profiles of ", nrow(x[["prof"]]),
      " row(s) over ", length(x[["grid"]]), " values of ", x[["term"]],
      "\n", sep = "")
  print(data.frame(pred = x[["pred"]], lo = r[1L, ], hi = r[2L, ]),
        row.names = FALSE)
  invisible(x)
}

#' Accumulated local effects of one input
#'
#' The effect of one input on a prediction, measured only where the data
#' are (Apley and Zhu 2020): the range of the column is cut at its
#' quantiles into intervals, each row's prediction is taken at the upper
#' and at the lower edge of its own interval with its other inputs as they
#' are, the differences are averaged within each interval and accumulated
#' from the lowest edge. Unlike partial dependence ([xppdp()]) no row is
#' moved far from where it lies, so an input correlated with others (prior
#' arrests and age, say) is not credited with their effects.
#'
#' The edges are the column's minimum and its quantiles at
#' `1/nbin, 2/nbin, ..., 1` (`quantile()` type 1), repeated values dropped,
#' so there are at most `nbin` intervals; each interval holds the rows
#' above its lower edge up to its upper one, the first its lower edge too.
#' The effects are centred so that their mean over the rows, the effect
#' taken as linear within each interval, is 0: the centring of the
#' authors' 'ALEPlot'. The rows are written and the effects accumulated in
#' the compiled core; `f` is called once on all the rows.
#'
#' With edges \eqn{z_0 < \ldots < z_K}{z_0 < ... < z_K}, \eqn{N_k} the rows in
#' interval
#' \eqn{(z_{k-1}, z_k]} and \eqn{\hat f(x_i; z)}{f_hat(x_i; z)} the prediction
#' at row
#' \eqn{i} with the input set to \eqn{z},
#' \deqn{eff_k = \frac{1}{|N_k|} \sum_{i \in N_k} [\hat f(x_i; z_k) -
#'   \hat f(x_i; z_{k-1})], \quad A_k = \sum_{l \le k} eff_l,}{eff_k =
#'   mean over i in N_k of (f(x_i; z_k) - f(x_i; z_(k-1))), A_k = sum_(l <=
#'   k) eff_l,}
#' \eqn{A_0 = 0}, and `ale` is \eqn{A_k - \frac{1}{n} \sum_l |N_l|
#' (A_{l-1} + A_l) / 2}{A_k - sum_l |N_l| (A_(l-1) + A_l) / 2 / n}; an
#' empty interval has \eqn{eff = 0}.
#'
#' @details
#' \strong{Notation.} As above: edges \eqn{z_k}, bins \eqn{N_k}.
#'
#' \strong{Algorithm.} Two calls of `f` per bin (the rows of the bin set
#' to each edge), the mean differences accumulated and centred.
#'
#' \strong{Assumptions.} The explanation describes the prediction
#' function `f` on these rows, not the world: it is not causal, and where
#' inputs are correlated, setting one while holding the others makes rows
#' the data never contain.
#'
#' @inheritParams xppdp
#' @param x The rows at which to predict: a numeric matrix, its column
#'   names those `f` sees, no missing values; for `print()`, a result
#'   of `xpale()`.
#' @param nbin The intervals asked for: one whole number from 1 to
#'   67108864 (default 10).
#' @return An object of class `xpale`, a list: `ale`, a data frame with
#'   the edges (`z`) and the centred accumulated effect there (`ale`);
#'   `bins`, a data frame with one row per interval (`lo`, `hi` its edges,
#'   `n` its rows, `eff` the mean difference of the predictions across it);
#'   and `term`.
#' @references
#'   Apley, D. W. and Zhu, J. (2020). Visualizing the effects of predictor
#'   variables in black box supervised learning models. *Journal of the
#'   Royal Statistical Society Series B*, 82(4), 1059-1086.
#'   \doi{10.1111/rssb.12377}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' age <- runif(200, 18, 60)
#' prior <- rpois(200, (60 - age) / 10)
#' x <- cbind(prior, age)
#' f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
#' xpale(x, f, "age", nbin = 5)
#' @export
xpale <- function(x, f, v, y = NULL, nbin = 10, lctl = list()) {
  fn <- "xpale"
  a <- .xpck(x, f, y, lctl, fn)
  x <- a$x
  j <- .xpv(v, a$nm, fn)
  nbin <- .cknum(nbin, "nbin", fn, min = 1, whole = TRUE)
  if (nbin > 67108864) .ckstop(fn, "`nbin` must be at most 67108864")
  .xpbig(2 * nrow(x), ncol(x), "x", fn)
  d <- .Call(C_clab_r_xpaled, x, j, nbin)
  colnames(d$des) <- colnames(x)
  z <- d$z
  k <- .Call(C_clab_r_xpale, .xpf(f, x, y, lctl, d$des, fn), d$bin,
             length(z) - 1L)
  structure(
    list(ale = data.frame(z = z, ale = k$ale),
         bins = data.frame(lo = z[-length(z)], hi = z[-1L], n = k$cnt,
                           eff = k$eff),
         term = a$nm[j]),
    class = "xpale"
  )
}

#' @rdname xpale
#' @export
print.xpale <- function(x, ...) {
  cat("xpale: accumulated local effects of ", x[["term"]], " over ",
      nrow(x[["bins"]]), " interval(s)\n", sep = "")
  print(x[["ale"]], row.names = FALSE)
  invisible(x)
}

#' Sampling Shapley values of single predictions
#'
#' Shares out one person's prediction among the inputs: the Shapley value
#' of input `j` is its contribution averaged over every order in which the
#' inputs could be revealed, the inputs not yet revealed taking values from
#' the rows of `x` (the reference data). Strumbelj and Kononenko (2014)
#' estimate it by sampling: each sample draws an order of the inputs and a
#' row `w` of `x`, and takes the prediction at the person's values on `j`
#' and the inputs before it (`w`'s on the rest) less the prediction with
#' `j` too taken from `w`. The value is the mean over `nsamp` samples, its
#' standard error their standard deviation over `sqrt(nsamp)`. Over all the
#' inputs the values add up, in expectation, to the person's prediction
#' less the mean prediction over `x`. In symbols, for sample \eqn{t} with
#' order \eqn{\pi_t}{pi_t} and reference row \eqn{w_t}, let \eqn{b_1} take the
#' person's values on \eqn{j} and the inputs before it in \eqn{\pi_t}{pi_t}
#' and \eqn{w_t}'s elsewhere, and \eqn{b_2} the same with \eqn{j} from
#' \eqn{w_t}; then
#' \deqn{\hat\phi_j = \frac{1}{M} \sum_{t=1}^M [\hat f(b_1) - \hat
#'   f(b_2)], \quad se_j = s / \sqrt{M},}{phi_j = mean over t of (f(b_1) -
#'   f(b_2)), se_j = s / sqrt(M),}
#' \eqn{M} = `nsamp`, \eqn{s} the standard deviation of the \eqn{M}
#' differences. The draws of the inputs are independent, so the values
#' add up to the prediction less the mean prediction only up to sampling
#' error: the gap has standard error about
#' \eqn{\sqrt{\sum_j se_j^2}}{sqrt(sum_j se_j^2)} and shrinks as
#' \eqn{1/\sqrt{M}}{1/sqrt(M)} (efficiency holds exactly for the exact
#' values, a sum over the \eqn{2^p}{2^p} subsets of inputs, which are not
#' computed). A value describes the tool's arithmetic for this person,
#' not a reason in the world: correlated inputs share credit in ways that
#' depend on the reference data.
#'
#' The orders and rows are drawn in the compiled core from `seed`, the same
#' on every platform; `f` is called once on all the rows.
#'
#' @details
#' \strong{Notation.} As above: \eqn{M} sampled orders and background
#' rows, \eqn{b_1}, \eqn{b_2} the two hybrid rows of each draw.
#'
#' \strong{Algorithm.} Monte Carlo over random input orders and rows of
#' `x` (the compiled core's generator from `seed`), two calls of `f` per
#' draw and input; the standard error is that of the Monte Carlo mean.
#'
#' \strong{Assumptions.} The explanation describes the prediction
#' function `f` on these rows, not the world: it is not causal, and where
#' inputs are correlated, setting one while holding the others makes rows
#' the data never contain.
#'
#' @inheritParams xpcp
#' @param x The reference data: a numeric matrix, its column names those
#'   `f` sees, no missing values (the rows the learners in `f` are fitted
#'   to); for `print()`, a result of `xpshap()`.
#' @param newx The rows to explain: a numeric matrix with the columns of
#'   `x` (by default its first row).
#' @param nsamp The samples of each value: one whole number from 1
#'   (default 200).
#' @param seed The seed of the draws: one number, at least 0 (default 1).
#' @return An object of class `xpshap`, a list: `phi` and `se`, the values
#'   and their standard errors (one row per row of `newx`, one column per
#'   input); `pred`, the prediction at each row of `newx`; `base`, the mean
#'   prediction over the rows of `x`; and `nsamp`.
#' @references
#'   Strumbelj, E. and Kononenko, I. (2014). Explaining prediction models
#'   and individual predictions with feature contributions. *Knowledge and
#'   Information Systems*, 41(3), 647-665. \doi{10.1007/s10115-013-0679-x}
#'
#'   Shapley, L. S. (1953). A value for n-person games. In Kuhn, H. W. and
#'   Tucker, A. W. (eds), *Contributions to the Theory of Games II*,
#'   307-318. Princeton University Press. \doi{10.1515/9781400881970-018}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
#' f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
#' xpshap(x, f, newx = x[1:2, ], nsamp = 100)
#' @export
xpshap <- function(x, f, newx = x[1L, , drop = FALSE], y = NULL,
                   nsamp = 200, seed = 1, lctl = list()) {
  fn <- "xpshap"
  a <- .xpck(x, f, y, lctl, fn)
  x <- a$x
  newx <- .xpnew(newx, x, fn)
  nsamp <- .cknum(nsamp, "nsamp", fn, min = 1, whole = TRUE)
  seed <- .cknum(seed, "seed", fn, min = 0)
  n <- nrow(x)
  ns <- nrow(newx)
  p <- ncol(x)
  .xpbig(2 * ns * p * nsamp + ns + n, p, "nsamp", fn)
  d <- .Call(C_clab_r_xpshd, x, newx, nsamp, seed)
  colnames(d) <- colnames(x)
  k <- .xpf(f, x, y, lctl, rbind(d, newx, x), fn)
  q <- nrow(d)
  s <- .Call(C_clab_r_xpsh, k[seq_len(q)], ns, p, nsamp)
  dn <- list(NULL, a$nm)
  b <- .Call(C_clab_r_xppd, k[q + ns + seq_len(n)], n, 1L)
  structure(
    list(phi = `dimnames<-`(s$phi, dn), se = `dimnames<-`(s$se, dn),
         pred = k[q + seq_len(ns)], base = b,
         nsamp = nsamp),
    class = "xpshap"
  )
}

#' @rdname xpshap
#' @export
print.xpshap <- function(x, ...) {
  cat("xpshap: sampling Shapley values, ", x[["nsamp"]],
      " samples each; mean prediction ", format(x[["base"]], digits = 4),
      "\n", sep = "")
  print(data.frame(pred = x[["pred"]], x[["phi"]], check.names = FALSE),
        row.names = FALSE)
  invisible(x)
}

#' xpimp(by =): the same shuffled predictions scored within each group.
#' @noRd
.xpby <- function(by, y, v, n, p, nrep, lc, ratio, nm) {
  lv <- if (is.factor(by)) levels(by) else sort(unique(by), method = "radix")
  lv <- lv[lv %in% by]
  blk <- (seq_len(p * nrep) - 1L) * n
  s <- lapply(lv, function(h) {
    i <- which(by == h)
    .Call(C_clab_r_xpimp, y[i], v[i], v[n + as.vector(outer(i, blk, "+"))],
          p, nrep, lc, ratio)$st
  })
  list(byimp = data.frame(grp = rep(as.character(lv), each = p),
                          term = rep(nm, length(lv)),
                          imp = unlist(lapply(s, `[`, 1L + seq_len(p))),
                          sd = unlist(lapply(s, `[`, 1L + p + seq_len(p)))),
       bybase = stats::setNames(vapply(s, `[`, 0, 1L), as.character(lv)))
}

# The settings of suplrn() that `lctl` may hold.
.xpset <- c("fam", "nfold", "fold", "disc", "alpha", "nlam", "nfin", "ntree",
            "mtry", "seed")

#' The learners named in `f` checked as suplrn() checks `lrns`, in its
#' order, under the name `f`.
#' @noRd
.xplrn <- function(f, fn) {
  lch <- c("glm", "lasso", "ridge", "enet", "forest")
  if (length(f) > 5L) {
    .ckstop(fn, "`f` must name from one to five learners")
  }
  for (j in seq_along(f)) {
    if (!f[[j]] %in% lch) {
      .ckstop(fn, "`f` must be one of %s",
              paste0("\"", lch, "\"", collapse = ", "))
    }
    if (f[[j]] %in% f[seq_len(j - 1L)]) {
      .ckstop(fn, "`f` names \"%s\" twice", f[[j]])
    }
  }
}

#' The checks the explanation functions share: x a numeric matrix, finite,
#' its column names (x1, x2, ... where it has none); f a function or the
#' names of learners; lctl their settings; y given for learners.
#' @noRd
.xpck <- function(x, f, y, lctl, fn) {
  if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || !ncol(x)) {
    .ckstop(fn, paste("`x` must be a numeric matrix with at least one row",
                      "and one column"))
  }
  if (!all(is.finite(x))) {
    .ckstop(fn, "`x` must be finite numbers with no missing values")
  }
  storage.mode(x) <- "double"
  nm <- colnames(x)
  if (is.null(nm)) nm <- rep("", ncol(x))
  e <- is.na(nm) | !nzchar(nm)
  nm[e] <- paste0("x", which(e))
  lrn <- is.character(f) && length(f) > 0L && !anyNA(f)
  if (!is.function(f) && !lrn) {
    .ckstop(fn, "`f` must be a function or the names of learners of suplrn()")
  }
  if (lrn) .xplrn(f, fn)
  k <- names(lctl)
  if (!is.list(lctl) || is.data.frame(lctl) ||
        (length(lctl) && (is.null(k) || !all(k %in% .xpset) ||
                            anyDuplicated(k)))) {
    .ckstop(fn, "`lctl` must be a list named by settings of suplrn(): %s",
            toString(.xpset))
  }
  if (!lrn && length(lctl)) {
    .ckstop(fn, "`lctl` is for learners named in `f`, not for a function")
  }
  if (lrn && is.null(y)) {
    .ckstop(fn, "`y` must be given to fit the learners named in `f`")
  }
  list(x = x, nm = nm)
}

#' The outcome: one finite number per row of x.
#' @noRd
.xpy <- function(y, n, fn) {
  y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
  if (length(y) != n) {
    .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
  }
  y
}

#' A design of rows times p values within 2^26.
#' @noRd
.xpbig <- function(rows, p, what, fn) {
  if (rows * p > 67108864) {
    .ckstop(fn, paste("`%s` asks for %.0f rows of %d columns to predict,",
                      "more than 67108864 values"), what, rows, p)
  }
}

#' The predictions of f at the rows of m: f(m) for a function, else the
#' learners named by f fitted to x and y by suplrn() with the settings lctl.
#' @noRd
.xpf <- function(f, x, y, lctl, m, fn) {
  if (is.function(f)) {
    v <- f(m)
    if (!is.numeric(v) || length(v) != nrow(m) || !all(is.finite(v))) {
      .ckstop(fn, "`f` must return a finite number for each of the %d rows",
              nrow(m))
    }
    return(as.numeric(v))
  }
  a <- c(list(x = x, y = y, lrns = f, newx = m), lctl)
  .clas(fn, do.call(suplrn, a))$pred
}

#' The column v of x, by name or number: its number.
#' @noRd
.xpv <- function(v, nm, fn) {
  j <- if (is.character(v) && length(v) == 1L && !is.na(v)) {
    match(v, nm)
  } else if (is.numeric(v) && length(v) == 1L && is.finite(v) &&
               v == round(v) && v >= 1 && v <= length(nm)) {
    as.integer(v)
  } else {
    NA_integer_
  }
  if (is.na(j)) .ckstop(fn, "`v` must name or number one column of `x`")
  j
}

#' The grid of column j of x: grid points spaced by gtype, or the values given.
#' @noRd
.xpg <- function(x, j, grid, gtype, fn) {
  gtype <- .ckarg(gtype, c("even", "quant"), "gtype", fn)
  ok <- is.numeric(grid) && length(grid) && all(is.finite(grid))
  if (ok && length(grid) == 1L) {
    ok <- grid >= 2 && grid <= 67108864 && grid == round(grid)
  }
  if (!ok) {
    .ckstop(fn, paste("`grid` must be a whole number of points from 2, or",
                      "at least two values"))
  }
  if (length(grid) > 1L) return(as.numeric(grid))
  .Call(C_clab_r_xpgrid, x[, j], grid, match(gtype, c("even", "quant")) - 1L)
}

#' The instances: a numeric matrix with the columns of x, finite.
#' @noRd
.xpnew <- function(newx, x, fn) {
  if (!is.matrix(newx) || !is.numeric(newx) || !nrow(newx) ||
        ncol(newx) != ncol(x) || !all(is.finite(newx))) {
    .ckstop(fn, paste("`newx` must be a numeric matrix with the %d columns",
                      "of `x`, no missing values"), ncol(x))
  }
  storage.mode(newx) <- "double"
  colnames(newx) <- colnames(x)
  newx
}

#' The checks of xpimp() on `loss` against `y`, `ratio`, `seed` and `by`
#' (`n` rows); the checked seed.
#' @keywords internal
#' @noRd
.xpck2 <- function(y, loss, ratio, seed, by, n, fn) {
  if (loss == "ce" && !all(y == 0 | y == 1)) {
    .ckstop(fn, "`loss = \"ce\"` needs `y` of 0 and 1")
  }
  if (!isTRUE(ratio) && !isFALSE(ratio)) {
    .ckstop(fn, "`ratio` must be TRUE or FALSE")
  }
  seed <- .cknum(seed, "seed", fn, min = 0)
  if (!is.null(by) && (length(by) != n || !.islab(by) || anyNA(by))) {
    .ckstop(fn, paste("`by` must be NULL or one label per row of `x`, %d,",
                      "none missing"), n)
  }
  seed
}
