#' Repair of features so that groups share one distribution
#'
#' Moves each numeric feature, within each group, onto a common target
#' distribution (the median of the groups' quantile functions) while
#' keeping each person's rank within their group: the repair of Feldman et
#' al. (2015), full or partial, a pre-processing step that removes what a
#' feature says about group membership through its distribution.
#'
#' @section Setting and notation:
#' People \eqn{i = 1, \dots, n}{i = 1, ..., n} in groups \eqn{g = 1, \dots, K}{g
#' = 1, ..., K}; for one
#' numeric feature \eqn{x}, \eqn{n_g} the non-missing values of group
#' \eqn{g} and \eqn{Q_g(u) = \min\{x_i : g_i = g,\, F_g(x_i) \ge u\}}{Q_g(u)
#' = min{x_i in g : F_g(x_i) >= u}} its type-1 quantile function
#' (\eqn{F_g} the empirical distribution function).
#'
#' @section Estimator:
#' Each person's within-group quantile level is \eqn{u_i = \mathrm{rank}_g(x_i)
#' / n_g}{u_i = rank_g(x_i) / n_g} (ties get their average rank), and
#' \deqn{\tilde x_i = \mathrm{median}_{g = 1, \dots, K}\, Q_g(u_i), \qquad
#'   x_i^{(\lambda)} = (1 - \lambda)\, x_i + \lambda\, \tilde x_i,}{xt_i =
#'   median over g of Q_g(u_i), x_i(lambda) = (1 - lambda) x_i + lambda
#'   xt_i,}
#' the median over groups being R's `median()` (the mean of the two middle
#' values for an even number of groups). With \eqn{\lambda = 1}{lambda = 1}
#' (full repair) and no ties every group's repaired values have the same
#' distribution when the groups are of equal size; with
#' \eqn{\lambda < 1}{lambda < 1} each value moves the fraction
#' \eqn{\lambda}{lambda} of the way (the geometric partial repair of
#' Feldman et al.). Ranks within groups are kept, so a model that uses
#' only within-group order is unaffected.
#'
#' @section Algorithm:
#' For each numeric column: the within-group ranks (average ranks on
#' ties); for every value its level \eqn{u_i}; \eqn{Q_g(u_i) =
#' x_{g,(\lceil u_i n_g \rceil)}}{Q_g(u_i) = x_g,(ceiling(u_i n_g))}, the
#' \eqn{\lceil u_i n_g \rceil}{ceiling(u_i n_g)}-th smallest value of
#' group \eqn{g} (a fuzz of \eqn{10^{-9}}{1e-9} so that a level that is a
#' multiple of \eqn{1 / n_g} up to rounding is not pushed up); the
#' median across groups; the mixture. A closed form, \eqn{O(n K)} per
#' column after the sorts.
#'
#' @section Assumptions:
#' None for the computation. Reading the repaired feature as free of group
#' information assumes the group carries its information through the
#' marginal distribution of that feature alone, and full equality of the
#' repaired distributions needs groups of equal size without ties.
#'
#' @section What is not done:
#' Features are repaired one at a time: dependence between features that
#' carries group information is left. The balanced error rate of
#' predicting the group from the features, Feldman et al.'s certificate of
#' disparate impact, is not computed here (see [prxaud()] for predicting
#' the group from features). Repairing features changes what a model is
#' trained on; it does not by itself make its decisions fair under any of
#' the criteria of [fairdf()].
#'
#' @section Edge cases:
#' Non-numeric columns are returned unchanged and not listed in `cols`.
#' Missing values in a feature stay missing and are left out of that
#' feature's ranks; a missing group label is refused unless
#' `narm = TRUE`, which leaves that person's row unchanged. A group with
#' one value maps it to the median of the groups' maxima.
#'
#' @param x The features: a numeric vector, matrix or data frame.
#' @param grp The groups: labels, or a list of label vectors.
#' @param lambda The amount of repair, from 0 (none) to 1 (full). Default `1`.
#' @param narm `TRUE` to leave rows with a missing group unchanged.
#'   Default `FALSE`.
#' @return A list of class `fdrep`: `x`, the repaired features in the form
#'   of the input; `cols`, the names of the repaired columns; `lambda`.
#' @references Feldman, M., Friedler, S. A., Moeller, J., Scheidegger, C.
#'   and Venkatasubramanian, S. (2015). Certifying and removing disparate
#'   impact. *Proceedings of the 21st ACM SIGKDD International Conference
#'   on Knowledge Discovery and Data Mining*, 259-268.
#'   \doi{10.1145/2783258.2783311}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [roemer()], [fairdf()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- c(1, 2, 3, 4, 3, 4, 5, 6)
#' g <- rep(c("a", "b"), each = 4)
#' fdrep(x, g)$x
#' fdrep(x, g, lambda = 0.5)$x
#' @export
fdrep <- function(x, grp, lambda = 1, narm = FALSE) {
  fn <- "fdrep"
  lambda <- .cknum(lambda, "lambda", fn, min = 0, max = 1)
  vec <- is.atomic(x) && is.null(dim(x))
  mat <- is.matrix(x)
  d <- .fddat(x, vec, mat)
  if (!is.data.frame(d) || !nrow(d)) {
    .ckstop(fn, "`x` must be a vector, a matrix or a data frame with rows")
  }
  g <- .fmlab(grp, nrow(d), "grp", fn)
  if (anyNA(g) && !.ckflag(narm, "narm", fn)) {
    .ckstop(fn, "%d groups are missing: `narm = TRUE` leaves those rows",
            sum(is.na(g)))
  }
  num <- vapply(d, is.numeric, TRUE)
  if (!any(num)) .ckstop(fn, "`x` must have a numeric column")
  for (j in which(num)) d[[j]] <- .fdone(d[[j]], g, lambda)
  out <- if (vec) d[[1L]] else if (mat) as.matrix(d) else d
  if (mat) dimnames(out) <- dimnames(x)
  structure(list(x = out, cols = names(d)[num], lambda = lambda),
            class = "fdrep")
}

#' @export
print.fdrep <- function(x, ...) {
  cat(sprintf("fdrep: %s repaired, lambda %s\n",
              toString(x$cols), format(x$lambda)))
  invisible(x)
}

#' One feature repaired (src/eszk.h).
#' @noRd
.fdone <- function(v, g, lambda) {
  ok <- !is.na(v) & !is.na(g)
  if (!any(ok)) return(v)
  g <- factor(g[ok])
  v[ok] <- .Call(C_clab_r_svk, "fdrpk",
                 list(v = as.double(v[ok]), g = as.integer(g),
                      ng = nlevels(g), lambda = lambda))$v
  v
}

#' fdrep()'s x as a data frame: a vector as one column, a matrix or data
#' frame as it is; NULL for anything else (a function, an environment),
#' which fdrep() refuses in words.
#' @noRd
.fddat <- function(x, vec, mat) {
  if (vec) {
    return(data.frame(x = x))
  }
  if (mat || is.data.frame(x)) as.data.frame(x)
}
