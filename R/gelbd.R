#' Gelbach decomposition of a group coefficient
#'
#' How much of the change in a group coefficient between a regression
#' without and with a set of covariates each block of covariates accounts
#' for (Gelbach 2016): the race coefficient of a detention or sentencing
#' regression "before and after controls", split exactly among prior
#' record, charge, neighbourhood and any other blocks, in a way that does
#' not depend on the order in which the blocks enter.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{y_i}, group
#' \eqn{g_i} among
#' \eqn{K} groups (the levels of `grp`), weights \eqn{w_i \ge 0}{w_i >= 0} (`w`,
#' 1 by
#' default). \eqn{D} is the \eqn{n \times (K - 1)}{n x (K - 1)} matrix of
#' indicators of the groups other than the base group `base`; \eqn{X_1}
#' holds the constant and the columns of `keep` (always included);
#' \eqn{X_2} (\eqn{n \times p}{n x p}) the columns of `x`, a factor or text
#' column expanded into indicators of every level but its first, each
#' column in one block \eqn{k = 1, \dots, B}{k = 1, ..., B} (`blocks`; by
#' default each
#' input column is its own block). \eqn{Z = [D, X_1]} and
#' \eqn{X = [Z, X_2]}. All fits are weighted least squares with weights
#' \eqn{w_i}; the regressors are fixed, the outcomes random.
#' @section Estimator:
#' The base and full fits
#' \deqn{y = D\beta^{b} + X_1 a + e^{b}, \qquad
#'   y = D\beta^{f} + X_1 c + X_2\gamma + e}{y = D beta_b + X1 a + e_b,
#'   y = D beta_f + X1 c + X2 gamma + e}
#' and the auxiliary fits of each column of \eqn{X_2} on \eqn{Z},
#' \eqn{X_{2j} = D\Gamma_{\cdot j} + X_1 h_j + u_j}{X2_j = D Gamma_j + X1 h_j
#' + u_j}, give the omitted-variable identity, exact in every sample:
#' \deqn{\hat\beta^{b} - \hat\beta^{f} = \hat\Gamma\hat\gamma =
#'   \sum_{k=1}^{B} \hat\delta_k, \qquad \hat\delta_k = \sum_{j \in k}
#'   \hat\Gamma_{\cdot j}\,\hat\gamma_j .}{beta_b - beta_f = Gamma gamma =
#'   sum_k delta_k, delta_k = sum_{j in k} Gamma_j gamma_j.}
#' It holds because the full-fit residual is orthogonal (in the weighted
#' inner product) to every column of \eqn{X}. \eqn{\hat\delta_k}{delta_k}
#' (one value per non-base group) is the part of the change in the group
#' coefficients that block \eqn{k} accounts for; `share` is
#' \eqn{\hat\delta_k / (\hat\beta^b - \hat\beta^f)}{delta_k / (beta_b -
#' beta_f)}. Adding the blocks one after another instead gives parts that
#' depend on the order; this split does not.
#' @section Variance:
#' With \eqn{A = (X'WX)^{-1}} and \eqn{A_Z = (Z'WZ)^{-1}}, the influence
#' rows of the full fit are \eqn{\psi_i = A x_i w_i e_i}{psi_i = A x_i w_i
#' e_i} and those of the auxiliary coefficients
#' \eqn{\psi^{\Gamma_j}_i = [A_Z z_i w_i]_D\,u_{ij}}{psi^Gamma_j_i = [A_Z z_i
#' w_i]_D u_ij}. By the delta method on the bilinear form,
#' \deqn{\psi^{\delta_k}_i = \sum_{j \in k} \big(\psi^{\Gamma_j}_i
#'   \hat\gamma_j + \hat\Gamma_{\cdot j}\,\psi^{\gamma_j}_i\big),
#'   \qquad \widehat{\mathrm{Var}}(\hat\delta_k) = c \sum_i
#'   \big(\psi^{\delta_k}_i\big)^2,}{psi^delta_k_i = sum_{j in k}
#'   (psi^Gamma_j_i gamma_j + Gamma_j psi^gamma_j_i),
#'   Var(delta_k) = c sum_i (psi^delta_k_i)^2,}
#' which takes the covariance of \eqn{\hat\Gamma}{Gamma} and
#' \eqn{\hat\gamma}{gamma} (estimated on the same cases) into account and
#' leaves out the product of two influence terms (of smaller order). The
#' change `diff` takes the sum over blocks of these rows (it equals the
#' difference of the base and full rows of the group coefficient), the
#' base and full coefficients their own rows. \eqn{c = n / (n - q)} (HC1,
#' \eqn{q} the coefficients of the full fit); with clusters `clus`, the
#' rows are first summed within each of the \eqn{G} clusters and
#' \eqn{c = G/(G-1) \cdot (n-1)/(n-q)}{c = G/(G-1) (n-1)/(n-q)}, the factor
#' Stata's `vce(cluster)` uses. Intervals are \eqn{\hat\theta \pm
#' z_{(1+\mathrm{level})/2}\,\mathrm{se}}{est +/- z se}; `p` is the
#' two-sided normal p-value of \eqn{\hat\theta / \mathrm{se}}{est / se} for
#' the hypothesis that the part is 0 (asymptotic). With `nboot` \eqn{> 0}
#' the standard errors are those of `nboot` pairs bootstrap replicates
#' (cases, or whole clusters, drawn with replacement) and the intervals
#' their percentile intervals; `p` then uses the bootstrap standard error.
#' @section Algorithm:
#' Each fit is a QR decomposition (tolerance \eqn{10^{-9}}{1e-9}) of
#' \eqn{W^{1/2}X}{sqrt(W) X}: \eqn{O(n q^2)}. A column that is a linear
#' combination of the others is refused by name. A bootstrap replicate in
#' which that happens (a group drawn empty, say) is dropped and counted in
#' `nfail`.
#' @section Assumptions and what is not done:
#' The identity is algebra and holds whatever the truth; the parts are
#' interpretable as the contribution of each block to the omitted-variable
#' bias of \eqn{\beta^b}{beta_b} only when the full model is the one of
#' interest. A part is not a causal effect of the block, and a group
#' coefficient that survives the controls is not by itself discrimination
#' (included-variable bias: a control can carry earlier unequal
#' treatment). The outcome model is linear: a 0/1 outcome is fitted as a
#' linear probability model, because the identity fails for logit and
#' probit (their coefficients are not collapsible). The variance formula is
#' derived here by the delta method on the joint influence functions; that
#' it reproduces each detail of Gelbach's (2016) section 3 was not checked
#' against the article.
#' @section Edge cases:
#' Missing or non-finite values in any input: refused unless
#' `narm = TRUE`, which drops those cases (`ndrop`). A column whose group
#' means are equal (given `keep`) has \eqn{\hat\Gamma = 0}{Gamma = 0} and
#' adds nothing to its block's part; a column constant within every group
#' is a combination of the group indicators and is refused as collinear. Groups
#' are sorted as [fair()] sorts them (a factor's levels, otherwise sorted
#' values); a list of label vectors gives their intersections.
#' @section Relation to other functions:
#' [oaxbd()] decomposes a gap in mean outcome between two groups by group
#' means of the covariates; `gelbd()` decomposes the change in a
#' conditional group coefficient. With one block the part equals the change
#' in the coefficient, as `lm()` with and without the block gives it.
#'
#' @param y The outcomes: numbers, one per case.
#' @param grp The group of each case: labels (text, numbers or a factor),
#'   or a list of such vectors (their intersections).
#' @param x The covariates whose contribution is split: a numeric vector, a
#'   matrix or a data frame (factor and text columns become indicators of
#'   every level but the first), one row per case.
#' @param keep `NULL`, or covariates in both fits: in the forms of `x`.
#' @param blocks `NULL` (each column of `x` its own block), or a named list
#'   of character vectors of column names of `x`, every column in exactly
#'   one block.
#' @param base The base group: `NULL` for the first, its label, or its position.
#' @param w `NULL` (every weight 1), or weights of the least squares fits:
#'   numbers from 0.
#' @param clus `NULL`, or cluster labels for the cluster-robust variance
#'   and the cluster bootstrap.
#' @param level The confidence level of the intervals, between 0 and 1.
#'   Default `0.95`.
#' @param nboot 0 for the delta-method standard errors, or the number of
#'   bootstrap replicates. Default `0`.
#' @param seed `NULL` to use R's generator as it stands, or one whole number
#'   for the bootstrap (the caller's stream is restored).
#' @param narm `TRUE` to drop cases with a missing value in any input.
#'   Default `FALSE`.
#' @return An object of class `gelbd`, a list: `gap`, one row per non-base
#'   group: `group`, `base` and `basese` (the base fit's coefficient and
#'   se), `full` and `fullse`, `diff` (base minus full) with `se`, `lo`,
#'   `hi`, `p`; `parts`, one row per group and block: `group`, `block`,
#'   `delta`, `se`, `lo`, `hi`, `p`, `share`; `aux`, the matrix
#'   \eqn{\hat\Gamma}{Gamma} (groups by columns of `x`); `coef`,
#'   \eqn{\hat\gamma}{gamma}; `n`, `ndrop`, `base` (its label), `vce`
#'   (`"hc1"`, `"cluster"` or `"boot"`), `nboot` and `nfail`.
#' @references Gelbach, J. B. (2016). When do covariates matter? And which
#'   ones, and how much? *Journal of Labor Economics*, 34(2), 509-543.
#'   \doi{10.1086/683668}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [oaxbd()] for the Oaxaca-Blinder split of a gap in means,
#'   [medpth()] for direct and indirect effects.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' n <- 400
#' g <- rep(c("a", "b"), each = n / 2)
#' pri <- rpois(n, ifelse(g == "b", 2, 1))
#' chg <- rnorm(n, ifelse(g == "b", 0.5, 0))
#' det <- 0.2 + 0.1 * pri + 0.2 * chg + 0.05 * (g == "b") + rnorm(n, 0, 0.3)
#' r <- gelbd(det, g, data.frame(pri, chg))
#' r$gap
#' r$parts
#' @export
gelbd <- function(y, grp, x, keep = NULL, blocks = NULL, base = NULL,
                  w = NULL, clus = NULL, level = 0.95, nboot = 0,
                  seed = NULL, narm = FALSE) {
  fn <- "gelbd"
  level <- .fmlev(level, fn)
  nboot <- .fmnb(nboot, fn)
  d <- .gbin(y, grp, x, keep, blocks, base, w, clus, .ckflag(narm, "narm",
                                                               fn), fn)
  f <- .gldfit(d, fn)
  k <- length(f$est)
  vce <- if (is.null(d$cl)) "hc1" else "cluster"
  nfail <- 0L
  if (nboot > 0) {
    rep <- .fmseed(seed, fn, .gbboot(d, nboot, k, fn))
    nfail <- sum(is.na(rep[, 1L]))
    tab <- .fmpct(f$est, rep, level)
    vce <- "boot"
  } else {
    tab <- .fmci(f$est, f$se, level)
  }
  G <- levels(d$g)[-d$b]
  nG <- length(G)
  bse <- if (nboot > 0) tab$se else f$se
  gap <- data.frame(
    group = G, base = f$est[seq_len(nG)], basese = bse[seq_len(nG)],
    full = f$est[nG + seq_len(nG)], fullse = bse[nG + seq_len(nG)],
    tab[2L * nG + seq_len(nG), ], row.names = NULL
  )
  names(gap)[names(gap) == "est"] <- "diff"
  bl <- levels(d$blk)
  pt <- tab[3L * nG + seq_len(nG * length(bl)), ]
  parts <- data.frame(group = rep(G, length(bl)), block = rep(bl, each = nG),
                      pt, row.names = NULL)
  names(parts)[names(parts) == "est"] <- "delta"
  parts$share <- parts$delta / rep(gap$diff, length(bl))
  o <- order(match(parts$group, G))
  structure(list(
    gap = gap, parts = parts[o, , drop = FALSE], aux = f$aux, coef = f$gam,
    n = length(d$y), ndrop = d$ndrop, base = levels(d$g)[d$b], vce = vce,
    nboot = nboot, nfail = nfail
  ), class = "gelbd")
}

#' @export
print.gelbd <- function(x, digits = 4, ...) {
  cat(sprintf("gelbd: %d cases, base group %s, %s standard errors\n",
              x$n, x$base, x$vce))
  print(x$gap, digits = digits, row.names = FALSE)
  print(x$parts, digits = digits, row.names = FALSE)
  invisible(x)
}

#' Checked inputs of gelbd(): y, g (factor), b (base position), Z = \[const,
#' D, keep\], X2, blk (block of each X2 column), w, cl, ndrop.
#' @noRd
.gbin <- function(y, grp, x, keep, blocks, base, w, clus, narm, fn) {
  n <- length(y)
  if (!n) .ckstop(fn, "`y` must have at least one value")
  y <- .fmnum(y, n, "y", fn)
  g <- .fmlab(grp, n, "grp", fn)
  X2 <- .fmmat(x, n, "x", fn, fac = TRUE)
  if (!ncol(X2)) .ckstop(fn, "`x` must have at least one column")
  K <- .fmmat(keep, n, "keep", fn, fac = TRUE)
  w <- .fmw(w, n, fn)
  cl <- if (is.null(clus)) NULL else .fmlab(clus, n, "clus", fn)
  bad <- is.na(y) | is.na(g) | is.na(w) | rowSums(is.na(X2)) > 0 |
    rowSums(is.na(K)) > 0 | (if (is.null(cl)) FALSE else is.na(cl))
  if (any(bad) && !narm) {
    .ckstop(fn, "%d cases have missing values: `narm = TRUE` drops them",
            sum(bad))
  }
  ok <- !bad
  y <- y[ok]
  g <- droplevels(g[ok])
  if (nlevels(g) < 2L) .ckstop(fn, "`grp` must hold at least two groups")
  b <- .fmref(base, levels(g), "base", fn)
  blk <- .gbblk(blocks, attr(X2, "var"), fn)
  D <- vapply(levels(g)[-b], function(l) as.numeric(g == l), numeric(sum(ok)))
  D <- matrix(D, sum(ok))
  colnames(D) <- paste0("grp=", levels(g)[-b])
  Z <- cbind(`(const)` = 1, D, K[ok, , drop = FALSE])
  list(y = y, g = g, b = b, Z = Z, X2 = X2[ok, , drop = FALSE], blk = blk,
       w = w[ok], cl = if (is.null(cl)) NULL else droplevels(cl[ok]),
       nd = ncol(D), ndrop = sum(bad))
}

#' The block of each matrix column (var: its input column), as a factor in
#' the order of the blocks.
#' @noRd
.gbblk <- function(blocks, var, fn) {
  u <- unique(var)
  if (is.null(blocks)) return(factor(var, levels = u))
  if (!is.list(blocks) || is.null(names(blocks)) ||
        !all(nzchar(names(blocks))) ||
        !all(vapply(blocks, is.character, TRUE))) {
    .ckstop(fn, "`blocks` must be a named list of column names of `x`")
  }
  v <- unlist(blocks, use.names = FALSE)
  bad <- setdiff(v, u)
  if (length(bad)) .ckstop(fn, "`blocks` names no column `%s` of `x`", bad[1L])
  dup <- v[duplicated(v)]
  if (length(dup)) {
    .ckstop(fn, "`blocks`: column `%s` is in more than one block", dup[1L])
  }
  out <- setdiff(u, v)
  if (length(out)) .ckstop(fn, "`blocks`: column `%s` is in no block", out[1L])
  map <- rep(names(blocks), lengths(blocks))
  factor(map[match(var, v)], levels = names(blocks))
}

#' One decomposition: est (base, full, diff, delta by block within group)
#' and its delta-method se.
#' @noRd
.gldfit <- function(d, fn) {
  Z <- d$Z
  X2 <- d$X2
  w <- d$w
  nd <- d$nd
  Dc <- 1L + seq_len(nd)
  fb <- .fmols(d$y, Z, w, fn)
  ff <- .fmols(d$y, cbind(Z, X2), w, fn)
  Bz <- fb$A %*% crossprod(Z * w, X2)
  U <- X2 - Z %*% Bz
  Gam <- Bz[Dc, , drop = FALSE]
  gam <- ff$b[ncol(Z) + seq_len(ncol(X2))]
  pg <- ff$psi[, ncol(Z) + seq_len(ncol(X2)), drop = FALSE]
  Pd <- ((Z * w) %*% fb$A)[, Dc, drop = FALSE]
  bl <- levels(d$blk)
  est <- c(fb$b[Dc], ff$b[Dc], numeric(nd), numeric(nd * length(bl)))
  P <- cbind(fb$psi[, Dc, drop = FALSE], ff$psi[, Dc, drop = FALSE],
             matrix(0, nrow(Z), nd + nd * length(bl)))
  for (k in seq_along(bl)) {
    for (j in which(d$blk == bl[k])) {
      col <- 3L * nd + (k - 1L) * nd + seq_len(nd)
      est[col] <- est[col] + Gam[, j] * gam[j]
      P[, col] <- P[, col] + Pd * (U[, j] * gam[j]) +
        outer(pg[, j], Gam[, j])
    }
  }
  for (k in seq_along(bl)) {
    col <- 3L * nd + (k - 1L) * nd + seq_len(nd)
    est[2L * nd + seq_len(nd)] <- est[2L * nd + seq_len(nd)] + est[col]
    P[, 2L * nd + seq_len(nd)] <- P[, 2L * nd + seq_len(nd)] + P[, col]
  }
  n <- nrow(Z)
  q <- ncol(Z) + ncol(X2)
  if (is.null(d$cl)) {
    cc <- n / (n - q)
  } else {
    P <- rowsum(P, d$cl)
    G <- nrow(P)
    cc <- G / (G - 1) * (n - 1) / (n - q)
  }
  aux <- Gam
  rownames(aux) <- levels(d$g)[-d$b]
  names(gam) <- colnames(X2)
  list(est = unname(est), se = sqrt(cc * colSums(P^2)), aux = aux,
       gam = gam)
}

#' nboot pairs (or cluster) bootstrap replicates of .gldfit()'s est; a
#' replicate that cannot be fitted is a row of NA.
#' @noRd
.gbboot <- function(d, nboot, k, fn) {
  out <- matrix(NA_real_, nboot, k)
  ids <- if (is.null(d$cl)) seq_along(d$y) else split(seq_along(d$y), d$cl)
  for (r in seq_len(nboot)) {
    pick <- sample.int(length(ids), length(ids), replace = TRUE)
    i <- if (is.list(ids)) unlist(ids[pick], use.names = FALSE) else pick
    e <- d
    e$y <- d$y[i]
    e$Z <- d$Z[i, , drop = FALSE]
    e$X2 <- d$X2[i, , drop = FALSE]
    e$w <- d$w[i]
    e$cl <- NULL
    f <- tryCatch(.gldfit(e, fn), error = .tlerr(NULL))
    if (!is.null(f)) out[r, ] <- f$est
  }
  out
}
