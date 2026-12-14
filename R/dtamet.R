#' Meta-analysis of sensitivity and specificity
#'
#' Pools the sensitivity and specificity of a diagnostic or identification
#' procedure over several studies: by the logit-normal bivariate
#' random-effects model (Reitsma et al. 2005; Chu and Cole 2006), fitted by
#' maximum likelihood with adaptive Gauss-Hermite quadrature, or by the
#' fixed-effect nonparametric estimator of Zapf et al. (2015) with its
#' study-level sandwich covariance (Liu, Kafadar, Garrett and Yaffe 2020,
#' sec. 21.4). In eyewitness research sensitivity is the hit rate and
#' specificity one minus the false-alarm rate.
#'
#' @section Setting and notation:
#' Studies \eqn{i = 1, \dots, m}{i = 1, ..., m} with \eqn{n_{1i} =
#' \mathrm{TP}_i + \mathrm{FN}_i}{n1_i = TP_i + FN_i} positive (target
#' present) and \eqn{n_{0i} = \mathrm{TN}_i + \mathrm{FP}_i}{n0_i = TN_i +
#' FP_i} negative cases. `logit(p) = log(p / (1 - p))`, `expit` its inverse.
#'
#' @section Bivariate random-effects model (method = "ml"):
#' \deqn{\mathrm{TP}_i \mid \theta_{Ai} \sim \mathrm{Bin}(n_{1i},
#' \mathrm{expit}(\mu_A + \theta_{Ai})), \quad \mathrm{TN}_i \mid
#' \theta_{Bi} \sim \mathrm{Bin}(n_{0i}, \mathrm{expit}(\mu_B +
#' \theta_{Bi})),}{TP_i | thA_i ~ Bin(n1_i, expit(muA + thA_i)), TN_i |
#' thB_i ~ Bin(n0_i, expit(muB + thB_i)),}
#' \deqn{(\theta_{Ai}, \theta_{Bi})^\top \sim N_2\Big(0, \Sigma =
#' \begin{pmatrix} \sigma_A^2 & \rho \sigma_A \sigma_B \\ \rho \sigma_A
#' \sigma_B & \sigma_B^2 \end{pmatrix}\Big)}{(thA_i, thB_i) ~ N2(0, Sigma),
#' Sigma = [sA^2, rho sA sB; rho sA sB, sB^2]}
#' (eq. 21.7-21.8 without covariates), independent over studies. The
#' marginal log-likelihood
#' \deqn{\ell = \sum_i \log \int\!\!\int f(\mathrm{TP}_i \mid a)
#' f(\mathrm{TN}_i \mid b) \, \phi_2(a, b; \Sigma) \, da \, db}{l = sum_i
#' log of the double integral of f(TP_i | a) f(TN_i | b) phi2(a, b; Sigma)}
#' is maximised over \eqn{(\mu_A, \mu_B, \log\sigma_A, \log\sigma_B,
#' \operatorname{atanh}\rho)}{(muA, muB, log sA, log sB, atanh rho)} by
#' BFGS (`optim`, relative tolerance 1e-12, at most 500 iterations). Each
#' integral is computed by adaptive Gauss-Hermite quadrature: the integrand's
#' log is maximised in \eqn{(a, b)}{(a, b)} by Newton's method, and the
#' `nq` by `nq` product rule is centred at that mode and scaled by the
#' Cholesky factor of the inverse negative Hessian there (Pinheiro and
#' Bates 1995); `nq = 1` is the Laplace approximation. Standard errors come
#' from the inverse of the numerically differentiated Hessian
#' (`optimHess`) on the transformed scale; `NA` when it is not positive
#' definite (for example a variance at its boundary 0). The summary
#' sensitivity and specificity are \eqn{\mathrm{expit}(\hat\mu_A)}{expit(muA^)}
#' and \eqn{\mathrm{expit}(\hat\mu_B)}{expit(muB^)}, the medians of the
#' study-level values (not their means), with Wald intervals
#' \eqn{\mathrm{expit}(\hat\mu \pm z_{(1 + \mathrm{level})/2} \,
#' \mathrm{se})}{expit(mu^ +/- qnorm((1 + level) / 2) se)}. The likelihood
#' ratios are \eqn{\mathrm{LR}^+ = \mathrm{Se} / (1 - \mathrm{Sp})}{LR+ =
#' Se / (1 - Sp)} and \eqn{\mathrm{LR}^- = (1 - \mathrm{Se}) /
#' \mathrm{Sp}}{LR- = (1 - Se) / Sp} at the summary point, each with an interval
#' by the delta method on the log scale: the bounds are the ratio times and
#' divided by
#' `exp(z * v)`, where `v` is the standard error of the ratio's logarithm,
#' computed from the gradient `g` of the logarithm and the covariance `V` as
#' `sqrt(g' V g)`. The gradient is taken on the scale the covariance is held in,
#' which differs between the two fits here: the logit scale for `"ml"`, the
#' probability scale for `"np"`. A ratio whose sensitivity or specificity sits
#' at the edge of the unit interval has no finite interval, and its bounds are
#' `NA`. With few studies these intervals are too short: where sensitivity and
#' specificity differed between studies (standard deviation 0.4 on the logit
#' scale), intervals at 0.95 held the true ratio in 0.89 to 0.93 of simulated
#' analyses of 5 studies and 0.91 to 0.93 of 10 for `"ml"`, and in 0.86 and 0.88
#' for `"np"`, which assumes that studies do not differ (dev/dtcov.R).
#' The composite likelihood of Chen et al. (eq. 21.9-21.10), covariates,
#' prediction regions and summary ROC curves are not provided.
#'
#' @section Nonparametric estimator (method = "np"):
#' Pooled proportions (eq. 21.12) \eqn{\widehat{\mathrm{Se}} = \mathrm{TP} /
#' n_1}{Se^ = TP / n1} and \eqn{\widehat{\mathrm{Sp}} = \mathrm{TN} /
#' n_0}{Sp^ = TN / n0} (totals over studies), and (eq. 21.13-21.15)
#' \deqn{\hat V = \frac{m^2}{m - 1} \sum_i (Y_i - S_i)(Y_i - S_i)^\top, \quad
#' Y_i = \Big(\frac{\mathrm{TP}_i}{n_1}, \frac{\mathrm{TN}_i}{n_0}\Big),
#' \quad S_i = \Big(\frac{n_{1i}}{n_1^2} \mathrm{TP}, \frac{n_{0i}}{n_0^2}
#' \mathrm{TN}\Big),}{V^ = (m^2 / (m - 1)) sum_i (Y_i - S_i) (Y_i - S_i)',
#' Y_i = (TP_i / n1, TN_i / n0), S_i = (n1_i TP / n1^2, n0_i TN / n0^2),}
#' the estimated covariance of \eqn{\sqrt{m}(\widehat{\mathrm{Se}} -
#' \mathrm{Se}, \widehat{\mathrm{Sp}} - \mathrm{Sp})}{sqrt(m) (Se^ - Se,
#' Sp^ - Sp)}. Standard errors are \eqn{\sqrt{\hat V_{jj} / m}}{sqrt(V^_jj
#' / m)}, the intervals Wald intervals on the probability scale cut to
#' \eqn{[0, 1]}{[0, 1]}, asymptotic in the number of studies. The estimator
#' assumes one sensitivity and one specificity common to all studies (no
#' heterogeneity); the covariance allows for correlation within studies.
#'
#' @param tp,fn,tn,fp Counts per study of true positives, false negatives,
#'   true negatives and false positives: whole numbers at least 0, one per
#'   study, every study with some positive and some negative cases.
#' @param method `"ml"` (the default) or `"np"`.
#' @param level Level of the intervals: strictly between 0 and 1.
#'   Default `0.95`.
#' @param nq Quadrature nodes per dimension (`"ml"`): a whole number from 1
#'   to 50. Default `11`.
#' @return A list: `se` and `sp`, each a named vector `est`, `lo`, `hi`,
#'   `sterr` (the standard error of the logit for `"ml"`, of the proportion
#'   for `"np"`); `lrpos`, `lrneg` and their bounds `lrposlo`, `lrposhi`,
#'   `lrneglo`, `lrneghi` (`NA` where there is no finite interval); `m`. For
#'   `"ml"` also `coef` (named `muA`, `muB`, `sA2`, `sB2`, `rho`), `vcov` (of
#'   `muA`, `muB`), `loglik`, `conv` (`TRUE` when BFGS reported convergence);
#'   for `"np"` `vcov`, \eqn{\hat V / m}{V^ / m}.
#'
#'   Errors: counts that are not whole numbers at least 0 or of different
#'   lengths; a study with no positive or no negative cases; fewer than 3
#'   studies (`"ml"`) or 2 (`"np"`).
#' @references
#'   Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
#'   new statistical approaches to eyewitness evidence. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 499-539. Chapman and Hall/CRC, Boca Raton. Section 21.4.
#'   \doi{10.1201/9780367527709-21}
#'
#'   Reitsma, J. B., Glas, A. S., Rutjes, A. W. S., Scholten, R. J. P. M.,
#'   Bossuyt, P. M. and Zwinderman, A. H. (2005). Bivariate analysis of
#'   sensitivity and specificity produces informative summary measures in
#'   diagnostic reviews. *Journal of Clinical Epidemiology*, 58(10),
#'   982-990. \doi{10.1016/j.jclinepi.2005.02.022}
#'
#'   Chu, H. and Cole, S. R. (2006). Bivariate meta-analysis of sensitivity
#'   and specificity with sparse data: a generalized linear mixed model
#'   approach. *Journal of Clinical Epidemiology*, 59(12), 1331-1332.
#'   \doi{10.1016/j.jclinepi.2006.06.011}
#'
#'   Zapf, A., Hoyer, A., Kramer, K. and Kuss, O. (2015). Nonparametric
#'   meta-analysis for diagnostic accuracy studies. *Statistics in
#'   Medicine*, 34(29), 3831-3841. \doi{10.1002/sim.6583}
#'
#'   Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
#'   log-likelihood function in the nonlinear mixed-effects model. *Journal
#'   of Computational and Graphical Statistics*, 4(1), 12-35.
#'   \doi{10.1080/10618600.1995.10474663}
#' @seealso [lnroc()], [smlci()], [ewacc()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' tp <- c(46, 23, 73, 59, 67, 29, 30, 58)
#' fn <- c(16, 9, 13, 12, 9, 16, 20, 14)
#' tn <- c(79, 66, 82, 85, 79, 49, 48, 31)
#' fp <- c(32, 11, 19, 20, 27, 19, 5, 18)
#' dtamet(tp, fn, tn, fp, nq = 5)$se
#' dtamet(tp, fn, tn, fp, method = "np")$sp
#' @export
dtamet <- function(tp, fn, tn, fp, method = c("ml", "np"), level = 0.95,
                   nq = 11) {
  f <- "dtamet"
  method <- .ckmarg("method", f)
  d <- lapply(list(tp = tp, fn = fn, tn = tn, fp = fp), function(x) x)
  for (k in names(d)) {
    d[[k]] <- .cknum(d[[k]], k, f, scalar = FALSE, min = 0, whole = TRUE)
  }
  m <- length(d$tp)
  if (any(lengths(d) != m)) {
    .ckstop(f, "`tp`, `fn`, `tn` and `fp` must have one count per study")
  }
  n1 <- d$tp + d$fn
  n0 <- d$tn + d$fp
  if (any(n1 == 0) || any(n0 == 0)) {
    .ckstop(f, "every study must have positive and negative cases")
  }
  level <- .cknum(level, "level", f)
  if (level <= 0 || level >= 1) {
    .ckstop(f, "`level` must be one number strictly between 0 and 1")
  }
  if (method == "np") {
    if (m < 2L) .ckstop(f, "method = \"np\" needs at least 2 studies")
    return(.dtnp(d$tp, n1, d$tn, n0, level))
  }
  if (m < 3L) .ckstop(f, "method = \"ml\" needs at least 3 studies")
  nq <- .cknum(nq, "nq", f, min = 1, max = 50, whole = TRUE)
  .dtml(d$tp, n1, d$tn, n0, level, nq)
}

#' The interval of a likelihood ratio, by the delta method on the log scale
#'
#' A ratio is positive and skewed, so its interval is built where it behaves:
#' `log(LR) +/- z * sqrt(g' V g)`, with `g` the gradient of `log(LR)` taken on
#' the scale the covariance is held in. The two fits differ there: `.dtml` holds
#' its covariance on the logit scale (`muA`, `muB`) and `.dtnp` on the
#' probability scale (`se`, `sp`), so the gradient is formed to suit each rather
#' than one being used for both.
#'
#' With `se` and `sp` on the probability scale the gradients are
#' `(1/se, 1/(1-sp))` for `LR+` and `(-1/(1-se), -1/sp)` for `LR-`; on the logit
#' scale they are `(1-se, sp)` and `(-se, -(1-sp))`, the chain rule
#' through `plogis`.
#'
#' A ratio with `se` or `sp` at the edge of the unit interval has no finite
#' interval, and one whose covariance is missing or not positive definite has
#' none either. Both come back `NA` rather than `Inf`: an unprintable bound in a
#' report is worse than an admitted gap.
#'
#' @return A 2 by 2 matrix: a row per ratio, `lo` and `hi`.
#' @noRd
.dtlr <- function(se, sp, vc, z, logit) {
  na <- matrix(NA_real_, 2L, 2L, dimnames = list(c("pos", "neg"),
                                                 c("lo", "hi")))
  if (!all(is.finite(vc)) || !isSymmetric(vc) ||
      se <= 0 || se >= 1 || sp <= 0 || sp >= 1) {
    return(na)
  }
  # Positive directional quadratic forms do not make an indefinite covariance
  # positive definite: a different direction can still have negative variance.
  pd <- tryCatch({
    ch <- chol(vc)
    all(is.finite(ch))
  }, error = function(e) FALSE)
  if (!pd) return(na)
  # on the logit scale, d plogis/d mu = p(1-p), so the chain rule gives
  # (1 - se, sp) for LR+ and (-se, -(1 - sp)) for LR-
  gpos <- if (logit) c(1 - se, sp) else c(1 / se, 1 / (1 - sp))
  gneg <- if (logit) c(-se, -(1 - sp)) else c(-1 / (1 - se), -1 / sp)
  band <- function(g, est) {
    v <- as.numeric(crossprod(g, vc %*% g))
    if (!is.finite(v) || v <= 0) return(c(NA_real_, NA_real_))
    b <- exp(log(est) + c(-1, 1) * z * sqrt(v))
    if (any(!is.finite(b)) || any(b <= 0)) return(c(NA_real_, NA_real_))
    b
  }
  rbind(band(gpos, se / (1 - sp)), band(gneg, (1 - se) / sp))
}

#' Coverage and Monte Carlo standard errors from dev/dtcov.R's summed counts.
#' s is LR+/LR- coverage, LR+/LR- missing intervals, then replicates.
#' @noRd
.dtcvr <- function(s) {
  n <- s[5L] - s[3:4]
  p <- s[1:2] / n
  list(p = p, mcse = sqrt(p * (1 - p) / n), n = n, miss = s[3:4])
}

#' Zapf et al.'s nonparametric estimator and its sandwich covariance.
#' @noRd
.dtnp <- function(tp, n1, tn, n0, level) {
  m <- length(tp)
  s1 <- sum(n1)
  s0 <- sum(n0)
  se <- sum(tp) / s1
  sp <- sum(tn) / s0
  y <- cbind(tp / s1, tn / s0)
  s <- cbind(n1 / s1^2 * sum(tp), n0 / s0^2 * sum(tn))
  r <- y - s
  v <- m^2 / (m - 1) * crossprod(r)
  vc <- v / m
  z <- stats::qnorm((1 + level) / 2)
  ci <- function(p, s) {
    c(est = p, lo = max(0, p - z * s), hi = min(1, p + z * s), sterr = s)
  }
  dimnames(vc) <- list(c("se", "sp"), c("se", "sp"))
  lr <- .dtlr(se, sp, vc, z, logit = FALSE)
  list(se = ci(se, sqrt(vc[1L, 1L])), sp = ci(sp, sqrt(vc[2L, 2L])),
       lrpos = se / (1 - sp), lrneg = (1 - se) / sp,
       lrposlo = lr[1L, 1L], lrposhi = lr[1L, 2L],
       lrneglo = lr[2L, 1L], lrneghi = lr[2L, 2L], m = m, vcov = vc)
}

#' Gauss-Hermite nodes and weights for weight exp(-x^2) (Golub-Welsch).
#' @noRd
.dtgh <- function(n) {
  if (n == 1L) {
    return(list(x = 0, w = sqrt(pi)))
  }
  b <- sqrt(seq_len(n - 1L) / 2)
  j <- matrix(0, n, n)
  j[cbind(1:(n - 1L), 2:n)] <- b
  j[cbind(2:n, 1:(n - 1L))] <- b
  e <- eigen(j, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = sqrt(pi) * e$vectors[1L, o]^2)
}

#' Log of one study's integrand at (a, b) and, with grad, its gradient and
#' Hessian.
#' @noRd
.dth <- function(u, k, p, si) {
  pa <- stats::plogis(p[1L] + u[1L])
  pb <- stats::plogis(p[2L] + u[2L])
  h <- stats::dbinom(k[1L], k[2L], pa, log = TRUE) +
    stats::dbinom(k[3L], k[4L], pb, log = TRUE) -
    0.5 * sum(u * (si %*% u))
  g <- c(k[1L] - k[2L] * pa, k[3L] - k[4L] * pb) - drop(si %*% u)
  hs <- -diag(c(k[2L] * pa * (1 - pa), k[4L] * pb * (1 - pb))) - si
  list(h = h, g = g, hs = hs)
}

#' Marginal log-likelihood by adaptive Gauss-Hermite quadrature; th =
#' (muA, muB, log sA, log sB, atanh rho).
#' @noRd
.dtll <- function(th, kk, gh) {
  sa <- exp(th[3L])
  sb <- exp(th[4L])
  r <- tanh(th[5L])
  sg <- matrix(c(sa^2, r * sa * sb, r * sa * sb, sb^2), 2L)
  si <- solve(sg)
  ldet <- log(sa^2 * sb^2 * (1 - r^2))
  zz <- as.matrix(expand.grid(gh$x, gh$x))
  ww <- as.vector(outer(gh$w, gh$w))
  tot <- 0
  for (i in seq_len(nrow(kk))) {
    k <- kk[i, ]
    u <- c(0, 0)
    for (it in 1:50) {
      e <- .dth(u, k, th, si)
      st <- solve(e$hs, e$g)
      u <- u - st
      if (max(abs(st)) < 1e-10) break
    }
    e <- .dth(u, k, th, si)
    l <- t(chol(solve(-e$hs)))
    nd <- t(u + sqrt(2) * l %*% t(zz))
    lh <- stats::dbinom(k[1L], k[2L], stats::plogis(th[1L] + nd[, 1L]),
                        log = TRUE) +
      stats::dbinom(k[3L], k[4L], stats::plogis(th[2L] + nd[, 2L]),
                    log = TRUE) -
      0.5 * rowSums((nd %*% si) * nd) + rowSums(zz^2)
    mx <- max(lh)
    tot <- tot + mx + log(sum(ww * exp(lh - mx))) + log(det(l)) +
      log(2) - log(2 * pi) - 0.5 * ldet
  }
  tot
}

#' The bivariate random-effects fit.
#' @noRd
.dtml <- function(tp, n1, tn, n0, level, nq) {
  kk <- cbind(tp, n1, tn, n0)
  gh <- .dtgh(nq)
  la <- stats::qlogis((tp + 0.5) / (n1 + 1))
  lb <- stats::qlogis((tn + 0.5) / (n0 + 1))
  st <- c(mean(la), mean(lb), 0.5 * log(max(stats::var(la), 0.01)),
          0.5 * log(max(stats::var(lb), 0.01)), 0)
  fn <- function(th) -.dtll(th, kk, gh)
  o <- stats::optim(st, fn, method = "BFGS",
                    control = list(reltol = 1e-12, maxit = 500L))
  th <- o$par
  hs <- tryCatch(stats::optimHess(th, fn), error = function(e) NULL)
  vc <- matrix(NA_real_, 2L, 2L)
  if (!is.null(hs)) {
    iv <- tryCatch(solve(hs), error = function(e) NULL)
    if (!is.null(iv) && all(is.finite(iv)) &&
          all(eigen(iv, symmetric = TRUE, only.values = TRUE)$values > 0)) {
      vc <- iv[1:2, 1:2]
    }
  }
  dimnames(vc) <- list(c("muA", "muB"), c("muA", "muB"))
  z <- stats::qnorm((1 + level) / 2)
  ci <- function(mu, s) {
    c(est = stats::plogis(mu), lo = stats::plogis(mu - z * s),
      hi = stats::plogis(mu + z * s), sterr = s)
  }
  se <- stats::plogis(th[1L])
  sp <- stats::plogis(th[2L])
  lr <- .dtlr(se, sp, vc, z, logit = TRUE)
  list(se = ci(th[1L], sqrt(vc[1L, 1L])), sp = ci(th[2L], sqrt(vc[2L, 2L])),
       lrpos = se / (1 - sp), lrneg = (1 - se) / sp,
       lrposlo = lr[1L, 1L], lrposhi = lr[1L, 2L],
       lrneglo = lr[2L, 1L], lrneghi = lr[2L, 2L], m = length(tp),
       coef = c(muA = th[1L], muB = th[2L], sA2 = exp(2 * th[3L]),
                sB2 = exp(2 * th[4L]), rho = tanh(th[5L])),
       vcov = vc, loglik = -o$value, conv = o$convergence == 0L)
}
