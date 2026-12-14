# How often the intervals of dtamet()'s likelihood ratios hold the true ratio,
# by simulation from the bivariate model with studies that differ: logit Se and
# Sp with standard deviation 0.4 and correlation -0.31, 40 to 120 cases and as
# many controls a study, medians 0.85 and 0.90. The figures stand in ?dtamet.
#   Rscript dev/dtcov.R            (about 20 minutes on 5 cores)
pkgload::load_all(".", quiet = TRUE)
one <- function(k, reps, meth, seed) {
  set.seed(seed)
  mu <- stats::qlogis(c(0.85, 0.9))
  ch <- chol(matrix(c(0.16, -0.05, -0.05, 0.16), 2L))
  r <- replicate(reps, {
    u <- matrix(stats::rnorm(2 * k), k) %*% ch
    n1 <- sample(40:120, k, TRUE)
    n0 <- sample(40:120, k, TRUE)
    tp <- stats::rbinom(k, n1, stats::plogis(mu[1L] + u[, 1L]))
    tn <- stats::rbinom(k, n0, stats::plogis(mu[2L] + u[, 2L]))
    z <- dtamet(tp, n1 - tp, tn, n0 - tn, method = meth, nq = 3)
    c(z$lrposlo <= 8.5 && 8.5 <= z$lrposhi,
      z$lrneglo <= 1 / 6 && 1 / 6 <= z$lrneghi)
  })
  c(colSums(t(r), na.rm = TRUE), sum(is.na(r[1L, ])), reps)
}
for (meth in c("np", "ml")) {
  for (k in c(5, 10)) {
    reps <- if (meth == "np") 400 else 60
    s <- Reduce(`+`, parallel::mclapply(101:105, function(q) {
      one(k, reps, meth, q)
    }, mc.cores = 5))
    cat(sprintf("%s, %d studies: LR+ %.3f, LR- %.3f of %d (no interval %d)\n",
                meth, k, s[1L] / (s[4L] - s[3L]), s[2L] / (s[4L] - s[3L]),
                s[4L], s[3L]))
  }
}
