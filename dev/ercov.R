# How often the 0.95 intervals of smlci(), svypci() and pmeta() hold the truth.
# dev/FORENSICS.md gives the figures; dtamet()'s are from dev/dtcov.R.
#   Rscript dev/ercov.R            (about a minute)
pkgload::load_all(".", quiet = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

# a binomial proportion: exact, the sum of the probabilities of the counts whose
# interval holds p, over a grid of p
p <- seq(0.005, 0.995, by = 0.005)
for (n in c(10, 50)) {
  for (m in c("wilson", "cp", "jeffreys")) {
    ci <- lapply(0:n, function(x) smlci(x, n, method = m))
    lo <- vapply(ci, `[[`, 0, "lo")
    hi <- vapply(ci, `[[`, 0, "hi")
    cv <- vapply(p, function(q) {
      sum(stats::dbinom(0:n, n, q)[lo <= q & q <= hi])
    }, 0)
    say("smlci %s, n = %d: mean %.3f, least %.3f", m, n, mean(cv), min(cv))
  }
}

# a proportion from a cluster sample: 25 clusters of 8, correlated within
set.seed(11)
for (truth in c(0.03, 0.2)) {
  rho <- 0.1
  a <- truth * (1 - rho) / rho
  b <- (1 - truth) * (1 - rho) / rho
  z <- replicate(4000, {
    y <- stats::rbinom(25, 8, stats::rbeta(25, a, b)) / 8
    c(mean(y), stats::sd(y) / 5)
  })
  for (m in c("beta", "logit", "wald")) {
    hit <- apply(z, 2L, function(v) {
      if (v[2L] == 0) return(NA)
      r <- svypci(v[1L], v[2L], 200, df = 24, method = m)
      r$lo <= truth && truth <= r$hi
    })
    say("svypci %s, p = %.2f, 25 clusters of 8: %.3f (no events: %d of 4000)",
        m, truth, mean(hit, na.rm = TRUE), sum(is.na(hit)))
  }
}

# a pooled effect, with and without variation between studies
for (k in c(5, 20)) {
  se <- seq(0.05, 0.15, length.out = k)
  for (tau in c(0, 0.1)) {
    for (m in c("fixed", "dl")) {
      set.seed(12)
      hit <- replicate(4000, {
        r <- pmeta(stats::rnorm(k, 0.3, sqrt(se^2 + tau^2)), se, method = m)
        r$pool$lo <= 0.3 && 0.3 <= r$pool$hi
      })
      say("pmeta %s, %d studies, tau = %.1f: %.3f", m, k, tau, mean(hit))
    }
  }
}
