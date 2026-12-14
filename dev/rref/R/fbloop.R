#' Runaway feedback in predictive policing: the urn model
#'
#' Simulates the feedback loop of Ensign et al. (2018): patrols are sent to
#' regions in proportion to the incidents discovered so far, and incidents
#' are discovered only where patrols go. Without correction the patrol
#' shares drift away from the regions' true incident rates (and with
#' unequal rates run away to the highest); counting each discovery with the
#' inverse of the probability that the region was patrolled restores
#' shares proportional to the true rates.
#'
#' @section Setting, notation and model:
#' Regions \eqn{r = 1, \dots, R}{r = 1, ..., R} with discovery rates
#' \eqn{\lambda_r \in [0,
#' 1]}{lambda_r in [0, 1]} (`lambda`: the chance that a patrol in region
#' \eqn{r} discovers an incident on a day). The urn holds weights
#' \eqn{n_r(0)} (`prior`). On day \eqn{t = 1, \dots, T}{t = 1, ..., T} (`days`)
#' one patrol
#' goes to region \eqn{r} with probability \eqn{p_r(t) = n_r(t-1) / \sum_k
#' n_k(t-1)}{p_r(t) = n_r(t-1) / sum_k n_k(t-1)}; it discovers an incident
#' with probability \eqn{\lambda_r}{lambda_r}, and a discovery adds to the
#' patrolled region's weight
#' \deqn{n_r(t) = n_r(t-1) + \begin{cases} 1 & \text{fix = FALSE (the
#'   Polya urn)}, \\ 1 / p_r(t) & \text{fix = TRUE (inverse-probability
#'   weighting)}. \end{cases}}{n_r(t) = n_r(t-1) + 1 (fix = FALSE), or
#'   n_r(t-1) + 1 / p_r(t) (fix = TRUE).}
#' The expected daily addition to region \eqn{r} is \eqn{p_r \lambda_r}{p_r
#' lambda_r} without the fix and \eqn{\lambda_r}{lambda_r} with it, so with
#' the fix the shares \eqn{p_r(t)} tend to \eqn{\lambda_r / \sum_k
#' \lambda_k}{lambda_r / sum_k lambda_k} (`target`); without it, with equal
#' rates the shares converge to a random limit (that of a Pólya urn) and
#' with unequal rates the region of highest rate takes all the patrols
#' (Ensign et al. 2018).
#'
#' @section Output and Monte Carlo error:
#' `nrep` independent runs. `share` gives, for each day and region, the
#' mean of \eqn{p_r(t+1)}{p_r(t+1)} (the share after day \eqn{t}) over the
#' runs and its `level` percentile band over the runs (the spread of the
#' process, not a confidence interval); `tab` gives the final shares'
#' mean, standard deviation and band; the Monte Carlo standard error of a
#' mean is its sd over \eqn{\sqrt{}}{sqrt(}`nrep`).
#'
#' @section Algorithm:
#' Two uniforms per run and day from R's generator: \eqn{O(T \cdot
#' \mathrm{nrep} \cdot R)}{O(days nrep R)} time, \eqn{O(\mathrm{nrep} \cdot
#' R)}{O(nrep R)} memory beyond the output.
#'
#' @section Assumptions:
#' The conclusions hold under the model: one patrol a day, discoveries
#' only where the patrol goes, a constant chance \eqn{\lambda_r}{lambda_r}
#' of discovery, days independent given the urn. The simulation is exact
#' for that model; the limits quoted above are long-run properties of it,
#' approached slowly (the shares at `days` are what is reported).
#'
#' @section What is not done:
#' The model has one patrol a day and no incidents reported by the public
#' (Ensign et al. also treat reported incidents); its corrected update here
#' is the inverse-probability weight, the form of their correction that
#' keeps every discovery (they also describe keeping a discovery with a
#' probability instead; its long-run shares are the same). It is a model
#' of the mechanism, not an estimate for a real city.
#'
#' @param lambda The discovery rates of the regions: at least two numbers
#'   from 0 to 1, at least one above 0, named or not.
#' @param days The days simulated: a whole number from 1. Default `365`.
#' @param prior The initial urn weights: one positive number or one per
#'   region. Default `1`.
#' @param fix `TRUE` for the inverse-probability update. Default `FALSE`.
#' @param nrep The runs: a whole number from 1. Default `100`.
#' @param seed `NULL` to use R's generator as it stands, or one whole number
#'   (the caller's stream is restored).
#' @param level The coverage of the bands. Default `0.9`.
#' @return An object of class `fbloop`, a list: `share`, a data frame with
#'   one row per day and region (`day`, `region`, `mean`, `lo`, `hi`);
#'   `tab`, one row per region: `region`, `lambda`, `target`, `mean`, `sd`,
#'   `lo`, `hi` of the final share; `final`, the final shares (runs by
#'   regions); `fix`, `days`, `nrep`.
#' @references Ensign, D., Friedler, S. A., Neville, S., Scheidegger, C. and
#'   Venkatasubramanian, S. (2018). Runaway feedback loops in predictive
#'   policing. *Proceedings of the 1st Conference on Fairness,
#'   Accountability and Transparency*, PMLR 81, 160-171.
#'
#'   Lum, K. and Isaac, W. (2016). To predict and serve? *Significance*,
#'   13(5), 14-19. \doi{10.1111/j.1740-9713.2016.00960.x}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [fairsim()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' a <- fbloop(c(north = 0.1, south = 0.1), days = 200, nrep = 50, seed = 1)
#' b <- fbloop(c(north = 0.1, south = 0.1), days = 200, nrep = 50, seed = 1,
#'             fix = TRUE)
#' rbind(urn = a$tab$sd, fixed = b$tab$sd)
#' @export
fbloop <- function(lambda, days = 365, prior = 1, fix = FALSE, nrep = 100,
                   seed = NULL, level = 0.9) {
  fn <- "fbloop"
  lam <- .cknum(lambda, "lambda", fn, scalar = FALSE, min = 0, max = 1)
  R <- length(lam)
  if (R < 2L) .ckstop(fn, "`lambda` must have at least two regions")
  nm <- names(lambda)
  if (is.null(nm)) nm <- paste0("r", seq_len(R))
  days <- .cknum(days, "days", fn, min = 1, max = 1e7, whole = TRUE)
  nrep <- .cknum(nrep, "nrep", fn, min = 1, max = 1e7, whole = TRUE)
  prior <- .cknum(prior, "prior", fn, scalar = FALSE, positive = TRUE)
  if (!length(prior) %in% c(1L, R)) {
    .ckstop(fn, "`prior` must be one number or one per region")
  }
  fix <- .ckflag(fix, "fix", fn)
  if (days * nrep * R > 5e7) {
    .ckstop(fn, "`days` x `nrep` x regions must be at most 5e7 (the paths)")
  }
  level <- .fmlev(level, fn)
  if (!any(lam > 0)) .ckstop(fn, "`lambda` must have a rate above 0")
  s <- .fmseed(seed, fn, .fbrun(lam, days, rep(prior, length.out = R), fix,
                                nrep))
  a <- (1 - level) / 2
  q <- function(x, p) stats::quantile(x, p, names = FALSE, type = 7)
  share <- data.frame(
    day = rep(seq_len(days), R), region = rep(nm, each = days),
    mean = as.vector(apply(s$path, c(1L, 3L), mean)),
    lo = as.vector(apply(s$path, c(1L, 3L), q, a)),
    hi = as.vector(apply(s$path, c(1L, 3L), q, 1 - a))
  )
  f <- s$path[days, , , drop = TRUE]
  f <- matrix(f, nrep, R, dimnames = list(NULL, nm))
  tab <- data.frame(region = nm, lambda = lam, target = lam / sum(lam),
                    mean = colMeans(f), sd = apply(f, 2L, stats::sd),
                    lo = apply(f, 2L, q, a), hi = apply(f, 2L, q, 1 - a),
                    row.names = NULL)
  structure(list(share = share, tab = tab, final = f, fix = fix,
                 days = days, nrep = nrep), class = "fbloop")
}

#' @export
print.fbloop <- function(x, digits = 4, ...) {
  cat(sprintf("fbloop: %d runs of %d days, %s update\n", x$nrep, x$days,
              if (x$fix) "inverse-probability" else "urn"))
  print(x$tab, digits = digits, row.names = FALSE)
  invisible(x)
}

#' The runs: path\[day, run, region\] the shares after each day.
#' @noRd
.fbrun <- function(lam, days, prior, fix, nrep) {
  R <- length(lam)
  N <- matrix(prior, nrep, R, byrow = TRUE)
  path <- array(0, c(days, nrep, R))
  rows <- seq_len(nrep)
  for (t in seq_len(days)) {
    tot <- rowSums(N)
    P <- N / tot
    u <- stats::runif(nrep)
    v <- stats::runif(nrep)
    cp <- P %*% upper.tri(diag(R), diag = TRUE)
    r <- pmin(1L + rowSums(u >= cp), R)
    hit <- v < lam[r]
    add <- if (fix) 1 / P[cbind(rows, r)] else rep(1, nrep)
    k <- cbind(rows[hit], r[hit])
    N[k] <- N[k] + add[hit]
    path[t, , ] <- N / rowSums(N)
  }
  list(path = path)
}
