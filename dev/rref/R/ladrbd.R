#' The Ladder leaderboard
#'
#' Releases a submission's holdout loss only when it beats the best loss
#' released so far by more than a margin, rounded to that margin, and
#' otherwise releases the previous best again (Blum and Hardt 2015): the
#' mechanism that keeps a leaderboard, or a team comparing many versions
#' of a risk tool on one holdout set, from overfitting the holdout.
#'
#' @section Mechanism:
#' Losses \eqn{L_1, \dots, L_T}{L_1, ..., L_T} of the submissions in order
#' (`loss`, each
#' computed on the same holdout set) and a margin \eqn{\eta > 0}{eta > 0}
#' (`eta`). With \eqn{R_0 = \infty}{R_0 = Inf} and \eqn{[x]_\eta = \eta\,
#' \mathrm{round}(x / \eta)}{[x]_eta = eta round(x / eta)},
#' \deqn{R_t = \begin{cases} [L_t]_\eta & L_t < R_{t-1} - \eta, \\
#'   R_{t-1} & \text{otherwise,} \end{cases}}{R_t = [L_t]_eta if L_t <
#'   R_{t-1} - eta, R_{t-1} otherwise,}
#' and \eqn{R_t} is released after submission \eqn{t} (`released`; `new`
#' is `TRUE` when it changed). The first submission is always released
#' (rounded). Blum and Hardt (2015) show that the released values track
#' the best true loss among the submissions with an error that grows only
#' slowly with the number of adaptive submissions.
#'
#' @section What is not done:
#' The parameter-free variant of Blum and Hardt (which sets the margin by a
#' paired test on the per-case losses) is not implemented. `round()` is
#' R's (an exact half goes to the even multiple).
#'
#' @section Algorithm:
#' One pass over the submissions, the recursion above.
#'
#' @section Assumptions:
#' The guarantee of Blum and Hardt assumes a holdout set drawn
#' independently of the submissions and losses bounded in \eqn{[0,
#' 1]}{[0, 1]}; the mechanism itself needs neither.
#'
#' @param loss The submissions' holdout losses, in order: finite numbers.
#' @param eta The margin: one positive number. Default `0.01`.
#' @return An object of class `ladrbd`, a list: `tab`, a data frame with
#'   one row per submission (`t`, `loss`, `released`, `new`); `best`, the
#'   last released value; `eta`.
#' @references Blum, A. and Hardt, M. (2015). The Ladder: a reliable
#'   leaderboard for machine learning competitions. *Proceedings of the
#'   32nd International Conference on Machine Learning*, PMLR 37, 1006-1014.
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press.
#' @seealso [ldasrc()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ladrbd(c(0.30, 0.29, 0.295, 0.25, 0.249, 0.20), eta = 0.01)
#' @export
ladrbd <- function(loss, eta = 0.01) {
  fn <- "ladrbd"
  loss <- .cknum(loss, "loss", fn, scalar = FALSE)
  eta <- .cknum(eta, "eta", fn, positive = TRUE)
  rel <- numeric(length(loss))
  best <- Inf
  for (t in seq_along(loss)) {
    if (loss[t] < best - eta) best <- eta * round(loss[t] / eta)
    rel[t] <- best
  }
  new <- c(TRUE, rel[-1L] != rel[-length(rel)])
  structure(list(tab = data.frame(t = seq_along(loss), loss = loss,
                                  released = rel, new = new),
                 best = rel[length(rel)], eta = eta), class = "ladrbd")
}

#' @export
print.ladrbd <- function(x, digits = 4, ...) {
  cat(sprintf("ladrbd: %d submissions, eta %s, best released %s\n",
              nrow(x$tab), format(x$eta), format(x$best, digits = digits)))
  print(x$tab, digits = digits, row.names = FALSE)
  invisible(x)
}
