#' Offending chosen under certainty and severity of sanction
#'
#' An offender picks the level of offending \eqn{x} from a menu to
#' maximise the benefit less the expected sanction,
#' \deqn{x^*(p) = \arg\max_x \{B(x) - p\, S(x)\},}{xopt(p) = argmax_x
#'   (B(x) - p S(x)),}
#' \eqn{B} = `ben`, \eqn{S} = `sanc` increasing in \eqn{x}, \eqn{p} the
#' certainty (Becker 1968). For any shape of the benefit (no concavity, no
#' smoothness) the chosen level never rises with the certainty `p`, and
#' never rises when the sanction schedule grows faster. Convexity makes the
#' response unique and smooth; it does not set its direction. Gives the
#' chosen level at
#' each certainty; of tied optima (within `1e-12`), the largest.
#'
#' @section Setting and notation:
#' Levels \eqn{x_1 < \dots < x_n}{x_1 < ... < x_n} with benefits
#' \eqn{B(x_k)}{B(x_k)} and sanctions \eqn{S(x_k)}{S(x_k)} (increasing);
#' certainties \eqn{p \ge 0}{p >= 0}.
#'
#' @section Algorithm:
#' For each \eqn{p}{p}, the net benefit at every level, its maximum, and
#' the largest level within \eqn{10^{-12}}{1e-12} of it. \eqn{O(n)}{O(n)}
#' per certainty; exact on the menu.
#'
#' @section Assumptions:
#' A risk-neutral offender who knows \eqn{p}{p} and \eqn{S}{S} and chooses
#' from a finite menu; perceived and actual certainty are the same. It is
#' the model's comparative static, not an estimate.
#'
#' @param x The levels of offending on the menu: finite numbers, no level
#'   twice (any order).
#' @param ben The benefit of each level: finite numbers.
#' @param sanc The sanction at each level: finite numbers, increasing with
#'   `x`.
#' @param p The certainties of sanction to evaluate: numbers from 0.
#' @return A data frame with one row per certainty: `p`, `xopt` (the level
#'   chosen) and `value` (its net benefit).
#' @references
#'   Becker, G. S. (1968). Crime and punishment: an economic approach.
#'   *Journal of Political Economy*, 76(2), 169-217.
#'   \doi{10.1086/259394}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- 0:10
#' detrsp(x, ben = 3 * sqrt(x) - (x %% 3 == 0), sanc = x^1.5,
#'        p = c(0.1, 0.3, 0.5, 1))
#' @export
detrsp <- function(x, ben, sanc, p) {
  .Call(C_clab_r_detrsp, x, ben, sanc, p)
}

#' Which deterrence effects a design identifies
#'
#' For the response \eqn{y = \beta_0 + \beta_1 p + \beta_2 s + \beta_3
#' c}{y = b0 + b1 p + b2 s + b3 c} to the certainty \eqn{p}, severity
#' \eqn{s} and celerity (delay) \eqn{c} of the sanction regimes observed,
#' a dimension that never varies has no identified coefficient, and the
#' coefficients are identified exactly when the design `(1, p, s, c)` has
#' full rank. Gives the rank and, for each dimension, whether its effect is
#' identified given the others (full rank, or the rank falls without it).
#' With `log = TRUE` the design is `(1, log p, log s, c)`: the expected
#' cost of an offence \eqn{p s e^{-\rho c}}{p s exp(-rho c)} has the log
#' \eqn{\log p + \log s - \rho c}{log p + log s - rho c}, linear on that
#' scale, so a response to the expected cost has \eqn{\beta_3 = -\rho
#' \beta_1}{b3 = -rho b1}, and \eqn{-\beta_3 / \beta_1}{-b3 / b1} is the
#' discount rate \eqn{\rho}{rho} the response implies. The rate is identified
#' only under that model of the response.
#'
#' @section Setting and notation:
#' Regimes \eqn{r = 1, \dots, n}{r = 1, ..., n} with \eqn{(p_r, s_r,
#' c_r)}{(p_r, s_r, c_r)} and, when given, responses \eqn{y_r}{y_r};
#' \eqn{X}{X} the \eqn{n \times 4}{n x 4} design.
#'
#' @section Algorithm:
#' The rank of \eqn{X}{X} column by column, a column whose
#' part not explained by those before it is below \eqn{10^{-7}}{1e-7} of
#' its norm adding nothing; each dimension's identification by the rank
#' with and without its column; with `y` and full rank, the least-squares
#' coefficients and \eqn{\hat\rho = -\hat\beta_3 / \hat\beta_1}{rho =
#' -b3 / b1}.
#'
#' @section Assumptions:
#' A linear response in the design's terms; identification here is
#' algebraic (rank), not statistical: collinear but not exactly so
#' dimensions are reported identified while their estimates are imprecise.
#'
#' @param p,s,c The certainty, severity and delay of each regime: finite
#'   numbers, one per regime (`p` and `s` positive with `log = TRUE`).
#' @param y `NULL`, or the response of each regime: finite numbers (the
#'   design must then have full rank). With `NULL`, the default, no
#'   coefficients are fitted (`coef` and `disc` are `NULL`).
#' @param log `TRUE` for the log design, `FALSE` for the plain one.
#'   Default `FALSE`.
#' @param rho `NULL`, or a discount rate at which to give the expected cost
#'   of each regime: one finite number. With `NULL`, the default, `cost` is
#'   `NULL`.
#' @return A list: `rank`; `ident` and `const`, for `certainty`,
#'   `severity` and `celerity`, whether the effect is identified and
#'   whether the dimension is constant; `coef`, `NULL` or the least-squares
#'   coefficients; `disc`, `NULL`, or the implied discount rate (`NA` but
#'   for the log design); `cost`, `NULL` or `p * s * exp(-rho * c)`.
#' @references
#'   Nagin, D. S. (2013). Deterrence in the twenty-first century. *Crime
#'   and Justice*, 42(1), 199-263.
#'   \doi{10.1086/670398}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # certainty varied at fixed severity and celerity
#' dtrid(p = c(0.1, 0.3, 0.5), s = c(2, 2, 2), c = c(30, 30, 30))
#' set.seed(2)
#' p <- runif(40, 0.1, 0.9)
#' s <- runif(40, 1, 10)
#' c <- runif(40, 0, 12)
#' y <- 2 - 0.8 * log(p) - 0.8 * log(s) + 0.08 * c + rnorm(40, sd = 0.1)
#' dtrid(p, s, c, y, log = TRUE)$disc
#' @export
dtrid <- function(p, s, c, y = NULL, log = FALSE, rho = NULL) {
  .Call(C_clab_r_dtrid, p, s, c, y, log, rho)
}

#' The criminal, citizen and inspector game
#'
#' Replicator dynamics of a rock-paper-scissors game of three strategies
#' (criminals, citizens, inspectors), each beating the next with stake
#' \eqn{a}:
#' \deqn{\dot x_i = a\, x_i (x_{i+1} - x_{i+2}),}{x_i' = a x_i (x_(i+1) -
#'   x_(i+2)),}
#' indices taken modulo 3. The centroid is the only
#' interior rest point and `x1 x2 x3` is conserved (Hofbauer and Sigmund
#' 1998), so the shares circle the centroid for ever and inspectors do not
#' settle crime at a lower level. The cycle (criminals beat citizens,
#' citizens beat inspectors, inspectors beat criminals) is the one that
#' emerges on a lattice in the spatial inspection game of Perc, Donnay and
#' Helbing (2013), reviewed by D'Orsogna and Perc (2015); there it arises
#' from the payoffs and the spatial structure, while here it is imposed
#' on a population without space. Integrated by fourth-order Runge-Kutta;
#' the drift of the invariant measures the integration error.
#'
#' @section Setting and notation:
#' Shares \eqn{x = (x_1, x_2, x_3)}{x = (x1, x2, x3)} on the simplex, stake
#' \eqn{a}{a}, step \eqn{\Delta t}{dt} = `dt`, `steps` steps; the invariant
#' \eqn{V(x) = x_1 x_2 x_3}{V(x) = x1 x2 x3}.
#'
#' @section Algorithm:
#' Classical fourth-order Runge-Kutta with fixed step \eqn{\Delta t}{dt};
#' `drift` reports how far \eqn{V}{V} moved, the measure of the integration
#' error. \eqn{O(\mathrm{steps})}{O(steps)}.
#'
#' @section Assumptions:
#' An infinite well-mixed population with deterministic replicator
#' dynamics; it illustrates the cycle and does not model any population.
#'
#' @param a The stake: one finite number, not 0.
#' @param x The starting shares: three numbers from 0 summing to 1.
#' @param steps The Runge-Kutta steps: one whole number from 0, at most
#'   1e7. Default `1000`.
#' @param dt The step size: one positive number. Default `0.01`.
#' @return A list: `traj`, the shares after each step (`steps + 1` rows);
#'   `inv`, the invariant `x1 x2 x3` along the path; `drift`, its largest
#'   departure from the start; `dvdt`, its exact derivative at the start
#'   (0); `field`, the vector field at the start; `fixed`, the centroid.
#' @references
#'   D'Orsogna, M. R. and Perc, M. (2015). Statistical physics of crime: a
#'   review. *Physics of Life Reviews*, 12, 1-21.
#'   \doi{10.1016/j.plrev.2014.11.001}
#'
#'   Hofbauer, J. and Sigmund, K. (1998). *Evolutionary Games and
#'   Population Dynamics*. Cambridge University Press.
#'   \doi{10.1017/CBO9781139173179}
#'
#'   Perc, M., Donnay, K. and Helbing, D. (2013). Understanding recurrent
#'   crime as system-immanent collective behavior. *PLoS ONE*, 8(10),
#'   e76063. \doi{10.1371/journal.pone.0076063}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- inspg(1, c(0.5, 0.3, 0.2), steps = 200)
#' g$drift
#' @export
inspg <- function(a, x, steps = 1000, dt = 0.01) {
  .Call(C_clab_r_inspg, a, x, steps, dt)
}

#' Phase diagram of the inspection game
#'
#' A well-mixed version of the inspection game of criminals, inspectors
#' and ordinary people (Perc, Donnay and Helbing 2013), here with
#' cooperators (C, the ordinary people), criminals (P) and inspectors
#' (O): against C, P, O, C earns (1, 0, 1), P earns (T, 0, T - 1) for the
#' temptation `T`, O earns `1 - g` whatever it meets for the inspection
#' cost `g`. The criminals' payoffs are the source's with the fine as the
#' unit (its relative temptation); the others are simplified: an ordinary
#' person loses 1, not `T`, to a criminal, and an inspector gets no reward
#' for meeting one. The source plays the game on a lattice, each player
#' imitating a neighbour by the Fermi rule, and its phases (cycles of
#' dominance, abrupt transitions) come from that spatial structure; the
#' steps here have no space, so the phases they map are not the
#' source's. Discrete replicator steps
#' \eqn{x_k \leftarrow x_k + \eta\, x_k (f_k - \bar f)}{x_k <- x_k + rate
#' x_k (f_k - fbar)}, \eqn{f_k} the payoff of strategy \eqn{k} against the
#' current shares, \eqn{\bar f = \sum_k x_k f_k}{fbar = sum x_k f_k} and
#' \eqn{\eta}{eta} = `rate` (negative shares set to 0, the shares
#' normalised) run from `x0` at each point of a grid of temptations and
#' costs; the final shares map the phases of the game, the criminals'
#' share standing for the crime rate.
#'
#' `model = "perc"` plays instead the spatial game of Perc, Donnay and
#' Helbing (2013) on a `size` by `size` square lattice with periodic
#' boundaries, each player meeting its four nearest neighbours. With
#' \eqn{N_O}, \eqn{N_C}, \eqn{N_I} the ordinary people, criminals and
#' inspectors among them, \eqn{\beta}{beta} the temptation `temp`,
#' \eqn{\alpha}{alpha}
#' the inspection cost `cost` and \eqn{\gamma}{gamma} the inspection incentive
#' `rew` (all relative to the fine), the payoffs are
#' \deqn{\pi_O = -\beta N_C, \quad \pi_I = \gamma N_C - 4 \alpha, \quad
#'   \pi_C = \beta N_O + (\beta - 1) N_I:}{pi_O = -beta N_C, pi_I = gamma N_C -
#' 4 alpha, pi_C = beta N_O + (beta - 1) N_I:}
#' an ordinary person loses \eqn{\beta}{beta} to each criminal met, a criminal
#' gains \eqn{\beta}{beta} from each ordinary person and \eqn{\beta - 1}{beta -
#' 1} (the
#' temptation less the fine, 1) from each inspector, and an inspector
#' pays the cost at each encounter and
#' is rewarded for each criminal met. The paper's equation 3 prints
#' \eqn{\pi_I = \gamma N_C - \alpha}{pi_I = gamma N_C - alpha}, the cost charged
#' once; its text
#' charges it at every encounter (\eqn{r - c} with a criminal, \eqn{-c}
#' otherwise), which sums to the form above, as equations 2 and 4 are
#' sums of its encounters. `pay = "each"` (the default) charges the cost
#' at each of the four encounters, the form that reproduces the paper's
#' Fig. 3; `pay = "once"` uses the equation as printed, which does not:
#' with temptation 0.4 and incentive 1 on a lattice of 100 the three
#' strategies keep cycling at costs 0.70, 0.85 and 0.95 (about 0.5
#' ordinary, 0.2 criminals, 0.3 inspectors), where the figure has
#' ordinary people extinct from 0.765 and criminals alone from 0.925.
#' Each site starts as ordinary, criminal or inspector
#' with the probabilities `x0` (C, P, O). A step is `size^2` updates in
#' random sequence: a random player \eqn{x} and a random neighbour
#' \eqn{y}; when their strategies differ, \eqn{y} takes \eqn{x}'s with
#' the Fermi probability
#' \deqn{q = 1 / (1 + \exp((\pi_y - \pi_x) / K)),}{q = 1 / (1 + exp((pi_y -
#' pi_x) / K)),}
#' \eqn{K} the `noise` (the paper's 0.5). Every uniform draw is the next
#' of [cunif()] at `seed`, one stream for the whole grid, so a run is the
#' same in every language. The result adds the shares after each step
#' and the final lattices.
#'
#' Use `"mixed"` for the phases of the well-mixed game (fast, a grid of
#' many cells), and `"perc"` for the paper's spatial game, whose cycles
#' of dominance and abrupt transitions exist only on the lattice. The
#' lattice is slow: `size^2` times `steps` updates per cell, and the
#' paper relaxes lattices of 200 to 1600 for up to 10^6 steps. Checked
#' against its Fig. 3 (temptation 0.4, incentive 1, size 100, 2000 steps,
#' the last 500 averaged): at cost 0.70 all three strategies coexist
#' (ordinary about 0.1); at 0.85 ordinary people are extinct and
#' criminals hold about 0.57 (the figure about 0.6); at 0.95 only
#' criminals are left (the figure's transition at 0.925). With temptation
#' 0.2 and incentive 0.5 cost 0.585 leaves only inspectors and 0.63 only
#' criminals, as in the figure; its first-order transition at 0.5625
#' falls lower on a lattice of 100 (0.55 already ends with inspectors).
#'
#' @section Setting and notation:
#' Strategies C, P, O (ordinary, criminal, inspector) with shares
#' \eqn{x_k}{x_k}; grid points \eqn{(T, g)}{(T, g)}; the symbols above.
#'
#' @section Algorithm:
#' Mean field: `steps` discrete replicator steps at each grid point.
#' Lattice: the random sequential updates above, every uniform from the
#' package's generator at `seed`, then the shares after the last step.
#' \eqn{O(\mathrm{steps}\, n_T n_g)}{O(steps nT ng)} or
#' \eqn{O(\mathrm{steps}\, L^2 n_T n_g)}{O(steps L^2 nT ng)}.
#'
#' @section Assumptions:
#' The payoffs above, relative to a fine of 1; the phases depend on the
#' update rule and the lattice, and the mean-field map has no spatial
#' structure. A simulation, not an estimate.
#'
#' @param temp,cost The temptations and inspection costs of the grid:
#'   finite numbers. Defaults 20 equally spaced values from 0.05 to 1.8
#'   (`temp`) and from 0.05 to 1.2 (`cost`).
#' @param steps The replicator steps (for `"perc"`, the lattice steps) at
#'   each point: one whole number from 0. Default `600`.
#' @param rate For `"mixed"`: the step size, one positive number. Default
#'   `0.05`.
#' @param x0 The starting shares of C, P and O: three numbers from 0 with a
#'   positive sum. Default `c(0.34, 0.33, 0.33)`.
#' @param model `"mixed"` (the default: the replicator steps) or `"perc"`
#'   (the lattice of Perc, Donnay and Helbing 2013).
#' @param rew For `"perc"`: the inspection incentive, the reward for a
#'   criminal met relative to the fine: one number from 0. Default `0.5`.
#' @param noise For `"perc"`: the noise \eqn{K} of the Fermi rule: one
#'   positive number. Default `0.5`.
#' @param size For `"perc"`: the side of the lattice: one whole number
#'   from 2 (the lattices and the shares over time of the grid at most
#'   1e8 values each). Default `200`.
#' @param seed For `"perc"`: `NULL` (drawn from R's generator, so
#'   [set.seed()] fixes it) or a whole number from 0 to 2147483647.
#' @param pay For `"perc"`: `"each"` (the default), the inspection cost
#'   paid at each of
#'   the four encounters (\eqn{\gamma N_C - 4 \alpha}{gamma N_C - 4 alpha}), or
#' `"once"`, the
#'   paper's equation 3 as printed (\eqn{\gamma N_C - \alpha}{gamma N_C -
#' alpha}).
#' @return A list: `crime`, `coop` and `insp`, the final shares of P, C and
#'   O (matrices, one row per temptation and one column per cost); `temp`
#'   and `cost`. For `"perc"` also `traj`, the shares after each step from
#'   the start (an array: step, `crime`/`coop`/`insp`, cell in the order of
#'   the matrices), `lattice`, the final lattices (an integer array: row,
#'   column, cell; 1 ordinary, 2 criminal, 3 inspector), and `seed`.
#' @references
#'   Perc, M., Donnay, K. and Helbing, D. (2013). Understanding recurrent
#'   crime as system-immanent collective behavior. *PLoS ONE*, 8(10),
#'   e76063. \doi{10.1371/journal.pone.0076063}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ph <- insphs(seq(0.1, 1.8, by = 0.3), seq(0.1, 1.1, by = 0.25),
#'              steps = 200)
#' round(ph$crime, 2)
#' # the spatial game: one cell, a small lattice
#' sp <- insphs(0.4, 0.85, steps = 100, model = "perc", rew = 1,
#'              size = 40, seed = 1)
#' tail(sp$traj[, , 1], 3)
#' try(insphs(0.4, 0.85, model = "perc", noise = 0))
#' @export
insphs <- function(temp = seq(0.05, 1.8, length.out = 20),
                   cost = seq(0.05, 1.2, length.out = 20), steps = 600,
                   rate = 0.05, x0 = c(0.34, 0.33, 0.33),
                   model = c("mixed", "perc"), rew = 0.5, noise = 0.5,
                   size = 200, seed = NULL, pay = c("each", "once")) {
  model <- .ckmarg("model", "insphs")
  if (model == "mixed") {
    return(.Call(C_clab_r_insphs, temp, cost, steps, rate, x0))
  }
  pay <- .ckmarg("pay", "insphs")
  .Call(C_clab_r_insperc, temp, cost, steps, x0, rew, noise, size,
        .xpseed(seed, "insphs"), as.integer(pay == "once"))
}

#' Collider bias of arrest data
#'
#' Two causes of arrest with prevalences `a` and `e`, independent in the
#' population, and a background cause of prevalence \eqn{b_g} (`bg`); a
#' person is arrested when any is present. Among arrestees the two causes
#' are no longer independent: with \eqn{c_{11} \propto a e}{c11 ~ a e},
#' \eqn{c_{10} \propto a (1 - e)}{c10 ~ a (1 - e)}, \eqn{c_{01} \propto
#' (1 - a) e}{c01 ~ (1 - a) e} and \eqn{c_{00} \propto (1 - a)(1 - e)
#' \, b_g}{c00 ~ (1 - a)(1 - e) bg}, their odds ratio
#' \eqn{c_{11} c_{00} / (c_{10} c_{01})}{c11 c00 / (c10 c01)} is exactly
#' \eqn{b_g}, below 1 whenever \eqn{b_g < 1}{bg < 1}, and the
#' negative association grows as arrests for other reasons become rare.
#' Studying arrestees alone manufactures it (Hernan and Robins, Fine Point 8.2).
#'
#' For the collider (Berkson) bias that selection on a common effect creates,
#' see Barocas, Hardt and Narayanan (2023, ch. 5).
#'
#' @section Setting and notation:
#' \eqn{a, e, b_g}{a, e, bg} as above; \eqn{c_{jk}}{c_jk} the share of
#' arrestees with cause one \eqn{j}{j} and cause two \eqn{k}{k}, normalised to
#' sum to 1.
#'
#' @section Algorithm:
#' Closed forms per pair of prevalences.
#'
#' @section Assumptions:
#' Independent causes in the population and arrest as the deterministic
#' OR of the causes; any arrest model in which the causes add to the
#' chance of arrest gives the same sign of association among arrestees.
#'
#' @param a,e The prevalences of the two causes: numbers strictly between 0
#'   and 1, one per scenario or one for all.
#' @param bg The prevalence of the background cause: numbers from 0 to 1,
#'   one per scenario or one for all.
#' @return A data frame with one row per scenario: `a`, `e`, `bg`, `or` the
#'   odds ratio among arrestees, `lor` its log, and the shares of arrestees
#'   with both causes (`c11`), `a` only (`c10`), `e` only (`c01`) and
#'   neither (`c00`).
#' @references
#'   Hernan, M. A. and Robins, J. M. (2020). *Causal Inference: What If*.
#'   Boca Raton: Chapman and Hall/CRC. <https://miguelhernan.org/whatifbook>
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' colarr(a = 0.3, e = 0.2, bg = c(0.5, 0.1, 0.01))
#' @export
colarr <- function(a, e, bg) {
  .Call(C_clab_r_colarr, a, e, bg)
}
