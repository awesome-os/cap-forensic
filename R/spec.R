#' Fairness metrics of a binary risk tool by group
#'
#' The confusion matrix of a risk score cut at `cut` within each group, and
#' the usual rates computed from it: accuracy, sensitivity (true positive
#' rate), specificity, false positive and false negative rates, positive and
#' negative predictive values, the share and number predicted positive and
#' the Matthews correlation, each with its ratio to the base group and, for
#' the first eight, a Wilson score interval (Wilson 1927). A case is
#' predicted positive when its score exceeds its group's `cut`. No single metric
#' defines fairness, and when base rates differ between groups the error
#' rates and the predictive values cannot all be equal at once
#' (Chouldechova 2017); the table shows which differ, not which should not.
#'
#' In group \eqn{g}, with \eqn{TP}, \eqn{FP}, \eqn{TN}, \eqn{FN} the counts
#' of true and false positives and negatives and \eqn{n} the group's size,
#' \deqn{\begin{aligned} acc &= \frac{TP + TN}{n}, \\ tpr &= \frac{TP}{TP +
#'   FN}, \\ tnr &= \frac{TN}{TN + FP}, \\ ppv &= \frac{TP}{TP + FP}, \\ npv &=
#'   \frac{TN}{TN + FN}, \end{aligned}}{acc = (TP + TN) / n, tpr = TP / (TP +
#'   FN),
#'   tnr = TN / (TN + FP), ppv = TP / (TP + FP), npv = TN / (TN + FN),}
#' \eqn{fpr = 1 - tnr}, \eqn{fnr = 1 - tpr}, \eqn{ppos = (TP + FP) / n},
#' \eqn{npos = TP + FP} and
#' \deqn{mcc = \frac{TP \cdot TN - FP \cdot FN}{\sqrt{(TP + FP)(TP + FN)
#'   (TN + FP)(TN + FN)}}.}{mcc = (TP TN - FP FN) / sqrt((TP + FP)(TP + FN)
#'   (TN + FP)(TN + FN)).}
#' Each of the first eight is a proportion \eqn{x / m}; its Wilson interval
#' is the set of \eqn{p} with \eqn{(x - m p)^2 \le z^2 m p (1 - p)}{(x - m p)^2
#' <= z^2 m p (1 - p)}, that
#' is \eqn{c \pm h}{c +/- h} with \eqn{c = (x + z^2/2) / (m + z^2)} and
#' \eqn{h = \frac{z}{m + z^2} \sqrt{x (m - x) / m + z^2 / 4}}{h = z / (m +
#' z^2) sqrt(x (m - x) / m + z^2 / 4)}, \eqn{z} the normal quantile of
#' \eqn{(1 + conf) / 2}. The ratios are plain divisions by the base group's
#' value (`Inf` or `NaN` when that value is 0). The rates describe the
#' tool on these cases; they say nothing about any one person scored.
#'
#' The column `fnfp` is \eqn{FN / FP}, the false negatives per false
#' positive: the cost ratio row of the tables of Berk (2019, sec. 7.3), and
#' the quantity whose equality across groups Berk et al. (2021) call
#' treatment equality. It is an IEEE division: `Inf` when there are false
#' negatives and no false positive, `NaN` when there are neither.
#'
#' A cut per group (`cut` with one value for each group, in the order of
#' the groups) gives group \eqn{g} the rule \eqn{s_i > c_g}{s_i > c_g}:
#' the device by which Berk (2019, sec. 7.3) trades the rates of one group
#' against another's. Every count, rate and interval is then that of
#' group \eqn{g} under its own cut.
#'
#' @details
#' \strong{Notation.} Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' score \eqn{s_i}, outcome \eqn{y_i \in \{0, 1\}}{y_i in {0, 1}} and group
#' \eqn{g_i \in \{1, \dots, G\}}{g_i in {1, ..., G}}; \eqn{c_g} the cut of
#' group \eqn{g}; the prediction is \eqn{\hat y_i = 1\{s_i >
#' c_{g_i}\}}{yhat_i = 1{s_i > c_(g_i)}} (a score equal to the cut is
#' negative). \eqn{TP = \sum_{i \in g} \hat y_i y_i}{TP = sum over g of
#' yhat_i y_i}, \eqn{FP = \sum_{i \in g} \hat y_i (1 - y_i)}{FP = sum
#' yhat_i (1 - y_i)}, and so on, within the group \eqn{g}.
#'
#' \strong{Algorithm.} One pass counts the four cells of each group; the
#' rates, the Wilson ends (closed form, no iteration) of acc, tpr, tnr,
#' fpr (\eqn{FP / (FP + TN)}), fnr (\eqn{FN / (FN + TP)}), ppv, npv and
#' ppos, and the ratios follow from the counts. The bootstrap is that of
#' the section below.
#'
#' \strong{Assumptions.} The Wilson intervals treat the cases of a group
#' as independent draws with the group's rates (binomial sampling of a
#' fixed number of cases); they are pointwise, with no adjustment for the
#' many metrics and groups compared. No interval is given for the ratios
#' except by the bootstrap.
#'
#' @section Bootstrap:
#' With `nboot` \eqn{= B > 0}{= B > 0}, each replicate redraws the
#' \eqn{n_g} cases of each group \eqn{g} with replacement, the group sizes
#' held (a stratified bootstrap; since a case enters only through its
#' cell, this is a multinomial draw of the four counts of each group at
#' their observed shares), and recomputes the eleven metrics and their
#' ratios to the base group. `blo`, `bhi` (metrics) and `rlo`, `rhi`
#' (ratios) are the percentile ends, R's quantile of type 7 at
#' \eqn{(1 - conf) / 2} and \eqn{(1 + conf) / 2} over the replicates in
#' which the value is defined (a replicate with an empty denominator is
#' left out; `NaN` when none is defined; an infinite value is kept, so an
#' end can be `Inf`); the base group's own ratios, 1 in every replicate,
#' get `NaN`. These are percentile intervals (Efron and Tibshirani 1993,
#' ch. 13): no bias correction, and with few cases in a cell they can be
#' far from their nominal coverage; the Wilson intervals of the first
#' eight metrics in `lo` and `hi` do not change.
#'
#' Errors: `score` not finite, `y` not 0 or 1, missing or mismatched
#' `grp`, `cut` neither one number nor one per group, an unknown `base`,
#' `conf` outside (0, 1), `nboot` not a whole number from 0.
#'
#' Berk (2019, sec. 5.4) calls the rates given the outcome (`tpr`, `tnr`, `fpr`,
#' `fnr`) classification error and those given the prediction (`ppv`, `npv`)
#' forecasting accuracy; in sec. 6.4 he reads fairness as their equality across
#' groups (classification error equality, forecasting accuracy equality) and
#' that of `ppos` (forecasting equality).
#'
#' Berk and Hyatt (2015, sec. III) argue that at sentencing a judge needs the
#' rates given the forecast (`ppv`, `npv`), not only those given the outcome.
#'
#' At the cut, `met` holds the three criteria of Barocas, Hardt and Narayanan
#' (2023, ch. 3) for the decision: independence through `ppos`, separation
#' through `tpr` and `fpr`, and sufficiency through `ppv` and `npv`.
#'
#' @param score Risk scores: finite numbers, one per case.
#' @param y Outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.
#' @param grp Group labels: numbers, text or a factor, one per case, no
#'   missing values. Groups are ordered as the factor's levels, or sorted.
#' @param cut The cut: one number, or one number per group in the order of
#'   the groups (default 0.5).
#' @param base The group the ratios are taken against: its label, or its
#'   position from 1 (default 1).
#' @param conf The confidence level of the intervals, strictly between 0
#'   and 1 (default 0.95).
#' @param nboot The bootstrap replicates: a whole number from 0 (none).
#'   Default 0.
#' @param seed `NULL` to draw the seed of the bootstrap from R's generator,
#'   so that [set.seed()] fixes it, or one whole number from 0.
#' @return A list of data frames, one row per group with its label in
#'   `group`: `cnt` (`tp`, `fp`, `tn`, `fn`, `n`), `met` (`acc`, `tpr`,
#'   `tnr`, `fpr`, `fnr`, `ppv`, `npv`, `ppos`, `npos`, `mcc`, `fnfp`;
#'   `NaN` where a rate has an empty denominator), `rat` (each metric over
#'   the base group's), `lo` and `hi` (the Wilson ends of the first eight
#'   metrics); with `nboot > 0` also `blo`, `bhi`, `rlo` and `rhi`, the
#'   bootstrap ends of the metrics and of the ratios.
#' @references Wilson, E. B. (1927). Probable inference, the law of
#'   succession, and statistical inference. *Journal of the American
#'   Statistical Association*, 22(158), 209-212.
#'   \doi{10.1080/01621459.1927.10502953}
#'
#'   Chouldechova, A. (2017). Fair prediction with disparate impact: a study
#'   of bias in recidivism prediction instruments. *Big Data*, 5(2),
#'   153-163. \doi{10.1089/big.2016.0047}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Berk, R., Heidari, H., Jabbari, S., Kearns, M. and Roth, A. (2021).
#'   Fairness in criminal justice risk assessments: the state of the art.
#'   *Sociological Methods & Research*, 50(1), 3-44.
#'   \doi{10.1177/0049124118782533}
#'
#'   Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
#'   Bootstrap*. New York: Chapman and Hall.
#'   \doi{10.1007/978-1-4899-4541-9}
#'
#'   Berk, R. A. and Hyatt, J. M. (2015). Machine learning forecasts of risk to
#'   inform sentencing decisions. *Federal Sentencing Reporter*, 27(4), 222-228.
#'   \doi{10.1525/fsr.2015.27.4.222}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
#'   Learning: Limitations and Opportunities*. MIT Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' g <- rep(c("a", "b"), each = 100)
#' y <- rbinom(200, 1, ifelse(g == "a", 0.3, 0.5))
#' s <- plogis(rnorm(200, ifelse(y == 1, 0.8, -0.8)))
#' fair(s, y, g)$met
#' # a cut per group, and bootstrap ends of the ratios
#' r <- fair(s, y, g, cut = c(0.5, 0.6), nboot = 199, seed = 1)
#' r$rat[, c("group", "fpr", "fnfp")]
#' r$rlo[, c("group", "fpr", "fnfp")]
#' @export
fair <- function(score, y, grp, cut = 0.5, base = 1, conf = 0.95,
                 nboot = 0, seed = NULL) {
  .Call(C_clab_r_fair, score, y, grp, cut, base, conf, nboot, seed)
}

#' Two-level model for multivariate trace evidence
#'
#' `tlvc()` estimates the background of the two-level normal model of
#' Aitken and Lucy (2004) from a reference collection, `x_ij = theta_i +
#' e_ij`, items `theta_i ~ N(mu, C)` and measurements within an item
#' `e_ij ~ N(0, U)`: the overall mean, the pooled within-item covariance
#' and the ANOVA between-item covariance (unbiased for any pattern of
#' replication). `tlvlr()` gives the likelihood ratio of same source against
#' different sources for two items (a control and a recovered fragment, say)
#' from their mean vectors, computed in logarithms from Cholesky factors so
#' that atypical or distant items give a finite value.
#'
#' With \eqn{m} items, \eqn{n_i} measurements of item \eqn{i},
#' \eqn{n = \sum_i n_i}{n = sum_i n_i}, item means \eqn{\bar x_i}{xbar_i} and
#' overall mean
#' \eqn{\mu = \bar x}{mu = xbar}, the background is
#' \deqn{U = \frac{1}{n - m} \sum_i \sum_j (x_{ij} - \bar x_i)(x_{ij} -
#'   \bar x_i)', \quad C = \frac{S_B - (m - 1) U}{n - \sum_i n_i^2 / n},}{U
#'   = sum_ij (x_ij - xbar_i)(x_ij - xbar_i)' / (n - m), C = (S_B - (m - 1)
#'   U) / (n - sum_i n_i^2 / n),}
#' with \eqn{S_B = \sum_i n_i (\bar x_i - \mu)(\bar x_i - \mu)'}{S_B = sum_i n_i
#' (xbar_i - mu)(xbar_i - mu)'}. For item
#' means \eqn{a}, \eqn{b} from \eqn{n_a}, \eqn{n_b} replicates,
#' \eqn{n_t = n_a + n_b} and \eqn{w = (n_a a + n_b b) / n_t}, write
#' \eqn{Q(r, M) = r' M^{-1} r + \log\det M}{Q(r, M) = r' M^-1 r + log det M}.
#' Then
#' \deqn{\begin{aligned} \log LR = \tfrac{1}{2} [ &Q(a - \mu, U / n_a + C) +
#'   Q(b - \mu, U / n_b + C) \\ &- Q(a - b, U / n_a + U / n_b) - Q(w - \mu,
#'   U / n_t + C)], \end{aligned}}{log LR
#'   = (Q(a - mu, U / na + C) + Q(b - mu, U / nb + C) - Q(a - b, U / na + U /
#'   nb) - Q(w - mu, U / nt + C)) / 2,}
#' the normal form of Aitken and Lucy (2004). A positive value supports the
#' same source, a negative one different sources; its size depends on the
#' background collection as much as on the two items, so the value is
#' evidence to weigh, not a decision on identity.
#'
#' \strong{Notation.} Items \eqn{i = 1, \dots, m}{i = 1, ..., m} of the
#' reference collection, replicates \eqn{j = 1, \dots, n_i}{j = 1, ...,
#' n_i}, \eqn{x_{ij} \in \mathbb{R}^r}{x_ij in R^r} the \eqn{r} variables
#' (columns of `x`); \eqn{\theta_i}{theta_i} the item's true mean,
#' \eqn{\mu}{mu}, \eqn{U} and \eqn{C} as above; \eqn{a}, \eqn{b} the two
#' compared means.
#'
#' \strong{Algorithm.} `tlvc()` is closed form (one pass for the item
#' means, one for the cross products). `tlvlr()` factors each of the four
#' matrices by Cholesky, \eqn{M = L L^\top}{M = L L'}, and evaluates
#' \eqn{Q(r, M) = \lVert L^{-1} r \rVert^2 + 2 \sum_k \log L_{kk}}{Q(r, M)
#' = ||L^-1 r||^2 + 2 sum_k log L_kk} by a triangular solve; `log10` is
#' `ln` \eqn{/ \log 10}{/ log(10)}.
#'
#' \strong{Assumptions.} Measurements normal within an item with a
#' covariance \eqn{U} common to all items, item means normal across items
#' (Aitken and Lucy's normal between-item model; their kernel version is
#' not implemented), and the two compared items measured on the same
#' instrument as the collection. The ANOVA \eqn{C} can fail to be
#' positive definite in small collections; `tlvlr()` then refuses.
#'
#' Errors: fewer than 2 items, no more observations than items, an item
#' without a measurement, non-finite values, `bg` not from `tlvc()`, and in
#' `tlvlr()` a covariance matrix that is not positive definite.
#'
#' The two-level model is the common-source model of Neumann, Hendricks and
#' Ausdemore (2020, ch. 13, secs. 13.3.1 and 13.3.3, eq. 13.1), there
#' univariate, and close in form to the two-covariance model of Morrison et al.
#' (2020, ch. 20, sec. 20.5.3).
#'
#' @param x The reference measurements: a numeric matrix, one row per
#'   observation and one column per variable.
#' @param item The item of each row: labels, every item at least once, some
#'   item more than once.
#' @param xa,xb The mean vectors of the two items compared: one number per
#'   variable.
#' @param na,nb Their numbers of replicates: positive.
#' @param bg The background, as `tlvc()` returns it.
#' @return `tlvc()`: a list of `mu` (the mean), `u` and `c` (the within- and
#'   between-item covariance matrices; `c` need not be positive definite,
#'   which `tlvlr()` then refuses). `tlvlr()`: a named vector, `ln` and
#'   `log10`, the natural and base-10 logarithms of the ratio.
#' @references Aitken, C. G. G. and Lucy, D. (2004). Evaluation of trace
#'   evidence in the form of multivariate data. *Journal of the Royal
#'   Statistical Society, Series C*, 53(1), 109-122.
#'   \doi{10.1046/j.0035-9254.2003.05271.x}
#'
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
#'   for conclusions in fingerprint examinations. In Banks, D., Kafadar, K.,
#'   Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
#'   chapter 13. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-13}
#'
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice comparison. In
#'   the same handbook, chapter 20. \doi{10.1201/9780367527709-20}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' th <- matrix(rnorm(20, 10, 2), 10, 2)
#' x <- th[rep(1:10, each = 3), ] + matrix(rnorm(60, 0, 0.2), 30, 2)
#' bg <- tlvc(x, rep(1:10, each = 3))
#' tlvlr(th[1, ], th[1, ] + 0.05, 3, 3, bg)
#' tlvlr(th[1, ], th[2, ], 3, 3, bg)
#' @export
tlvc <- function(x, item) {
  .Call(C_clab_r_tlvc, x, item)
}

#' @rdname tlvc
#' @export
tlvlr <- function(xa, xb, na, nb, bg) {
  .Call(C_clab_r_tlvlr, xa, xb, na, nb, bg)
}

#' Aoristic weights
#'
#' Spreads each event known only to have happened in an interval `[from,
#' to)` with uniform density over that interval and counts each instant in
#' the bin of its local clock time (Ratcliffe 2002): with the defaults, the
#' 168 hours of the week from Sunday 00:00. A change of clock (daylight
#' saving) moves the remaining time to the right hours: skipped hours get
#' nothing and a repeated hour gets both. Missing values follow stated
#' rules: an event with no `from` is left out; with no `to`, a reversed
#' interval or one shorter than `lo` seconds, its whole weight goes to the
#' start's bin; one of at least `hi` seconds is spread evenly over all bins.
#'
#' An event \eqn{i} with interval \eqn{[f_i, e_i)}, of a length from `lo`
#' to below `hi` seconds, gives bin \eqn{b} the weight
#' \deqn{w_{ib} = \frac{|[f_i, e_i) \cap B_b|}{e_i - f_i},}{w_ib = |[f_i,
#'   e_i) and B_b| / (e_i - f_i),}
#' \eqn{B_b} the instants whose local clock time falls in bin \eqn{b} of
#' any period and \eqn{|\cdot|}{|.|} a length of time; `tot` is
#' \eqn{\sum_i w_{ib}}{sum_i w_ib} (Ratcliffe 2002).
#'
#' @details
#' \strong{Notation.} Events \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' interval \eqn{[f_i, e_i)} in seconds UTC; bins \eqn{b = 1, \dots,
#' n_b}{b = 1, ..., nb} of width \eqn{\Delta}{bw} (`bw`), period
#' \eqn{P = n_b \Delta}{P = nb bw}; \eqn{o(t)} the clock offset in force
#' at \eqn{t} (`off` before `tt[1]`, then `toff`). The local clock time
#' \eqn{c(t) = t + o(t)} falls in bin \eqn{b(t) = \lfloor ((c(t) -
#' \mathrm{origin}) \bmod P) / \Delta \rfloor + 1}{b(t) = floor(((c(t) -
#' origin) mod P) / bw) + 1}.
#'
#' \strong{Algorithm.} Exact, no sampling of instants: the interval is cut
#' at the offset changes inside it; each piece is a translate of clock
#' time and its mass \eqn{1 / (e_i - f_i)} per second is laid bin by bin
#' from the bin of its start (whole periods first, each adding
#' \eqn{\Delta / (e_i - f_i)}{bw / (e_i - f_i)} to every bin). The rules
#' for a missing `to`, a reversed interval and one of length 0 or below
#' `lo` put weight 1 in the bin of \eqn{b(f_i)}; one of at least `hi`
#' gives \eqn{1 / n_b}{1 / nb} to every bin.
#'
#' \strong{Assumptions.} Every instant of the interval is equally likely
#' to be the time of the event (Ratcliffe's uniform assumption); a
#' different within-interval distribution (more burglaries by day, say)
#' is not modelled. The offsets and their change times must be those of
#' the place's clock; they are not looked up.
#'
#' @param from,to The start and end of each event's interval: date-times
#'   (POSIXct) or seconds since 1970-01-01 UTC; `NA` allowed as above, not
#'   infinite values.
#' @param bw The bin width in seconds, positive (default 3600).
#' @param nb The number of bins in a period: one whole number from 1 to
#'   67108864 (2^26). Default 168.
#' @param origin The local clock time at which bin 1 starts, in the same
#'   units (the default is Sunday 1970-01-04 00:00).
#' @param off The offset of the local clock from UTC in seconds, before
#'   `tt[1]` (for a fixed offset, the only one). Default 0.
#' @param tt,toff `NULL` (the default: the offset `off` throughout), or
#'   the instants at which the local clock's offset changes (strictly
#'   increasing) and the new offsets.
#' @param lo,hi The lengths in seconds below which an interval counts at its
#'   start and from which it counts everywhere, `0 <= lo < hi` (`lo = 0`,
#'   `hi = Inf` spread every interval exactly). Defaults 120 and 604800.
#' @param each `TRUE` to return each event's weights (default `FALSE`).
#' @return A list: `tot` (the summed weights by bin), `w` (`NULL` unless
#'   `each = TRUE`, then a matrix with one row per event and one column
#'   per bin, rows summing to 1, 0 for events left out) and `cnt` (events
#'   left out, without end, reversed, short and long).
#' @references Ratcliffe, J. H. (2002). Aoristic signatures and the
#'   spatio-temporal analysis of high volume crime patterns. *Journal of
#'   Quantitative Criminology*, 18(1), 23-43.
#'   \doi{10.1023/A:1013240828824}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' f <- as.POSIXct(c("2024-03-04 22:00", "2024-03-05 09:30"), tz = "UTC")
#' t <- as.POSIXct(c("2024-03-05 02:00", "2024-03-05 10:30"), tz = "UTC")
#' a <- aorwt(f, t, bw = 3600, nb = 24, origin = 0)
#' a$tot
#' @export
aorwt <- function(from, to, bw = 3600, nb = 168, origin = 259200, off = 0,
                  tt = NULL, toff = NULL, lo = 120, hi = 604800,
                  each = FALSE) {
  .Call(C_clab_r_aorwt, from, to, bw, nb, origin, off, tt, toff, lo, hi,
        each)
}

#' Benford digit screens
#'
#' `bdig()` takes the first `nd` significant digits of each value. With
#' `dp = -1` they are the digits of the shortest decimal that gives back the
#' double, decided exactly, so 0.29 gives 29 where truncating `x` times a
#' power of ten gives 28; with `dp` from 0 to 22 the data are taken as
#' recorded to `dp` decimals. `bnft()` tests the digits against Benford's
#' law, `P(d) = log10(1 + 1 / d)`, by the chi-square statistic with its
#' exact upper tail, a Monte Carlo p-value from samples of Benford digits of
#' the same size, and Nigrini's mean absolute deviation. A departure from
#' Benford's law is a reason to look, not a finding of fabrication: many
#' honest data sets (bounded amounts, assigned numbers) do not follow it.
#'
#' With \eqn{nd} digits the prefixes run over \eqn{d = 10^{nd-1}, \ldots,
#' 10^{nd} - 1}{d = 10^(nd-1), ..., 10^nd - 1} (\eqn{k = 9 \cdot
#' 10^{nd-1}}{k = 9 10^(nd-1)} cells), \eqn{P(d) = \log_{10}(1 + 1/d)}{P(d)
#' = log10(1 + 1/d)}, \eqn{O_d} the observed counts of the \eqn{m} digits
#' used and \eqn{E_d = m P(d)}:
#' \deqn{X^2 = \sum_d \frac{(O_d - E_d)^2}{E_d}, \quad
#'   p = P(\chi^2_{k-1} \ge X^2), \quad
#'   MAD = \frac{1}{k} \sum_d |O_d / m - P(d)|.}{X2 = sum_d (O_d - E_d)^2 /
#'   E_d, p = P(chisq_(k-1) >= X2), MAD = sum_d |O_d / m - P(d)| / k.}
#' The Monte Carlo p-value draws `nsim` samples of \eqn{m} Benford prefixes,
#' \eqn{\lfloor 10^{nd - 1 + u} \rfloor}{floor(10^(nd - 1 + u))} with
#' \eqn{u} uniform, and is \eqn{(1 + \#\{X^{2*} \ge X^2\}) / (nsim +
#' 1)}{(1 + #(X2* >= X2)) / (nsim + 1)} (North, Curtis and Sham 2002).
#' Nigrini (2012) gives conformity ranges for the MAD of the first digit
#' and of the first two digits.
#'
#' \strong{Notation.} Values \eqn{x_i}, \eqn{i = 1, \dots, n}{i = 1, ...,
#' n}; the prefix of \eqn{x_i} is the integer \eqn{d_i = \lfloor |x_i|
#' 10^{nd - 1 - \lfloor \log_{10} |x_i| \rfloor} \rfloor}{d_i =
#' floor(|x_i| 10^(nd - 1 - floor(log10 |x_i|)))} taken on the shortest
#' round-trip decimal of \eqn{x_i} (`dp = -1`) or on \eqn{x_i} rounded to
#' `dp` decimals, so that no binary representation error moves a digit.
#'
#' \strong{Algorithm.} `bdig()` decides the prefix \eqn{D} by comparing
#' \eqn{x_i} with the correctly rounded doubles of the block bounds
#' \eqn{D\, 10^q} and \eqn{(D + 1) 10^q}{(D + 1) 10^q} (exact powers of
#' ten up to \eqn{10^{22}}{1e22}), so no decimal string is formed and no
#' rounding of a logarithm decides a digit; values outside that exact
#' range are set aside. `bnft()` counts the
#' prefixes, gives \eqn{X^2}, its upper \eqn{\chi^2_{k-1}}{chisq_(k-1)}
#' tail and the MAD in closed form, and simulates `nsim` Benford samples
#' of size \eqn{m} for `pmc`.
#'
#' \strong{Assumptions.} The chi-square tail is asymptotic (expected
#' counts \eqn{E_d} small for many cells with two or more digits, and the
#' digits treated as independent draws); `pmc` is exact for that
#' multinomial null up to Monte Carlo error. Benford's law itself is
#' expected only of data spanning several orders of magnitude.
#'
#' Errors: `nd` or `dp` out of range, an unknown `sgn`, `dig` values that
#' are not `nd`-digit numbers (or 0), `nsim` not a whole number from 0.
#'
#' @param x Numbers. Zeros, non-finite values (including `NA`), values of
#'   the excluded sign and values outside the exact range are set aside and
#'   counted.
#' @param nd The number of leading digits: from 1 to 9 for `bdig()`, 1 to
#'   6 for `bnft()` (default 1).
#' @param dp `-1`, or the number of decimals the data were recorded to
#'   (default -1).
#' @param sgn Which values to keep: `"pos"`, `"neg"` or `"both"` (by
#'   absolute value). Default `"pos"`.
#' @param dig Digits as `bdig()` returns them (0 is skipped).
#' @param nsim The number of Monte Carlo samples: a whole number from 0
#'   (default 0).
#' @inheritParams nnidx
#' @return `bdig()`: a list of `dig` (an integer per value, 0 when set
#'   aside) and `cnt` (zeros, non-finite, excluded sign, out of range).
#'   `bnft()`: a list of `obs` (a data frame of `digit`, observed `count` and
#'   Benford `exp`ected count) and `stat` (`m` digits used, `chisq`, `df`,
#'   `p`, `pmc` (Monte Carlo, `NaN` without samples) and `mad`).
#' @references Benford, F. (1938). The law of anomalous numbers.
#'   *Proceedings of the American Philosophical Society*, 78(4), 551-572.
#'
#'   Nigrini, M. J. (2012). *Benford's Law: Applications for Forensic
#'   Accounting, Auditing, and Fraud Detection*. Wiley.
#'   \doi{10.1002/9781119203094}
#'
#'   North, B. V., Curtis, D. and Sham, P. C. (2002). A note on the
#'   calculation of empirical p values from Monte Carlo procedures. *The
#'   American Journal of Human Genetics*, 71(2), 439-441.
#'   \doi{10.1086/341527}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- exp(runif(500, 0, 10))
#' d <- bdig(x)$dig
#' bnft(d, nsim = 199, seed = 1)$stat
#' @export
bdig <- function(x, nd = 1, dp = -1, sgn = "pos") {
  .Call(C_clab_r_bdig, x, nd, dp, sgn)
}

#' @rdname bdig
#' @export
bnft <- function(dig, nd = 1, nsim = 0, seed = NULL) {
  .Call(C_clab_r_bnft, dig, nd, nsim, seed)
}

#' Scott-Knott grouping of measurements
#'
#' Splits sorted measurements into groups that differ (Scott and
#' Knott 1974) when the variance of one measurement is known, as in the forensic
#' glass version of Triggs, Curran, Buckleton and Walsh (1997): a segment is
#' split at the cut with the largest between-groups sum of squares when that
#' is significant at `alpha`, judged against `nsim` simulated samples of
#' independent normal values with the known variance (a test of exact size
#' under that null).
#'
#' For a segment of \eqn{k} sorted values with mean \eqn{\bar v}{vbar}, the
#' split after the \eqn{i}-th value has between-groups sum of squares
#' \eqn{B_i = k C_i^2 / (i (k - i))}{B_i = k C_i^2 / (i (k - i))}, with
#' \eqn{C_i = \sum_{l \le i} (v_l - \bar v)}{C_i = sum_(l <= i) (v_l -
#' vbar)}; \eqn{B_0 = \max_i B_i}{B_0 = max_i B_i} (the first maximum on
#' ties) and the statistic is
#' \deqn{\lambda = \frac{\pi}{2 (\pi - 2)} \frac{B_0}{\sigma^2},}{lambda =
#'   pi / (2 (pi - 2)) B_0 / sigma^2,}
#' \eqn{\sigma^2 = }{sigma^2 =} `s2`. The split is made when \eqn{(1 +
#' \#\{\lambda^*
#' \ge \lambda\}) / (nsim + 1) \le \alpha}{(1 + #(lambda* >= lambda)) /
#' (nsim + 1) <= alpha}, \eqn{\lambda^*}{lambda^(*)} computed on \eqn{k}
#' independent
#' normal values of variance \eqn{\sigma^2}{sigma^2}; the two parts are then
#' examined in turn. Scott and Knott compare \eqn{\lambda}{lambda} with a
#' chi-square law on \eqn{k / (\pi - 2)}{k / (pi - 2)} degrees of freedom; the
#' simulation replaces that approximation. Two fragments in one group are
#' consistent with a common source; the grouping does not say they share
#' one.
#'
#' \strong{Notation.} Measurements \eqn{x_1, \dots, x_n}{x_1, ..., x_n},
#' sorted \eqn{v_{(1)} \le \dots \le v_{(n)}}{v_(1) <= ... <= v_(n)}; a
#' segment is a run of consecutive sorted values of length \eqn{k};
#' \eqn{\sigma^2}{sigma^2} the known variance of one measurement.
#'
#' \strong{Algorithm.} The whole sample is the first segment. A segment
#' with \eqn{k \ge 2}{k >= 2} gets \eqn{B_0} and \eqn{\lambda}{lambda};
#' the simulated \eqn{\lambda^*}{lambda*} are drawn (normal values by
#' Box-Muller from the package's generator seeded by `seed`) and the
#' count stops early as soon as the p-value must exceed `alpha`. A
#' significant segment is cut at the first maximiser of \eqn{B_i} and
#' both parts are examined, the lower first (a depth-first stack), so
#' groups are numbered in increasing order of their values; a segment that
#' is not split is a group.
#'
#' \strong{Assumptions.} The measurements are independent normal with the
#' stated variance, the same for every fragment; an underestimated
#' `s2` splits too often. Each split is tested at `alpha`, so the overall
#' error rate of the grouping is not `alpha`.
#'
#' Errors: non-finite `x`, `s2` not positive, `alpha` outside (0, 1),
#' `nsim` below 1.
#'
#' @param x Measurements: finite numbers (refractive indices, say).
#' @param s2 The variance of one measurement, on the scale of `x`: positive.
#' @param alpha The level of each split's test, strictly between 0 and 1
#'   (default 0.05).
#' @param nsim The number of simulated samples per test: a whole number from
#'   1 (default 999).
#' @inheritParams nnidx
#' @return An integer vector of group labels, one per measurement in input
#'   order, numbered from 1 in increasing order of the values.
#' @references Scott, A. J. and Knott, M. (1974). A cluster analysis method
#'   for grouping means in the analysis of variance. *Biometrics*, 30(3),
#'   507-512. \doi{10.2307/2529204}
#'
#'   Triggs, C. M., Curran, J. M., Buckleton, J. S. and Walsh, K. A. J.
#'   (1997). The grouping problem in forensic glass analysis: a divisive
#'   approach. *Forensic Science International*, 85(1), 1-14.
#'   \doi{10.1016/S0379-0738(96)02037-3}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- c(rnorm(5, 1.5180, 4e-5), rnorm(5, 1.5195, 4e-5))
#' skp(x, s2 = 4e-5^2, nsim = 199, seed = 1)
#' @export
skp <- function(x, s2, alpha = 0.05, nsim = 999, seed = NULL) {
  .Call(C_clab_r_skp, x, s2, alpha, nsim, seed)
}

#' Constant reporters of a reporting panel
#'
#' The units (agencies reporting to a national crime statistics programme,
#' say) that report at least `minrep` months in every year from `y0` to
#' `y1`. A year without a record of the unit, or with too few months,
#' disqualifies it, whatever other units do that year. Counts over time are
#' comparable only on such a constant panel; a trend from all reporters
#' mixes change in crime with change in who reports.
#'
#' @details
#' With records \eqn{(u_r, t_r, m_r)} (unit, year, months reported), unit
#' \eqn{u} is a constant reporter when
#' \deqn{\forall t \in \{y_0, \dots, y_1\}\ \exists r : u_r = u,\ t_r =
#' t,\ m_r \ge \mathrm{minrep},}{for every year t from y0 to y1 some
#' record r of u in year t has m_r >= minrep,}
#' so one qualifying record in a year suffices even when another record
#' of the same unit and year falls short (records are not summed), and
#' records outside \eqn{[y_0, y_1]}{[y0, y1]} are ignored. Units appear
#' once each, sorted; no imputation is made for the months not reported
#' (Maltz 1999 discusses imputation).
#'
#' \strong{Notation.} Records \eqn{r} with unit \eqn{u_r}, year \eqn{t_r}
#' and months \eqn{m_r}, as in the display above.
#'
#' \strong{Algorithm.} A table of units by years in \eqn{[y_0, y_1]}{[y0,
#' y1]} is marked from each qualifying record in one pass; a unit is
#' constant when every year of its row is marked.
#'
#' \strong{Assumptions.} A month reported is taken as complete; the
#' months a unit reports need not be the same months each year. The
#' function does not judge whether the reports are complete, only whether
#' enough months were reported.
#'
#' @param unit The unit of each record: labels, no missing values.
#' @param year The year of each record: whole numbers.
#' @param rep The months reported in each record: whole numbers.
#' @param y0,y1 The first and last years, `y0 <= y1`, from 0.
#' @param minrep The fewest months that count as reporting: a whole number
#'   from 0 (default 12).
#' @return A data frame with one row per unit (sorted): `unit` and `const`
#'   (`TRUE` for a constant reporter).
#' @references Maltz, M. D. (1999). *Bridging Gaps in Police Crime Data*.
#'   Bureau of Justice Statistics, NCJ 176365.
#'   <https://bjs.ojp.gov/content/pub/pdf/bgpcd.pdf>
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' rptc(unit = c("a", "a", "b", "b", "b"), year = c(2020, 2021, 2020, 2021,
#'      2021), rep = c(12, 12, 12, 6, 12), y0 = 2020, y1 = 2021)
#' @export
rptc <- function(unit, year, rep, y0, y1, minrep = 12) {
  .Call(C_clab_r_rptc, unit, year, rep, y0, y1, minrep)
}

#' Rosenbaum sensitivity bounds for matched pairs
#'
#' How strong would hidden bias have to be to explain away a matched-pairs
#' result? `gam` is Gamma, the most the odds of treatment can differ within
#' a pair because of an unobserved covariate (1: no hidden bias).
#' `rswp()` gives the bounds on the one-sided p-value of Wilcoxon's
#' signed-rank test at each Gamma (Rosenbaum 1987), from the normal
#' approximation, and the Gamma at which the upper bound reaches `alpha`.
#' `rshl()` gives the bounds on the Hodges-Lehmann estimate of the effect
#' (Rosenbaum 1993), computed exactly from the Walsh averages, with no
#' grid.
#'
#' Zero differences are dropped and the \eqn{m} others ranked by absolute
#' value (midranks for ties), ranks \eqn{q_i}. With \eqn{T} the sum of the
#' ranks of positive differences, \eqn{S_1 = \sum q_i}{S_1 = sum q_i},
#' \eqn{S_2 = \sum q_i^2}{S_2 = sum q_i^2}, \eqn{p^+ = \Gamma / (1 +
#' \Gamma)}{p^(+) = Gamma / (1 + Gamma)} and \eqn{p^- = 1 / (1 + \Gamma)}{p^(-)
#' = 1 / (1 + Gamma)},
#' \deqn{p_{up} = 1 - \Phi\left(\frac{T - p^+ S_1}{\sqrt{p^+ p^- S_2}}
#'   \right), \quad p_{lo} = 1 - \Phi\left(\frac{T - p^- S_1}{\sqrt{p^+
#'   p^- S_2}}\right),}{pup = 1 - Phi((T - p+ S_1) / sqrt(p+ p- S_2)), plo
#'   = 1 - Phi((T - p- S_1) / sqrt(p+ p- S_2)),}
#' with no continuity correction; \eqn{\Gamma = 1}{Gamma = 1} gives the usual
#' normal
#' approximation (with ties) of the signed-rank test. `gcrit` solves
#' \eqn{p_{up} = \alpha}{pup = alpha} in closed form: with \eqn{z} the
#' upper \eqn{\alpha}{alpha} normal quantile and \eqn{T^- = S_1 - T},
#' \deqn{\Gamma_c = \frac{2 T^2}{2 T T^- + z^2 S_2 + z \sqrt{S_2 (z^2 S_2 +
#'   4 T T^-)}}.}{Gamma_c = 2 T^2 / (2 T T- + z^2 S_2 + z sqrt(S_2 (z^2 S_2
#'   + 4 T T-))).}
#' For `rshl()`, with \eqn{W_{(1)} \le \ldots \le W_{(M)}}{W_(1) <= ... <=
#' W_(M)} the \eqn{M = n (n + 1) / 2} Walsh averages \eqn{(d_i + d_j) / 2},
#' \eqn{i \le j}{i <= j}, of all \eqn{n} differences, each bound is
#' \eqn{(W_{(\lceil a \rceil)} + W_{(\lfloor a \rfloor + 1)}) / 2}{(W_(ceil
#' a) + W_(floor a + 1)) / 2}, with \eqn{a = M \Gamma / (1 + \Gamma)}{a = M
#' Gamma / (1 + Gamma)} for
#' `hi` and \eqn{a = M / (1 + \Gamma)}{a = M / (1 + Gamma)} for `lo`. A large
#' `gcrit` means
#' only a strong hidden bias could explain the result away; it does not
#' show that no such bias exists.
#'
#' \strong{Notation.} Pairs \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' treated-minus-control differences \eqn{d_i}; \eqn{m} the nonzero ones;
#' \eqn{\Gamma \ge 1}{Gamma >= 1} the sensitivity parameter.
#'
#' \strong{Algorithm.} Closed form: one sort for the ranks. For `rshl()`
#' the Walsh averages are not stored: the \eqn{k}-th smallest is the
#' smallest double \eqn{t} with at least \eqn{k} averages \eqn{\le t}{<=
#' t}, found by bisection on the ordered doubles between the smallest and
#' largest difference (at most 64 counts of \eqn{O(n)} each on the
#' sorted differences), so it is exact and needs \eqn{O(n)} memory.
#'
#' \strong{Assumptions.} Pairs independent, matched exactly on the
#' observed covariates, with treatment assigned within a pair with odds at
#' most \eqn{\Gamma}{Gamma} (Rosenbaum's model). The p-value bounds use
#' the normal approximation to the signed-rank law (with ties), so they
#' are asymptotic, one-sided (upper: larger \eqn{T} is evidence of a
#' positive effect), and not exact for small \eqn{m}.
#'
#' Errors: non-finite `d`, a Gamma below 1 or infinite, `alpha` outside
#' (0, 0.5), more than \eqn{2^{26}} differences in `rshl()`.
#'
#' @param d The treated-minus-control differences: finite numbers, one per
#'   pair.
#' @param gam Values of Gamma: numbers from 1 (default 1).
#' @param alpha The level for the critical Gamma, strictly between 0 and
#'   0.5 (default 0.05).
#' @return `rswp()`: a list of `p` (a data frame of `gam`, `plo`, `pup`),
#'   `gcrit` (the critical Gamma, below 1 when the test is not significant
#'   without bias) and `t` (the signed-rank statistic). `rshl()`: a data
#'   frame of `gam`, `lo`, `hi`. `NaN` when every difference is 0.
#' @references Rosenbaum, P. R. (1987). Sensitivity analysis for certain
#'   permutation inferences in matched observational studies. *Biometrika*,
#'   74(1), 13-26. \doi{10.1093/biomet/74.1.13}
#'
#'   Rosenbaum, P. R. (1993). Hodges-Lehmann point estimates of treatment
#'   effect in observational studies. *Journal of the American Statistical
#'   Association*, 88(424), 1250-1253. \doi{10.1080/01621459.1993.10476405}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' d <- rnorm(50, 0.5)
#' rswp(d, gam = c(1, 1.5, 2))
#' rshl(d, gam = c(1, 1.5, 2))
#' @export
rswp <- function(d, gam = 1, alpha = 0.05) {
  .Call(C_clab_r_rswp, d, gam, alpha)
}

#' @rdname rswp
#' @export
rshl <- function(d, gam = 1) {
  .Call(C_clab_r_rshl, d, gam)
}

#' Group-based trajectory model for counts
#'
#' The finite mixture of Nagin (1999) for counts over time, zero-inflated
#' Poisson within groups (Lambert 1992; Nielsen et al. 2014): unit `i`
#' belongs to group `k` with probability `prob[k]`; given `k`, its counts
#' are independent Poisson with log mean `off + x_t' beta_k` and, when `z` is
#' given, zero with extra probability `plogis(z_t' gamma_k)`. `zgll()`
#' evaluates the log-likelihood and the posterior memberships; `zgem()`
#' fits by a generalised EM from the values given (the log-likelihood never
#' decreases). One start per call: the model has local maxima, so several
#' starts are the caller's loop, and the number of groups is the caller's
#' choice (compare the log-likelihoods with a penalty such as BIC).
#'
#' With \eqn{\eta_{it} = o_{it} + x_t'\beta_k}{eta_it = o_it + x_t'
#' beta_k}, \eqn{\lambda = e^\eta}{lambda = exp(eta)} and \eqn{\rho_t =
#' 1 / (1 + e^{-z_t'\gamma_k})}{rho_t = plogis(z_t' gamma_k)} (\eqn{\rho =
#' 0}{rho = 0} without `z`), a count has log-probability
#' \deqn{\ell(0) = \log(\rho + (1 - \rho) e^{-\lambda}), \quad \ell(y) =
#'   \log(1 - \rho) + y \eta - \lambda - \log y! \; (y > 0),}{l(0) =
#'   log(rho + (1 - rho) exp(-lambda)), l(y) = log(1 - rho) + y eta -
#'   lambda - log y! (y > 0),}
#' and the log-likelihood over units \eqn{i} and their observed periods is
#' \deqn{LL = \sum_i \log \sum_k \pi_k \exp\left(\sum_t \ell_k(y_{it})
#'   \right),}{LL = sum_i log sum_k pi_k exp(sum_t l_k(y_it)),}
#' \eqn{\pi_k}{pi_k} = `prob[k]`; `post` holds \eqn{\pi_k \exp(\sum_t
#' \ell_k) / \sum_l \pi_l \exp(\sum_t \ell_l)}{pi_k exp(sum_t l_k) / sum_l
#' pi_l exp(sum_t l_l)}. Each EM step sets \eqn{\pi_k}{pi_k} to the mean
#' posterior and raises each group's expected log-likelihood by up to four
#' damped Newton steps; it stops when the gain is at most \eqn{tol (1 +
#' |LL|)}. The returned `par` and `prob` are those of the last M-step and
#' `ll` and `post` are evaluated at them (the E-step that follows it), so
#' `zgll(y, x, z, f$par, f$prob)` reproduces `f$ll` and `f$post`;
#' `colMeans(post)` is the share the next M-step would set and differs from
#' `prob` by no more than the convergence allows (Dempster, Laird and Rubin
#' 1977, the E- and M-steps). Group membership is a summary of the data,
#' not a label for a person: a unit's posterior can be spread over several
#' groups.
#'
#' @details
#' \strong{Notation.} Units \eqn{i = 1, \dots, n}{i = 1, ..., n}, periods
#' \eqn{t = 1, \dots, T}{t = 1, ..., T}, groups \eqn{k = 1, \dots, K}{k =
#' 1, ..., K}; \eqn{y_{it}} the count (missing when `NA` or negative, then
#' left out of the sum over \eqn{t}), \eqn{o_{it}} the log exposure (0
#' without `off`), \eqn{x_t} and \eqn{z_t} the design rows of period
#' \eqn{t}; the parameters of group \eqn{k} are the column \eqn{(\beta_k,
#' \gamma_k)}{(beta_k, gamma_k)} of `par`.
#'
#' \strong{Algorithm.} The E-step computes `post` and \eqn{LL} with
#' log-sum-exp. The M-step sets \eqn{\pi_k = n^{-1} \sum_i w_{ik}}{pi_k =
#' mean_i w_ik} and, for each group with \eqn{\pi_k > 0}{pi_k > 0},
#' makes up to 4 Newton steps on \eqn{Q_k = \sum_i w_{ik} \sum_t
#' \ell_k(y_{it})}{Q_k = sum_i w_ik sum_t l_k(y_it)} with the analytic
#' gradient and Hessian, damped Levenberg-Marquardt style (\eqn{-H + \mu
#' I}{-H + mu I}, \eqn{\mu}{mu} raised tenfold from \eqn{10^{-8}(1 +
#' \max|H_{jj}|)}{1e-8 (1 + max |H_jj|)} until a step does not lower
#' \eqn{Q_k}), stopping when the largest gradient element is at most
#' \eqn{10^{-10} (1 + |Q_k|)}{1e-10 (1 + |Q_k|)}. A group whose share
#' falls to 0 keeps \eqn{10^{-300}}{1e-300}. The loop ends when an
#' iteration gains at most `tol` \eqn{(1 + |LL|)} or after `maxit`
#' iterations; no convergence flag is returned beyond `iter`. The
#' returned `post` and `ll` are those of the last E-step, after the last
#' update of `prob`, so `prob` is the mean of the previous posteriors.
#'
#' \strong{Assumptions.} Units independent; within a group, counts
#' independent over periods given the group (no serial dependence beyond
#' the shared trajectory); the number of groups fixed by the caller.
#' Standard errors are not computed.
#'
#' @param y Counts: a matrix with one row per unit and one column per
#'   period; `NA` or a negative value is a missing period.
#' @param x The design of the Poisson part: a matrix with one row per
#'   period (columns 1, t, t^2, say).
#' @param z `NULL` for a Poisson model, or the design of the zero-inflation
#'   part, one row per period.
#' @param par The coefficients: a matrix with one row per column of `x`
#'   (then of `z`) and one column per group.
#' @param prob The group shares: positive numbers summing to 1.
#' @param off `NULL` (the default: log exposure 0), or log exposures with
#'   the dimensions of `y`.
#' @param maxit The most iterations: a whole number from 1 (default 500).
#' @param tol Stop when an iteration gains at most `tol (1 + |ll|)`
#'   (default 1e-8).
#' @return `zgll()`: a list of `ll` and `post` (a matrix of posterior
#'   memberships, one row per unit). `zgem()`: a list of the fitted `par`,
#'   `prob`, `post`, `ll` and `iter` (iterations made).
#' @references Dempster, A. P., Laird, N. M. and Rubin, D. B. (1977).
#'   Maximum likelihood from incomplete data via the EM algorithm. *Journal
#'   of the Royal Statistical Society, Series B*, 39(1), 1-22.
#'   \doi{10.1111/j.2517-6161.1977.tb01600.x}
#'
#'   Nagin, D. S. (1999). Analyzing developmental trajectories: a
#'   semiparametric, group-based approach. *Psychological Methods*, 4(2),
#'   139-157. \doi{10.1037/1082-989X.4.2.139}
#'
#'   Nielsen, J. D., Rosenthal, J. S., Sun, Y., Day, D. M., Bevc, I. and
#'   Duchesne, T. (2014). Group-based criminal trajectory analysis using
#'   cross-validation criteria. *Communications in Statistics - Theory and
#'   Methods*, 43(20), 4337-4356. \doi{10.1080/03610926.2012.719986}
#'
#'   Lambert, D. (1992). Zero-inflated Poisson regression, with an
#'   application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
#'   \doi{10.2307/1269547}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(1, (1:6 - 3.5) / 2.5)
#' b <- cbind(c(0.5, -1), c(1.5, 0.5))
#' y <- t(vapply(rep(1:2, each = 50),
#'               function(k) rpois(6, exp(x %*% b[, k])), integer(6)))
#' f <- zgem(y, x, par = b + 0.2, prob = c(0.5, 0.5))
#' f$par
#' @export
zgll <- function(y, x, z = NULL, par, prob, off = NULL) {
  .Call(C_clab_r_zgll, y, x, z, par, prob, off)
}

#' @rdname zgll
#' @export
zgem <- function(y, x, z = NULL, par, prob, off = NULL, maxit = 500,
                 tol = 1e-8) {
  .Call(C_clab_r_zgem, y, x, z, par, prob, off, maxit, tol)
}

#' Group-based multivariate trajectories
#'
#' The group-based trajectory model with several normal indicators per unit
#' (Nagin 1999; Magrini 2022): given group `k`, the `r` indicators of a unit
#' at period `t` are multivariate normal with mean `B_k' x_t` and covariance
#' `S_k`, independently over periods. `mvtll()` evaluates the
#' log-likelihood and posterior memberships; `mvtem()` fits by EM with
#' closed-form steps from the values given. A period with any missing
#' indicator is left out for that unit.
#'
#' The log-likelihood is
#' \deqn{LL = \sum_i \log \sum_k \pi_k \prod_t \phi_r(y_{it}; B_k' x_t,
#'   S_k),}{LL = sum_i log sum_k pi_k prod_t phi_r(y_it; B_k' x_t, S_k),}
#' \eqn{\phi_r}{phi_r} the \eqn{r}-variate normal density and the product over
#' the
#' unit's complete periods. The M-step sets \eqn{\pi_k}{pi_k} to the mean
#' posterior \eqn{w_{ik}}, \eqn{B_k} by least squares with weights
#' \eqn{w_{ik}} (one fit for all indicators, as the design is shared) and
#' \eqn{S_k} to the \eqn{w_{ik}}-weighted mean of the residual cross
#' products; the stopping rule is that of [zgem()].
#'
#' \strong{Notation.} Units \eqn{i}, periods \eqn{t}, indicators \eqn{1,
#' \dots, r}{1, ..., r}, groups \eqn{k}; \eqn{y_{it} \in \mathbb{R}^r}{y_it
#' in R^r}; \eqn{T_i} the complete periods of unit \eqn{i};
#' \eqn{w_{ik}} the posterior memberships.
#'
#' \strong{Algorithm.} One EM iteration is the E-step (log-sum-exp over
#' groups, each density by a Cholesky factor of \eqn{S_k}) and the
#' closed-form M-step
#' \deqn{\hat B_k = \Big(\sum_i w_{ik} \sum_{t \in T_i} x_t x_t^\top
#' \Big)^{-1} \sum_i w_{ik} \sum_{t \in T_i} x_t y_{it}^\top, \quad \hat
#' S_k = \frac{\sum_i w_{ik} \sum_{t \in T_i} e_{it} e_{it}^\top}{\sum_i
#' w_{ik} |T_i|},}{B_k = (sum_i w_ik sum_(t in T_i) x_t x_t')^-1 sum_i
#' w_ik sum_(t in T_i) x_t y_it', S_k = sum_i w_ik sum_(t in T_i) e_it
#' e_it' / sum_i w_ik |T_i|,}
#' \eqn{e_{it} = y_{it} - \hat B_k^\top x_t}{e_it = y_it - B_k' x_t} (the
#' new coefficients). The loop stops as in [zgem()]; `iter` counts the
#' iterations.
#'
#' \strong{Assumptions.} Indicators of a period multivariate normal given
#' the group, periods independent given the group, periods with a missing
#' indicator missing at random. No standard errors are computed.
#'
#' Errors: a covariance that is not positive definite, a weighted design
#' that is singular, a residual variance that is zero to rounding.
#'
#' @param y The indicators: an array of units by periods by indicators;
#'   `NA` allowed, not infinite values.
#' @param x The design: a matrix with one row per period.
#' @param beta The coefficients: an array of design columns by indicators by
#'   groups.
#' @param sig The covariances: an array of indicators by indicators by
#'   groups, each positive definite.
#' @inheritParams zgll
#' @return `mvtll()`: a list of `ll` and `post`. `mvtem()`: a list of the
#'   fitted `beta`, `sig`, `prob`, `post`, `ll` and `iter`.
#' @references Magrini, A. (2022). Assessment of agricultural sustainability
#'   in European Union countries: a group-based multivariate trajectory
#'   approach. *AStA Advances in Statistical Analysis*, 106(4), 673-703.
#'   \doi{10.1007/s10182-022-00437-9}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(1, 1:5)
#' y <- array(rnorm(40 * 5 * 2), c(40, 5, 2))
#' y[1:20, , 1] <- y[1:20, , 1] + 3
#' b <- array(c(0, 0, 0, 0, 3, 0, 0, 0), c(2, 2, 2))
#' s <- array(diag(2), c(2, 2, 2))
#' mvtem(y, x, b, s, prob = c(0.5, 0.5))$prob
#' @export
mvtll <- function(y, x, beta, sig, prob) {
  .Call(C_clab_r_mvtll, y, x, beta, sig, prob)
}

#' @rdname mvtll
#' @export
mvtem <- function(y, x, beta, sig, prob, maxit = 500, tol = 1e-8) {
  .Call(C_clab_r_mvtem, y, x, beta, sig, prob, maxit, tol)
}

#' Glass fragments recovered under transfer and persistence
#'
#' The probability of recovering 0, 1, ... fragments of glass from a
#' suspect under the transfer, persistence and recovery model of Curran,
#' Triggs, Buckleton, Walsh and Hicks (1998), with uncertain parameters
#' averaged over: the transfer amount and the distance deterministically
#' (by quadrature), the time since the offence exactly, and the loss and
#' recovery rates by `nsim` Monte Carlo draws (exactly when every rate is
#' fixed).
#'
#' @details
#' \strong{Model.} The count recovered is \eqn{Y \mid V \sim
#' \mathrm{Poisson}(V)}{Y | V ~ Poisson(V)} with
#' \deqn{V = M\, R\, \Big[(1 - Q) \prod_{h=1}^{H} (1 - L_h) + Q
#' \prod_{h=1}^{H} (1 - S_h)\Big],}{V = M R [(1 - Q) prod_h (1 - L_h) + Q
#' prod_h (1 - S_h)],}
#' \eqn{M = |X|\, e^{1 - D/d}}{M = |X| exp(1 - D / d)} (or \eqn{M = |X|}
#' with `deffect = FALSE`), \eqn{X \sim N(\mathrm{lam},
#' \mathrm{lsd}^2)}{X ~ N(lam, lsd^2)}, \eqn{D \sim
#' \mathrm{Gamma}(\mathrm{shape} = d, \mathrm{rate} = 1)}{D ~ Gamma(shape
#' d, rate 1)}, \eqn{R \sim U(l_R, u_R)}{R ~ U(lR, uR)}, \eqn{L_1 \sim
#' U(l_0, u_0)}{L_1 ~ U(l0, u0)}, \eqn{L_h \sim U(l_j, u_j)}{L_h ~ U(lj,
#' uj)} and \eqn{S_1 \sim U(l_{s0}, u_{s0})}{S_1 ~ U(ls0, us0)},
#' \eqn{S_h \sim U(l_{sj}, u_{sj})}{S_h ~ U(lsj, usj)} for \eqn{h \ge
#' 2}{h >= 2}, all independent, and \eqn{H = \max(T, 1)}{H = max(T, 1)}
#' hours of loss, \eqn{T} the time: fixed at `lt` when `lt == ut` (then a
#' whole number); else, with size \eqn{\nu = (l_t + u_t)/2}{nu = (lt +
#' ut) / 2}, \eqn{P(T = t) = \binom{t + \nu - 1}{t} r^\nu (1 -
#' r)^t}{P(T = t) = choose(t + nu - 1, t) r^nu (1 - r)^t} on \eqn{t = 0,
#' 1, \dots}{t = 0, 1, ...} (`"nb"`, the tail beyond the point where it
#' is below \eqn{10^{-16}}{1e-16} left out and reported in `cut`), that
#' law restricted to \eqn{\lfloor l_t \rfloor, \dots, \lceil u_t
#' \rceil}{floor(lt), ..., ceiling(ut)} and renormalised (`"nbtrunc"`),
#' or uniform on those hours (`"unif"`).
#'
#' \strong{Computation.} \eqn{P(Y = y) = E[e^{-V} V^y / y!]}{P(Y = y) =
#' E[exp(-V) V^y / y!]}, \eqn{y = 0, \dots,}{y = 0, ...,} `ymax`. The law
#' of \eqn{M} is integrated deterministically: \eqn{\log M}{log M} has a
#' density tabulated on a grid of step `hl` from \eqn{\log 10^{-17}}{log
#' 1e-17} to \eqn{\log(\mathrm{lam} + 12\,\mathrm{lsd}) + 1}{log(lam + 12
#' lsd) + 1} with trapezoid weights, the distance effect entering it by
#' a composite 8-point Gauss-Legendre rule with `nq` panels in \eqn{w =
#' D^d}{w = D^d} on \eqn{[0, (d + 60 + 10\sqrt d)^d]}{[0, (d + 60 + 10
#' sqrt(d))^d]} (with `lsd = 0` that rule alone gives the nodes); nodes
#' below \eqn{10^{-20}}{1e-20} of the total weight are dropped. The law
#' of \eqn{H} is summed exactly. The rates \eqn{(R, L_1, S_1, \dots,
#' L_{H}, S_{H})}{(R, L_1, S_1, ..., L_H, S_H)} are drawn `nsim` times
#' from the package's generator (in that order, one set of hourly rates
#' shared by every \eqn{H}); with every rate interval degenerate one
#' replicate is exact. With \eqn{p^{(b)}_y}{p_y(b)} the probability of
#' replicate \eqn{b},
#' \deqn{\hat p_y = \frac{1}{B}\sum_b p^{(b)}_y, \qquad
#' \mathrm{se}_y = \sqrt{\frac{1}{B(B - 1)}\sum_b (p^{(b)}_y - \hat
#' p_y)^2},}{p_y = mean_b p_y(b), se_y = sd_b(p_y(b)) / sqrt(B),}
#' \eqn{B} the replicates (`se` 0 when \eqn{B = 1}). `cut` gives the
#' probability of the time law left out and the total weight of the
#' intensity nodes (1 up to quadrature error and the mass below the
#' grid, which adds only to \eqn{P(Y = 0)}). The probabilities of the
#' counts above `ymax` are not returned, so `p` sums to less than 1.
#'
#' \strong{Notation.} As in the model above; \eqn{B} = `nsim` (or 1 when
#' every rate interval is degenerate).
#'
#' \strong{Algorithm.} The quadrature and Monte Carlo steps above, in
#' that order; there is no iteration.
#'
#' \strong{Assumptions.} Those of Curran et al. (1998): transfer,
#' persistence and recovery independent; loss hour by hour at the drawn
#' rates; the time since the offence of the stated law. The answer is
#' only as good as the parameter ranges, which come from experiments
#' rather than from the case.
#'
#' @param par The 17 parameters, in order: `lam`, `lsd` (transfer amount
#'   N(lam, lsd^2), used as its absolute value), `d` (distance scale), `Q`
#'   (share of high-persistence fragments), `l0`, `u0` (first-hour loss of
#'   the others, uniform), `ls0`, `us0` (of the high-persistence ones),
#'   `lj`, `uj` and `lsj`, `usj` (each later hour), `lR`, `uR` (share
#'   recovered), `lt`, `ut` (hours since the offence: fixed when equal) and
#'   `r` (the negative binomial probability of the time).
#' @param deffect `TRUE` for the distance effect, `FALSE` without it
#'   (default `TRUE`).
#' @param tdist The law of the time when `lt < ut`: `"nb"` (negative
#'   binomial with size `(lt + ut) / 2` and probability `r`), `"nbtrunc"`
#'   (that law on `floor(lt)` to `ceiling(ut)`) or `"unif"` (uniform on those
#'   hours). Default `"nb"`.
#' @param ymax The largest count reported: a whole number from 0, below
#'   67108864 (2^26). Default 20.
#' @param nsim The Monte Carlo draws of the rates: a whole number from 1
#'   (default 1000).
#' @inheritParams nnidx
#' @param hl,nq The quadrature's grid step (1e-4 to 1) and panels (1 to
#'   100000); the defaults resolve the model's usual settings.
#' @return A list: `prob`, a data frame of `y` (0 to `ymax`), `p` and `se`
#'   (the Monte Carlo standard error, 0 when exact); `cut`, the time mass
#'   left out and the intensity mass on the grid.
#' @references Curran, J. M., Triggs, C. M., Buckleton, J. S., Walsh, K. A.
#'   J. and Hicks, T. (1998). Assessing transfer probabilities in a Bayesian
#'   interpretation of forensic glass evidence. *Science and Justice*,
#'   38(1), 15-21. \doi{10.1016/S1355-0306(98)72068-4}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' par <- c(80, 50, 0.5, 0.05, 0.8, 0.9, 0.1, 0.2, 0.4, 0.6, 0.05, 0.1,
#'          0.5, 0.7, 1, 1, 0.5)
#' tfrp(par, ymax = 10, nsim = 100, seed = 1)$prob
#' @export
tfrp <- function(par, deffect = TRUE, tdist = "nb", ymax = 20, nsim = 1000,
                 seed = NULL, hl = 0.02, nq = 256) {
  .Call(C_clab_r_tfrp, par, deffect, tdist, ymax, nsim, seed, hl, nq)
}

#' Lowess smoothing
#'
#' Robust locally weighted regression (Cleveland 1979) with the conventions
#' of the classic implementation, so that the fit equals that of
#' [stats::lowess()]; the fitted values come back in the order of the
#' input, not sorted.
#'
#' @details
#' With the points sorted by \eqn{x} and \eqn{q = \max(\min(\lfloor f n +
#' 10^{-7} \rfloor, n), 2)}{q = max(min(floor(f n + 1e-7), n), 2)}, the
#' fit at \eqn{x_i} is the weighted least-squares line through the
#' \eqn{q} nearest points, evaluated at \eqn{x_i}, with tricube weights
#' \deqn{w_j = \delta_j \Big(1 - \Big(\frac{|x_j - x_i|}{h_i}\Big)^3\Big)^3
#' \quad (|x_j - x_i| \le 0.999\,h_i;\ w_j = \delta_j \text{ when } |x_j -
#' x_i| \le 0.001\,h_i),}{w_j = delta_j (1 - (|x_j - x_i| / h_i)^3)^3 for
#' |x_j - x_i| <= 0.999 h_i (delta_j alone within 0.001 h_i), 0
#' beyond,}
#' \eqn{h_i} the distance to the farthest of the \eqn{q} points and
#' \eqn{\delta_j}{delta_j} the robustness weights (1 in the first pass).
#' After each pass, with residuals \eqn{e_j} and \eqn{s = 6\,
#' \mathrm{median}|e_j|}{s = 6 median |e_j|},
#' \deqn{\delta_j = \big(1 - (e_j / s)^2\big)^2 \quad (|e_j| \le 0.999 s),
#' \quad 1 \quad (|e_j| \le 0.001 s), \quad 0 \text{ otherwise}}{delta_j
#' = (1 - (e_j / s)^2)^2 for |e_j| <= 0.999 s, 1 within 0.001 s, 0
#' beyond,}
#' and the fit is repeated, `iter` times in all after the first (sooner
#' when \eqn{s < 10^{-7}}{s < 1e-7} times the mean \eqn{|e_j|}). Points
#' within `delta` of the last point fitted are not fitted but linearly
#' interpolated (ties in \eqn{x} share the fit). These are the
#' conventions of `clowess`, the C code behind [stats::lowess()], whose
#' fitted values this function reproduces in input order.
#'
#' \strong{Notation.} Points \eqn{(x_j, y_j)}, \eqn{j = 1, \dots, n}{j =
#' 1, ..., n}, \eqn{f} the span, \eqn{e_j} the residuals of a pass.
#'
#' \strong{Algorithm.} As above: one pass of weighted local lines, then
#' `iter` robustness passes; fixed work, no convergence test beyond the
#' early stop when the residuals vanish.
#'
#' \strong{Assumptions.} A smooth mean of \eqn{y} in \eqn{x}; no
#' standard errors or bands are returned.
#'
#' @param x,y The points: finite numbers of equal length.
#' @param f The share of points in each neighbourhood: positive (default `2/3`).
#' @param iter The number of robustness steps: a whole number from 0
#'   (default 3).
#' @param delta Points within `delta` of the last fitted one are
#'   interpolated: `NULL` for 1 per cent of the range of `x`, or a number
#'   from 0.
#' @return A numeric vector of fitted values, one per point in input order.
#' @references Cleveland, W. S. (1979). Robust locally weighted regression
#'   and smoothing scatterplots. *Journal of the American Statistical
#'   Association*, 74(368), 829-836. \doi{10.1080/01621459.1979.10481038}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lwss(c(3, 1, 2, 5, 4), c(2, 1, 3, 6, 4))
#' @export
lwss <- function(x, y, f = 2 / 3, iter = 3, delta = NULL) {
  .Call(C_clab_r_lwss, x, y, f, iter, delta)
}

#' The Chumbley score for two tool-mark profiles
#'
#' Compares two striated tool-mark profiles by the deterministic Chumbley
#' score (Chumbley et al. 2010; Hadler and Morris 2018): each profile is
#' trimmed and detrended by its lowess smooth, the pair of windows of
#' `wopt` points with the largest correlation fixes the shift, and windows
#' of `wval` points at that shift are compared with windows at other
#' shifts by a standardised Wilcoxon rank-sum statistic. The validation
#' windows are stepped by `wval` from the best pair as the authors' own
#' implementation steps them (toolmaRk 0.0.2, `chumbley_non_random()`,
#' whose values this function reproduces): with windows numbered from 1 to
#' \eqn{n_r}{nr} by their start, a step backward is taken while the next
#' start is at least 1, a step forward while it is below
#' \eqn{n_r}{nr}, so the window flush with the end of a profile is never
#' used while the one flush with its start is. Hadler and Morris (2018,
#' p. 851) fix only steps of `wval` from the best pair with no pixel
#' shared between windows; which boundary windows are used is not stated
#' there. The asymmetry is that of the reference software and is kept.
#'
#' VanderPlas et al. (2020, ch. 16, sec. 16.3) list the Chumbley score among the
#' methods that measure the similarity of two marks from 2D and 3D images.
#'
#' @details
#' \strong{Detrending.} Each profile of length \eqn{n} is trimmed to the
#' positions \eqn{\mathrm{round}(0.01 n)}{round(0.01 n)} (at least 1) to
#' \eqn{\mathrm{round}(0.99 n)}{round(0.99 n)} (R's rounding, halves to
#' even), and its residuals from [lwss()] against \eqn{1, \dots, m}{1,
#' ..., m} (span `coarse`, 3 robustness steps, `delta` \eqn{0.01(m -
#' 1)}{0.01 (m - 1)}) are kept: \eqn{y^{(1)}}{y1} and \eqn{y^{(2)}}{y2}.
#'
#' \strong{Optimisation.} With \eqn{\rho(i, j; w)}{rho(i, j; w)} the
#' Pearson correlation of \eqn{y^{(1)}_{i..i+w-1}}{y1[i .. i + w - 1]}
#' and \eqn{y^{(2)}_{j..j+w-1}}{y2[j .. j + w - 1]}, the pair
#' \eqn{(i^*, j^*) = \arg\max_{i,j} \rho(i, j; w_{opt})}{(i*, j*) =
#' argmax rho(i, j; wopt)} is found over all windows (the smallest
#' \eqn{i}, then \eqn{j}, among equal values); windows whose spread is at
#' the rounding level of the profile are left out.
#'
#' \strong{Validation.} Windows of \eqn{w_{val}}{wval} points are taken
#' in steps of \eqn{w_{val}}{wval} from the best pair: at the same shift
#' \eqn{j - i = j^* - i^*}{j - i = j* - i*} (forward from the end of the
#' best windows and backward from their start), giving the correlations
#' \eqn{s_1, \dots, s_{n_s}}{s_1, ..., s_ns}, and along the anti-diagonal
#' through the best pair (one profile moving forward, the other back),
#' giving \eqn{d_1, \dots, d_{n_d}}{d_1, ..., d_nd}. With
#' \eqn{N = n_s + n_d}{N = ns + nd}, \eqn{R_k} the mid-ranks of
#' all \eqn{N} correlations and \eqn{W} the sum of the ranks of the
#' \eqn{s}'s,
#' \deqn{u = \frac{W - n_s (N + 1)/2}{\sqrt{\frac{n_s n_d}{N(N -
#' 1)}\sum_k R_k^2 - \frac{n_s n_d (N + 1)^2}{4(N - 1)}}}, \qquad p =
#' 1 - \Phi(u),}{u = (W - ns (N + 1) / 2) / sqrt(ns nd / (N (N - 1)) sum
#' R_k^2 - ns nd (N + 1)^2 / (4 (N - 1))), p = 1 - Phi(u),}
#' the Wilcoxon rank-sum statistic standardised with its tie-corrected
#' variance, referred to the standard normal (an approximation: the
#' correlations of overlapping profiles are not independent, and
#' \eqn{n_s}{ns}, \eqn{n_d}{nd} are often small). Large \eqn{u} means the
#' same-shift windows agree better than the others, as for marks made by
#' one tool. \eqn{u} and \eqn{p} are `NaN` when either set is empty.
#' Profiles shorter than `wopt` after trimming are refused.
#'
#' \strong{Notation.} Profiles \eqn{a} (length \eqn{n_1}) and \eqn{b}
#' (\eqn{n_2}) as above; windows are numbered from 1 by their first
#' position.
#'
#' \strong{Algorithm.} All \eqn{c_1 c_2}{c1 c2} window pairs of the
#' optimisation step are scanned one lag at a time with running cross
#' products (recomputed exactly every 128 steps), \eqn{O(c_1 c_2)}{O(c1
#' c2)}. In the validation step a window at the same shift is taken while
#' its start is below the number of windows of each profile, so a window
#' that ends exactly at the end of a profile is not used. Midranks give
#' the ties.
#'
#' \strong{Assumptions.} The two marks are of comparable resolution and
#' scale and differ by a shift only (no stretch or rotation); the normal
#' reference treats the window correlations as independent, which they
#' are not.
#'
#' @param a,b The two profiles: finite numbers (heights along the mark).
#' @param wopt,wval The window lengths of the optimisation and validation
#'   steps: whole numbers from 2 with `wval <= wopt`.
#' @param coarse The lowess span of the detrending: positive (default 0.25).
#' @return A named numeric vector: `nsame`, `ndiff` (window pairs used),
#'   `u` (the statistic) and `p` (its upper normal tail; `NaN` when either
#'   set is empty).
#' @references Chumbley, L. S., Morris, M. D., Kreiser, M. J. et al.
#'   (2010). Validation of tool mark comparisons obtained using a quantitative,
#'   comparative, statistical algorithm. *Journal of Forensic Sciences*,
#'   55(4), 953-961. \doi{10.1111/j.1556-4029.2010.01424.x}
#'
#'   Hadler, J. R. and Morris, M. D. (2018). An improved version of a
#'   tool mark comparison algorithm. *Journal of Forensic Sciences*, 63(3),
#'   849-855. \doi{10.1111/1556-4029.13640}
#'
#'   VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
#'   (2020). An introduction to firearms examination for researchers in
#'   statistics. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
#'   *Handbook of Forensic Statistics*, chapter 16. Chapman and Hall/CRC, Boca
#'   Raton. \doi{10.1201/9780367527709-16}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' m <- cumsum(rnorm(700))
#' a <- m[1:600] + rnorm(600, sd = 0.2)
#' b <- m[51:650] + rnorm(600, sd = 0.2)
#' chmb(a, b, wopt = 120, wval = 30)
#' @export
chmb <- function(a, b, wopt, wval, coarse = 0.25) {
  .Call(C_clab_r_chmb, a, b, wopt, wval, coarse)
}

#' Local Getis-Ord Gi* on a grid of counts
#'
#' The local statistic Gi* of Getis and Ord (1992; Ord and Getis 1995) for
#' each cell of a grid of counts, with binary weights on the cells within
#' `rad` cell widths (`rad = 1.5`: the 3 by 3 block, cell included), its
#' normal p-value and Benjamini-Hochberg q-value, a conditional permutation
#' p-value, and an exposure-aware version: given the total, the count of a
#' neighbourhood is binomial with the neighbourhood's share of the exposure
#' under complete spatial randomness, so cells overhanging the study area
#' neither inflate the mean nor get flagged. No threshold is applied.
#'
#' Over the \eqn{m} cells with positive exposure, with counts \eqn{x_j},
#' mean \eqn{\bar x}{xbar} and \eqn{s^2 = \sum_j x_j^2 / m - \bar x^2}{s^2 =
#' sum_j x_j^2 / m - xbar^2}, let \eqn{G_i} be the total count of the
#' \eqn{W_i} cells of the neighbourhood of cell \eqn{i} (inside the grid
#' and the window). The classic statistic is
#' \deqn{z_i = \frac{G_i - W_i \bar x}{s \sqrt{(m W_i - W_i^2) / (m -
#'   1)}},}{z_i = (G_i - W_i xbar) / (s sqrt((m W_i - W_i^2) / (m - 1))),}
#' `pz` its two-sided normal p-value. With \eqn{N = \sum_j x_j}{N = sum_j x_j}
#' and
#' \eqn{P_i} the neighbourhood's share of the exposure,
#' \eqn{ze = (G_i - N P_i) / \sqrt{N P_i (1 - P_i)}}{ze = (G_i - N P_i) /
#' sqrt(N P_i (1 - P_i))} and `pe` is twice the smaller exact
#' Binomial\eqn{(N, P_i)} tail at \eqn{G_i}, at most 1. The permutation
#' p-value keeps the cell's own count and draws its \eqn{W_i - 1}
#' neighbours from the other counts: \eqn{(1 + \#\{|G^* - W_i \bar x| \ge
#' |G_i - W_i \bar x|\}) / (nsim + 1)}{(1 + #(|G* - W_i xbar| >= |G_i - W_i
#' xbar|)) / (nsim + 1)}. The q-values are those of Benjamini and Hochberg
#' (1995) over the cells with a p-value. A flagged cell is a place to look
#' at, not proof of a cause.
#'
#' \strong{Notation.} Cells \eqn{j} of the grid (rows by columns); the
#' \eqn{m} cells with positive exposure \eqn{e_j} (all when `ex` is
#' `NULL`); the neighbourhood of cell \eqn{i}, the cells with positive
#' exposure whose centres lie within `rad` cell widths of its centre
#' (itself included), \eqn{W_i} of them; \eqn{P_i = \sum_{j \in
#' \mathrm{nbr}(i)} e_j / \sum_j e_j}{P_i = sum over the neighbourhood of
#' e_j / sum_j e_j}.
#'
#' \strong{Algorithm.} Closed form for `gz` and `ze`; `pe` by the exact
#' binomial tails; the permutation step keeps one permutation of the
#' other \eqn{m - 1} counts and redraws \eqn{W_i - 1} of them by a partial
#' Fisher-Yates shuffle for each of the `nsim` draws (the package's
#' generator, seeded by `seed`).
#'
#' \strong{Assumptions.} `gz` and `pz` refer to a normal approximation
#' of the classic statistic under randomisation of the counts; `ze` and
#' `pe` to complete spatial randomness given the total, with intensity
#' proportional to exposure. Neighbouring cells share counts, so the
#' tests of nearby cells are dependent; the q-values assume the
#' Benjamini-Hochberg conditions (independence or positive dependence).
#'
#' Errors: counts that are not whole numbers from 0, negative or
#' non-finite exposure, fewer than 2 cells with exposure, `rad` outside 0
#' to 1000.
#'
#' @param cnt Counts per cell: a matrix of whole numbers from 0.
#' @param ex `NULL` for equal exposure, or a matrix of the same dimensions:
#'   each cell's exposure (its area inside the study window, say), 0 for a
#'   cell outside (its results are `NaN`).
#' @param rad The neighbourhood radius in cell widths, from 0 to 1000 (1:
#'   the cell and its four rook neighbours; 1.5: the queen neighbourhood).
#'   Default 1.5.
#' @param nsim The number of permutations: a whole number from 0.
#'   Default `0` (no permutations).
#' @inheritParams nnidx
#' @return A data frame with one row per cell (down the columns of `cnt`):
#'   `row`, `col`, `gz` (the classic Gi* z), `pz`, `qz`, `pp` (the
#'   permutation p-value, `NaN` without permutations), `ze` (the
#'   exposure-aware z), `pe` (its exact two-sided binomial p-value) and
#'   `qe`.
#' @references Getis, A. and Ord, J. K. (1992). The analysis of spatial
#'   association by use of distance statistics. *Geographical Analysis*,
#'   24(3), 189-206. \doi{10.1111/j.1538-4632.1992.tb00261.x}
#'
#'   Ord, J. K. and Getis, A. (1995). Local spatial autocorrelation
#'   statistics: distributional issues and an application. *Geographical
#'   Analysis*, 27(4), 286-306. \doi{10.1111/j.1538-4632.1995.tb00912.x}
#'
#'   Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery
#'   rate: a practical and powerful approach to multiple testing. *Journal
#'   of the Royal Statistical Society, Series B*, 57(1), 289-300.
#'   \doi{10.1111/j.2517-6161.1995.tb02031.x}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' m <- matrix(rpois(100, 2), 10)
#' m[4:5, 4:5] <- 9
#' g <- gstr(m)
#' g[g$qe < 0.05, ]
#' @export
gstr <- function(cnt, ex = NULL, rad = 1.5, nsim = 0, seed = NULL) {
  .Call(C_clab_r_gstr, cnt, ex, rad, nsim, seed)
}

#' Andresen's spatial point pattern test
#'
#' Compares where two point patterns fall over the same areal units
#' (Andresen 2009): for each unit, the difference between its share of the
#' test pattern `b` and its share of the base pattern `a`, with a bootstrap
#' p-value from multinomial resamples of each pattern; the S index is the
#' share of units whose difference is not significant (1: the patterns are
#' alike everywhere).
#'
#' With totals \eqn{N_a}, \eqn{N_b} over the units used and \eqn{c} =
#' `scale`, unit \eqn{i} has \eqn{D_i = c (b_i / N_b - a_i / N_a)}. Each
#' resample draws \eqn{N_a} points over the units with probabilities
#' \eqn{a_i / N_a}, and \eqn{N_b} with \eqn{b_i / N_b}; with
#' \eqn{\bar D_i^*}{Dbar*_i} the mean of the resampled differences,
#' \deqn{p_i = \frac{1 + \#\{|D_i^* - \bar D_i^*| \ge |D_i|\}}{nboot +
#'   1}.}{p_i = (1 + #(|D_i* - mean D_i*| >= |D_i|)) / (nboot + 1).}
#' Over the \eqn{E} eligible units (not empty in both) with \eqn{F}
#' flagged at \eqn{p_i \le \alpha}{p_i <= alpha}, \eqn{S = 1 - F / E},
#' \eqn{z = (S - (1 - \alpha)) / \sqrt{\alpha (1 - \alpha) / E}}{z = (S - (1 -
#' alpha)) / sqrt(alpha (1 - alpha) / E)} and
#' \eqn{p = P(X \ge F)}{p = P(X >= F)}, \eqn{X} Binomial\eqn{(E, \alpha)}{(E,
#' alpha)}. Units are
#' tested one by one, so about \eqn{\alpha E}{alpha E} flags are expected when
#' the
#' patterns are alike.
#'
#' \strong{Notation.} Units \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' counts \eqn{a_i} (base) and \eqn{b_i} (test); the units used are those
#' with neither count missing; a unit is eligible when \eqn{a_i + b_i >
#' 0}{a_i + b_i > 0}.
#'
#' \strong{Algorithm.} Each resample draws the two multinomials by
#' Walker's alias method (the package's generator seeded by `seed`). The
#' resamples are streamed twice from the same seed, the first time for
#' \eqn{\bar D_i^*}{Dbar*_i}, the second to count the centred resamples,
#' so memory is linear in the number of units.
#'
#' \strong{Assumptions.} Points independent given their unit shares (the
#' multinomial); the per-unit tests are not adjusted for multiplicity, and
#' the binomial `p` treats the units' flags as independent, which the
#' fixed totals make only approximately true.
#'
#' Errors: counts that are not whole numbers from 0, `nboot` below 1,
#' `alpha` outside (0, 1), `scale` not positive.
#'
#' @param a,b The counts of the base and the test pattern by unit: whole
#'   numbers from 0; `NA` in either leaves the unit out (counted, never
#'   taken as 0).
#' @param nboot The number of bootstrap resamples: a whole number from 1
#'   (default 200).
#' @inheritParams nnidx
#' @param alpha The level of each unit's test, strictly between 0 and 1
#'   (default 0.05).
#' @param scale The multiplier of the differences (100: percentage points).
#'   Default 100.
#' @return A list: `units`, a data frame with one row per unit of `diff`, `p`
#'   and `flag` (the sign of a significant difference, 0 otherwise; `NaN`
#'   without a p-value); `glob`, a named vector: units `left` out, `empty` in
#'   both, `elig`ible and `flagged`, the S index `s`, its `z` against
#'   `1 - alpha`, the exact `p` of so many flags and `nboot`.
#' @references Andresen, M. A. (2009). Testing for similarity in area-based
#'   spatial patterns: a nonparametric Monte Carlo approach. *Applied
#'   Geography*, 29(3), 333-345. \doi{10.1016/j.apgeog.2008.12.004}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' a <- rpois(30, 10)
#' b <- rpois(30, 10)
#' sptst(a, b, nboot = 199, seed = 1)$glob
#' @export
sptst <- function(a, b, nboot = 200, seed = NULL, alpha = 0.05,
                  scale = 100) {
  .Call(C_clab_r_sptst, a, b, nboot, seed, alpha, scale)
}
