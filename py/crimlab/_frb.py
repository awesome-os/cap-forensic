# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Forensic statistics from the Handbook of Forensic Statistics (Banks,
Kafadar, Kaye and Tackett, eds., 2020) through clab_jrun() (cli/jfrb.inc):
the functions of R of the same names, as in ``_j``. R alone computes
``glsmch(sim=)``, ``gmmubm()`` started from k-means (give ``init``) and
``dtamet(method="ml")``; ``bnet()`` and ``abcbf()`` are R only."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def cnsamp(z: Any, n: Any, thr: Any = 0.95, a: Any = 1, b: Any = 1, loss: Any = None,
           nc: Any = None, prob: Any = 0.95) -> Any:
    r"""Bayesian inspection of a consignment.

    The arguments and the result are those of R's ``cnsamp()``: see its help
    page. ``loss`` left out is ``[1, 1]``.


    .. rdoc begin

    Parameters
    ----------
    z
        Number of inspected units found positive: one whole number from 0 to ``n``.
    n
        Number of units inspected: one whole number, at least 0.
    thr
        The threshold proportion :math:`\theta^*`: one number strictly between 0 and 1.
        Default ``0.95``.
    a
        Parameters of the beta prior: positive numbers (1 and 1: the uniform prior).
        Defaults ``a = 1``, ``b = 1``.
    b
        Parameters of the beta prior: positive numbers (1 and 1: the uniform prior).
        Defaults ``a = 1``, ``b = 1``.
    loss
        Two positive numbers: :math:`l_1`, the loss of deciding
        :math:`\theta \le \theta^*` when it is not, and :math:`l_2`, the loss of deciding
        :math:`\theta > \theta^*` when it is not. Default ``c(1, 1)``.
    nc
        ``NULL`` for a large consignment, or the number of units in it: a whole number,
        at least 1 and ``n`` (and at most 1e6).
    prob
        The level for ``nreq``: one number strictly between 0 and 1. Default ``0.95``.

    Returns
    -------
    A list: priorNamed numeric ``h1``, ``h2``: the prior probabilities. postNamed
    numeric ``h1``, ``h2``: the posterior probabilities. el0Named numeric ``d1``,
    ``d2``: the prior expected losses. elNamed numeric ``d1``, ``d2``: the posterior
    expected losses. dec0, dec\ ``"d1"`` or ``"d2"``: the decision before and after the
    inspection. evpiThe posterior expected loss of ``dec``. vsi\ ``min(el0) - min(el)``.
    nreqThe number of all-positive units needed for ``prob`` (see Details); ``NA`` past
    2^31 - 1.

    Errors: ``z`` above ``n`` or not whole; ``thr``, ``prob`` not strictly between 0
    and 1; ``a``, ``b``, ``loss`` not positive; ``nc`` below ``n`` or above 1e6.

    .. rdoc end

    Notes
    -----
    :math:`\theta` the proportion of positive units, :math:`H_1:\theta \le
    \theta^*`, :math:`H_2:\theta > \theta^*` (``thr``); :math:`z` positives
    among :math:`n` inspected. Large consignment: :math:`\theta \mid z \sim
    \mathrm{Beta}(a + z, b + n - z)` and :math:`P(H_2 \mid z) = 1 -
    I_{\theta^*}(a + z, b + n - z)`. Consignment of :math:`N` units: the
    positives :math:`Y` among the :math:`N - n` not inspected are
    beta-binomial, :math:`P(Y = y \mid z) = \binom{N-n}{y} B(a + z + y, b +
    n - z + N - n - y) / B(a + z, b + n - z)`, and :math:`P(H_2 \mid z) =
    P(z + Y > \theta^* N)`. Expected losses :math:`EL(d_1) = P(H_2) l_1`,
    :math:`EL(d_2) = P(H_1) l_2`; the smaller is taken (ties: ``"d1"``).
    ``evpi`` :math:`= \min_i EL(d_i)`, ``vsi`` :math:`= \min EL_0 - \min
    EL`. ``nreq``: the least :math:`m` with :math:`P(H_2)` after :math:`m`
    all-positive units at least ``prob`` (doubling, then bisection).
    Taroni, Bozza and Biedermann (2020), sec. 5.3.2.3.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A consignment of units of which an unknown proportion :math:`\theta` is positive.
    :math:`n` units are inspected at random, without replacement, and :math:`z` of them
    are positive. The two propositions are :math:`H_1: \theta \le \theta^*` and
    :math:`H_2: \theta > \theta^*` (``thr``), the two decisions :math:`d_1` (accept
    :math:`H_1`) and :math:`d_2` (accept :math:`H_2`). A correct decision costs 0;
    :math:`l_1` (``loss[1]``) is the loss of :math:`d_1` when :math:`H_2` is true and
    :math:`l_2` (``loss[2]``) that of :math:`d_2` when :math:`H_1` is true (the "0 -
    l_i" loss of Taroni, Bozza and Biedermann).

    **Model**

    Large consignment (``nc = NULL``): :math:`\theta \sim \mathrm{Beta}(\alpha, \beta)` a
    priori (``a``, ``b``) and :math:`z \mid \theta \sim \mathrm{Bin}(n, \theta)`, so that

    .. math::

       \theta \mid z \sim \mathrm{Beta}(\alpha + z, \beta + n - z), \quad P(H_2 \mid z) = 1 - I_{\theta^*}(\alpha + z, \beta + n - z),

    :math:`I_x` the regularised incomplete beta function (``pbeta``).

    Consignment of :math:`N` units (``nc``): :math:`\theta = X / N` with :math:`X` the
    number of positive units. The superpopulation proportion has the beta prior, so
    that the number :math:`Y` of positive units among the :math:`N - n` not inspected is,
    given :math:`z`, beta-binomial:

    .. math::

       P(Y = y \mid z) = \binom{N - n}{y} \frac{B(\alpha + z + y, \beta + n - z + N - n - y)}{B(\alpha + z, \beta + n - z)}, \quad y = 0, \dots, N - n,

    and :math:`P(H_2 \mid z) = P(z + Y > \theta^* N \mid z)`. The prior probabilities are the same
    expressions with :math:`n = z = 0`. (:math:`\theta^* N` within :math:`10^{-9}` of a
    whole number is taken as that number, so that 0.95 x 100 is 95.)

    **Expected loss and decision**

    .. math::

       \mathrm{EL}(d_1) = P(H_2) \, l_1, \quad \mathrm{EL}(d_2) = P(H_1) \, l_2;

    the decision with the smaller expected loss is taken, :math:`d_1` exactly when
    :math:`P(H_2) < l_2 / (l_1 + l_2)` (a tie, :math:`P(H_2) = l_2 / (l_1 + l_2)`, is reported as
    ``"d1"``). ``el0`` and ``dec0`` use the prior, ``el`` and ``dec`` the posterior.
    ``evpi`` is the expected loss of the posterior optimal decision,
    :math:`\min_i \mathrm{EL}(d_i)`: what perfect knowledge of :math:`\theta` would
    save, since a correct decision costs 0. ``vsi``, the value of the sample
    information as Taroni, Bozza and Biedermann define it, is
    :math:`\min_i \mathrm{EL}_0(d_i) - \min_i \mathrm{EL}(d_i)`; for one realised sample it
    can be negative (the expected value over samples, EVSI, is not computed).

    **Sample size**

    ``nreq`` is the smallest :math:`m \ge 0` such that, from the prior (not from ``z``
    and ``n``), the posterior probability of :math:`H_2` after :math:`m` inspected
    units all found positive is at least ``prob``:
    :math:`1 - I_{\theta^*}(\alpha + m, \beta) \ge p` for a large consignment,
    :math:`P(m + Y_m > \theta^* N) \ge p` with
    :math:`Y_m \sim \mathrm{BetaBin}(N - m, \alpha + m, \beta)` for :math:`N` units. Both
    probabilities increase with :math:`m`; the search doubles :math:`m` until the level
    is reached and then bisects, exact in whole numbers. Under the uniform prior and a
    large consignment it is the smallest :math:`m` with :math:`1 - (\theta^*)^{m + 1} \ge p`:
    58 for :math:`\theta^* = p = 0.95`. For a large consignment and :math:`\beta` small the
    level may need more units than :math:`2^{31}`; ``nreq`` is then ``NA``.

    **Algorithm**

    The posterior is :math:`\mathrm{Beta}(\alpha + z, \beta + n - z)`; :math:`P(H_2)` is the
    regularised incomplete beta function (``pbeta()``), or for a finite consignment the
    beta-binomial tail summed term by term over the :math:`N - n` units not inspected.
    The expected losses and decisions follow in closed form. ``nreq``:
    :math:`m = 1, 2, 4, \dots` until the level is reached (or :math:`m` passes
    :math:`2^{31}`, then ``NA``), then bisection on the whole numbers between the last
    two values.

    **Assumptions and what is not done**

    The inspected units are a simple random sample of the consignment and each is
    classified without error. The prior is the user's: the decision can change with it,
    as the worked example shows. Expected values of sample information over the
    possible outcomes (EVSI, ENVSI), costs of inspection, and sample sizes that allow
    some negatives are not computed.

    **Worked example**

    Taroni, Bozza and Biedermann (2020, sec. 5.3.2.3): before any inspection, uniform
    prior, :math:`\theta^* = 0.95`, :math:`l_1 = l_2 = 100000`:
    :math:`\mathrm{EL}(d_1) = 5000`, :math:`\mathrm{EL}(d_2) = 95000`, :math:`d_1`; with a
    Beta(3, 0.3) prior :math:`P(H_2) = 0.595` ("approximately 0.6"), 59.5K against 40.5K
    (printed 60K and 40K from the rounded probability), :math:`d_2`.

    **References**

    Taroni, F., Bozza, S. and Biedermann, A. (2020). Decision theory. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
    103-130. Chapman and Hall/CRC, Boca Raton. Section 5.3.2.3.
    `https://doi.org/10.1201/9780367527709-5
    <https://doi.org/10.1201/9780367527709-5>`__

    Aitken, C. G. G. (1999). Sampling: how big a sample? *Journal of Forensic
    Sciences*, 44(4), 750-760. `https://doi.org/10.1520/jfs14549j
    <https://doi.org/10.1520/jfs14549j>`__

    .. rdoc end

    """
    return jcall("cnsamp", z=z, n=n, thr=thr, a=a, b=b, loss=loss, nc=nc, prob=prob)


def ewacc(x: Any, p1: Any, p2: Any, a1: Any, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Probability that an eyewitness identification is accurate.

    Arguments and result as R's ``ewacc()``.


    .. rdoc begin

    Parameters
    ----------
    x
        Whether each witness chose someone: ``TRUE``/``FALSE`` or 1/0.
    p1
        Probability of choosing the target when present: one number, or one per
        witness, from 0 to 1.
    p2
        Probability of choosing a filler when the target is present: as ``p1``, with
        ``p1 + p2`` at most 1.
    a1
        Probability of choosing no one when the target is absent: as ``p1``.
    level
        Level of the likelihood-ratio interval for :math:`\theta`: one number strictly
        between 0 and 1. Default ``0.95``.
    narm
        ``TRUE`` to drop witnesses with a missing value in any argument; ``FALSE`` (the
        default) refuses them.

    Returns
    -------
    A list: theta\ :math:`\hat\theta`, the estimated probability that a lineup holds
    the culprit. seIts standard error from the observed information (``NA`` at 0 or 1).
    ciNamed ``lo``, ``hi``: the likelihood-ratio interval. accEach witness's estimated
    probability of an accurate decision. loglik\ :math:`\ell(\hat\theta)`. nWitnesses
    used.

    Errors: probabilities outside 0 to 1 or ``p1 + p2`` above 1; lengths other than 1 or
    the number of witnesses; every :math:`b_i = 0` (:math:`\theta` not identified); a
    choice of probability 0 for every :math:`\theta`.

    .. rdoc end

    Notes
    -----
    :math:`P(x_i = 1) = a_i + b_i\theta`, :math:`a_i = 1 - a_{1i}`,
    :math:`b_i = p_{1i} + p_{2i} + a_{1i} - 1`; :math:`\hat\theta` maximises
    the concave :math:`\ell(\theta) = \sum x_i \log(a_i + b_i\theta) + (1 -
    x_i)\log(1 - a_i - b_i\theta)` on :math:`[0, 1]` (bisection on the score
    to :math:`10^{-14}`), :math:`P(\mathrm{Acc}_i) = p_{1i}\hat\theta +
    a_{1i}(1 - \hat\theta)`. ``se`` from the observed information (None at 0
    or 1); ``ci`` the likelihood-ratio interval :math:`2(\ell(\hat\theta) -
    \ell(\theta)) \le \chi^2_{1,\mathrm{level}}`. Liu, Kafadar, Garrett and
    Yaffe (2020), sec. 21.7, eq. 21.29-21.36.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Witnesses :math:`i = 1, \dots, n`, each shown one lineup; :math:`T = 1` when the lineup
    holds the culprit (target present, TP) and :math:`T = 0` when not (TA), with
    :math:`\theta = P(T = 1)` the same for all, the unknown. :math:`x_i = 1` when witness
    :math:`i` chose someone (target or filler) and 0 when not; this is always observed,
    :math:`T` is not. Fixed, known for each witness (in practice from classifiers
    fitted to experimental data): :math:`p_{1i} = P(\text{choose target} \mid TP)`,
    :math:`p_{2i} = P(\text{choose filler} \mid TP)` and
    :math:`a_{1i} = P(\text{no choice} \mid TA)`. (The handbook's eq. 21.29 writes the third
    TP probability with a factor :math:`P(TP)`; with :math:`p_1 + p_2 + p_3 = 1` it is
    :math:`P(\text{no choice} \mid TP)`, as used here.) An accurate decision is choosing
    the target when it is present or choosing no one when it is absent.

    **Estimator**

    .. math::

       P(x_i = 1) = a_i + b_i \theta, \quad a_i = 1 - a_{1i}, \quad b_i = p_{1i} + p_{2i} + a_{1i} - 1,

    .. math::

       \ell(\theta) = \sum_{i} x_i \log(a_i + b_i \theta) + (1 - x_i) \log(1 - a_i - b_i \theta),

    and :math:`\hat\theta = \arg\max_{0 \le \theta \le 1} \ell(\theta)` (eq. 21.33-21.36).
    Each term is the logarithm of a linear function, so :math:`\ell` is concave and the
    maximum is unique when some :math:`b_i \ne 0`; it is at 0 or 1 when the score
    :math:`\ell'(\theta) = \sum_i x_i b_i / (a_i + b_i \theta) - (1 - x_i) b_i / (1 - a_i - b_i \theta)`
    does not change sign on :math:`[0, 1]`. Then

    .. math::

       P(\mathrm{Acc}_i) = p_{1i} \hat\theta + a_{1i} (1 - \hat\theta)

    (eq. 21.32).

    **Standard error and interval**

    ``se`` is :math:`(-\ell''(\hat\theta))^{-1/2}`, the observed information, with
    :math:`-\ell''(\theta) = \sum_i b_i^2 [x_i / (a_i + b_i \theta)^2 + (1 - x_i) / (1 - a_i - b_i \theta)^2]`;
    ``NA`` when :math:`\hat\theta` is 0 or 1. The interval ``ci`` is the
    likelihood-ratio interval
    :math:`\{\theta \in [0, 1] : 2(\ell(\hat\theta) - \ell(\theta)) \le \chi^2_{1, \mathrm{level}}\}`,
    its ends found by root finding (tolerance 1e-12), cut at 0 and 1; it is asymptotic
    (the handbook gives no interval). ``acc`` carries no interval.

    **Algorithm**

    Bisection on the sign of the score over :math:`[0, 1]` (the score decreases), to an
    interval width of :math:`10^{-14}`: O(n) per step, about 50 steps. Witnesses with
    :math:`b_i = 0` add nothing to the score (their choice carries no information on
    :math:`\theta`).

    **Assumptions and what is not done**

    The witnesses are independent given :math:`\theta`, and share one :math:`\theta`;
    the :math:`p_{1i}, p_{2i}, a_{1i}` are taken as known, so their own estimation error
    is not in ``se`` or ``ci``. Fitting the classifiers that give them is left to the
    user (for example with ``lgtreg()``). Whether the chosen person was the target or a
    filler is not used, as in the handbook (it is not observed in casework). Missing
    values: refused, or dropped row-wise with ``narm = TRUE``.

    **References**

    Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing new
    statistical approaches to eyewitness evidence. In Banks, D., Kafadar, K., Kaye, D.
    H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 499-539. Chapman and
    Hall/CRC, Boca Raton. Section 21.7. `https://doi.org/10.1201/9780367527709-21
    <https://doi.org/10.1201/9780367527709-21>`__

    .. rdoc end

    """
    return jcall("ewacc", x=x, p1=p1, p2=p2, a1=a1, level=level, narm=narm)


def glsmch(k: Any, r: Any, nsd: Any = 4, rsd: Any = 0.03, mthd: Any = "astm",
           level: Any = 0.95, log: Any = False, sim: Any = None) -> Any:
    r"""Glass elemental comparison: ASTM match interval, t intervals, T2.

    Arguments and result as R's ``glsmch()``; a ``sim`` other than None is
    refused, as on the command line (it needs R's random streams).


    .. rdoc begin

    Parameters
    ----------
    k
        Known-source replicates: a numeric matrix or data frame, one row per replicate,
        one column per element (named or not), at least two rows.
    r
        Recovered fragment: a matrix of replicates with the columns of ``k``, or a
        vector of its mean concentrations (one per element).
    nsd
        :math:`k`, the number of SDs of the match interval: positive. Default ``4``.
    rsd
        :math:`c`, the minimum relative SD: at least 0. Default ``0.03``.
    mthd
        ``"astm"``, ``"t"`` or ``"t2"``: the criterion. Default ``"astm"``.
    level
        Level of the ``"t"`` intervals and of the ``"t2"`` test: one number strictly
        between 0 and 1. Default ``0.95``.
    log
        ``TRUE`` to compare natural logarithms (all concentrations then positive).
        Default ``FALSE``.
    sim
        ``NULL``, or a list with ``v`` (the covariance matrix of the log
        concentrations, :math:`p \times p`, positive definite) and optionally ``delta``
        (default ``seq(0, 0.3, by = 0.05)``), ``nrep`` (3), ``nsim`` (10000), ``wdf``
        (``NULL``: no Wishart draw), ``tdf`` (``Inf``: normal; otherwise above 2) and
        ``seed`` (``NULL``: R's generator in its current state).

    Returns
    -------
    A list of class ``glsmch`` (plot method: the match rates of ``sim`` against
    ``delta``, ``plot.glsmch()``): tabData frame by element: ``elem``, ``mean``,
    ``sd``, ``lo``, ``hi``, ``r`` (recovered mean), ``out`` (outside the interval). For
    ``"astm"`` the interval is the match interval; for ``"t"`` and ``"t2"`` it is the t
    interval for the difference of means (``r`` then holds the recovered mean and
    ``mean`` the known one). match\ ``TRUE`` when the criterion finds no difference.
    t2For ``"t2"``: named ``stat`` (:math:`T^2`), ``f``, ``df1``, ``df2``, ``p``;
    otherwise ``NULL``. rateWith ``sim``: data frame ``delta``, ``rate``, ``se``;
    otherwise ``NULL``.

    Errors: non-numeric or missing values; ``r`` with other columns than ``k``; fewer
    than two known replicates; non-positive values with ``log = TRUE``; the ``t2``
    conditions above; ``sim$v`` not a positive-definite p x p matrix.

    .. rdoc end

    Notes
    -----
    ASTM: :math:`s^*_j = \max(c\bar x_j, s_j)` (:math:`\max(c, s_j)` on logs),
    interval :math:`\bar x_j \pm k s^*_j`; match when every recovered mean
    lies inside. ``"t"``: pooled two-sample intervals :math:`\bar x_j - \bar
    y_j \pm t_{m+n-2,(1+\gamma)/2} s_{pj}\sqrt{1/m + 1/n}`. ``"t2"``:
    :math:`T^2 = \frac{mn}{m+n} d^\top S_p^{-1} d`, :math:`F = \frac{m + n -
    p - 1}{(m + n - 2)p} T^2 \sim F_{p, m+n-p-1}`; match when the p-value
    exceeds :math:`1 - \gamma`. Pan, Chen and Kafadar (2020), Table 18.1,
    sec. 18.3-18.4.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`p` elements (columns). The known source gives :math:`m` replicate vectors
    :math:`x_1, \dots, x_m` (rows of ``k``), the recovered fragment :math:`n` replicates
    :math:`y_1, \dots, y_n` (rows of ``r``) or only its mean vector. With ``log = TRUE``
    every concentration is replaced by its natural logarithm first. For element
    :math:`j`: :math:`\bar x_j`, :math:`s_j` the mean and the standard deviation
    (divisor :math:`m - 1`) of the known replicates, :math:`\bar y_j` the recovered mean.
    The estimand of the tests is :math:`\mu_X - \mu_Y`, the difference of the mean
    concentration vectors; equal means do not establish a common source.

    **ASTM match interval (mthd = "astm")**

    .. math::

       s_j^* = \max(c\,\bar x_j, s_j) \text{ (raw) or } \max(c, s_j) \text{ (log)}, \quad L_j = \bar x_j - k s_j^*, \quad U_j = \bar x_j + k s_j^*,

    with :math:`k` = ``nsd`` (4 for E2330 and E2927, 3 for E2926) and :math:`c` =
    ``rsd`` (0.03: the "minimum SD"; on the log scale a relative SD of 3 percent is an
    absolute 0.03, as in Pan and Kafadar's step 3). The fragments are
    "indistinguishable" (``match = TRUE``) when :math:`L_j \le \bar y_j \le U_j` for every
    :math:`j`. The interval uses the SD, not a standard error, and ignores the
    recovered fragment's own variation and the correlation between elements; it has no
    stated error rate.

    **t intervals (mthd = "t")**

    For each element the pooled two-sample interval for :math:`\mu_{Xj} - \mu_{Yj}`,

    .. math::

       \bar x_j - \bar y_j \pm t_{m + n - 2, (1 + \gamma)/2}\, s_{pj} \sqrt{1/m + 1/n}, \quad s_{pj}^2 = \frac{(m - 1) s_{xj}^2 + (n - 1) s_{yj}^2}{m + n - 2},

    :math:`\gamma` = ``level`` (the handbook compares 0.95, 0.998 and 0.999); ``match``
    when every interval holds 0. The handbook shows these intervals (Fig. 18.9) without
    printing their formula; the pooled form above is the textbook one and is this
    function's choice. No multiplicity adjustment is made.

    **Hotelling's T2 (mthd = "t2")**

    With :math:`S_p` the pooled covariance matrix (divisor :math:`m + n - 2`) and
    :math:`d = \bar x - \bar y`,

    .. math::

       T^2 = \frac{m n}{m + n} d^\top S_p^{-1} d, \quad F = \frac{m + n - p - 1}{(m + n - 2) p} T^2 \sim F_{p, m + n - p - 1}

    under :math:`H_0: \mu_X = \mu_Y`, exactly for normal replicates with a common
    covariance (Hotelling 1931); ``p`` is the upper tail. ``match`` when
    :math:`p > 1 - \gamma`. Needs :math:`m + n - 2 \ge p` and :math:`S_p` of full rank; the
    handbook's point is that casework rarely has them.

    **Simulated match rates (sim)**

    ``sim`` gives :math:`V`, a :math:`p \times p` covariance of the log concentrations of
    one replicate. For each :math:`\delta` and each of ``nsim`` runs (Pan, Chen and
    Kafadar 2020, sec. 18.4.1, steps 1-6): (2) when ``wdf`` is given,
    :math:`\hat V_1, \hat V_2` are drawn independently as :math:`W / \nu`,
    :math:`W \sim \mathrm{Wishart}_p(\nu, V)`, :math:`\nu` = ``wdf``, so that their mean
    is :math:`V`; otherwise both are :math:`V`; (3) ``nrep`` known replicates from
    :math:`N_p(0, \hat V_1)`; (5) ``nrep`` recovered replicates from
    :math:`N_p(\delta \mathbf{1}, \hat V_2)`; (4, 6) the criterion ``mthd``, on the log
    scale, decides match or not. The rate is the share of matches; its binomial
    standard error is :math:`\sqrt{r(1 - r)/N}`. With ``tdf`` = :math:`\nu_t` finite,
    each replicate is multivariate t instead: :math:`Z \sqrt{\nu_t / C}`,
    :math:`Z \sim N_p(0, \hat V (\nu_t - 2)/\nu_t)`, :math:`C \sim \chi^2_{\nu_t}`, so that its
    covariance is :math:`\hat V`. The handbook says only that t-distributed data were
    used; this scaling (and a shared :math:`C` across the elements of one replicate) is
    this function's choice, so rates under t need not equal the published tables. The
    rate at :math:`\delta = 0` is one minus the false exclusion rate; at :math:`\delta > 0`
    it is the false inclusion rate for that difference. A relative difference of
    :math:`e^\delta - 1` on the raw scale corresponds to :math:`\delta`.

    **Edge cases and what is not done**

    Zero SDs are floored by ``rsd``; negative lower limits are kept as computed. ``t``
    and ``t2`` need replicates of the recovered fragment (a matrix ``r``); ``t2``
    refuses :math:`m + n - 2 < p` and a singular pooled covariance (naming the reason).
    Missing values are refused. Estimating :math:`V` from a database (pooled
    within-sample covariances) is left to the user. Likelihood ratios for glass are in
    ``tlvc()`` and ``tlvlr()``.

    **Algorithm**

    Closed forms for the three criteria (:math:`T^2` through the Cholesky factor of
    :math:`S_p`, refused when it fails). The simulation draws, for each :math:`\delta`
    and run, the Wishart matrices (when ``wdf`` is given, ``rWishart``) and the normal
    or t replicates from R's generator (``rnorm``, ``rchisq``), then applies the
    criterion: :math:`O(\mathrm{nsim}\, \mathrm{nrep}\, p^2)` per :math:`\delta`.

    **Assumptions**

    Replicates independent within each source; for the t intervals and :math:`T^2`,
    normal replicates with a common variance (covariance) in the two sources; the
    simulated rates assume the given covariance :math:`V` and a constant shift
    :math:`\delta` on every element.

    **References**

    Pan, K., Chen, J. and Kafadar, K. (2020). Forensic glass evidence. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
    411-442. Chapman and Hall/CRC, Boca Raton. Table 18.1 and sections 18.3-18.4.
    `https://doi.org/10.1201/9780367527709-18
    <https://doi.org/10.1201/9780367527709-18>`__

    Pan, K. and Kafadar, K. (2018). Statistical modeling and analysis of trace element
    concentrations in forensic glass evidence. *Annals of Applied Statistics*, 12(2),
    788-814. `https://doi.org/10.1214/18-AOAS1180
    <https://doi.org/10.1214/18-AOAS1180>`__

    Hotelling, H. (1931). The generalization of Student's ratio. *Annals of
    Mathematical Statistics*, 2(3), 360-378. `https://doi.org/10.1214/aoms/1177732979
    <https://doi.org/10.1214/aoms/1177732979>`__

    .. rdoc end

    """
    return jcall("glsmch", k=k, r=r, nsd=nsd, rsd=rsd, mthd=mthd, level=level, log=log,
                 sim=sim)


def adhpmi(temp: Any, dt: Any = 1, ldt: Any = None, udt: Any = None, req: Any = None,
           method: Any = "adh", curv: Any = None, tc: Any = None, tg: Any = None,
           y: Any = None, post: Any = None, nmax: Any = None) -> Any:
    r"""Insect age for a minimum post-mortem interval.

    Arguments and result as R's ``adhpmi()`` (``udt`` None: no upper
    threshold; ``post`` None: NA).


    .. rdoc begin

    Parameters
    ----------
    temp
        Temperatures (degrees Celsius), oldest first, one per step, the last step
        ending at collection: finite numbers.
    dt
        Step length in hours: positive. Default ``1``.
    ldt
        Lower and upper developmental thresholds (``"adh"``): numbers, ``ldt`` below
        ``udt`` (``udt`` may be ``Inf``). Default ``udt = Inf``.
    udt
        Lower and upper developmental thresholds (``"adh"``): numbers, ``ldt`` below
        ``udt`` (``udt`` may be ``Inf``). Default ``udt = Inf``.
    req
        Required ADH for the stage observed (``"adh"``): positive numbers.
    method
        ``"adh"`` (the default) or ``"curve"``.
    curv
        Growth curves (``"curve"``): a numeric matrix, one row per grid time of ``tg``,
        one column per temperature of ``tc``.
    tc
        Temperatures of the columns of ``curv``: increasing, covering every value of
        ``temp``.
    tg
        Times after hatching (hours) of the rows of ``curv``: increasing, at least two.
    y
        Larval lengths measured at collection (``"curve"``), in the units of ``curv``.
    post
        ``TRUE``, ``FALSE`` or ``NA``: whether the larvae were seen to be post-feeding
        (see the growth-curve section). Default ``NA``.
    nmax
        ``NULL`` (every step a candidate start), or the number of most recent steps to
        consider.

    Returns
    -------
    A list of class ``adhpmi`` (plot method ``plot.adhpmi()``). For ``"adh"``: ``adh``,
    a data frame of ``before`` (hours before collection, :math:`j \Delta`) and ``adh``
    (:math:`A_j`); ``start``, the hours before collection at which each ``req`` is
    reached (``NA`` where never). For ``"curve"``, a list: ``start``, the estimated
    hatching time in hours before collection (``NA`` when no start is admissible);
    ``len``, its reconstructed length at collection; ``prof``, a data frame of
    ``before``, ``len``, ``post`` (falling phase at collection), ``crit`` (:math:`Q`)
    and ``ok`` (admissible), one row per candidate.

    .. rdoc end

    Notes
    -----
    ADH: :math:`g_i = \max(0, \min(T_i, U) - L)`, :math:`A_j = \Delta
    \sum_{i=n-j+1}^n g_i`; the start for :math:`R` is :math:`(j - 1)\Delta +
    (R - A_{j-1})/g_{n-j+1}` at the first :math:`A_j \ge R`. Curves: the
    user's curves interpolated linearly in temperature (no registration);
    Euler steps of eq. 19.1, :math:`\ell_{i+1} = \ell_i + \Delta
    \mathcal{L}'_{T_i}(\mathcal{L}_{T_i}^{-1}(\ell_i))`; the start minimises
    :math:`\sum (\ell - Y_i)^2` (eq. 19.3). No interval. Pigoli, Hall and
    Aston (2020), sec. 19.3, 19.6.

    .. rdoc begin

    From the R help page:

    Errors: missing or non-finite temperatures; ``udt`` not above ``ldt``; ``curv`` not
    ``length(tg)`` by ``length(tc)``; ``tc`` or ``tg`` not increasing; a temperature
    outside ``tc``.

    **Setting and notation**

    The temperature series :math:`T_1, \dots, T_n` (``temp``), oldest first, each the
    temperature over a step of :math:`\Delta` hours (``dt``), the last step ending at
    collection. "Hours before collection" of the start of step :math:`i` is
    :math:`(n - i + 1) \Delta`. The temperature is taken as constant within a step.

    **Accumulated degree hours (method = "adh")**

    With lower and upper developmental thresholds :math:`L` (``ldt``) and :math:`U`
    (``udt``), step :math:`i` contributes :math:`g_i \Delta`,
    :math:`g_i = \max(0, \min(T_i, U) - L)` (the "horizontal cut-off" at the upper
    threshold), and

    .. math::

       A_j = \Delta \sum_{i = n - j + 1}^{n} g_i, \quad j = 1, \dots, n,

    is the ADH accumulated over the last :math:`j` steps. For a required amount
    :math:`R` (``req``, from the species' reference data for the stage observed) the
    start is the time :math:`h` before collection at which the backward accumulation
    reaches :math:`R`: with :math:`j` the first step with :math:`A_j \ge R`,

    .. math::

       h = (j - 1) \Delta + (R - A_{j - 1}) / g_{n - j + 1}, \quad A_0 = 0,

    exact under constant temperature within the step; ``NA`` when the series never
    accumulates :math:`R`. Several values of ``req`` (a range for the stage) give
    several starts. ADH divided by 24 are degree days (ADD).

    **Growth-curve reconstruction (method = "curve")**

    The user gives constant-temperature mean growth curves
    :math:`\mathcal{L}_{T^*_k}(u)`, larval length at time :math:`u` after hatching, on
    a common grid :math:`u_1 < \dots < u_G` (``tg``) for temperatures
    :math:`T^*_1 < \dots < T^*_K` (``tc``): ``curv[g, k]``. For a temperature :math:`T`
    between :math:`T^*_k` and :math:`T^*_{k+1}` the curve is interpolated linearly in
    temperature at each grid time,

    .. math::

       \mathcal{L}_T(u_g) = \frac{T^*_{k+1} - T}{T^*_{k+1} - T^*_k} \mathcal{L}_{T^*_k}(u_g) + \frac{T - T^*_k}{T^*_{k+1} - T^*_k} \mathcal{L}_{T^*_{k+1}}(u_g),

    and linearly in :math:`u` between grid times. This differs from the handbook's
    interpolation: Pigoli et al. first register the curves (landmark warping of
    hatching, peak and pupation times) and interpolate the shapes and the warping
    functions separately; without registration, interpolating curves whose peaks fall
    at different times blurs the peak. Give curves at temperatures close enough, or
    already registered, for the interpolation to be adequate. Smoothing the
    experimental data into curves is also left to the user.

    The expected length under the series started at step :math:`s` follows eq. 19.1 by
    Euler steps of :math:`\Delta`:

    .. math::

       \ell_s = \mathcal{L}_{T_s}(u_1), \quad \ell_{i+1} = \ell_i + \Delta \, \mathcal{L}'_{T_i}\big(\mathcal{L}_{T_i}^{-1}(\ell_i)\big), \quad i = s, \dots, n,

    the growth rate of the constant-temperature curve at the point where it has the
    current length. The inverse is taken on the rising part of the curve (up to its
    maximum) while the larva feeds and on the falling part (post-feeding shrinkage)
    once the length has reached the maximum of the current curve; the derivative is the
    slope of the grid segment that holds the length; a length beyond the end of the
    falling part, or a curve with no fall after a reached maximum, grows at rate 0. The
    handbook states the recursion; the phase rule is this function's.

    With measured lengths :math:`Y_1, \dots, Y_m` (``y``) at collection, the criterion
    for a start at step :math:`s` is (eq. 19.3)

    .. math::

       Q(s) = \sum_{i=1}^{m} (\ell_{n+1}(s) - Y_i)^2,

    and the estimate is the admissible :math:`s` minimising it, reported as hours
    before collection; ties go to the latest start. ``post = TRUE`` admits only starts
    whose reconstructed larva is in the falling phase at collection, ``post = FALSE``
    only those still feeding, ``NA`` all. Candidates are the starts of the last
    ``nmax`` steps (all by default). Cost: :math:`O(n^2 G)` for :math:`n` candidate
    starts.

    **Algorithm**

    ``"adh"``: the rates :math:`g_i` are reversed so that the first is the step ending
    at collection, their cumulative sum times :math:`\Delta` gives
    :math:`A_1, \dots, A_n`, and for each value of ``req`` the first :math:`j` with
    :math:`A_j \ge R` is found by a linear scan and the start interpolated within that
    step as above (that step has :math:`g > 0`, since :math:`A_{j-1} < R \le A_j`);
    :math:`O(n)` per value. No iteration.

    ``"curve"``: (1) for every step :math:`i` the curve at :math:`T_i` is formed on the
    grid by the interpolation in temperature (a temperature equal to the last of ``tc``
    takes that column); (2) for each candidate start :math:`s = n, n - 1, \dots` (latest
    first) the Euler recursion runs from :math:`s` to :math:`n` with the phase rule, a
    length within :math:`10^{-9} \max(|\mathcal{L}|_\infty, 1)` of the curve's maximum
    counting as having reached it; (3) :math:`Q(s)` is computed for each, and the
    admissible minimum taken (the first, so the latest start, among equal values). The
    recursion is a fixed number of steps; nothing is iterated to convergence.

    **Assumptions and what is not done**

    The scene temperatures are those the insects experienced; development is linear in
    temperature between the thresholds (ADH) or follows the local dynamics of eq. 19.1
    (curves). No interval is given: the asymptotic interval of Pigoli et al. (2017) is
    not printed in the handbook and is not implemented (the criterion profile ``prof``
    shows how flat it is). Nonlinear development models (Sharpe-DeMichele, logistic,
    GAM) and spectral ageing are not provided. Missing temperatures are refused.

    **References**

    Pigoli, D., Hall, M. J. R. and Aston, J. A. D. (2020). Estimation of insect age for
    assessing minimum post-mortem interval in forensic entomology casework. In Banks,
    D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
    Statistics*, chapter 19. Chapman and Hall/CRC, Boca Raton. Sections 19.3 and 19.6.
    `https://doi.org/10.1201/9780367527709-19
    <https://doi.org/10.1201/9780367527709-19>`__

    Pigoli, D., Aston, J. A. D., Ferraty, F., Mazumder, A., Richards, C. and Hall, M.
    J. R. (2017). Estimation of temperature-dependent growth profiles for the
    assessment of time of hatching in forensic entomology. arXiv:1709.00623.
    `https://doi.org/10.48550/arXiv.1709.00623
    <https://doi.org/10.48550/arXiv.1709.00623>`__

    .. rdoc end

    """
    return jcall("adhpmi", temp=temp, dt=dt, ldt=ldt, udt=udt, req=req, method=method,
                 curv=curv, tc=tc, tg=tg, y=y, post=post, nmax=nmax)


def blfeat(a: Any = None, b: Any = None, scr: Any = None, maxlag: Any = None) -> Any:
    r"""Bullet signatures: cross-correlation, distance, sequence average maximum.

    Arguments and result as R's ``blfeat()``.


    .. rdoc begin

    Parameters
    ----------
    a
        Two signatures: numeric vectors (missing values allowed), or both ``NULL`` when
        only ``scr`` is given.
    b
        Two signatures: numeric vectors (missing values allowed), or both ``NULL`` when
        only ``scr`` is given.
    scr
        ``NULL`` (no sequence averages), or a square numeric matrix of land-to-land
        scores.
    maxlag
        Largest shift :math:`L` in positions: a whole number at least 0; ``NULL`` for
        half the shorter signature.

    Returns
    -------
    A list with, when ``a`` and ``b`` are given, ``ccf``, ``lag``, ``d``, ``n``
    (:math:`m_\ell` at ``lag``) and ``prof``, a data frame of ``lag``, ``ccf`` and
    ``n`` over the shifts tried; and, when ``scr`` is given, ``sa`` (named by ``k``),
    ``sam`` and ``kmax``.

    .. rdoc end

    Notes
    -----
    At shift :math:`\ell` the pairs :math:`(a_i, b_{i-\ell})` both present;
    ``ccf`` the largest Pearson correlation over :math:`|\ell| \le L` (at
    least 3 pairs), ``d`` :math:`= (m_\ell^{-1}\sum (a_i - b_{i-\ell})^2)^{1/2}`
    there. :math:`\mathrm{SA}(A, k) = p^{-1}\sum_i a_{i,((i-1+k) \bmod p)+1}`,
    ``sam`` its maximum. VanderPlas et al. (2020), sec. 16.5.1.

    .. rdoc begin

    From the R help page:

    Errors: non-numeric signatures; fewer than three overlapping present pairs at every
    shift; a signature with no variation over every overlap; ``scr`` not square or with
    missing values.

    **Setting and notation**

    Signatures :math:`a_1, \dots, a_{n_a}` and :math:`b_1, \dots, b_{n_b}`: heights at
    equally spaced positions (the same spacing for both), missing values allowed
    (``NA``, typically at the ends). At the shift :math:`\ell` the pairs compared are
    :math:`(a_i, b_{i - \ell})` for every :math:`i` where both are present; :math:`O_\ell`
    is that set of indices and :math:`m_\ell = |O_\ell|`. A positive :math:`\ell` moves
    :math:`b` to the right.

    **Signature features**

    .. math::

       r_\ell = \frac{\sum_{O_\ell} (a_i - \bar a_\ell)(b_{i-\ell} - \bar b_\ell)}{\sqrt{\sum_{O_\ell} (a_i - \bar a_\ell)^2 \sum_{O_\ell} (b_{i-\ell} - \bar b_\ell)^2}},

    the Pearson correlation of the overlapping pairs (means over :math:`O_\ell`), for
    :math:`|\ell| \le L` (``maxlag``) and :math:`m_\ell \ge 3`. ``ccf`` is
    :math:`\max_\ell r_\ell`, ``lag`` the :math:`\ell` attaining it (the smallest
    :math:`|\ell|`, then the smaller :math:`\ell`, on ties), and

    .. math::

       D = \Big(\frac{1}{m_\ell} \sum_{O_\ell} (a_i - b_{i-\ell})^2\Big)^{1/2}

    at that shift, in the units of the heights. The default :math:`L` is half the
    shorter signature, so that a correlation rests on at least about half of it;
    correlations over short overlaps are large by chance.

    These are the cross-correlation and distance features in the form stated here.
    Hare, Hofmann and Carriquiry (2017) define seven features (including consecutive
    matching striae and counts of matching and non-matching striae, from peaks and
    valleys of smoothed signatures); the handbook names them without their definitions,
    and the striae features are not computed here. Their random-forest score is not
    provided either (``rfcls()`` fits a random forest to features the user supplies).

    **Sequence average maximum**

    For a :math:`p \times p` matrix :math:`A` of land-to-land scores (rows the lands of
    bullet 1 in scan order, columns those of bullet 2),

    .. math::

       \mathrm{SA}(A, k) = \frac{1}{p} \sum_{i=1}^{p} a_{i, ((i - 1 + k) \bmod p) + 1}, \quad k = 0, \dots, p - 1, \qquad \mathrm{SAM}(A) = \max_k \mathrm{SA}(A, k):

    the mean score along each of the :math:`p` cyclic land alignments. (The handbook
    writes the index as :math:`(i + k) \bmod p + 1`, which shifts :math:`k` by one; the set
    of alignments, and so SAM, is the same.) Hare et al. (2017) declared bullets from
    the same barrel when the SAM of random-forest scores exceeded 0.5; no threshold is
    applied here. ``kmax`` is the alignment attaining SAM (the first on ties).

    **Algorithm**

    For each shift :math:`\ell = -L, \dots, L`, the index set :math:`O_\ell` is formed, the
    means and sums of squares and products computed over it (two passes), and
    :math:`r_\ell` kept when :math:`m_\ell \ge 3` and both sums of squares are positive;
    the maximum is found with the tie rule above, and :math:`D` computed at that shift.
    :math:`O((2L + 1) \min(n_a, n_b))`. SAM: the :math:`p` cyclic diagonal means, then
    their maximum, :math:`O(p^2)`; missing scores are not allowed.

    **Assumptions**

    The two signatures are sampled at the same spacing and in the same direction along
    the land, and were detrended alike; the features compare shapes, so a difference in
    scale (calibration) lowers :math:`D`'s meaning but not :math:`r`. The lands of both
    bullets are in scan order, so that the true alignment is one of the cyclic ones.
    The features carry no error rates by themselves: their distribution under same and
    different sources must come from reference studies.

    **What is not done**

    Extraction of signatures from 3D scans (choice of the stable cross-section, groove
    removal, loess detrending) is not done; see ``chmb()`` for detrending and
    ``cmpsc()`` for the CMPS score of two signatures.

    **References**

    VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H. (2020). An
    introduction to firearms examination for researchers in statistics. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
    365-390. Chapman and Hall/CRC, Boca Raton. Section 16.5.1.
    `https://doi.org/10.1201/9780367527709-16
    <https://doi.org/10.1201/9780367527709-16>`__

    Hare, E., Hofmann, H. and Carriquiry, A. (2017). Automatic matching of bullet land
    impressions. *Annals of Applied Statistics*, 11(4), 2332-2356.
    `https://doi.org/10.1214/17-AOAS1080 <https://doi.org/10.1214/17-AOAS1080>`__

    .. rdoc end

    """
    return jcall("blfeat", a=a, b=b, scr=scr, maxlag=maxlag)


def gmmubm(bg: Any, kn: Any, q: Any, g: Any = 8, tau: Any = 16, init: Any = None,
           maxit: Any = 200, tol: Any = 1e-8, vfl: Any = 1e-3, seed: Any = None) -> Any:
    r"""GMM-UBM score for forensic voice comparison.

    Arguments and result as R's ``gmmubm()``; ``init`` (a g by d matrix of
    starting means) is needed when ``g > 1``.


    .. rdoc begin

    Parameters
    ----------
    bg
        Background feature vectors: a numeric matrix (or data frame), one row per
        vector, at least ``g`` distinct rows.
    kn
        Known-speaker feature vectors: a numeric matrix with the columns of ``bg``.
    q
        Questioned-recording feature vectors: a numeric matrix with the columns of
        ``bg``.
    g
        :math:`G`, the number of components: a whole number at least - Default ``8``.
    tau
        The relevance factor :math:`\tau`: at least 0. Default ``16``.
    init
        ``NULL`` for k-means starting means, or a ``g`` by ``ncol(bg)`` matrix of
        starting means.
    maxit
        Largest number of EM iterations: a whole number at least 1. Default ``200``.
    tol
        Relative tolerance on the mean log-likelihood: positive. Default ``1e-08``.
    vfl
        Variance floor as a share of each dimension's overall variance: at least 0 and
        below 1. Default ``0.001``.
    seed
        ``NULL`` (k-means draws from the caller's random stream), or a seed for the
        k-means start (the caller's random stream is restored).

    Returns
    -------
    A list: ``score`` (:math:`S`), ``llr`` (the :math:`\lambda_i`), ``ubm`` (a list of
    ``w``, ``mu`` (g by d), ``var`` (g by d)), ``mu`` (the adapted means, g by d),
    ``alpha``, ``loglik`` (:math:`\bar\ell` at the end), ``iter`` and ``conv``.

    Errors: non-numeric or missing values; matrices with different columns; fewer
    distinct background vectors than ``g``; a dimension with no variation in ``bg``;
    ``init`` of the wrong size.

    .. rdoc end

    Notes
    -----
    EM for a diagonal mixture (eq. 20.1-20.5, variances floored at ``vfl``
    times each dimension's variance), stopping when the mean log-likelihood
    changes by less than ``tol``; MAP means :math:`\mu^k_g = \alpha_g
    \bar z_g + (1 - \alpha_g)\mu_g`, :math:`\alpha_g = n_g/(n_g + \tau)`
    (eq. 20.6); score :math:`S = Q^{-1}\sum_i \log(p_k(y_i)/p_{UBM}(y_i))`
    (eq. 20.7-20.8), not a calibrated likelihood ratio. Morrison et al.
    (2020), sec. 20.4; Reynolds, Quatieri and Dunn (2000).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Feature vectors in :math:`\mathbb{R}^d` (for example MFCCs after mismatch
    compensation; their extraction is not done here): :math:`x_1, \dots, x_N` from the
    background sample (``bg``), :math:`z_1, \dots, z_M` from the known speaker (``kn``)
    and :math:`y_1, \dots, y_Q` from the questioned recording (``q``). A
    :math:`G`-component mixture with diagonal covariances has density

    .. math::

       p(x) = \sum_{g=1}^{G} w_g \prod_{j=1}^{d} \phi(x_j; \mu_{gj}, \sigma^2_{gj}), \quad \sum_g w_g = 1, \ w_g \ge 0

    (eq. 20.1), :math:`\phi` the normal density.

    **EM for the UBM**

    Start: means from k-means of the background vectors into :math:`G` clusters
    (``stats::kmeans``, one start, Hartigan-Wong, at most 50 iterations; the overall
    mean when :math:`G = 1`) or the user's ``init``; every variance the variance (divisor
    :math:`N`) of its dimension over all background vectors; weights :math:`1/G`. E
    step (eq. 20.2):

    .. math::

       \gamma_{gi} = \frac{w_g p_g(x_i)}{\sum_h w_h p_h(x_i)},

    computed on the log scale (log-sum-exp). M step (eq. 20.3-20.5), with
    :math:`n_g = \sum_i \gamma_{gi}`:

    .. math::

       \mu_g = \frac{1}{n_g} \sum_i \gamma_{gi} x_i, \quad \sigma^2_{gj} = \frac{1}{n_g} \sum_i \gamma_{gi} (x_{ij} - \mu_{gj})^2, \quad w_g = \frac{n_g}{N}.

    (The handbook's eq. 20.4 omits the square.) Each variance is floored at ``vfl``
    times the overall variance of its dimension, so that a component cannot collapse on
    a point; a component whose :math:`n_g` falls below :math:`10^{-10}` keeps its
    previous mean and variance. The mean log-likelihood
    :math:`\bar\ell = N^{-1} \sum_i \log p(x_i)` does not decrease from one iteration to the
    next (without flooring); iterations stop when it changes by less than ``tol`` times
    :math:`\max(1, |\bar\ell|)` or after ``maxit`` (``conv`` is then ``FALSE`` and a
    warning is given). The likelihood has local maxima: another ``seed`` may give
    another fit. Cost per iteration :math:`O(N G d)`.

    **MAP adaptation and score**

    With the UBM responsibilities :math:`\gamma_{gm}` of the known speaker's vectors
    and :math:`n_g = \sum_m \gamma_{gm}`, one adaptation step of the means only (eq.
    20.6):

    .. math::

       \mu^{k}_{g} = \alpha_g \frac{\sum_m \gamma_{gm} z_m}{n_g} + (1 - \alpha_g) \mu_g, \quad \alpha_g = \frac{n_g}{n_g + \tau},

    :math:`\tau` = ``tau`` (the relevance factor; 16 in Reynolds et al.); the
    known-speaker model keeps the UBM weights and variances. The per-frame log
    likelihood ratio and the score (eq. 20.7-20.8, natural logarithms):

    .. math::

       \lambda_i = \log \frac{p_k(y_i)}{p_{\mathrm{UBM}}(y_i)}, \quad S = \frac{1}{Q} \sum_{i=1}^{Q} \lambda_i.

    :math:`S` is a score, not a calibrated likelihood ratio: frames are not independent
    and the models are approximations; convert it with a calibration model trained on
    same- and different-speaker scores (for example ``lrcal()``). Weight and variance
    adaptation, i-vectors and PLDA are not provided.

    **Assumptions**

    The background sample represents the relevant population of speakers under the
    recording conditions of the case; the feature vectors are treated as independent
    draws (they are not: consecutive frames are correlated), so :math:`S` is a score to
    be calibrated, not a likelihood ratio. The diagonal covariance and the number of
    components :math:`G` are modelling choices.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.4.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Reynolds, D. A., Quatieri, T. F. and Dunn, R. B. (2000). Speaker verification using
    adapted Gaussian mixture models. *Digital Signal Processing*, 10(1-3), 19-41.
    `https://doi.org/10.1006/dspr.1999.0361 <https://doi.org/10.1006/dspr.1999.0361>`__

    Dempster, A. P., Laird, N. M. and Rubin, D. B. (1977). Maximum likelihood from
    incomplete data via the EM algorithm. *Journal of the Royal Statistical Society,
    Series B*, 39(1), 1-22. `https://doi.org/10.1111/j.2517-6161.1977.tb01600.x
    <https://doi.org/10.1111/j.2517-6161.1977.tb01600.x>`__

    .. rdoc end

    """
    return jcall("gmmubm", bg=bg, kn=kn, q=q, g=g, tau=tau, init=init, maxit=maxit, tol=tol,
                 vfl=vfl, seed=seed)


def dtamet(tp: Any, fn: Any, tn: Any, fp: Any, method: Any = "np", level: Any = 0.95,
           nq: Any = 11) -> Any:
    r"""Nonparametric meta-analysis of sensitivity and specificity.

    Arguments and result as R's ``dtamet(method="np")``; the bivariate
    random-effects fit (``"ml"``) is R only, so the default here is ``"np"``.


    .. rdoc begin

    Parameters
    ----------
    tp
        Counts per study of true positives, false negatives, true negatives and false
        positives: whole numbers at least 0, one per study, every study with some
        positive and some negative cases.
    fn
        Counts per study of true positives, false negatives, true negatives and false
        positives: whole numbers at least 0, one per study, every study with some
        positive and some negative cases.
    tn
        Counts per study of true positives, false negatives, true negatives and false
        positives: whole numbers at least 0, one per study, every study with some
        positive and some negative cases.
    fp
        Counts per study of true positives, false negatives, true negatives and false
        positives: whole numbers at least 0, one per study, every study with some
        positive and some negative cases.
    method
        ``"ml"`` (the default) or ``"np"``.
    level
        Level of the intervals: strictly between 0 and 1. Default ``0.95``.
    nq
        Quadrature nodes per dimension (``"ml"``): a whole number from 1 to 50. Default
        ``11``.

    Returns
    -------
    A list: ``se`` and ``sp``, each a named vector ``est``, ``lo``, ``hi``, ``sterr``
    (the standard error of the logit for ``"ml"``, of the proportion for ``"np"``);
    ``lrpos``, ``lrneg`` and their bounds ``lrposlo``, ``lrposhi``, ``lrneglo``,
    ``lrneghi`` (``NA`` where there is no finite interval); ``m``. For ``"ml"`` also
    ``coef`` (named ``muA``, ``muB``, ``sA2``, ``sB2``, ``rho``), ``vcov`` (of ``muA``,
    ``muB``), ``loglik``, ``conv`` (``TRUE`` when BFGS reported convergence); for
    ``"np"`` ``vcov``, :math:`\hat V / m`.

    Errors: counts that are not whole numbers at least 0 or of different lengths; a
    study with no positive or no negative cases; fewer than 3 studies (``"ml"``) or 2
    (``"np"``).

    .. rdoc end

    Notes
    -----
    :math:`\widehat{Se} = TP/n_1`, :math:`\widehat{Sp} = TN/n_0` (totals);
    :math:`\hat V = \frac{m^2}{m-1}\sum_i (Y_i - S_i)(Y_i - S_i)^\top`,
    :math:`Y_i = (TP_i/n_1, TN_i/n_0)`, :math:`S_i = (n_{1i}TP/n_1^2,
    n_{0i}TN/n_0^2)`; standard errors :math:`\sqrt{\hat V_{jj}/m}`, Wald
    intervals cut to [0, 1]. Zapf et al. (2015); Liu et al. (2020), eq.
    21.12-21.15.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Studies :math:`i = 1, \dots, m` with :math:`n_{1i} = \mathrm{TP}_i + \mathrm{FN}_i`
    positive (target present) and :math:`n_{0i} = \mathrm{TN}_i + \mathrm{FP}_i` negative
    cases. ``logit(p) = log(p / (1 - p))``, ``expit`` its inverse.

    **Bivariate random-effects model (method = "ml")**

    .. math::

       \mathrm{TP}_i \mid \theta_{Ai} \sim \mathrm{Bin}(n_{1i}, \mathrm{expit}(\mu_A + \theta_{Ai})), \quad \mathrm{TN}_i \mid \theta_{Bi} \sim \mathrm{Bin}(n_{0i}, \mathrm{expit}(\mu_B + \theta_{Bi})),

    .. math::

       (\theta_{Ai}, \theta_{Bi})^\top \sim N_2\Big(0, \Sigma = \begin{pmatrix} \sigma_A^2 & \rho \sigma_A \sigma_B \\ \rho \sigma_A \sigma_B & \sigma_B^2 \end{pmatrix}\Big)

    (eq. 21.7-21.8 without covariates), independent over studies. The marginal
    log-likelihood

    .. math::

       \ell = \sum_i \log \int\!\!\int f(\mathrm{TP}_i \mid a) f(\mathrm{TN}_i \mid b) \, \phi_2(a, b; \Sigma) \, da \, db

    is maximised over
    :math:`(\mu_A, \mu_B, \log\sigma_A, \log\sigma_B, \operatorname{atanh}\rho)` by BFGS
    (``optim``, relative tolerance 1e-12, at most 500 iterations). Each integral is
    computed by adaptive Gauss-Hermite quadrature: the integrand's log is maximised in
    :math:`(a, b)` by Newton's method, and the ``nq`` by ``nq`` product rule is centred
    at that mode and scaled by the Cholesky factor of the inverse negative Hessian
    there (Pinheiro and Bates 1995); ``nq = 1`` is the Laplace approximation. Standard
    errors come from the inverse of the numerically differentiated Hessian
    (``optimHess``) on the transformed scale; ``NA`` when it is not positive definite
    (for example a variance at its boundary 0). The summary sensitivity and specificity
    are :math:`\mathrm{expit}(\hat\mu_A)` and :math:`\mathrm{expit}(\hat\mu_B)`, the
    medians of the study-level values (not their means), with Wald intervals
    :math:`\mathrm{expit}(\hat\mu \pm z_{(1 + \mathrm{level})/2} \, \mathrm{se})`. The
    likelihood ratios are :math:`\mathrm{LR}^+ = \mathrm{Se} / (1 - \mathrm{Sp})` and
    :math:`\mathrm{LR}^- = (1 - \mathrm{Se}) / \mathrm{Sp}` at the summary point, each with
    an interval by the delta method on the log scale: the bounds are the ratio times
    and divided by ``exp(z * v)``, where ``v`` is the standard error of the ratio's
    logarithm, computed from the gradient ``g`` of the logarithm and the covariance
    ``V`` as ``sqrt(g' V g)``. The gradient is taken on the scale the covariance is held
    in, which differs between the two fits here: the logit scale for ``"ml"``, the
    probability scale for ``"np"``. A ratio whose sensitivity or specificity sits at
    the edge of the unit interval has no finite interval, and its bounds are ``NA``.
    With few studies these intervals are too short: where sensitivity and specificity
    differed between studies (standard deviation 0.4 on the logit scale), intervals at
    0.95 held the true ratio in 0.89 to 0.93 of simulated analyses of 5 studies and
    0.91 to 0.93 of 10 for ``"ml"``, and in 0.86 and 0.88 for ``"np"``, which assumes
    that studies do not differ (dev/dtcov.R). The composite likelihood of Chen et al.
    (eq. 21.9-21.10), covariates, prediction regions and summary ROC curves are not
    provided.

    **Nonparametric estimator (method = "np")**

    Pooled proportions (eq. 21.12) :math:`\widehat{\mathrm{Se}} = \mathrm{TP} / n_1` and
    :math:`\widehat{\mathrm{Sp}} = \mathrm{TN} / n_0` (totals over studies), and (eq.
    21.13-21.15)

    .. math::

       \hat V = \frac{m^2}{m - 1} \sum_i (Y_i - S_i)(Y_i - S_i)^\top, \quad Y_i = \Big(\frac{\mathrm{TP}_i}{n_1}, \frac{\mathrm{TN}_i}{n_0}\Big), \quad S_i = \Big(\frac{n_{1i}}{n_1^2} \mathrm{TP}, \frac{n_{0i}}{n_0^2} \mathrm{TN}\Big),

    the estimated covariance of
    :math:`\sqrt{m}(\widehat{\mathrm{Se}} - \mathrm{Se}, \widehat{\mathrm{Sp}} - \mathrm{Sp})`.
    Standard errors are :math:`\sqrt{\hat V_{jj} / m}`, the intervals Wald intervals on
    the probability scale cut to :math:`[0, 1]`, asymptotic in the number of studies.
    The estimator assumes one sensitivity and one specificity common to all studies (no
    heterogeneity); the covariance allows for correlation within studies.

    **References**

    Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing new
    statistical approaches to eyewitness evidence. In Banks, D., Kafadar, K., Kaye, D.
    H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 499-539. Chapman and
    Hall/CRC, Boca Raton. Section 21.4. `https://doi.org/10.1201/9780367527709-21
    <https://doi.org/10.1201/9780367527709-21>`__

    Reitsma, J. B., Glas, A. S., Rutjes, A. W. S., Scholten, R. J. P. M., Bossuyt, P.
    M. and Zwinderman, A. H. (2005). Bivariate analysis of sensitivity and specificity
    produces informative summary measures in diagnostic reviews. *Journal of Clinical
    Epidemiology*, 58(10), 982-990. `https://doi.org/10.1016/j.jclinepi.2005.02.022
    <https://doi.org/10.1016/j.jclinepi.2005.02.022>`__

    Chu, H. and Cole, S. R. (2006). Bivariate meta-analysis of sensitivity and
    specificity with sparse data: a generalized linear mixed model approach. *Journal
    of Clinical Epidemiology*, 59(12), 1331-1332.
    `https://doi.org/10.1016/j.jclinepi.2006.06.011
    <https://doi.org/10.1016/j.jclinepi.2006.06.011>`__

    Zapf, A., Hoyer, A., Kramer, K. and Kuss, O. (2015). Nonparametric meta-analysis
    for diagnostic accuracy studies. *Statistics in Medicine*, 34(29), 3831-3841.
    `https://doi.org/10.1002/sim.6583 <https://doi.org/10.1002/sim.6583>`__

    Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the log-likelihood
    function in the nonlinear mixed-effects model. *Journal of Computational and
    Graphical Statistics*, 4(1), 12-35. `https://doi.org/10.1080/10618600.1995.10474663
    <https://doi.org/10.1080/10618600.1995.10474663>`__

    .. rdoc end

    """
    return jcall("dtamet", tp=tp, fn=fn, tn=tn, fp=fp, method=method, level=level, nq=nq)
