# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Risk assessment: the functions of R/rsk*.R, reached through clab_jrun()
(cli/jrsk.inc).

Each takes the arguments of the R function of its name with the same
defaults (None stands for an argument left out) and returns what R
returns. Draws come from the library's own splitmix64 stream: a function
that draws needs ``seed``, and its intervals agree with R's in
distribution, not draw by draw."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def cnftab(y: Any, pred: Any, grp: Any = None, loss: Any = None, base: Any = 1,
           level: Any = 0.95, nboot: Any = 0, seed: Any = None) -> Any:
    r"""Confusion table read by row and by column, for K classes.

    Cross-tabulates the actual class of each case against the class
    forecast for it and reads the table both ways (Berk 2019, sec. 5.4):
    by row the classification accuracy of each actual class, by column the
    forecasting accuracy of each forecast class; with base and use rates,
    the ratio of the two kinds of error for each pair of classes, skill,
    mean loss, intervals, and the same by group.

    Parameters
    ----------
    y : sequence
        The actual class of each case: numbers, text or booleans, none
        missing.
    pred : sequence
        The class forecast for each case, in the labels of ``y``.
    grp : sequence, optional
        The group of each case.
    loss : list of rows, optional
        A K x K matrix, entry ``[a][b]`` the loss of forecasting class
        ``b`` for a case of class ``a``; non-negative, 0 on the diagonal.
        The 0-1 loss when left out.
    base : label or position from 1
        The group the differences are taken against.
    level : float
        The confidence level, strictly between 0 and 1.
    nboot : int
        0 for Wilson and Newcombe intervals, or the number of bootstrap
        replicates for percentile intervals.
    seed : int, optional
        The seed of the bootstrap draws; needed when ``nboot > 0``.

    Returns
    -------
    Record
        ``tab`` (the counts, rows the actual class; a Record of tables by
        group with ``grp``), ``cls`` (by group and class: ``n``, ``nf``,
        ``base``, ``use``, ``cacc``, ``facc`` each with ``..lo`` and
        ``..hi``, ``cerr``, ``ferr``, ``fpt``, ``skill``), ``pair`` (by
        group and pair of classes: ``nab``, ``nba``, ``ratio``, ``lo``,
        ``hi``), ``sum`` (by group: ``n``, ``acc``, ``err``, ``loss``,
        ``lossk``, ``skill`` with limits), ``dif`` (differences from the
        base group, or None with one group), ``lev``, ``base``, ``ci``,
        ``level``, ``nboot``.

    Notes
    -----
    Cases are independent draws of (actual class :math:`Y`, forecast
    :math:`\hat Y`); the table is :math:`n_{ab} = \#\{i: Y_i = a, \hat Y_i
    = b\}` with margins :math:`n_{a\cdot}`, :math:`n_{\cdot b}`. Estimands
    and estimators:

    .. math::

        \mathrm{base}_a = \Pr(Y = a),\ \hat{} = n_{a\cdot}/n; \quad
        \mathrm{use}_a = \Pr(\hat Y = a),\ \hat{} = n_{\cdot a}/n;

        \mathrm{cacc}_a = \Pr(\hat Y = a \mid Y = a),\ \hat{} =
        n_{aa}/n_{a\cdot}; \quad
        \mathrm{facc}_a = \Pr(Y = a \mid \hat Y = a),\ \hat{} =
        n_{aa}/n_{\cdot a}.

    ``cerr`` and ``ferr`` are the complements. For classes :math:`a` before
    :math:`b` the error ratio is :math:`r_{ab} = n_{ab}/n_{ba}` (false
    positives over false negatives for classes 0 and 1): the cost of a
    false negative relative to a false positive that the table implies.
    ``fpt`` is the number of wrong forecasts of a class per right one,
    :math:`(n_{\cdot a} - n_{aa})/n_{aa}`, with :math:`\mathrm{facc}_a =
    1/(1 + \mathrm{fpt}_a)` (Berk and Hyatt 2015). With loss matrix
    :math:`L`,

    .. math::

        \mathrm{loss} = \frac{1}{n}\sum_{a,b} n_{ab} L_{ab}, \quad
        \mathrm{lossk} = \min_b \frac{1}{n}\sum_a n_{a\cdot} L_{ab}, \quad
        \mathrm{skill} = 1 - \mathrm{loss}/\mathrm{lossk},

    and by class :math:`\mathrm{skill}_a = 1 - (1 - \mathrm{facc}_a)/(1 -
    \mathrm{base}_a)`.

    Intervals with ``nboot = 0``: for each proportion :math:`x/m` the
    Wilson (1927) score interval at :math:`z = \Phi^{-1}((1 +
    \mathrm{level})/2)`,

    .. math::

        \frac{x + z^2/2}{m + z^2} \pm \frac{z}{m + z^2}
        \sqrt{\frac{x(m - x)}{m} + \frac{z^2}{4}};

    for :math:`r_{ab}` the odds of the Wilson limits of :math:`\pi =
    n_{ab}/(n_{ab} + n_{ba})`; for a difference between groups Newcombe's
    (1998) hybrid score interval :math:`(p_1 - p_2 - \sqrt{(p_1 - l_1)^2 +
    (u_2 - p_2)^2},\ p_1 - p_2 + \sqrt{(u_1 - p_1)^2 + (p_2 - l_2)^2})`.
    With ``nboot > 0`` all limits are percentile bootstrap limits (quantile
    type 7 of the finite replicates), cases resampled within group as
    multinomial draws of the cell counts.

    Missing values are refused. Classes and groups are sorted as text,
    byte by byte. The function does not choose a cut-off, measure
    discrimination or calibration, or test differences; the bootstrap
    takes the forecasts as given.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` are taken as independent draws of a pair (actual class
    :math:`Y`, forecast class :math:`\hat Y`) with values in the classes
    :math:`1, \dots, K`; the forecasts are fixed functions of the cases (the tool is not
    refitted). The table is :math:`n_{ab} = \#\{i: Y_i = a, \hat Y_i = b\}`, rows the actual
    class and columns the forecast, with margins :math:`n_{a\cdot}`,
    :math:`n_{\cdot b}`. The estimands and their estimators (sample proportions) are,
    for class :math:`a`,

    .. math::

       \begin{aligned} \mathrm{base}_a &= \Pr(Y = a), & \widehat{\mathrm{base}}_a &= n_{a\cdot} / n, \\ \mathrm{use}_a &= \Pr(\hat Y = a), & \widehat{\mathrm{use}}_a &= n_{\cdot a} / n, \\ \mathrm{cacc}_a &= \Pr(\hat Y = a \mid Y = a), & \widehat{\mathrm{cacc}}_a &= n_{aa} / n_{a\cdot}, \\ \mathrm{facc}_a &= \Pr(Y = a \mid \hat Y = a), & \widehat{\mathrm{facc}}_a &= n_{aa} / n_{\cdot a}, \end{aligned}

    with :math:`\mathrm{cerr}_a = 1 - \mathrm{cacc}_a` and
    :math:`\mathrm{ferr}_a = 1 - \mathrm{facc}_a`. With two classes, negative (first) and
    positive (second), ``cerr`` of the negative class is the false positive rate,
    ``cerr`` of the positive class the false negative rate, ``cacc`` the specificity
    and the sensitivity, and ``facc`` the negative and the positive predictive value.
    Overall, :math:`\mathrm{acc} = \sum_a n_{aa} / n` and ``err`` is its complement.

    **Error ratios (implied relative costs)**

    For classes :math:`a` before :math:`b`, ``ratio`` is

    .. math::

       r_{ab} = \frac{n_{ab}}{n_{ba}}, \quad \text{estimating} \quad \frac{\Pr(Y = a, \hat Y = b)}{\Pr(Y = b, \hat Y = a)}.

    With classes 0 and 1 this is false positives over false negatives. A procedure that
    accepts :math:`r` false positives for each false negative behaves as if a false
    negative cost :math:`r` times a false positive (Berk 2019, secs. 5.3 and 7.1): the
    ratio is the cost ratio of false negatives to false positives implied by the table,
    to be compared with the ratio the stakeholders asked for. It is ``Inf`` when
    :math:`n_{ba} = 0 < n_{ab}` and ``NaN`` when both are 0.

    **Loss and skill**

    With loss matrix :math:`L` (:math:`L_{ab}` the loss of forecasting :math:`b` for a
    case of class :math:`a`; the 0-1 loss when ``loss`` is ``NULL``), the mean loss and
    the least mean loss of one forecast for everyone are

    .. math::

       \mathrm{loss} = \frac{1}{n} \sum_{a,b} n_{ab} L_{ab}, \qquad \mathrm{lossk} = \min_b \frac{1}{n} \sum_a n_{a\cdot} L_{ab}, \qquad \mathrm{skill} = 1 - \frac{\mathrm{loss}}{\mathrm{lossk}}.

    Under the 0-1 loss, ``loss`` is ``err`` and ``lossk`` is one minus the largest base
    rate: the error of forecasting the modal class for everyone. ``skill`` is positive
    when the forecasts do better than that, and can be very negative for a tool tuned
    to unequal costs when it is judged by the 0-1 loss. By class, the skill of forecast
    :math:`a` compares its forecasting error with the error of forecasting :math:`a`
    for every case, which is :math:`1 - \mathrm{base}_a`:

    .. math::

       \mathrm{skill}_a = 1 - \frac{1 - \widehat{\mathrm{facc}}_a}{1 - \widehat{\mathrm{base}}_a}.

    **Wrong forecasts per right forecast**

    For forecast class :math:`a`, ``fpt`` is the number of wrong forecasts of :math:`a`
    for each right one,

    .. math::

       \mathrm{fpt}_a = \frac{n_{\cdot a} - n_{aa}}{n_{aa}}, \qquad \widehat{\mathrm{facc}}_a = \frac{1}{1 + \mathrm{fpt}_a}.

    With two classes it is false positives per true positive. The identity is the
    ceiling Berk and Hyatt (2015) point to: a tool tuned to accept :math:`r` false
    positives for each true positive cannot have a forecasting accuracy of the positive
    class above :math:`1 / (1 + r)` (one third for :math:`r = 2`), whatever the learner.
    ``fpt`` is ``Inf`` for a class forecast but never rightly, ``NaN`` for one never
    forecast.

    **Intervals**

    With ``nboot = 0``, each proportion :math:`x / m` above (``base``, ``use``, ``cacc``,
    ``facc``, ``acc``) has the Wilson (1927) score interval at normal quantile
    :math:`z = \Phi^{-1}((1 + \mathrm{level}) / 2)`:

    .. math::

       \frac{x + z^2 / 2}{m + z^2} \pm \frac{z}{m + z^2} \sqrt{\frac{x (m - x)}{m} + \frac{z^2}{4}},

    the set of :math:`p` with :math:`(x - m p)^2 \le z^2 m p (1 - p)`; for ``cacc`` and ``facc``
    it is conditional on the margin :math:`m`. The ratio :math:`r_{ab}` is the odds
    :math:`\pi / (1 - \pi)` of :math:`\pi = n_{ab} / (n_{ab} + n_{ba})`, a binomial proportion
    given the number of errors of the pair: its limits are the odds of the Wilson
    limits of :math:`\pi`. The skills and the loss have no interval (``NaN``). A
    difference between a group and the base group has Newcombe's (1998) hybrid score
    interval (his method 10): with :math:`(l_1, u_1)`, :math:`(l_2, u_2)` the Wilson
    limits of the two proportions :math:`p_1`, :math:`p_2`,

    .. math::

       \Big(p_1 - p_2 - \sqrt{(p_1 - l_1)^2 + (u_2 - p_2)^2}, \; p_1 - p_2 + \sqrt{(u_1 - p_1)^2 + (p_2 - l_2)^2}\Big).

    These intervals are asymptotic (score intervals keep close to nominal coverage for
    small :math:`m`); they are not simultaneous.

    With ``nboot > 0``, all intervals (the skills and the loss included) are percentile
    bootstrap intervals (Efron and Tibshirani 1993): the cases of each group are
    resampled with replacement ``nboot`` times, separately by group (group sizes
    fixed), every statistic is recomputed, and the limits are the
    :math:`(1 - \mathrm{level}) / 2` and :math:`(1 + \mathrm{level}) / 2` quantiles (type 7 of
    ``stats::quantile()``) of the finite replicates; for a ratio the quantiles are
    taken of :math:`\pi` and turned into odds. Resampling cases is drawing the
    :math:`K^2` cell counts from a multinomial distribution with the observed shares,
    which is how it is computed. A replicate with an empty denominator is left out of
    that statistic. The bootstrap treats the forecasts as given: it does not carry the
    uncertainty of fitting the tool (see ``optbs()`` for that).

    **Algorithm and assumptions**

    One pass tabulates the :math:`K \times K` counts of each group; every statistic is a
    closed form of the counts; a bootstrap replicate is a multinomial draw of the cells
    from R's generator at ``seed`` (restored afterwards). Nothing is iterated. The
    intervals assume the cases are independent draws and the forecasts fixed (see
    Setting); with clustered cases (several per person or officer) they are too narrow.

    **Conventions**

    Missing values are refused. Classes are the union of the values of ``y`` and
    ``pred``: a factor's levels in their order (those of ``y`` first), otherwise sorted
    as text, byte by byte (so ``"10"`` before ``"2"``; use a factor for another order);
    a class never forecast has ``facc`` ``NaN``, one never observed ``cacc`` ``NaN``.
    Groups are ordered the same way. The result does not depend on the order of the
    cases. Computing time is linear in ``n`` plus ``nboot`` times :math:`K^2` per
    group.

    **What it does not do**

    It does not choose a cut-off (see ``cstcut()``), measure discrimination or
    calibration of a score (see ``rskval()``, ``lnroc()``), or test whether the groups
    differ; it does not say which of the rates ought to be equal between groups, and
    when base rates differ they cannot all be (``impfpr()``). ``fair()`` gives the
    two-class rates with ratios to a base group and ``fairdf()`` the differences in
    flagging; ``cnftab()`` adds the reading by column for any number of classes, the
    error ratios, the skill and the loss. With two classes its ``cacc``, ``facc`` and
    Wilson limits equal ``tnr``/``tpr`` and ``npv``/``ppv`` of ``fair()``.

    **References**

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to inform
    sentencing decisions. *Federal Sentencing Reporter*, 27(4), 222-228.
    `https://doi.org/10.1525/fsr.2015.27.4.222
    <https://doi.org/10.1525/fsr.2015.27.4.222>`__

    Wilson, E. B. (1927). Probable inference, the law of succession, and statistical
    inference. *Journal of the American Statistical Association*, 22(158), 209-212.
    `https://doi.org/10.1080/01621459.1927.10502953
    <https://doi.org/10.1080/01621459.1927.10502953>`__

    Newcombe, R. G. (1998). Interval estimation for the difference between independent
    proportions: comparison of eleven methods. *Statistics in Medicine*, 17(8),
    873-890.
    `https://doi.org/10.1002/(SICI)1097-0258(19980430)17:8%3C873::AID-SIM779%3E3.0.CO;2-I
    <https://doi.org/10.1002/(SICI)1097-0258(19980430)17:8%3C873::AID-SIM779%3E3.0.CO;2-I>`__

    Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. New
    York: Chapman and Hall. `https://doi.org/10.1007/978-1-4899-4541-9
    <https://doi.org/10.1007/978-1-4899-4541-9>`__

    .. rdoc end

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
    inform sentencing decisions. Federal Sentencing Reporter, 27(4),
    222-228. doi:10.1525/fsr.2015.27.4.222

    Wilson, E. B. (1927). Probable inference, the law of succession, and
    statistical inference. Journal of the American Statistical
    Association, 22(158), 209-212. doi:10.1080/01621459.1927.10502953

    Newcombe, R. G. (1998). Interval estimation for the difference between
    independent proportions: comparison of eleven methods. Statistics in
    Medicine, 17(8), 873-890. doi:10.1002/(sici)1097-0258(19980430)17:8<873::aid-sim779>3.0.co;2-i

    Examples
    --------
    >>> r = cnftab(y=[0, 0, 0, 1, 1, 0], pred=[0, 1, 0, 1, 0, 0])
    >>> list(r)
    ['tab', 'cls', 'pair', 'sum', 'dif', 'lev', 'base', 'ci', 'level', 'nboot']
    """
    return jcall("cnftab", y=y, pred=pred, grp=grp, loss=loss, base=base, level=level,
                 nboot=nboot, seed=seed)


def cstcut(score: Any, y: Any, ratio: Any = None, cap: Any = None, grp: Any = None,
           mthd: Any = "ratio", level: Any = 0.95, nboot: Any = 0, seed: Any = None) -> Any:
    r"""Cut-off for a target cost ratio or a cap on the share flagged.

    Finds the cut on a risk score (a case is flagged when its score
    exceeds the cut) that delivers a target ratio of the cost of a false
    negative to that of a false positive, a cap on the share flagged, or
    both, and reports the table at the cut for all cases and by group.

    Parameters
    ----------
    score : sequence of float
        Risk scores, higher meaning riskier; probabilities in [0, 1] for
        ``mthd="bayes"``.
    y : sequence
        Outcomes, 0 or 1, both present.
    ratio : float, optional
        Target cost ratio :math:`r = R_{fn}/R_{fp}`, positive.
    cap : float, optional
        Largest share of cases that may be flagged, from 0 to 1.
    grp : sequence, optional
        Group of each case, for the table by group.
    mthd : {"ratio", "cost", "bayes"}
        The rule used with ``ratio``.
    level : float
        Confidence level, strictly between 0 and 1.
    nboot : int
        0 for no intervals, or the number of bootstrap replicates.
    seed : int, optional
        Seed of the bootstrap; needed when ``nboot > 0``.

    Returns
    -------
    Record
        ``cut``, ``cutlo``, ``cuthi``, ``capped``, ``bayes``
        (:math:`1/(1 + r)`), ``tab`` (a row for all cases and one per
        group: ``n``, ``tp``, ``fp``, ``tn``, ``fn``, ``use``, ``tpr``,
        ``fpr``, ``ppv``, ``npv``, ``fpfn``, ``fpt``, ``loss``), ``lo``
        and ``hi`` (limits, None when ``nboot`` is 0), ``path`` (every
        candidate cut), ``mthd``, ``ratio``, ``cap``, ``level``,
        ``nboot``.

    Notes
    -----
    The rule with cut :math:`c` flags :math:`\hat Y_c = 1\{S > c\}`, with
    counts :math:`TP(c), FP(c), TN(c), FN(c)` and use rate :math:`u(c) =
    (TP + FP)/n`. Candidates are :math:`-\infty` and each distinct score.

    ``"ratio"`` (Berk 2019, sec. 7.1):

    .. math:: \hat c = \arg\min_c |\log\{FP(c)/FN(c)\} - \log r|

    over candidates with both kinds of error. ``"cost"``:

    .. math:: \hat c = \arg\min_c \{FP(c) + r\,FN(c)\}.

    ``"bayes"``, for a calibrated probability, flags when

    .. math:: S > c_B = \frac{R_{fp}}{R_{fp} + R_{fn}} = \frac{1}{1 + r}.

    Without ``ratio``: :math:`\hat c = \min\{c: u(c) \le \mathrm{cap}\}`.
    With both, the choice is among candidates with :math:`u(c) \le
    \mathrm{cap}`; ``capped`` says the cap changed it. Ties go to the
    highest cut. In the table, ``fpfn`` is :math:`FP/FN`, ``fpt`` is
    :math:`FP/TP` (so :math:`ppv = 1/(1 + fpt)`), and ``loss`` is
    :math:`(FP + r\,FN)/n` (:math:`r = 1` without ``ratio``).

    With ``nboot > 0`` the cases are resampled, the cut chosen again in
    each resample and its table recomputed; limits are percentile limits
    (quantile type 7; order statistics, type 1, for the cut; ``fpfn`` and
    ``fpt`` through the shares :math:`FP/(FP + FN)`, :math:`FP/(FP +
    TP)`). The score is taken as given; the function does not fit,
    recalibrate or choose the cost ratio.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` are independent draws of a score :math:`S` and an outcome
    :math:`Y \in \{0, 1\}` (1 the event the tool is meant to forecast). The rule with cut
    :math:`c` flags :math:`\hat Y_c = 1\{S > c\}`, with counts :math:`TP(c)`, :math:`FP(c)`,
    :math:`TN(c)`, :math:`FN(c)` and use rate :math:`u(c) = (TP(c) + FP(c)) / n`. Let
    :math:`R_{fn}` and :math:`R_{fp}` be the costs of a false negative and of a false
    positive and :math:`r = R_{fn} / R_{fp}` (``ratio``). The candidate cuts are
    :math:`-\infty` (flag every case) and each distinct score (the largest flags none):
    every rule of this form on these cases is among them.

    **The four choices**

    ``mthd = "ratio"`` (Berk 2019, sec. 7.1) takes the cut whose table shows the target
    ratio: a rule that makes :math:`r` false positives for each false negative treats a
    false negative as :math:`r` times as costly, so

    .. math::

       \hat c = \arg\min_c \left| \log \frac{FP(c)}{FN(c)} - \log r \right|

    over the candidates with :math:`FP(c) > 0` and :math:`FN(c) > 0`. :math:`FP(c) / FN(c)`
    does not increase with :math:`c`, so the minimum is where the ratio crosses
    :math:`r`.

    ``mthd = "cost"`` takes the cut of least total cost on these cases,

    .. math::

       \hat c = \arg\min_c \{FP(c) + r \, FN(c)\},

    the empirical risk minimiser under the loss :math:`R_{fp} = 1`, :math:`R_{fn} = r`.

    ``mthd = "bayes"`` uses no outcomes: for a calibrated probability
    :math:`S = \Pr(Y = 1 \mid X)`, flagging costs :math:`(1 - S) R_{fp}` in expectation and not
    flagging :math:`S R_{fn}`, so the cost-minimising rule flags when

    .. math::

       S > c_B = \frac{R_{fp}}{R_{fp} + R_{fn}} = \frac{1}{1 + r}.

    The result always reports :math:`c_B` (``bayes``) next to the cut chosen: a
    ``"cost"`` cut far from it says the score is not calibrated (see ``rskval()``,
    ``plotcal()``).

    With ``ratio = NULL``, the cut is the lowest one that meets the cap (``mthd`` is then
    ``"cap"``): :math:`\hat c = \min\{c: u(c) \le \mathrm{cap}\}`.

    With both ``ratio`` and ``cap``, the choice is made among the candidates with
    :math:`u(c) \le \mathrm{cap}` (for ``"bayes"``: the lowest such cut at or above
    :math:`c_B`); ``capped`` is ``TRUE`` when the cap changed the choice, the conflict
    between a cost ratio and a resource limit of Berk (2019, sec. 7.2). Ties go to the
    highest cut (fewest flagged).

    **The table at the cut**

    For all cases and for each group, at the one cut :math:`\hat c`: :math:`u`,
    :math:`tpr = TP / (TP + FN)`, :math:`fpr = FP / (FP + TN)`, :math:`ppv = TP / (TP + FP)`,
    :math:`npv = TN / (TN + FN)`, :math:`fpfn = FP / FN` (the cost ratio the table implies),
    :math:`fpt = FP / TP` (false positives per true positive; :math:`ppv = 1 / (1 + fpt)`, the
    ceiling of Berk and Hyatt 2015) and the cost per case in units of one false
    positive,

    .. math::

       \mathrm{loss} = \frac{FP + r \, FN}{n}

    (:math:`r = 1` when ``ratio`` is ``NULL``). The same cut applies to every group; cuts
    that differ by group are ``eqthr()``.

    **Uncertainty**

    With ``nboot > 0`` the cases are resampled with replacement ``nboot`` times; in each
    resample the cut is chosen again by the same rule (among the scores of that
    resample) and its table recomputed, so the intervals include the uncertainty of the
    choice. Limits are percentile limits (quantile type 7 at
    :math:`(1 \mp \mathrm{level}) / 2`) of the finite replicates (for the cut itself, which
    moves over the scores, the order statistics: quantile type 1); ``fpfn`` and ``fpt``
    take the limits of the shares :math:`FP / (FP + FN)` and :math:`FP / (FP + TP)`, turned
    into odds. A resample in which no cut qualifies is left out. The percentile
    interval of a cut is a description of its sampling variation: the cut is a
    non-smooth functional (it moves over the observed scores), for which bootstrap
    coverage is not guaranteed. The score is taken as given: refitting the model is not
    repeated (see ``optbs()``). Wilson intervals of the rates at a fixed cut are in
    ``cnftab()``.

    **Algorithm and assumptions**

    The scores are sorted once and the counts :math:`TP(c)`, :math:`FP(c)` at every
    candidate cut follow by cumulative sums (:math:`O(n \log n)`); the chosen cut is
    found by a scan of the candidates. The resamples are drawn by R's generator at
    ``seed``. The intervals assume independent cases and a score fixed in advance;
    ``"bayes"`` assumes the score is a calibrated probability.

    **Conventions**

    Missing values are refused. Tied scores fall on the same side of any cut.
    ``"ratio"`` needs a candidate with both kinds of error and refuses otherwise. A
    rate with an empty denominator is ``NaN``. The result does not depend on the order
    of the cases. Sorting costs :math:`O(n \log n)`; each bootstrap replicate
    :math:`O(n)`.

    **What it does not do**

    It does not fit or recalibrate the score, does not weight the learner by costs
    (Berk's own route changes the fit, by stratified sampling or case weights; this
    function moves the cut of a given score, which changes the classes but not the
    ranking), and does not choose the cost ratio: that is a decision for stakeholders.

    **References**

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to inform
    sentencing decisions. *Federal Sentencing Reporter*, 27(4), 222-228.
    `https://doi.org/10.1525/fsr.2015.27.4.222
    <https://doi.org/10.1525/fsr.2015.27.4.222>`__

    Elkan, C. (2001). The foundations of cost-sensitive learning. In *Proceedings of
    the Seventeenth International Joint Conference on Artificial Intelligence
    (IJCAI-01)*, 973-977.

    Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. New
    York: Chapman and Hall. `https://doi.org/10.1007/978-1-4899-4541-9
    <https://doi.org/10.1007/978-1-4899-4541-9>`__

    .. rdoc end

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
    inform sentencing decisions. Federal Sentencing Reporter, 27(4),
    222-228. doi:10.1525/fsr.2015.27.4.222

    Elkan, C. (2001). The foundations of cost-sensitive learning.
    Proceedings of IJCAI-01, 973-977.

    Examples
    --------
    >>> r = cstcut(score=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95],
    ...            y=[0, 0, 0, 1, 0, 0, 1, 0, 1, 1], ratio=3)
    >>> r["cut"]
    0.4
    """
    return jcall("cstcut", score=score, y=y, ratio=ratio, cap=cap, grp=grp, mthd=mthd,
                 level=level, nboot=nboot, seed=seed)


def eqbase(y: Any, grp: Any, target: Any = None, ref: Any = None, w: Any = None,
           pred: Any = None, pred2: Any = None) -> Any:
    r"""Case weights that give every group the same base rate.

    A remedy applied before fitting (Berk 2019, secs. 6.4 and 7.3): weights
    under which each group has the same share of positive outcomes. With
    the pooled base rate as target these are the reweighing weights of
    Kamiran and Calders (2012).

    Parameters
    ----------
    y : sequence
        Outcomes, 0 or 1.
    grp : sequence
        Group of each case.
    target : float, optional
        The base rate every group is given, strictly between 0 and 1.
    ref : label, optional
        The group whose base rate is the target. With neither, the pooled
        base rate.
    w : sequence of float, optional
        Prior case weights, positive.
    pred, pred2 : sequence, optional
        0/1 forecasts of the model fitted without the weights and of the
        model refitted with them.

    Returns
    -------
    Record
        ``w`` (the weights), ``fac`` (by group: ``n``, ``base``, ``fpos``,
        ``fneg``, ``basew``, ``ess``, ``essr``), ``target``, ``tab`` and
        ``tab2`` (by group for ``pred`` and ``pred2``: ``n``, ``base``,
        ``use``, ``tpr``, ``fpr``, ``fnr``, ``ppv``, ``npv``, ``fpfn``;
        None when not given).

    Notes
    -----
    With prior weights :math:`w_i`, the base rate of group :math:`g` is
    :math:`p_g = \sum_{i \in g} w_i y_i / \sum_{i \in g} w_i` and the
    target :math:`p^*` the pooled rate, the rate of ``ref`` or ``target``.
    The weights are

    .. math::

        w_i^* = w_i \times \begin{cases} p^*/p_{g_i} & y_i = 1 \\
        (1 - p^*)/(1 - p_{g_i}) & y_i = 0, \end{cases}

    which leave each group's total weight unchanged and give it the base
    rate :math:`p^*`. With the pooled target the factor is
    :math:`\Pr(G = g)\Pr(Y = y)/\Pr(G = g, Y = y)` in sample shares.
    ``ess`` is Kish's effective sample size :math:`(\sum w_i^*)^2 / \sum
    w_i^{*2}` by group and ``essr`` its ratio to the same under the prior
    weights. The tables are computed on the cases as observed
    (unweighted). A group with base rate 0 or 1 is refused. No interval is
    given; the function does not fit a model or choose the target.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` have an outcome :math:`y_i \in \{0, 1\}`, a group
    :math:`g_i` and a prior weight :math:`w_i` (1 when ``w`` is ``NULL``). The base
    rate of group :math:`g` is

    .. math::

       p_g = \frac{\sum_{i: g_i = g} w_i y_i}{\sum_{i: g_i = g} w_i},

    estimating :math:`\Pr(Y = 1 \mid G = g)`. The target :math:`p^*` is the pooled rate
    :math:`\sum_i w_i y_i / \sum_i w_i` (the default), the rate of the group ``ref``, or the
    number ``target``.

    **The weights**

    Each case's weight is multiplied by a factor that depends on its group and outcome,

    .. math::

       w_i^* = w_i \times \begin{cases} p^* / p_{g_i} & y_i = 1, \\ (1 - p^*) / (1 - p_{g_i}) & y_i = 0, \end{cases}

    the only factors constant within group and outcome that leave each group's total
    weight unchanged and give it the base rate :math:`p^*`:

    .. math::

       \sum_{i: g_i = g} w_i^* = W_g p_g \frac{p^*}{p_g} + W_g (1 - p_g) \frac{1 - p^*}{1 - p_g} = W_g, \qquad \frac{\sum_{i: g_i = g} w_i^* y_i}{\sum_{i: g_i = g} w_i^*} = p^*,

    with :math:`W_g` the group's total prior weight. With the pooled target, the factor
    is :math:`\Pr(G = g) \Pr(Y = y) / \Pr(G = g, Y = y)` in sample shares, the reweighing of
    Kamiran and Calders (2012). Example: a group with base rate 0.4 moved to 0.2 has
    factors 0.5 for its positives and 4/3 for its negatives.

    Unequal weights cost precision. ``ess`` is Kish's effective sample size of each
    group after weighting,

    .. math::

       \mathrm{ess}_g = \frac{(\sum_{i: g_i = g} w_i^*)^2}{\sum_{i: g_i = g} w_i^{*2}},

    and ``essr`` its ratio to the same quantity under the prior weights.

    **Before and after tables**

    With ``pred`` (0/1 forecasts of a model fitted without the weights) and ``pred2``
    (those of the model refitted with them: the refit is the analyst's, with a learner
    that takes case weights), ``tab`` and ``tab2`` give for each group, on the cases as
    observed (unweighted, as Berk's tables on test data): the base rate, the use rate,
    ``tpr``, ``fpr``, ``fnr``, ``ppv``, ``npv`` and ``fpfn`` (false positives over
    false negatives, the cost ratio the table implies), each as defined in ``cnftab()``
    and ``cstcut()``. Comparing the two shows what the remedy changed and what it cost:
    Berk (2019, sec. 7.3) finds the error rates and forecasting accuracies of two
    groups brought together while the implied cost ratios move apart and accuracy
    falls.

    **Assumptions and what the weights mean**

    The weights change the data a learner sees, not the cases: they treat a positive
    outcome in one group as counting for less (or more) than in another, which is
    itself unequal treatment, and they are a remedy only on the view that the
    difference in recorded base rates should not inform the forecasts (for instance
    because it reflects how outcomes are recorded; see ``nsbnd()``). Equal base rates
    make it possible, not certain, for error rates and forecasting accuracy to be equal
    across groups together (``impfpr()``). The weights are functions of estimated base
    rates: there is no interval here, and an analysis that uses them should repeat the
    weighting inside any resampling (``optbs()``).

    **Algorithm**

    Two passes: the group base rates and the target, then the factors and Kish's sums;
    closed form, :math:`O(n)`, no iteration and no randomness.

    **Conventions**

    Missing values are refused. A group whose base rate is 0 or 1 cannot be moved to
    another rate and is refused by name, as is a target of 0 or 1. Groups are ordered
    as a factor's levels, otherwise sorted as text. Computing time is linear in ``n``.

    **What it does not do**

    It does not fit a model, choose the target (the pooled rate and a group's own rate
    give different answers, and Berk notes that the choice of which group's rate to
    adopt is a policy decision), or adjust forecasts after fitting (see ``eqthr()``).
    ``fair()`` and ``fairdf()`` measure disparities; ``eqbase()`` is a remedy and shows
    its price.

    **References**

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Kamiran, F. and Calders, T. (2012). Data preprocessing techniques for
    classification without discrimination. *Knowledge and Information Systems*, 33(1),
    1-33. `https://doi.org/10.1007/s10115-011-0463-8
    <https://doi.org/10.1007/s10115-011-0463-8>`__

    Kish, L. (1965). *Survey Sampling*. New York: Wiley.

    .. rdoc end

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Kamiran, F. and Calders, T. (2012). Data preprocessing techniques for
    classification without discrimination. Knowledge and Information
    Systems, 33(1), 1-33. doi:10.1007/s10115-011-0463-8

    Examples
    --------
    >>> r = eqbase(y=[1, 1, 0, 0, 0, 1, 0, 0], grp=["a"] * 4 + ["b"] * 4)
    >>> list(r)
    ['w', 'fac', 'target', 'tab', 'tab2']
    """
    return jcall("eqbase", y=y, grp=grp, target=target, ref=ref, w=w, pred=pred, pred2=pred2)


def eqthr(score: Any, y: Any = None, grp: Any = None, crit: Any = "fpr", target: Any = None,
          cut: Any = 0.5, ratio: Any = 1) -> Any:
    r"""Cut-offs by group for a common error rate or stated detention rates.

    A remedy applied after fitting: for each group the rule that flags the
    cases whose score exceeds a group cut, and those at the cut with a
    stated probability, so that the group's false positive rate
    (``crit="fpr"``), true positive rate (``"tpr"``, equality of
    opportunity, Hardt, Price and Srebro 2016) or share flagged (``"use"``,
    a quota such as the judges' detention rate for the group, Kleinberg et
    al. 2018) equals a target; or the randomised rules of least expected
    cost under equal opportunity (``"opp"``) or equalised odds
    (``"odds"``) over the convex hulls of the groups' ROC curves (Hardt,
    Price and Srebro 2016).

    Parameters
    ----------
    score : sequence of float
        The score of each case, higher meaning higher risk.
    y : sequence, optional
        Outcomes, 0 or 1; may be left out with ``crit="use"``.
    grp : sequence
        Group of each case.
    crit : {"fpr", "tpr", "use", "opp", "odds"}
        The rate made equal to the target, or equal opportunity /
        equalised odds at least cost (``target`` not used).
    target : float, sequence or mapping, optional
        One rate in [0, 1] for all groups, one per group (in the order of
        the sorted group labels), or a mapping from group label to rate.
        Left out: the pooled rate of the common rule ``score > cut``.
    cut : float
        The common cut of the default target and of ``tab0``.
    ratio : float
        Cost of a false negative relative to a false positive.

    Returns
    -------
    Record
        ``rule`` (by group: ``target``, ``cut``, ``q``; None for opp/odds),
        ``mix`` (opp/odds: by group and cut used, ``cut``, ``w``, ``fpr``,
        ``tpr``), ``p`` (each case's probability of being flagged), ``tab``
        and ``tab0`` (by group, for the rule and for the common cut:
        ``n``, ``base``, ``use``, ``tpr``, ``fpr``, ``fnr``, ``ppv``,
        ``npv``, ``fpfn``, ``fnn``, ``acc``, in expected counts), ``roc``
        (``group``, ``cut``, ``fpr``, ``tpr``, ``up``, ``low``), ``cost``
        (per case: ``con``, ``unc``, ``price``), ``crit``, ``cut``,
        ``ratio``.

    Notes
    -----
    In group :math:`g` the rule :math:`(t_g, q_g)` flags case :math:`i`
    with probability :math:`\pi_i = 1\{s_i > t_g\} + q_g 1\{s_i = t_g\}`,
    :math:`0 \le q_g < 1`. Along the path of such rules from "flag nobody"
    to "flag everybody" (distinct scores in decreasing order, linear in
    :math:`q` between them) the reference count :math:`R_g` (false
    positives, true positives or both) is non-decreasing; the rule chosen
    has :math:`R_g = \rho_g M_g` with :math:`M_g` the number of negatives,
    positives or cases of the group. Where several points qualify, the
    last is taken for ``"fpr"`` (most true positives at that rate) and the
    first for ``"tpr"`` (fewest false positives). Rates are expectations
    over the randomisation, computed exactly; no draw is made.

    With ``"odds"``, each group's achievable rates are the convex hull
    :math:`H_g` of its ROC points; the cost of a common point is
    :math:`N f + \lambda P (1 - t)`, the best :math:`t` is
    :math:`U(f) = \min_g U_g(f)` (upper hulls), and :math:`N f - \lambda P
    U(f)` is convex piecewise linear with breaks at hull vertices and
    crossings of two groups' hulls, all evaluated: the exact optimum of
    the linear programme of Hardt, Price and Srebro on the empirical
    hulls. With ``"opp"`` each group takes the least :math:`f_g` on its
    upper hull at a common :math:`t`, minimised over the hull vertices'
    ordinates. ``cost`` compares with each group's own least-cost cut.
    The score is not refitted; the rates are those of the cases given.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` have a score :math:`s_i` (higher meaning higher risk), a
    group :math:`g_i` and, unless ``crit = "use"``, an outcome :math:`y_i \in \{0, 1\}`. In
    group :math:`g` the rule :math:`(t_g, q_g)` flags case :math:`i` with probability

    .. math::

       \pi_i = \mathbf{1}\{s_i > t_g\} + q_g\, \mathbf{1}\{s_i = t_g\}, \qquad 0 \le q_g < 1.

    Its rates are expectations over that randomisation, computed exactly (no draw is
    made): with :math:`TP_g = \sum_{i \in g} \pi_i y_i`,
    :math:`FP_g = \sum_{i \in g} \pi_i (1 - y_i)`, :math:`P_g` and :math:`N_g` the numbers of
    positive and negative cases and :math:`n_g` the group size,

    .. math::

       \mathrm{fpr}_g = FP_g / N_g, \quad \mathrm{tpr}_g = TP_g / P_g, \quad \mathrm{use}_g = (TP_g + FP_g) / n_g.

    **The rule chosen**

    Write :math:`R_g` for the reference count of the criterion (:math:`FP_g`,
    :math:`TP_g` or :math:`TP_g + FP_g`) and :math:`M_g` for its denominator
    (:math:`N_g`, :math:`P_g` or :math:`n_g`). With the distinct scores of the group
    :math:`u_1 > \dots > u_m`, the rules :math:`(u_j, q)`, :math:`q \in [0, 1]`, form a path
    from "flag nobody" to "flag everybody" along which :math:`TP_g`, :math:`FP_g` and
    :math:`R_g` are non-decreasing and linear in :math:`q`. For the target rate
    :math:`\rho_g` the rule chosen is a point of this path with

    .. math::

       R_g = \rho_g M_g;

    such a point always exists, and where several do (a stretch of the path on which
    only cases of the other outcome are added) it is the last one for ``"fpr"`` (the
    most true positives at that false positive rate) and the first one for ``"tpr"``
    (the fewest false positives at that true positive rate). Among rules that flag by
    the score within a group these maximise :math:`TP_g` at the stated
    :math:`\mathrm{fpr}_g` and minimise :math:`FP_g` at the stated
    :math:`\mathrm{tpr}_g`. A point at a vertex is reported with :math:`q_g = 0` and the
    next lower distinct score as cut (:math:`t_g = -\infty` when everybody is flagged).
    With ``crit = "use"`` and integer quotas :math:`\rho_g n_g` and no tied scores at the
    boundary, the rule flags exactly the :math:`\rho_g n_g` highest scores of the group,
    as the constrained reranking of Kleinberg et al. (2018, Table VII) does.

    The target is one rate for every group or one per group. Left out, it is the rate
    of the common rule :math:`s_i > c` (``cut``) over all cases pooled, so that the new
    rule matches the pooled rate in every group.

    **Equal opportunity and equalised odds at least cost**

    With ``crit = "opp"`` or ``"odds"`` the target is not stated but chosen. In group
    :math:`g`, the ROC points of the cuts,
    :math:`(f_{gj}, t_{gj}) = (FP_{gj} / N_g, TP_{gj} / P_g)` for the rules flagging the
    :math:`j` highest distinct scores (:math:`j = 0` flags nobody, the last everybody),
    span a convex hull :math:`H_g`; a rule that draws one of these cuts at random with
    probabilities :math:`w_{gj}` attains every point of :math:`H_g` and nothing else
    among rules that use the score and the group only through cuts. The expected cost
    of rates :math:`(f_g, t_g)` in every group is

    .. math::

       C = \sum_g \left[ N_g f_g + \lambda P_g (1 - t_g) \right],

    with :math:`\lambda` = ``ratio``. Equalised odds asks for a common point
    :math:`(f, t) \in \bigcap_g H_g`, and then :math:`C = N f + \lambda P (1 - t)`: since each hull
    contains the diagonal and lies between its lower hull :math:`L_g` and upper hull
    :math:`U_g`, the intersection is :math:`\{(f, t): \max_g L_g(f) \le t \le \min_g U_g(f)\}`
    for every :math:`f \in [0, 1]`, so the best point is :math:`t = U(f) = \min_g U_g(f)` with
    :math:`f` minimising :math:`N f - \lambda P U(f)`, a convex piecewise-linear function
    whose breaks are the abscissae of the hull vertices and of the crossings of two
    groups' upper hulls: all of them are evaluated, and the result is the exact optimum
    of the linear programme of Hardt, Price and Srebro (2016) on the empirical hulls,
    found without a solver. A group whose upper hull passes through the point mixes two
    adjacent vertices; any other mixes its upper and lower hull at :math:`f` (at most
    four cuts). Equal opportunity asks only for a common :math:`t`: each group then
    takes the least :math:`f_g` on its upper hull at :math:`t`, the total
    :math:`\sum_g N_g f_g(t) + \lambda P (1 - t)` is convex and piecewise linear in :math:`t`
    with breaks at the ordinates of the upper hull vertices, all of which are
    evaluated. Ties go to the smallest :math:`f` (odds) or :math:`t` (opp). The mixture
    reported is one of possibly several that give the same rates.

    ``cost`` gives, per case, the expected cost of the rule (``con``), the cost of each
    group's own least-cost cut (``unc``, a vertex of its path) and their difference
    (``price``), for every ``crit``.

    **The tables**

    ``tab`` (the rule by group) and ``tab0`` (the common cut,
    :math:`\pi_i = \mathbf{1}\{s_i > c\}`) give for each group, in expected counts: ``n``,
    ``base``, ``use``, ``tpr``, ``fpr``, ``fnr``, ``ppv``, ``npv``, ``fpfn`` (false
    positives over false negatives), ``fnn`` (false negatives per case of the group:
    with flagging meaning detention, the failures among those released per case heard,
    the "crime rate" of Kleinberg et al. 2018) and ``acc``; with ``crit = "use"`` and no
    ``y``, only ``n`` and ``use``. These are the measures of ``cnftab()`` and
    ``eqbase()`` for two classes.

    **Assumptions and what the rule means**

    The score is taken as given; nothing is refitted. A randomised rule (:math:`q_g > 0`)
    treats cases with the same score differently by chance; Berk (2019, sec. 6.4)
    cautions that equalising one rate moves others (compare ``tab`` with ``tab0``) and
    that different cuts by group is itself unequal treatment by group. The rates are
    those of the cases given: on training cases they are optimistic; set the cuts on
    evaluation cases.

    **Conventions**

    Missing values are refused. A group with no negative case (for ``"fpr"``) or no
    positive case (for ``"tpr"``) is refused by name. A rate with an empty denominator
    is ``NaN``. Groups are ordered as a factor's levels, otherwise sorted as text.
    Computing time is :math:`O(n \log n)`.

    **What it does not do**

    It does not choose a stated target, which is a policy decision, and does not draw
    the randomised flags: ``p`` gives the probabilities. The rates and costs are those
    of the cases given, without intervals (a bootstrap that repeats the choice in each
    resample is not provided). Rules are mixtures of cuts on the score within group: a
    derived predictor that reverses the score is not considered. For the best accuracy
    within a tolerated gap, and the comparison of policies, see ``fairfr()``.

    **References**

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press. Ch. 3 (separation, pp. 56-60).

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in supervised
    learning. *Advances in Neural Information Processing Systems*, 29. Curran
    Associates.
    `https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html
    <https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html>`__

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    .. rdoc end

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in
    supervised learning. Advances in Neural Information Processing Systems,
    29. Curran Associates.

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
    Mullainathan, S. (2018). Human decisions and machine predictions. The
    Quarterly Journal of Economics, 133(1), 237-293. doi:10.1093/qje/qjx032

    Examples
    --------
    >>> r = eqthr([0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2], grp=["a"] * 4 + ["b"] * 4,
    ...           crit="use", target=[0.25, 0.5])
    >>> len(r["p"])
    8
    """
    return jcall("eqthr", score=score, y=y, grp=grp, crit=crit, target=target, cut=cut,
                 ratio=ratio)


def fairfr(score: Any, y: Any = None, grp: Any = None, crit: Any = "fpr", ratio: Any = 1,
           grid: Any = None) -> Any:
    r"""The accuracy and fairness trade-off of cut-offs by group, and five policies compared.

    For each tolerated gap :math:`\delta` between groups in a chosen rate
    (false positive rate, true positive rate or share flagged), the least
    expected cost per case, and the accuracy, that rules with one cut per
    group and a probability at the cut reach on the cases given, with the
    rules (Berk 2019, secs. 6.4 and 7.3).

    Parameters
    ----------
    score : sequence of float
        The score of each case, higher meaning higher risk.
    y : sequence
        Outcomes, 0 or 1.
    grp : sequence
        Group of each case.
    crit : {"fpr", "tpr", "use"}
        The rate whose gap between groups is constrained.
    ratio : float
        Cost of a false negative relative to a false positive, positive.
    grid : sequence of float, optional
        Tolerated gaps in [0, 1]; by default 11 equally spaced from 0 to
        the gap of the unconstrained rules, which is always added.

    Returns
    -------
    Record
        ``front`` (by gap: ``delta``, ``gap``, ``loss``, ``acc``, ``unc``),
        ``rule`` (by gap and group: ``delta``, ``group``, ``cut``, ``q``,
        ``rate``, ``use``, ``tpr``, ``fpr``, ``ppv``), ``pol`` (by policy
        and group: ``use``, ``tpr``, ``fpr``, ``ppv``), ``tot`` (by policy:
        ``loss``, ``diff`` against ``maxutil``), ``crit``, ``ratio``. The
        policies (Barocas, Hardt and Narayanan 2023, ch. 3): ``maxutil``
        (each group's least-cost cut), ``single`` (one cut), ``parity``
        (equal shares flagged, one cut per group with a probability at the
        cut), ``opp`` and ``odds`` (as :func:`eqthr`); None when a group
        lacks an outcome.

    Notes
    -----
    A rule flags case :math:`i` of group :math:`g` with probability
    :math:`\pi_i = 1\{s_i > t_g\} + q_g 1\{s_i = t_g\}` (as in
    :func:`eqthr`). For each :math:`\delta`

    .. math::

        L(\delta) = \min_{(t_g, q_g)} \frac{FP + \lambda FN}{n}
        \quad \text{s.t.} \quad \max_g r_g - \min_g r_g \le \delta,

    with :math:`\lambda` = ``ratio`` and expected counts
    :math:`FP = \sum_i \pi_i (1 - y_i)`, :math:`FN = \sum_i (1 - \pi_i)
    y_i`. The constraint holds when every rate lies in a window
    :math:`[a, a + \delta]`; for fixed :math:`a` the problem separates by
    group, each group's least cost over a window is at a vertex of its
    path of rules or at the window's ends, and as a function of :math:`a`
    the total is piecewise concave, so searching the values of :math:`a`
    where a vertex rate equals :math:`a` or :math:`a + \delta` gives the
    exact minimum over this class of rules, in :math:`O(V^2)` per
    :math:`\delta` for :math:`V` distinct scores. Ties: smallest
    :math:`a`, then the rule flagging fewest. Mixtures of two cuts per
    group (the convex hull of the ROC curve) and constraints on two rates
    at once (equalised odds) are not searched. The costs are those of the
    cases given: optimistic on the cases used to choose the rules.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` have a score :math:`s_i`, an outcome
    :math:`y_i \in \{0, 1\}` and a group :math:`g_i \in \{1, \dots, G\}`. A rule gives each
    group a cut :math:`t_g` and a probability :math:`q_g \in [0, 1)` and flags case
    :math:`i` with probability
    :math:`\pi_i = \mathbf{1}\{s_i > t_{g_i}\} + q_{g_i} \mathbf{1}\{s_i = t_{g_i}\}`, as in
    ``eqthr()``. Its expected counts are :math:`FP = \sum_i \pi_i (1 - y_i)` and
    :math:`FN = \sum_i (1 - \pi_i) y_i`, and the rate :math:`r_g` of group :math:`g` is its
    false positive rate, true positive rate or share flagged (``crit``).

    **The frontier**

    With :math:`\lambda` the cost of a false negative relative to a false positive
    (``ratio``), for each :math:`\delta` in the grid

    .. math::

       L(\delta) = \min_{(t_g, q_g)_g} \frac{FP + \lambda FN}{n} \quad \text{subject to} \quad \max_g r_g - \min_g r_g \le \delta.

    The constraint holds exactly when every :math:`r_g` lies in a common window
    :math:`[a, a + \delta]`; for fixed :math:`a` the problem separates by group. In each
    group the rules form a path in order of decreasing cut along which the counts are
    piecewise linear (linear in :math:`q` between two distinct scores), so the least
    cost of a group over a window is reached at a vertex of the path inside it or at
    the first point of rate :math:`a` or the last of rate :math:`a + \delta`. Between two
    consecutive values of :math:`a` at which some group's vertex rate equals :math:`a`
    or :math:`a + \delta`, each group's least cost is the minimum of constants and of
    functions linear in :math:`a`, hence concave, and so is their sum: the minimum over
    :math:`a` is attained at one of those values (or at 0 or :math:`1 - \delta`), which
    are all searched. The result is the exact minimum over this class of rules, not an
    approximation. ``acc`` is :math:`1 - (FP + FN) / n` of the rule found; with
    :math:`\lambda = 1`, :math:`L(\delta) = 1 - \mathrm{acc}`.

    The grid defaults to 11 equally spaced values from 0 to :math:`\delta_0`, the gap
    of the unconstrained rules (each group's least-cost rule on its own);
    :math:`\delta_0` is added to a grid given, and its row is marked ``unc``. Ties: the
    smallest :math:`a`, and in a group the rule earliest on the path (fewest flagged).

    **The five policies**

    ``pol`` and ``tot`` compare, with cost :math:`FP + \lambda FN`: ``maxutil``, each
    group's own least-cost cut (a vertex of its path, the first on ties); ``single``,
    the one cut on all cases of least total cost (the cut that flags fewest on ties);
    ``parity``, equal shares flagged at least cost among rules with one cut per group
    and a probability at the cut (the frontier above at :math:`\delta = 0` with
    ``crit = "use"``); ``opp`` and ``odds``, the least-cost randomised rules over the
    groups' ROC hulls of ``eqthr()``. ``diff`` is each policy's cost minus that of
    ``maxutil``. When a group lacks an outcome, ``pol`` and ``tot`` are ``NULL``.

    **Algorithm**

    For :math:`V` distinct scores in all, the search evaluates :math:`O(V)` windows,
    each in :math:`O(V)` time: :math:`O(V^2)` per value of :math:`\delta`, run compiled
    in R, the command line and Python alike; round the scores to coarsen it.

    **Assumptions and what the curve means**

    The score is fixed; only the cuts move. The costs and rates are those of the cases
    given, so the curve is optimistic on the cases used to choose the rules: compute it
    on evaluation cases, and expect the chosen rules to do somewhat worse on new ones.
    The curve shows a price, not which point to choose; Berk (2019, sec. 6.4) cautions
    that equalising one rate moves the others (see ``rule``) and that different cuts by
    group are unequal treatment by group.

    **Conventions**

    Missing values are refused. A group with no negative case (for ``"fpr"``) or no
    positive case (for ``"tpr"``) is refused by name. Rates with an empty denominator
    are ``NaN``.

    **What it does not do**

    It searches one cut per group, with a probability at that cut. Mixing two cuts per
    group reaches the convex hull of the group's ROC curve and can do better where the
    curve is not concave; that, and constraints on two rates at once (equalised odds,
    Hardt, Price and Srebro 2016), are not searched for the frontier; only the policies
    ``opp`` and ``odds`` use the ROC hulls (see ``eqthr()`` for equalised odds at least
    cost). It does not refit the score: remedies before or within fitting
    (``eqbase()``) can move the frontier itself; training under a fairness constraint
    is not provided.

    **References**

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press. Ch. 3 (credit scoring, pp. 67-71).

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in supervised
    learning. *Advances in Neural Information Processing Systems*, 29. Curran
    Associates.
    `https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html
    <https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html>`__

    .. rdoc end

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in
    supervised learning. Advances in Neural Information Processing Systems,
    29. Curran Associates.

    Examples
    --------
    >>> r = fairfr([4, 3, 2, 1, 4, 3, 2, 1], [1, 1, 0, 0, 1, 0, 0, 0],
    ...            ["a"] * 4 + ["b"] * 4, crit="use")
    >>> list(r)
    ['front', 'rule', 'pol', 'tot', 'crit', 'ratio']
    """
    return jcall("fairfr", score=score, y=y, grp=grp, crit=crit, ratio=ratio, grid=grid)


def rskslm(x: Any, y: Any, size: Any = 5, cmax: Any = 5, imax: Any = 10, c0: Any = 1e-6,
           loss: Any = "logistic", wpos: Any = 1, exact: Any = None, maxenum: Any = 2e5,
           fold: Any = None) -> Any:
    r"""Integer risk scores (the RiskSLIM and SLIM objectives).

    Small integer points for each predictor and an integer intercept, at
    most ``size`` non-zero, minimising the mean logistic loss (risks are
    the logistic function of the total; Ustun and Rudin 2019) or SLIM's
    weighted 0-1 loss (Zeng, Ustun and Rudin 2017) plus ``c0`` per non-zero
    point. Exact by enumeration when the lattice has at most ``maxenum``
    candidates; otherwise a heuristic with a certified lower bound and gap.

    Parameters
    ----------
    x : list of rows, or mapping of columns
        The predictors; a mapping keeps its column names, rows are named
        x1, x2, ...
    y : sequence
        Outcomes, 0 or 1, both present.
    size, cmax, imax : int
        The most non-zero points, the largest absolute point and the
        largest absolute intercept.
    c0 : float
        Charge per non-zero point, at least 0.
    loss : {"logistic", "01"}
    wpos : float
        Weight of a case with y = 1 (1 for y = 0).
    exact : bool, optional
        True to enumerate, False for the heuristic; by default enumerate
        when there are at most ``maxenum`` candidates.
    maxenum : float
    fold : sequence of int, optional
        Fold of each case (1 to K, each used, K >= 2) for held-out scores.

    Returns
    -------
    Record
        ``points``, ``tab`` (``score``, ``n``, ``events``, ``obs``,
        ``risk``), ``loss``, ``obj``, ``nnz``, ``lower``, ``gap``, ``mthd``
        ("enum" or "heuristic"), ``ncand``, ``auc``, ``ece``, ``cv``
        (``auc``, ``ece``, ``z``; None without ``fold``).

    Notes
    -----
    With :math:`m_i = 2y_i - 1`, :math:`z_i = b + x_i^\top\lambda`,
    :math:`b \in \{-B..B\}`, :math:`\lambda_j \in \{-C..C\}`,
    :math:`\lVert\lambda\rVert_0 \le k`, the problem is

    .. math::

        \min \frac{1}{n}\sum_i w_i \ell(m_i z_i) + c_0 \lVert\lambda\rVert_0,

    :math:`\ell(v) = \log(1 + e^{-v})` or :math:`1\{v \le 0\}` (a score of
    0 is an error, as in SLIM). The enumeration covers
    :math:`N = (2B+1)\sum_{s \le k}\binom{d}{s}(2C)^s` candidates (ties
    within 1e-12 relative to the least sum of absolute values, then the
    first). The heuristic: the box-constrained continuous relaxation by
    coordinate descent with halved Newton steps, the k largest rounded to
    the nearest integer, then discrete coordinate descent; for the
    logistic loss its lower bound is the linearisation
    :math:`f(\tilde\beta) + \sum_j \min_{|u_j| \le h_j} \nabla_j
    f(\tilde\beta)(u_j - \tilde\beta_j)`, valid by convexity, and ``gap``
    is :math:`(\mathrm{obj} - L)/\mathrm{obj}`. It is not the lattice
    cutting-plane algorithm nor an integer program; heuristic results are
    not certified optimal. ``auc`` (ties one half) and ``ece``
    (:math:`n^{-1}\sum_i |p_i - \bar y_{z_i}|`) are unweighted.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` have predictors :math:`x_i \in \mathbb{R}^d` (typically 0/1
    indicators) and outcome :math:`y_i \in \{0, 1\}`; :math:`m_i = 2 y_i - 1`. A scoring system
    is an integer intercept :math:`b \in \{-B, \dots, B\}` (``imax``) and integer points
    :math:`\lambda_j \in \{-C, \dots, C\}` (``cmax``) with
    :math:`\lVert \lambda \rVert_0 \le k` (``size``); the score of case :math:`i` is
    :math:`z_i = b + x_i^\top \lambda`. Case weights are :math:`w_i = w_+` (``wpos``) for
    :math:`y_i = 1` and 1 otherwise.

    **The problem**

    .. math::

       \min_{b, \lambda} \; \frac{1}{n} \sum_{i=1}^n w_i\, \ell(m_i z_i) + c_0 \lVert \lambda \rVert_0,

    with :math:`\ell(v) = \log(1 + e^{-v})` for ``loss = "logistic"`` (the predicted risk of
    a score :math:`z` is then :math:`1 / (1 + e^{-z})`) and
    :math:`\ell(v) = \mathbf{1}\{v \le 0\}` for ``loss = "01"`` (a score of 0 counts as an
    error for either outcome, as in SLIM; the forecast is positive when :math:`z_i > 0`).
    The intercept is not charged. ``loss`` in the result is the first term, ``obj`` the
    whole objective.

    **Exact search**

    When the number of candidates

    .. math::

       N = (2B + 1) \sum_{s=0}^{\min(k, d)} \binom{d}{s} (2C)^s

    is at most ``maxenum`` (or ``exact = TRUE``), every candidate is evaluated: supports
    in increasing size (in the order of ``utils::combn()``), the non-zero values of
    each, the intercept. The result is a global optimum (``mthd = "enum"``,
    ``lower = obj``, ``gap = 0``). Ties within a relative :math:`10^{-12}` go to the least
    :math:`|b| + \sum_j |\lambda_j|`, then to the first enumerated. Time is :math:`O(nN)`.

    **Heuristic search and its bound**

    Otherwise (``mthd = "heuristic"``): (i) the continuous relaxation, the least mean
    weighted logistic loss over the box :math:`|b| \le B`, :math:`|\lambda_j| \le C`
    without the count of non-zeros, by cyclic coordinate descent with projected Newton
    steps halved until the loss does not rise (at most 500 sweeps; stop when no
    coordinate moves by more than :math:`10^{-12}`); (ii) the :math:`k` largest relaxed
    points in absolute value rounded to the nearest integer (ties to even), the others
    set to 0, the intercept rounded; (iii) discrete coordinate descent: each coordinate
    in turn, intercept first, moved to the integer value of least objective in its
    range when that lowers the objective, never past :math:`k` non-zero points, until a
    sweep moves nothing (at most 100 sweeps). For the logistic loss the lower bound is

    .. math::

       L = f(\tilde\beta) + \sum_j \min_{u_j \in [-h_j, h_j]} \nabla_j f(\tilde\beta)\,(u_j - \tilde\beta_j) \le \min f \le \mathrm{obj}^*,

    with :math:`f` the mean weighted logistic loss, :math:`\tilde\beta` the relaxed
    point and :math:`h_j` its box: valid because :math:`f` is convex, whether or not
    the descent converged, and below the optimum of the integer problem since that
    problem is the relaxation with more constraints and a non-negative charge. ``gap``
    is :math:`(\mathrm{obj} - L) / \mathrm{obj}`. The 0-1 loss has no convex relaxation:
    its heuristic starts from the logistic one's rounding and has no bound (``lower``
    and ``gap`` are ``NaN``).

    This is not the lattice cutting-plane algorithm of Ustun and Rudin (2019) nor the
    integer program of SLIM, which need a mixed-integer solver; the heuristic results
    are not certified optimal, and the gap is often loose because the bound ignores
    integrality and the charge for non-zeros. Only naive rounding is tried (not their
    sequential rounding or polishing), and there is no branch and bound.

    **Score table, AUC and calibration**

    ``tab`` has one row per score value taken by the cases: ``score``, ``n``,
    ``events``, ``obs`` (the observed share of :math:`y = 1`) and, for the logistic loss,
    ``risk`` :math:`= 1 / (1 + e^{-z})`. ``auc`` is the Mann-Whitney estimate on the scores
    (ties count one half); ``ece`` the expected calibration error of Ustun and Rudin
    (2019),

    .. math::

       \mathrm{ece} = \frac{1}{n} \sum_i |p_i - \bar y_{z_i}|,

    with :math:`p_i` the predicted risk and :math:`\bar y_z` the observed share among
    the cases of score :math:`z` (logistic loss only). Both are unweighted and
    optimistic on the training cases. With ``fold``, the model is refitted (with the
    same settings and choice of method) without each fold, the held-out cases are
    scored, and ``cv`` gives the AUC and calibration error of the pooled held-out
    scores.

    **Assumptions and conventions**

    The loss is the empirical risk on the cases given; the points are bounded, so
    separation and collinear or constant columns cause no failure (a constant column
    acts as a second intercept and is charged). Missing values are refused; ``y`` must
    hold both outcomes. Columns are named ``x1``, ``x2``, ... when ``x`` has no names.
    ``size`` above the number of columns allows them all.

    **What it does not do**

    It does not choose ``c0``, ``size`` or the ranges (cross-validate them), does not
    enforce other operational constraints, does not scale or binarise the predictors,
    and gives no standard errors for the points.

    **References**

    Ustun, B. and Rudin, C. (2019). Learning optimized risk scores. *Journal of Machine
    Learning Research*, 20(150), 1-75.

    Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification models for
    recidivism prediction. *Journal of the Royal Statistical Society, Series A*,
    180(3), 689-722. `https://doi.org/10.1111/rssa.12227
    <https://doi.org/10.1111/rssa.12227>`__

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    .. rdoc end

    References
    ----------
    Ustun, B. and Rudin, C. (2019). Learning optimized risk scores. Journal
    of Machine Learning Research, 20(150), 1-75.

    Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification
    models for recidivism prediction. Journal of the Royal Statistical
    Society, Series A, 180(3), 689-722. doi:10.1111/rssa.12227

    Examples
    --------
    >>> x = [[1, 1], [1, 1], [1, 0], [1, 0], [0, 1], [0, 1], [0, 0], [0, 0],
    ...      [1, 1], [0, 0], [1, 0], [0, 1]]
    >>> r = rskslm(x, [1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1], size=2, cmax=2, imax=3, c0=0.01)
    >>> r["mthd"]
    'enum'
    """
    return jcall("rskslm", x=x, y=y, size=size, cmax=cmax, imax=imax, c0=c0, loss=loss, wpos=wpos,
                 exact=exact, maxenum=maxenum, fold=fold)


def optbs(fit: Any, perf: Any, data: Any, nboot: int = 200, seed: Any = None) -> Any:
    r"""Bootstrap internal validation: optimism-corrected performance.

    Runs in the library's C++ core (clab_jrunf()), which draws the
    resamples with R's generator (``sample.int(n, n, TRUE)`` after
    ``set.seed(seed)``: the rows R's ``optbs()`` takes for the same seed)
    and calls ``fit`` and ``perf`` back; ``seed`` None draws a seed from
    the operating system.

    Parameters
    ----------
    fit : callable or mapping
        ``fit(data)`` returns a model. Or the built-in choice of the
        command line, ``{"logit": {"y": "y", "x": [...]}}`` (the logistic
        regression of the column ``y`` on the columns ``x``), computed in
        the core on ``data`` given as a mapping of columns; ``perf`` is
        then ``"brier"``, ``"auc"`` or a list of both.
    perf : callable or str or list
        ``perf(model, data)`` returns a number or a mapping of measure name
        to number, the same measures every time; with the built-in ``fit``
        the names of its measures.
    data : sequence of rows, or an object with ``iloc`` (a pandas data
        frame) or ``take`` (a NumPy array)
        The cases, one per row; ``fit`` and ``perf`` get its resampled rows
        in the same type.
    nboot : int
        Number of resamples, at least 1.
    seed : int, optional
        Seed of the resample draws.

    Returns
    -------
    Record
        ``perf`` (a table: ``measure``, ``app``, ``opt``, ``corr``, ``se``),
        ``rep`` (the optimism of each resample, one row per resample, None
        for one that failed), ``nok``, ``nboot``.

    Notes
    -----
    With apparent performance :math:`A = P(M(D), D)` and, for resamples
    :math:`D_b^*` of the n cases drawn with replacement and
    :math:`M_b = M(D_b^*)`,

    .. math::

        O_b = P(M_b, D_b^*) - P(M_b, D), \quad \hat O = \frac{1}{B'}
        \sum_b O_b, \quad \hat\theta = A - \hat O

    over the :math:`B'` resamples in which ``fit`` and ``perf`` succeeded
    with finite values (Efron 1983; Harrell, Lee and Mark 1996); a
    resample in which either raised is dropped and counted, an exception
    on the data itself is the error of the call. ``se`` is the Monte Carlo
    standard error :math:`s_O/\sqrt{B'}`, not a standard error of
    :math:`\hat\theta`. Every data-driven step must be inside ``fit``.
    Not given: .632/.632+ estimators, intervals.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    The data are :math:`n` cases :math:`D = (d_1, \dots, d_n)` (the rows of ``data``),
    taken as independent draws from a population. ``fit`` maps a data set to a model
    :math:`M(D)`; ``perf`` maps a model and a data set to one or more measures
    :math:`P(M, D)` (numbers, a named vector for several). The estimand is the expected
    performance of :math:`M(D)` on new cases from the population,
    :math:`\theta = E_{\mathrm{new}}[P(M(D), D_{\mathrm{new}})]`.

    **The estimator**

    The apparent performance is :math:`A = P(M(D), D)`. For :math:`b = 1, \dots, B`
    (``nboot``), :math:`D_b^*` is a resample of :math:`n` cases drawn with replacement,
    :math:`M_b = M(D_b^*)`, and

    .. math::

       O_b = P(M_b, D_b^*) - P(M_b, D), \qquad \hat O = \frac{1}{B'} \sum_{b \in \mathcal{B}} O_b, \qquad \hat\theta = A - \hat O,

    with :math:`\mathcal{B}` the :math:`B'` replicates in which ``fit`` and ``perf``
    returned finite values (``nok``). For a measure where larger is better (AUC,
    accuracy) the optimism is usually positive; for a loss (Brier score, deviance)
    usually negative; the sign convention above is the same for both.

    **Monte Carlo error**

    ``se`` is the Monte Carlo standard error of :math:`\hat O`, :math:`s_O / \sqrt{B'}`
    with :math:`s_O` the standard deviation of the :math:`O_b`: it measures the error
    from using finitely many resamples, not the sampling uncertainty of
    :math:`\hat\theta`, for which this method gives no standard error or interval.

    **Assumptions and what it means**

    The bootstrap stands in for drawing new samples from the population; the correction
    is valid when every step that used the data (selection of predictors, tuning,
    weighting such as ``eqbase()``, choice of cut) is inside ``fit``, so that it is
    repeated in every resample. It estimates performance in the population sampled, not
    in another place or time (external validation). With clustered or dependent cases,
    resampling single rows understates the optimism.

    **Algorithm and conventions**

    One call of ``fit`` and ``perf`` on the original data, then for each resample one
    call of ``fit`` and two of ``perf``: :math:`B + 1` fits in all. A replicate in which
    ``fit`` or ``perf`` fails, or returns a value that is not finite or of another
    length, is dropped and counted; all failing is refused; a failure on the original
    data is that error. The resamples are drawn by the package's C++ core as R's
    ``sample.int(n, n, TRUE)`` draws them (``R_unif_index()``, rejection sampling, on the
    Mersenne-Twister), from the session's stream (set from ``seed`` and restored
    afterwards when ``seed`` is given), which ``fit`` and ``perf`` also draw from
    between the resamples: the draws R's own ``sample.int()`` made. (With ``RNGkind()``
    not the default, the core draws from its own copy of the default generator, seeded
    from the session's stream.) The means and standard deviations are computed in the
    core.

    The user's functions run apart from the calling code: a restart or a calling
    handler established outside the call cannot be reached from inside them; an error
    or an interrupt in them is passed on unchanged once the core has stopped.

    Outside R (the command line, Python, Go, Rust, Java, JavaScript) the same core
    runs, with ``fit`` and ``perf`` functions of that language, given the resampled
    rows; or, on the command line, the built-in logistic regression
    ``{"logit": {"y": "<column>", "x": ["<column>", ...]}}`` (``lgtreg()``, R's
    ``glm(y ~ x, binomial)``) with ``perf`` one or both of ``"brier"`` (the mean of
    :math:`(y_i - \hat p_i)^2`) and ``"auc"`` (the share of pairs of a 1 and a 0 that the
    linear predictor orders, ties a half); a seed left out there is drawn from the
    operating system.

    **What it does not do**

    It does not give the .632 or .632+ estimators, a calibration slope, or a confidence
    interval for the corrected performance; it does not run anything in parallel.

    **References**

    Efron, B. (1983). Estimating the error rate of a prediction rule: improvement on
    cross-validation. *Journal of the American Statistical Association*, 78(382),
    316-331. `https://doi.org/10.1080/01621459.1983.10477973
    <https://doi.org/10.1080/01621459.1983.10477973>`__

    Harrell, F. E., Lee, K. L. and Mark, D. B. (1996). Multivariable prognostic models:
    issues in developing models, evaluating assumptions and adequacy, and measuring and
    reducing errors. *Statistics in Medicine*, 15(4), 361-387.
    `https://doi.org/10.1002/(sici)1097-0258(19960229)15:4%3C361::aid-sim168%3E3.0.co;2-4
    <https://doi.org/10.1002/(sici)1097-0258(19960229)15:4%3C361::aid-sim168%3E3.0.co;2-4>`__

    Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P., Larsson, H.
    and Mallett, S. (2016). Prediction of violent reoffending on release from prison:
    derivation and external validation of a scalable tool. *The Lancet Psychiatry*,
    3(6), 535-543. `https://doi.org/10.1016/s2215-0366(16)00103-6
    <https://doi.org/10.1016/s2215-0366(16)00103-6>`__

    .. rdoc end

    References
    ----------
    Efron, B. (1983). Estimating the error rate of a prediction rule:
    improvement on cross-validation. Journal of the American Statistical
    Association, 78(382), 316-331. doi:10.1080/01621459.1983.10477973

    Harrell, F. E., Lee, K. L. and Mark, D. B. (1996). Multivariable
    prognostic models: issues in developing models, evaluating assumptions
    and adequacy, and measuring and reducing errors. Statistics in
    Medicine, 15(4), 361-387. doi:10.1002/(sici)1097-0258(19960229)15:4<361::aid-sim168>3.0.co;2-4

    Examples
    --------
    >>> ys = [3, 1, 4, 1, 5, 9, 2, 6, 5, 3]
    >>> r = optbs(lambda d: sum(d) / len(d),
    ...           lambda m, d: sum((v - m) ** 2 for v in d) / len(d), ys, nboot=20, seed=1)
    >>> r["nok"]
    20.0
    """
    if isinstance(fit, dict):
        # the built-in choice of the command line: the core checks it
        return jcall("optbs", fit=fit, perf=perf, data=data, nboot=nboot, seed=seed)
    if not callable(fit):
        raise ValueError("optbs: `fit` must be a function of a data set.")
    if not callable(perf):
        raise ValueError("optbs: `perf` must be a function of a model and a data set.")
    n = len(data)
    if n == 0:
        raise ValueError("optbs: `data` must hold at least one case.")

    def take(ix: list) -> Any:
        if hasattr(data, "iloc"):
            return data.iloc[ix]
        if hasattr(data, "take"):
            return data.take(ix, axis=0)
        return [data[i] for i in ix]

    # the core resamples the row numbers i; the data and the model stay here
    m: list = [None]

    def f(d: Any) -> int:
        m[0] = fit(take([int(i) for i in d["i"]]))
        return 0

    def p(_: Any, d: Any) -> Any:
        return perf(m[0], take([int(i) for i in d["i"]]))

    return jcall("optbs", fit=f, perf=p, data={"i": list(range(n))}, nboot=nboot, seed=seed)


def tripod(ans: Any = None, type: Any = "D") -> Any:
    r"""The TRIPOD checklist for a risk tool.

    Lists the 37 items of the TRIPOD statement (Collins et al. 2015) that
    apply to a development study (``"D"``), a validation study (``"V"``) or
    both (``"DV"``), records where each is reported, and lists those not
    reported. It does not judge whether an item is reported adequately.

    Parameters
    ----------
    ans : mapping, optional
        Item identifier ("1" to "22", some as "3a", "3b"; case ignored) to
        where it is reported (text; True for "yes"; None, "" or False for
        not reported).
    type : {"D", "V", "DV"}

    Returns
    -------
    Record
        ``tab`` (``item``, ``section``, ``topic``, ``study``, ``need``,
        ``where``, ``done``), ``miss`` (items needed and not reported),
        ``type``.

    Notes
    -----
    Items 10a, 10b, 14a, 14b, 15a, 15b are for development only, 10c,
    10e, 12, 13c, 17, 19a for validation only; the rest for both, so 31
    items are needed for D or V and 37 for DV. Topics are paraphrased; the
    statement's wording governs. Extensions of the statement (clustered
    data, machine learning, the 2024 update) are not covered.


    .. rdoc begin

    From the R help page:

    **The checklist**

    Each item has an identifier (``"1"`` to ``"22"``, some split as ``"3a"``,
    ``"3b"``), a section of the report, a topic (paraphrased here; the wording of the
    statement and its explanation and elaboration paper govern), and the studies it
    applies to: ``"D"`` (development only: items 10a, 10b, 14a, 14b, 15a, 15b), ``"V"``
    (validation only: 10c, 10e, 12, 13c, 17, 19a) or ``"DV"`` (both). An item is needed
    when it applies to ``type``; a study that both develops and validates (``"DV"``)
    needs all 37. An item is reported when ``ans`` gives it a value other than ``NA``,
    ``""`` or ``FALSE`` (the value, such as a page or section, is kept as text;
    ``TRUE`` is kept as ``"yes"``).

    **Conventions**

    Identifiers in ``ans`` are matched exactly (case does not matter); an unknown
    identifier is refused by name. Items in ``ans`` that do not apply to ``type`` are
    kept and marked as not needed.

    **What it does not do**

    It does not read the report, score its quality, or cover the extensions of the
    statement (for clustered data, for machine learning models, or the 2024 update),
    whose items differ.

    **References**

    Collins, G. S., Reitsma, J. B., Altman, D. G. and Moons, K. G. M. (2015).
    Transparent reporting of a multivariable prediction model for individual prognosis
    or diagnosis (TRIPOD): the TRIPOD statement. *Annals of Internal Medicine*, 162(1),
    55-63. `https://doi.org/10.7326/M14-0697 <https://doi.org/10.7326/M14-0697>`__

    Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P., Larsson, H.
    and Mallett, S. (2016). Prediction of violent reoffending on release from prison:
    derivation and external validation of a scalable tool. *The Lancet Psychiatry*,
    3(6), 535-543. `https://doi.org/10.1016/s2215-0366(16)00103-6
    <https://doi.org/10.1016/s2215-0366(16)00103-6>`__

    .. rdoc end

    References
    ----------
    Collins, G. S., Reitsma, J. B., Altman, D. G. and Moons, K. G. M.
    (2015). Transparent reporting of a multivariable prediction model for
    individual prognosis or diagnosis (TRIPOD): the TRIPOD statement.
    Annals of Internal Medicine, 162(1), 55-63. doi:10.7326/M14-0697

    Examples
    --------
    >>> r = tripod({"1": "title", "16": "Table 2"})
    >>> r["type"]
    'D'
    """
    return jcall("tripod", ans=ans, type=type)
