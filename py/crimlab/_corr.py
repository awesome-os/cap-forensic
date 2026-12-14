# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Corrections and sentencing (R/corr.R)."""

from __future__ import annotations

from typing import Any

from . import _clab
from ._out import Table, Vector, tab, vec
from ._util import Vec, grp, label1, labels, named


def incap(lam: Vec, q: Vec, s: Vec, share: Vec | None = None) -> Table:
    """Incapacitation: crime rate, share prevented and the marginal year.

    An offender commits crimes at rate ``lam`` a year while free, and each
    crime leads to a custodial sentence of ``s`` years with probability
    ``q``. Over a career the crime rate is ``lam / (1 + lam q s)``; the
    share prevented, ``lam q s / (1 + lam q s)``, never reaches 1, and one
    more year of sentence prevents less for each year added. See
    ``proof("incap")`` and :func:`incapr`.

    Parameters
    ----------
    lam : offending rates while free (crimes a year), positive, one per
        group, optionally named.
    q : the chance a crime leads to a custodial sentence, above 0 and at
        most 1: one value, or one per group.
    s : sentence lengths in years, non-negative: one value, or one per
        group.
    share : None, or one non-negative population share per group, summing
        to 1.

    Returns
    -------
    A data frame: ``group``, ``lam``, ``q``, ``s``, ``rate`` (the long-run
    crime rate), ``prev`` (the share prevented) and ``marg`` (the crimes a
    year one more year of sentence prevents). With ``share``, a last row
    ``all`` holds the weighted free rate in ``lam``, the weighted rate in
    ``rate`` and the share of all offending prevented in ``prev``; its
    ``q``, ``s`` and ``marg`` are None (R's NA).


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    With :math:`\\lambda` = ``lam``, :math:`q` = ``q`` and :math:`s` = ``s``:

    .. math::

       \\mathrm{rate} = \\frac{\\lambda}{1 + \\lambda q s}, \\qquad \\mathrm{prev} = \\frac{\\lambda q s}{1 + \\lambda q s}, \\qquad \\mathrm{marg} = \\frac{\\lambda^2 q}{(1 + \\lambda q s)(1 + \\lambda q (s + 1))},

    ``marg`` being the fall in ``rate`` from :math:`s` to :math:`s + 1`. With shares
    :math:`\\pi_g`, the ``all`` row holds :math:`\\sum_g \\pi_g \\lambda_g`,
    :math:`\\sum_g \\pi_g \\mathrm{rate}_g` and one minus their ratio. The rates are those
    of a model with assumed inputs; the result is a projection, not a measured effect
    of sentencing.

    **Algorithm**

    Closed forms per group (arguments recycled and matched by name), then the weighted
    row. No iteration.

    **Assumptions**

    The Avi-Itzhak and Shinnar model: crimes a Poisson process of constant rate
    :math:`\\lambda` while free, each leading to custody with probability :math:`q`
    independently, a fixed sentence :math:`s`, no offending in custody, no career end,
    no replacement and no deterrent or criminogenic effect of the sentence. Each
    departure (desistance, replacement) lowers the crimes prevented below these values.

    **References**

    Avi-Itzhak, B. and Shinnar, R. (1973). Quantitative models in crime control.
    *Journal of Criminal Justice*, 1(3), 185-217.
    `https://doi.org/10.1016/0047-2352(73)90061-5
    <https://doi.org/10.1016/0047-2352(73)90061-5>`__

    .. rdoc end

    Examples
    --------
    >>> r = incap(lam={"low": 2, "high": 10}, q=0.1, s=1, share=[0.8, 0.2])
    >>> r["group"], [round(x, 4) for x in r["prev"]]
    (['low', 'high', 'all'], [0.1667, 0.5, 0.3519])
    """
    (lv, qv, sv, hv), g = named("incap", [("lam", lam), ("q", q), ("s", s), ("share", share)])
    return tab(_clab.incap(lv, qv, sv, hv, g))


def incapr(lam: Vec, t0: int, s: int, r: float = 0) -> Vector:
    """Incapacitation under desistance and replacement.

    Crimes prevented by a sentence of ``s`` periods served from career age
    ``t0``, when the offending rate falls with age and a share ``r`` of the
    crimes prevented is committed by someone else instead. The constant-rate
    estimate overstates what a sentence buys under both. See
    ``proof("incapr")``.

    Parameters
    ----------
    lam : offending rates by career age, ``lam[0]`` at age 0, non-negative
        and never increasing.
    t0 : the career age at which the sentence starts, a whole number from
        0, with ``t0 + s`` at most ``len(lam) - 1``.
    s : the sentence in periods, a whole number from 1.
    r : the replacement share, from 0 to 1.

    Returns
    -------
    ``prev`` (crimes prevented), ``net`` (net of replacement), ``upper``
    (``s * lam`` at age ``t0``), ``lower`` (``s * lam`` at age ``t0 + s``)
    and ``later`` (crimes prevented by the same sentence from age
    ``t0 + 1``).


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    With :math:`\\lambda_t` the rate at career age :math:`t` (``lam[t + 1]``),

    .. math::

       \\mathrm{prev} = \\sum_{j=0}^{s-1} \\lambda_{t_0 + j}, \\qquad \\mathrm{net} = (1 - r)\\, \\mathrm{prev}, \\qquad s \\lambda_{t_0 + s} \\le \\mathrm{prev} \\le s \\lambda_{t_0},

    and ``later`` is the same sum from :math:`t_0 + 1`.

    **Algorithm**

    Sums of the given rates; the non-increase of ``lam`` is checked, since the bounds
    rest on it. No iteration.

    **Assumptions**

    The rates by career age are those of the person sentenced had he been free (no
    effect of the sentence on later offending), offending in custody is 0, and a fixed
    share :math:`r` of the prevented crimes is replaced.

    **References**

    Shinnar, S. and Shinnar, R. (1975). The effects of the criminal justice system on
    the control of crime: a quantitative approach. *Law and Society Review*, 9(4),
    581-611. `https://doi.org/10.2307/3053340 <https://doi.org/10.2307/3053340>`__

    .. rdoc end

    Examples
    --------
    >>> incapr([12, 10, 8, 6, 5, 4, 3, 2, 2, 1], t0=2, s=3, r=0.25)
     prev   net upper lower later
    19.00 14.25 24.00 12.00 15.00
    """
    return vec(_clab.incapr(lam, t0, s, r))


def sellab(y: Vec, rel: Any, rule: Any, w: Vec | None = None, per: str = "released") -> Vector:
    """Evaluating a release rule from the released alone.

    Failures are seen only for the defendants a judge released. A rule
    that releases people the judge detained has a failure rate known only
    up to an interval whose width is the share of the rule's releases the
    judge detained. See ``proof("sellab")``.

    Parameters
    ----------
    y : failures, 1 or 0 for each released defendant; values for detained
        defendants are ignored and may be None.
    rel : released by the judge, True or False for each defendant.
    rule : released by the rule, True or False, same length.
    w : None for equal weights, or one non-negative weight per defendant.
        When ``y``, ``rel``, ``rule`` (and ``w``) are all named with unique
        names, they are matched by name.
    per : "released" (the rates per release) or "all" (per defendant
        heard: ``obs``, ``lower``, ``upper`` and ``width`` over the weight
        of everyone, Kleinberg et al. 2018, section IV.C).

    Returns
    -------
    ``obs`` (the failure rate among the judge's releases), ``unobs`` (the
    share of the rule's releases the judge detained), ``lower`` and
    ``upper`` (the bounds on the rule's failure rate), ``width`` and
    ``naive`` (the failure rate on the rule's observed releases; NaN when
    none were).


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    With weights :math:`w_i`, :math:`R` the rule's releases, :math:`J` the judge's,
    :math:`W_R = \\sum_{i \\in R} w_i` and :math:`F = \\sum_{i \\in R \\cap J} w_i y_i`, the rule's
    failure rate lies in

    .. math::

       \\Big[\\frac{F}{W_R},\\ \\frac{F + \\sum_{i \\in R \\setminus J} w_i}{W_R}\\Big],

    the lower end if every unobserved release would succeed and the upper if every one
    would fail.

    Rules that release different shares of the defendants are compared per defendant
    heard, not per release (Kleinberg et al. 2018, section IV.C): with ``per = "all"``
    and :math:`W = \\sum_i w_i`, ``lower``, ``upper`` and ``width`` are :math:`F / W`,
    :math:`(F + \\sum_{i \\in R \\setminus J} w_i) / W` and their difference, and ``obs`` is the
    judge's failures over :math:`W`; ``unobs`` and ``naive`` stay as they are. Each
    bound is the per-release one times :math:`W_R / W`, so the interval says the same
    thing in other units.

    ``upper`` is the worst case of Kleinberg et al. (2018, sec. IV.C), in which
    everyone the judge detained would fail. They narrow it by imputing, for the
    detained up to the release rate of the most lenient judge in the cell, the failure
    rate of comparable released defendants, and a multiple :math:`\\alpha` of it (at
    most 1) beyond.

    Barocas, Hardt and Narayanan (2023, ch. 7) set out the selective labels problem:
    error rates measured only on those who received the favourable decision suffer from
    selection bias, and the way around it, an experiment, is row 9 of their Table 7.1.

    **Algorithm**

    Weighted sums over :math:`R \\cap J` and :math:`R \\setminus J`; closed forms. ``naive``
    is :math:`F / \\sum_{i \\in R \\cap J} w_i`.

    **Assumptions**

    None about the detained beyond their outcome being 0 or 1: the bounds are sharp
    under that alone. Narrower bounds need assumptions (that the judge's detained
    resemble released defendants with the same observables, or a bound on their failure
    rate), which are not made.

    **References**

    Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J. and Mullainathan, S. (2017).
    The selective labels problem: evaluating algorithmic predictions in the presence of
    unobservables. *Proceedings of the 23rd ACM SIGKDD International Conference on
    Knowledge Discovery and Data Mining*, 275-284.
    `https://doi.org/10.1145/3097983.3098066
    <https://doi.org/10.1145/3097983.3098066>`__

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> sellab([1, 0, None, 0], [True, True, False, True],
    ...        [True, False, True, True])
          obs     unobs     lower     upper     width     naive
    0.3333333 0.3333333 0.3333333 0.6666667 0.3333333 0.5000000
    """
    if per not in ("released", "all"):
        raise ValueError(f'sellab: `per` must be one of "released", "all", not "{per}".')
    (a, b, c, d), _ = named("sellab", [("y", y), ("rel", rel), ("rule", rule), ("w", w)],
                            strict=False)
    r = vec(_clab.sellab(a, b, c, d))
    if per == "all":
        # per defendant heard: the rates over the weight of everyone
        ww = [1.0] * len(list(b)) if d is None else [float(x) for x in d]
        sw = sum(ww)
        sr = sum(x for x, u in zip(ww, c) if u)
        sj = sum(x for x, u in zip(ww, b) if u)
        r["obs"] *= sj / sw
        for k in ("lower", "upper", "width"):
            r[k] *= sr / sw
    return r


def losbnd(done: Vec, open: Vec) -> Vector:
    """Mean time in custody from completed and current stays.

    The mean length of the completed stays leaves out everyone still
    inside; their elapsed time is a lower bound on their stay, so the mean
    over everyone is at least ``lower``. No upper bound exists without a
    cap on how long the current stays will last. See ``proof("losbnd")``.

    Parameters
    ----------
    done : completed stays, non-negative.
    open : elapsed time of the stays still open, non-negative.

    Returns
    -------
    ``mean`` (of the completed stays), ``age`` (the mean elapsed time of
    the open ones), ``lower`` (the lower bound on the mean over all) and
    ``bias`` (``lower - mean``).


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    With :math:`n` completed stays :math:`t_i` and :math:`m` open stays of elapsed time
    :math:`a_j`,

    .. math::

       \\mathrm{lower} = \\frac{\\sum_i t_i + \\sum_j a_j}{n + m}, \\qquad \\mathrm{bias} = \\frac{m}{n + m} (\\bar a - \\bar t).

    **Algorithm**

    Means and the two closed forms. No iteration.

    **Assumptions**

    The completed and open stays are all the stays of one admission cohort (or a census
    of a period's admissions); an open stay will last at least its elapsed time. Stays
    begun before the observation window and ended within it (left truncation) are not
    accounted for.

    **References**

    Manski, C. F. (2003). *Partial Identification of Probability Distributions*. New
    York: Springer. `https://doi.org/10.1007/b97478 <https://doi.org/10.1007/b97478>`__

    .. rdoc end

    Examples
    --------
    >>> losbnd([30, 45, 60, 90, 120], [100, 150, 200])
      mean     age   lower    bias
    69.000 150.000  99.375  30.375
    """
    return vec(_clab.losbnd(done, open))


def sntbnd(y: Vec, z: Any, treat: Any = None, w: Vec | None = None) -> Table:
    """Bounds on a sentence's effect without assumptions.

    Each person receives one of two sentences and shows the outcome under
    that one only. With no assumption about who receives which, the effect
    of one sentence against the other lies in an interval of width exactly
    1 that always contains 0. See ``proof("sntbnd")``.

    Parameters
    ----------
    y : outcomes, 0 or 1 for each person.
    z : sentences, exactly two distinct labels, one per person: text,
        numbers, bools or a categorical (read by its labels). Labels are
        written as R's ``as.character()`` writes them (``2.0`` is ``"2"``).
    treat : the label of ``z`` taken as the treatment, matched exactly.
        None is allowed only where the treatment is explicit in ``z``:
        True for a ``z`` of bools, 1 for a ``z`` of 0 and 1; otherwise it
        must be given, since a treatment chosen by sorting would be
        arbitrary. The comparison comes first, the two labels in Unicode
        code-point order otherwise.
    w : None for equal weights, or one non-negative weight per person with
        a positive total.

    Returns
    -------
    A data frame with three rows, the comparison sentence, the treatment and
    ``effect``: ``term``, ``share`` (None for the effect), ``lower``,
    ``upper`` and ``observed``.


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    With :math:`P(z = k)` the weighted share given sentence :math:`k` and :math:`p_k` the
    observed rate among them, the outcome rate under sentence :math:`k` for everyone
    lies in

    .. math::

       [p_k P(z = k),\\ p_k P(z = k) + 1 - P(z = k)]

    (Manski and Nagin 1998), and the effect, treatment minus comparison, in the
    difference of the two intervals, of width 1.

    **Algorithm**

    Weighted shares and rates per sentence, the two intervals, and the effect interval
    :math:`[L_1 - U_0, U_1 - L_0]`. Closed forms.

    **Assumptions**

    Only that the outcome is binary: the bounds are the worst-case (no-assumption)
    bounds of Manski. Narrower bounds need assumptions on selection into sentences
    (monotone treatment response or selection, an instrument), which are not made here.

    **References**

    Manski, C. F. and Nagin, D. S. (1998). Bounding disagreements about treatment
    effects: a case study of sentencing and recidivism. *Sociological Methodology*,
    28(1), 99-137. `https://doi.org/10.1111/0081-1750.00043
    <https://doi.org/10.1111/0081-1750.00043>`__

    .. rdoc end

    Examples
    --------
    >>> r = sntbnd([1, 0, 1, 1, 0, 0], ["a", "a", "b", "b", "b", "a"], treat="b")
    >>> r["term"], [round(x, 4) for x in r["lower"]]
    (['a', 'b', 'effect'], [0.1667, 0.3333, -0.3333])
    """
    (a, b, c), _ = named("sntbnd", [("y", y), ("z", z), ("w", w)], strict=False)
    lv, kind = labels("sntbnd", "z", b)
    return tab(_clab.sntbnd(a, lv, None if treat is None else label1(treat), c, kind))


def hzdsel(s: float, h: float, l: float, surh: Vec, surl: Vec) -> Vector:
    """Period-two hazards after selective depletion.

    A share ``s`` of a cohort is at high risk, ``h`` a period, and the rest
    at low risk, ``l``. If a programme changes who survives the first
    period, the period-two hazard among the survivors rises with the share
    of high-risk survivors: a period-by-period hazard ratio is not a causal
    contrast. See ``proof("hzdsel")``.

    Parameters
    ----------
    s : the high-risk share at the start, strictly between 0 and 1.
    h : the period hazard of the high-risk type, at most 1.
    l : the period hazard of the low-risk type, from 0, below ``h``.
    surh : period-one survival of the high-risk type in the control and
        treated arms, two numbers above 0 and at most 1, the control arm
        first, or named ``control`` and ``treated`` in either order (with
        ``surl`` named too).
    surl : period-one survival of the low-risk type, the same way; named
        inputs are matched to ``surh`` by name.

    Returns
    -------
    ``share0``, ``share1`` (the high-risk share among the survivors of each
    arm), ``haz0``, ``haz1`` (the period-two hazard in each arm) and
    ``ratio`` (``haz1 / haz0``).


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    With :math:`a_k` and :math:`b_k` the period-one survival of the high- and low-risk
    types in arm :math:`k`, the high-risk share among the survivors and the period-two
    hazard are

    .. math::

       \\sigma_k = \\frac{s a_k}{s a_k + (1 - s) b_k}, \\qquad \\eta_k = \\sigma_k h + (1 - \\sigma_k) l,

    and ``ratio`` is :math:`\\eta_1 / \\eta_0`.

    **Algorithm**

    Closed forms for the two arms. No iteration.

    **Assumptions**

    Two latent types with constant hazards :math:`h` and :math:`l` in period two, the
    same in both arms (no effect of the programme in period two), and a common starting
    share :math:`s` (randomised arms). The result illustrates the selection; it is not
    an estimator.

    **References**

    Hernan, M. A. (2010). The hazards of hazard ratios. *Epidemiology*, 21(1), 13-15.
    `https://doi.org/10.1097/EDE.0b013e3181c1ea43
    <https://doi.org/10.1097/EDE.0b013e3181c1ea43>`__

    .. rdoc end

    Examples
    --------
    >>> {k: round(v, 4) for k, v in hzdsel(0.5, 0.5, 0.1, [0.5, 0.8], [0.9, 0.9]).items()}
    {'share0': 0.3571, 'share1': 0.4706, 'haz0': 0.2429, 'haz1': 0.2882, 'ratio': 1.1869}
    """
    (a, b), g = named("hzdsel", [("surh", surh), ("surl", surl)])
    # arms named control and treated (both arguments named) are read by
    # name, in either order; otherwise the first is the control arm
    if g == ["treated", "control"] and grp(surh)[1] is not None and grp(surl)[1] is not None:
        a, b = list(a)[::-1], list(b)[::-1]
    return vec(_clab.hzdsel(s, h, l, a, b))
