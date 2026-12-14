# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Disparity tests (R/disp.R)."""

from __future__ import annotations

import math
from statistics import NormalDist
from typing import Any

from . import _clab
from ._out import Table, Vector, tab, vec
from ._util import Vec, byname, grp, items, named, order, rows, size, twice


def _split2(day: Any) -> tuple[Any, Any]:
    """vodtst(day=<table>) with night left out: one table whose two columns
    are named day and night, in either order (never taken by position): a
    mapping of the two columns (a dict, a pandas DataFrame), each a
    sequence or a mapping from group to stops; or a sequence of rows that
    name them."""
    p = items(day)
    if p is not None and sorted(str(k) for k, _ in p) == ["day", "night"]:
        d = dict(p)
        return d["day"], d["night"]
    r, g, cols = rows(day) if p is None else (None, None, None)
    if r is None or cols is None or sorted(map(str, cols)) != ["day", "night"]:
        raise ValueError("vodtst: `night` is missing: give `night`, or `day` as one table (a "
                         "matrix or a data frame) with two columns named day and night.")
    out = []
    for c in ("day", "night"):
        v = [e[cols.index(c)] for e in r]
        out.append(v if g is None else list(zip(g, v)))
    return out[0], out[1]


def vodtst(day: Vec, night: Vec | None = None, ref: Any = 1,
           shift: Vec | None = None, level: float | None = None) -> Table:
    r"""Veil-of-darkness test.

    Compares each group's share of stops made in daylight, when a driver's
    race can be seen, with its share in darkness, when it cannot. The ratio
    of the two odds against a reference group is the factor by which
    visibility changes that group's chance of being stopped; 1 means no
    change. It identifies the visibility effect only when the mix of
    drivers on the road is the same in daylight and darkness: ``shift``
    states how much each group's exposure differs between the two, and
    ``adj`` is the ratio with that difference taken out. See
    ``proof("vodtst")``.

    Parameters
    ----------
    day : stops by group in daylight, non-negative, optionally named.
        With ``night`` left out, one table of groups by stops whose two
        columns are named ``day`` and ``night``: a mapping of the two
        columns, each a sequence or a mapping from group to stops.
    night : stops by group in darkness, positive, one per group; matched to
        ``day`` by name when both are named.
    ref : the reference group, by name (matched exactly) or by position
        from 1 in ``day`` as given.
    shift : None, or one positive number per group: daylight exposure over
        darkness exposure.
    level : None (no interval), or the confidence level of Woolf's
        interval, strictly between 0 and 1.

    Returns
    -------
    A data frame (dict of columns), one row per group in the order of
    ``day``: ``group``, ``ref`` (True for the reference group), ``shday``,
    ``shnight``, ``ratio``, ``sign`` (the sign of ``shday - shnight``)
    and, with ``shift``, ``adj``; with ``level`` also ``se`` (of the log
    ratio), ``lo``, ``hi`` and ``p``, and with ``shift`` ``adjlo`` and
    ``adjhi``.

    Notes
    -----
    With ``level``, Woolf's (1955) interval of the odds ratio,
    :math:`\\exp(\\log \\mathrm{ratio}_g \\pm z\\,\\mathrm{se}_g)` with
    :math:`\\mathrm{se}_g = \\sqrt{1/D_g + 1/D_r + 1/N_g + 1/N_r}`, and the
    two-sided Wald test of a ratio of 1,
    :math:`2\\Phi(-|\\log \\mathrm{ratio}_g| / \\mathrm{se}_g)`; ``shift`` is
    taken as known. The reference row and a group with no daylight stops
    have None there. Stops clustered by officer or place make the interval
    too narrow.


    .. rdoc begin

    From the R help page:

    The ratio identifies the visibility effect only when the mix of drivers on the road
    is the same in daylight and darkness. ``shift`` states how much each group's
    exposure differs between the two, and ``adj`` is the ratio with that difference
    taken out. See ``proof("vodtst")``.

    With :math:`D_g` and :math:`N_g` the stops of group :math:`g` in daylight and
    darkness, :math:`r` the reference group and :math:`\sigma_g` = ``shift``,

    .. math::

       \mathrm{ratio}_g = \frac{D_g / D_r}{N_g / N_r}, \qquad \mathrm{adj}_g = \frac{\mathrm{ratio}_g}{\sigma_g / \sigma_r},

    and ``shday``, ``shnight`` are :math:`D_g / \sum D` and :math:`N_g / \sum N`. A ratio
    above 1 is consistent with the group being stopped more when it can be seen; it is
    a screen of a pattern of stops, not a finding about any officer or stop.

    With ``level``, the ratio is an odds ratio of the two-by-two table of group
    :math:`g` and the reference by daylight and darkness, and its interval is that of
    Woolf (1955), treating the counts as independent Poisson (or the table as
    multinomial) counts:

    .. math::

       \widehat{\mathrm{se}}_g = \sqrt{\frac{1}{D_g} + \frac{1}{D_r} + \frac{1}{N_g} + \frac{1}{N_r}}, \qquad \exp\left(\log \mathrm{ratio}_g \pm z_{1 - \alpha/2} \widehat{\mathrm{se}}_g\right),

    with :math:`z_{1-\alpha/2}` the normal quantile at ``level``, and ``p`` the
    two-sided Wald test of :math:`\mathrm{ratio}_g = 1`,
    :math:`2 \Phi(-|\log \mathrm{ratio}_g| / \widehat{\mathrm{se}}_g)`, asymptotic (large
    counts). ``shift`` is taken as known, so ``adjlo``, ``adjhi`` are ``lo``, ``hi``
    divided by :math:`\sigma_g / \sigma_r`. The reference row, and a group with no
    daylight stops (its ratio 0), have ``NA`` there. The test assumes stops independent
    of one another; stops clustered by officer or place make the interval too narrow.
    Clock-time adjustment and the restriction to the inter-twilight window (Grogger and
    Ridgeway 2006) are not done here: they come before the counts (see ``vodprp()``).

    **Setting and notation**

    Groups :math:`g` with stops :math:`D_g` (daylight) and :math:`N_g` (darkness),
    reference :math:`r`, exposure shifts :math:`\sigma_g`; :math:`\alpha = 1 -` ``level``.

    **Algorithm**

    Closed forms per group: the ratio, ``adj``, the shares, and with ``level`` Woolf's
    standard error, the interval
    :math:`\exp(\log \mathrm{ratio}_g \pm z_{1-\alpha/2} \widehat{\mathrm{se}}_g)` and the
    Wald p.

    **References**

    Grogger, J. and Ridgeway, G. (2006). Testing for racial profiling in traffic stops
    from behind a veil of darkness. *Journal of the American Statistical Association*,
    101(475), 878-887. `https://doi.org/10.1198/016214506000000168
    <https://doi.org/10.1198/016214506000000168>`__

    Woolf, B. (1955). On estimating the relation between blood group and disease.
    *Annals of Human Genetics*, 19(4), 251-253.
    `https://doi.org/10.1111/j.1469-1809.1955.tb01348.x
    <https://doi.org/10.1111/j.1469-1809.1955.tb01348.x>`__

    .. rdoc end

    Examples
    --------
    >>> r = vodtst(day={"white": 600, "black": 400},
    ...            night={"white": 700, "black": 300})
    >>> r["group"], [round(x, 4) for x in r["ratio"]]
    (['white', 'black'], [1.0, 1.5556])
    """
    if night is None:
        day, night = _split2(day)
    (d, n, s), g = named("vodtst", [("day", day), ("night", night), ("shift", shift)])
    r = tab(_clab.vodtst(d, n, ref, s, g))
    if level is None:
        return r
    if isinstance(level, bool) or not isinstance(level, (int, float)) or not 0 < level < 1:
        raise ValueError("vodtst: `level` must be one number in (0, 1).")
    # Woolf's interval from the counts, as R and the command line give it
    k = [i for i, e in enumerate(r["ref"]) if e][0]
    z = NormalDist().inv_cdf(1 - (1 - level) / 2)
    # the counts from the shares (the rows are in the order of day)
    td, tn = sum(float(x) for x in d), sum(float(x) for x in n)
    dv, nv = [x * td for x in r["shday"]], [x * tn for x in r["shnight"]]
    out: dict[str, list[Any]] = {c: [] for c in ("se", "lo", "hi", "p")}
    for i, ra in enumerate(r["ratio"]):
        s = math.inf if dv[i] == 0 else math.sqrt(1 / dv[i] + 1 / dv[k] + 1 / nv[i] + 1 / nv[k])
        if i == k or not math.isfinite(s):
            for c in out:
                out[c].append(None)
            continue
        lr = math.log(ra)
        out["se"].append(s)
        out["lo"].append(math.exp(lr - z * s))
        out["hi"].append(math.exp(lr + z * s))
        out["p"].append(math.erfc(abs(lr) / s / math.sqrt(2)))
    r.update(out)
    if "adj" in r:
        f = [None if lo is None else ra / a for lo, ra, a in zip(out["lo"], r["ratio"], r["adj"])]
        r["adjlo"] = [None if q is None else lo / q for lo, q in zip(out["lo"], f)]
        r["adjhi"] = [None if q is None else hi / q for hi, q in zip(out["hi"], f)]
    return r


def orrisk(*args: float, **kwargs: float) -> Vector:
    """Risks behind an odds ratio.

    An odds ratio is not a relative risk: it lies further from 1, and by
    more the more common the outcome. Given the odds ratio, the overall
    rate of the outcome and the share exposed, this returns the two risks
    and the relative risk they imply. See ``proof("orrisk")``.

    The arguments are ``or``, ``rate`` and ``share``, as in R. ``or`` is a
    Python keyword, so it is given as ``or_`` (as ``from_`` and ``lambda_``
    are elsewhere), by position or as ``**{"or": 3}``.

    Parameters
    ----------
    or : the odds ratio, one positive number.
    rate : the overall rate of the outcome, strictly between 0 and 1.
    share : the exposed share of the population, strictly between 0 and 1.

    Returns
    -------
    ``exposed`` and ``unexposed`` (the two risks), ``rr`` (their ratio) and
    ``or``. A risk closer to 1 than a double can hold is returned as 1.


    .. rdoc begin

    Notes
    -----

    With :math:`OR` = ``or``, :math:`q` = ``rate`` and :math:`s` = ``share``, the risks
    :math:`a` (exposed) and :math:`b` (unexposed) solve

    .. math::

       s a + (1 - s) b = q, \\qquad \\frac{a / (1 - a)}{b / (1 - b)} = OR,

    and ``rr`` is :math:`a / b`.

    **Setting and notation**

    :math:`OR`, :math:`q`, :math:`s`, :math:`a`, :math:`b` as above; :math:`c = OR - 1`,
    :math:`t = 1 - s`.

    **Algorithm**

    With :math:`a = OR\\, b / (1 + c b)`, the rate equation becomes the quadratic
    :math:`t c b^2 + (1 + s c - q c) b - q = 0`, negative at 0 and positive at 1, so it has one root
    in (0, 1), taken in a form free of cancellation; an :math:`OR < 1` is solved as
    :math:`1 / OR` with the groups exchanged. Closed form.

    **Assumptions**

    The odds ratio is the marginal (unadjusted) one of this population and the rate and
    share are exact; an odds ratio adjusted for covariates converts only approximately.

    .. rdoc end

    Examples
    --------
    >>> {k: round(v, 4) for k, v in orrisk(3, 0.4, 0.5).items()}
    {'exposed': 0.5282, 'unexposed': 0.2718, 'rr': 1.9436, 'or': 3.0}
    """
    names = ("or", "rate", "share")
    # an R name that is a Python keyword has a final underscore
    kw = [("or" if k == "or_" else k, v) for k, v in kwargs.items()]
    extra = [k for k, _ in kw if k not in names]
    if len(args) > 3 or extra:
        raise TypeError(f"orrisk: takes or, rate and share, not {extra or len(args)}")
    a = dict(zip(names, args))
    for k, v in kw:
        if k in a:
            raise TypeError(f"orrisk: `{k}` given twice")
        a[k] = v
    miss = [k for k in names if k not in a]
    if miss:
        raise TypeError(f"orrisk: missing {', '.join(miss)}")
    return vec(_clab.orrisk(a["or"], a["rate"], a["share"]))


def outtst(q: Vec, t: float, w: Vec | None = None) -> Vector:
    """Outcome test.

    The stop rate and the hit rate of a group searched whenever the chance
    of guilt exceeds a threshold. Two groups held to the same threshold can
    show different hit rates (infra-marginality). See ``proof("outtst")``.

    Parameters
    ----------
    q : the chances of guilt in the group, from 0 to 1.
    t : the search threshold, one number.
    w : None for equal weights, or one non-negative weight per element of
        ``q`` with a positive total; matched to ``q`` by name when both are
        named with unique names.

    Returns
    -------
    ``stop`` (the weighted share searched) and ``hit`` (the weighted mean
    chance of guilt among them; NaN when nobody is searched).


    .. rdoc begin

    Notes
    -----

    With chances of guilt :math:`q_i`, weights :math:`w_i` and threshold :math:`t`,
    :math:`\\mathrm{stop} = \\sum_i w_i 1(q_i > t) / \\sum_i w_i` and
    :math:`\\mathrm{hit} = \\sum_i w_i q_i 1(q_i > t) / \\sum_i w_i 1(q_i > t)`.

    The outcome test and the threshold test are rows 7 and 8 of the summary of tests in
    Barocas, Hardt and Narayanan (2023, Table 7.1), which notes infra-marginality as
    the limit of the first.

    **Setting and notation**

    Members :math:`i` of one group with chance of guilt :math:`q_i`, weight :math:`w_i`
    (1 by default), threshold :math:`t`.

    **Algorithm**

    Weighted sums over :math:`q_i > t`; closed form (``hit`` is ``NaN`` when nobody is
    searched).

    **Assumptions**

    Officers search exactly when the chance of guilt exceeds :math:`t` and the chances
    are known: the function shows what follows from that model, it estimates nothing.

    **References**

    Ayres, I. (2002). Outcome tests of racial disparities in police practices. *Justice
    Research and Policy*, 4(1-2), 131-142. `https://doi.org/10.3818/JRP.4.1.2002.131
    <https://doi.org/10.3818/JRP.4.1.2002.131>`__

    Simoiu, C., Corbett-Davies, S. and Goel, S. (2017). The problem of
    infra-marginality in outcome tests for discrimination. *The Annals of Applied
    Statistics*, 11(3), 1193-1216. `https://doi.org/10.1214/17-AOAS1058
    <https://doi.org/10.1214/17-AOAS1058>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> outtst([0.1, 0.5, 0.9], 0.3)
         stop       hit
    0.6666667 0.7000000
    """
    (qv, wv), _ = named("outtst", [("q", q), ("w", w)], strict=False)
    return vec(_clab.outtst(qv, t, wv))


def dspbm(pop: Vec, contact: Vec, force: Vec, ref: Any = 1) -> Table:
    """Benchmark decomposition of a disparity.

    Splits each group's disparity in force per resident, against a
    reference group, into a disparity in contact per resident times a
    disparity in force per contact; the split is a product, never a sum.
    See ``proof("dspbm")``.

    Parameters
    ----------
    pop : residents by group, positive, optionally named.
    contact : police contacts by group, positive, one per group.
    force : uses of force by group, positive, one per group.
    ref : the reference group, by name or by position from 1.

    Returns
    -------
    A data frame in the order of ``pop``: ``group``, ``ref`` (True for the
    reference group), ``cd`` (contact per resident), ``fd`` (force
    per contact) and ``rd`` (force per resident), each against the
    reference group, with ``rd = cd * fd``.


    .. rdoc begin

    Notes
    -----

    With population :math:`P_g`, contacts :math:`C_g` and uses of force :math:`F_g` of
    group :math:`g`, against the reference :math:`r`,

    .. math::

       \\underbrace{\\frac{F_g / P_g}{F_r / P_r}}_{rd} = \\underbrace{\\frac{C_g / P_g}{C_r / P_r}}_{cd} \\times \\underbrace{\\frac{F_g / C_g}{F_r / C_r}}_{fd}.

    Which benchmark (residents, contacts) is right is a question the arithmetic does
    not settle.

    **Setting and notation**

    Groups :math:`g`, reference :math:`r`, :math:`P_g, C_g, F_g` as above.

    **Algorithm**

    Three ratios per group, each against the reference; the product identity holds
    exactly. Closed forms.

    **Assumptions**

    The contact benchmark is itself the outcome of policing: a disparity in contacts
    may be the disparity of interest, so the force-per-contact ratio can understate it.

    .. rdoc end

    Examples
    --------
    >>> r = dspbm(pop={"a": 9000, "b": 1000}, contact={"a": 900, "b": 300},
    ...           force={"a": 9, "b": 6})
    >>> [round(x, 4) for x in r["rd"]]
    [1.0, 6.0]
    """
    (p, c, f), g = named("dspbm", [("pop", pop), ("contact", contact), ("force", force)])
    return tab(_clab.dspbm(p, c, f, ref, g))


def dyadrt(count: Any, pop: Vec) -> Table:
    """Dyadic offending rates.

    Offences by one group against another, as a rate per member of the
    offending group and as a rate per offender-victim pair exposed. The
    rate per offender rises with the size of the victim group even when
    offenders choose victims at random; the rate per pair does not. See
    ``proof("dyadrt")``.

    Parameters
    ----------
    count : a square table of offence counts, offending group in rows and
        victim group in columns: a sequence of rows, a 2-D array, or a
        mapping of columns ``{victim group: {offending group: count}}``. When it
        names both its rows and its columns, the columns are matched to the
        rows by name, and both to ``pop`` when ``pop`` is named.
    pop : group sizes, positive, optionally named; unnamed, in the order of
        the rows.

    Returns
    -------
    A data frame with one row per dyad: ``off``, ``vic``, ``count``,
    ``rtoff``, ``rtpair``, ``nulloff`` (the rate per offender under random
    mixing) and ``ratio`` (``rtpair`` over the pooled pair rate).


    .. rdoc begin

    Notes
    -----

    With :math:`y_{ab}` the offences by group :math:`a` against group :math:`b`,
    populations :math:`P_a` and :math:`P = \\sum_a P_a`, the pairs exposed are
    :math:`E_{ab} = P_a P_b / P`; the rates are :math:`y_{ab} / P_a` per offender and
    :math:`y_{ab} / E_{ab}` per pair, and ``ratio`` is the rate per pair over the pooled
    :math:`\\sum y / \\sum E`.

    **Setting and notation**

    Groups :math:`a, b`, :math:`y_{ab}`, :math:`P_a`, :math:`E_{ab}` as above;
    ``nulloff`` is :math:`(\\sum y / \\sum E) P_b / P`, the rate per offender under random
    mixing.

    **Algorithm**

    Closed forms over the :math:`K^2` dyads, rows matched to ``pop`` by name when
    named.

    **Assumptions**

    Random mixing (every offender-victim pair equally likely to meet) is the null; real
    contact follows residence and routine, so a ratio above 1 measures departure from
    random mixing, not preference.

    **References**

    O'Brien, R. M. (1987). The interracial nature of violent crimes: a reexamination.
    *American Journal of Sociology*, 92(4), 817-835. `https://doi.org/10.1086/228584
    <https://doi.org/10.1086/228584>`__

    .. rdoc end

    Examples
    --------
    >>> r = dyadrt([[640, 160], [160, 40]], {"a": 800, "b": 200})
    >>> r["off"], r["vic"], [round(x, 4) for x in r["ratio"]]
    (['a', 'b', 'a', 'b'], ['a', 'a', 'b', 'b'], [1.0, 1.0, 1.0, 1.0])
    """
    p, pn = grp(pop)
    tab, rn, cn = rows(count)
    rd, cd = "the row names of `count`", "the column names of `count`"
    for what, nm in (("`pop`", pn), (rd, rn), (cd, cn)):
        k = twice(nm or [])
        if k is not None:
            raise ValueError(f"dyadrt: {what} names a group twice: {k}.")
    g = len(p) if hasattr(p, "__len__") else 1
    if tab is not None and len(tab) == g and all(len(r) == g for r in tab) \
            and rn is not None and cn is not None:
        # the columns in the order of the rows, both in the order of pop
        i = list(range(g))
        ro = order("dyadrt", "`pop`", pn, rd, rn, i) if pn is not None else i
        co = order("dyadrt", "`pop`", pn, cd, cn, i) if pn is not None else \
            order("dyadrt", rd, rn, cd, cn, i)
        tab = [[tab[r][c] for c in co] for r in ro]
    names = pn if pn is not None else rn if rn is not None else cn
    nr = len(tab) if tab is not None else -1
    nc = len(tab[0]) if tab else (0 if tab is not None else -1)
    if tab is not None and any(len(r) != nc for r in tab):
        tab = None
    flat = None if tab is None else [tab[i][j] for j in range(nc) for i in range(nr)]
    return Table(_clab.dyadrt(flat, nr, nc, p, names))


def impfpr(p: Vec, ppv: Vec, fnr: Vec) -> Vector | list[float]:
    """The false positive rate that calibration leaves.

    A risk score with the same positive predictive value and the same false
    negative rate in two groups must give them different false positive
    rates when their base rates differ (Chouldechova 2017):
    ``fpr = p / (1 - p) (1 - ppv) / ppv (1 - fnr)``.

    Parameters
    ----------
    p : base rates, strictly between 0 and 1.
    ppv : positive predictive values, above 0 and at most 1.
    fnr : false negative rates, from 0 and below 1. The three have one
        length (or length 1); named ones are matched by name.

    Returns
    -------
    The false positive rates, one per triple: named by the first argument
    of full length that is named, a list otherwise.


    .. rdoc begin

    Notes
    -----

    Errors: a base rate not strictly between 0 and 1, a ``ppv`` not above 0 or above 1,
    an ``fnr`` below 0 or not below 1, lengths that do not match.

    Berk (2019, sec. 6.4) gives the practical reading: except in very improbable
    settings, equal false positive and false negative rates across groups and equal
    forecasting accuracy cannot both hold.

    Barocas, Hardt and Narayanan (2023, ch. 3, Proposition 5) prove the conflict
    between separation and sufficiency for a binary classifier with a non-zero false
    positive rate from
    :math:`\\mathrm{ppv} = (1 - \\mathrm{fnr})\\, p / ((1 - \\mathrm{fnr})\\, p + \\mathrm{fpr} (1 - p))`,
    which solved for ``fpr`` is the identity above.

    **References**

    Chouldechova, A. (2017). Fair prediction with disparate impact: a study of bias in
    recidivism prediction instruments. *Big Data*, 5(2), 153-163.
    `https://doi.org/10.1089/big.2016.0047 <https://doi.org/10.1089/big.2016.0047>`__

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer, Cham. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> {k: round(v, 4) for k, v in impfpr({"a": 0.3, "b": 0.5}, 0.6, 0.25).items()}
    {'a': 0.2143, 'b': 0.5}
    """
    vs = byname("impfpr", [("p", p), ("ppv", ppv), ("fnr", fnr)])
    out = _clab.impfpr(*(v for v, _ in vs))
    for v, nm in vs:
        if nm is not None and size(v) == len(out):
            return vec(dict(zip(nm, out)))
    return out

