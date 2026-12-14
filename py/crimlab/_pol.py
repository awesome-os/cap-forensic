# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Policing (R/pol.R)."""

from __future__ import annotations

from typing import Any

from . import _clab
from ._out import Record, Table, Vector, rec, tab, vec
from ._util import Vec, named


def clrsmp(clra: Vec, reca: Vec, clrb: Vec, recb: Vec) -> Record:
    """Clearance-rate decomposition and Simpson's paradox.

    Splits the change in the clearance rate between two areas or services
    (A and B) into a rate effect, from each offence type clearing more or
    less, and a mix effect, from the workload moving between types that
    clear at different rates (Kitagawa's decomposition); the two always add
    up to the change. Each part's mix term is measured from the mean of the
    two aggregate rates. ``rateeff`` and ``mixeff`` are Kitagawa's split
    with midpoint weights, not the natural direct and indirect effects of
    a causal model: for those, see ``medpth()``. See ``proof("clrsmp")``.

    Parameters
    ----------
    clra : offences cleared in A, by type, non-negative, optionally named.
    reca : offences recorded in A, by type, positive.
    clrb : offences cleared in B, by type, non-negative.
    recb : offences recorded in B, by type, positive.

    Returns
    -------
    ``parts``, a data frame with one row per type: ``part``, ``ratea``,
    ``rateb`` (clearance rates), ``sharea``, ``shareb`` (shares of the
    recorded workload), ``rateeff`` and ``mixeff``; and ``total``:
    ``ratea``, ``rateb`` (aggregate rates), ``change``, ``rateeff``,
    ``mixeff`` (``change = rateeff + mixeff``), ``up`` and ``down`` (types
    whose rate rose or fell) and ``simpson``: 2 when every type moved one
    way and the aggregate the other, 1 when the aggregate change and the
    rate effect differ in sign, 0 otherwise.


    .. rdoc begin

    Notes
    -----

    With :math:`r_{Ak}` and :math:`r_{Bk}` the clearance rates of type :math:`k`
    (cleared over recorded), :math:`w_{Ak}` and :math:`w_{Bk}` its shares of the
    recorded workload, :math:`R_A` and :math:`R_B` the aggregate rates and
    :math:`\\bar R = (R_A + R_B) / 2`,

    .. math::

       \\mathrm{rateeff}_k = \\frac{w_{Ak} + w_{Bk}}{2} (r_{Bk} - r_{Ak}), \\quad \\mathrm{mixeff}_k = \\Big(\\frac{r_{Ak} + r_{Bk}}{2} - \\bar R\\Big) (w_{Bk} - w_{Ak}),

    and :math:`R_B - R_A = \\sum_k \\mathrm{rateeff}_k + \\sum_k \\mathrm{mixeff}_k` exactly. Each
    part's mix term is measured from the mean of the two aggregate rates, so a part's
    term is negative when work moved toward a part that clears below average; the
    centre changes how the mix effect is shared among the parts, never its total (the
    shares sum to 1 in each period). ``rateeff`` and ``mixeff`` are Kitagawa's split
    with midpoint weights, not the natural direct and indirect effects of a causal
    model: for those, see ``medpth()``.

    **Notation and algorithm.** Types :math:`k = 1, \\dots, K` with cleared counts
    :math:`c_{Ak}`, :math:`c_{Bk}` and recorded counts :math:`n_{Ak}`, :math:`n_{Bk}`:
    :math:`r_{Ak} = c_{Ak} / n_{Ak}`, :math:`w_{Ak} = n_{Ak} / \\sum_l n_{Al}`,
    :math:`R_A = \\sum_k c_{Ak} / \\sum_k n_{Ak} = \\sum_k w_{Ak} r_{Ak}`, likewise for B. ``up``
    and ``down`` count the types with :math:`r_{Bk} > r_{Ak}` and :math:`r_{Bk} < r_{Ak}`.
    Closed form, one pass; nothing is estimated, so the parts carry no sampling error.
    The split assumes the same types in both periods; a type absent from one cannot
    enter.

    A clearance rate counts what the police recorded as cleared; a rise can come from
    changes in recording or charging practice as well as from more cases solved.

    Errors: a cleared count below 0 or a recorded count not above 0, inputs that do not
    match by name or length.

    With the 1973 Berkeley admissions of Barocas, Hardt and Narayanan (2023, Table 5.1)
    (men as A, women as B, departments as types, admissions as clearances) it gives
    aggregate rates 0.4365 and 0.3033, a positive rate effect and ``simpson = 1``.

    **References**

    Kitagawa, E. M. (1955). Components of a difference between two rates. *Journal of
    the American Statistical Association*, 50(272), 1168-1194.
    `https://doi.org/10.1080/01621459.1955.10501299
    <https://doi.org/10.1080/01621459.1955.10501299>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = clrsmp(clra={"minor": 90, "serious": 20}, reca=[100, 50],
    ...            clrb=[19, 60], recb=[20, 140])
    >>> r["parts"]["part"], round(r["total"]["change"], 4), r["total"]["simpson"]
    (['minor', 'serious'], -0.2396, 2.0)
    """
    (a, b, c, d), g = named("clrsmp", [("clra", clra), ("reca", reca), ("clrb", clrb),
                                       ("recb", recb)])
    return rec(_clab.clrsmp(a, b, c, d, g))


def expbnd(y: Vec, m: Vec, gamma: float, ref: Any = 1) -> Table:
    """Rates and disparities when exposure is measured by a proxy.

    If each group's true exposure lies within a factor ``gamma`` of an
    observed proxy, each group's true rate lies within a factor ``gamma``
    of its proxy rate, and the ratio of two groups' true rates within a
    factor ``gamma**2`` of the proxy ratio. The direction of a disparity is
    settled only when the proxy ratio lies outside that band. See
    ``proof("expbnd")``.

    Parameters
    ----------
    y : recorded counts by group, positive, optionally named.
    m : the exposure proxy by group, positive.
    gamma : the factor within which true exposure lies around the proxy,
        one number, at least 1.
    ref : the reference group, by name or by position from 1.

    Returns
    -------
    A data frame in the order of ``y``: ``group``, ``ref`` (True for the
    reference group), ``rate`` (``y / m``), ``lo`` and ``hi`` (the
    bounds on the true rate), ``ratio`` (the proxy rate against the
    reference group), ``rlo`` and ``rhi`` (the bounds on the true ratio)
    and ``sign``: 1 when the true ratio exceeds 1 for every admissible
    exposure, -1 when it is below 1 for every one, 0 when the data leave it
    open.


    .. rdoc begin

    Notes
    -----

    Notation: groups :math:`g` with counts :math:`y_g`, proxies :math:`m_g` and unknown
    true exposures :math:`e_g` with :math:`m_g / \\gamma \\le e_g \\le \\gamma m_g` (the
    assumption, one :math:`\\gamma` for all groups); :math:`\\mathrm{rate}_g = y_g / e_g`.
    The bounds are closed forms (the extremes of a ratio of monotone terms), sharp, and
    computed in one pass.

    Errors: a count or proxy not above 0, ``gamma`` below 1, a ``ref`` that names no
    group, inputs that do not match.

    **References**

    Knox, D., Lowe, W. and Mummolo, J. (2020). Administrative records mask racially
    biased policing. *American Political Science Review*, 114(3), 619-637.
    `https://doi.org/10.1017/S0003055420000039
    <https://doi.org/10.1017/S0003055420000039>`__

    .. rdoc end

    Examples
    --------
    >>> r = expbnd(y={"white": 100, "black": 300}, m=[1000, 1000], gamma=1.5)
    >>> [round(x, 4) for x in r["ratio"]], r["sign"]
    ([1.0, 3.0], [0, 1])
    """
    (a, b), g = named("expbnd", [("y", y), ("m", m)])
    return tab(_clab.expbnd(a, b, gamma, ref, g))


def misrd(r1: float, r0: float, prev: float, se: float, sp: float) -> Vector:
    """Risk difference when group membership is misrecorded.

    When group membership is recorded with error at random, the measured
    risk difference is the true one times the factor
    ``(se + sp - 1) p (1 - p) / (d1 d0)``, never larger in size; with
    ``se + sp < 1`` it has the opposite sign. See ``proof("misrd")``.

    Parameters
    ----------
    r1, r0 : the true risks in groups 1 and 0, each from 0 to 1.
    prev : the true share in group 1, strictly between 0 and 1.
    se : sensitivity, from 0 to 1.
    sp : specificity, from 0 to 1.

    Returns
    -------
    ``true`` (``r1 - r0``), ``measured`` (the difference between the
    recorded groups), ``factor`` (``measured / true`` whenever ``true`` is
    not 0), ``d1`` and ``d0`` (the shares recorded in each group).


    .. rdoc begin

    Notes
    -----

    Notation: :math:`G \\in \\{0, 1\\}` the true group, :math:`\\tilde G` the recorded one,
    :math:`Y` the outcome; :math:`p = P(G = 1)`, :math:`r_g = P(Y = 1 \\mid G = g)`,
    :math:`\\mathrm{se} = P(\\tilde G = 1 \\mid G = 1)`, :math:`\\mathrm{sp} = P(\\tilde G = 0 \\mid G = 0)`,
    and :math:`m_g = P(Y = 1 \\mid \\tilde G = g)`, with
    :math:`m_0 = (p (1 - \\mathrm{se}) r_1 + (1 - p) \\mathrm{sp}\\, r_0) / d_0`. The assumption is
    nondifferential misclassification: :math:`\\tilde G` independent of :math:`Y` given
    :math:`G`. Closed form; ``factor`` is ``NaN`` when ``true`` is 0.

    Errors: a risk, ``se`` or ``sp`` outside 0 to 1, ``prev`` not strictly between 0
    and 1, rates that leave a recorded group empty.

    **References**

    Bross, I. (1954). Misclassification in 2 x 2 tables. *Biometrics*, 10(4), 478-486.
    `https://doi.org/10.2307/3001619 <https://doi.org/10.2307/3001619>`__

    .. rdoc end

    Examples
    --------
    >>> {k: round(v, 4) for k, v in misrd(0.3, 0.1, 0.4, 0.8, 0.9).items()}
    {'true': 0.2, 'measured': 0.1426, 'factor': 0.7131, 'd1': 0.38, 'd0': 0.62}
    """
    return vec(_clab.misrd(r1, r0, prev, se, sp))


def rtmhs(x1: Vec, x2: Vec, cut: float, w: Vec | None = None) -> Vector:
    """Regression to the mean at selected hot spots.

    Places selected for a high count in one period tend to fall in the
    next even with no treatment. This reports the change at the selected
    places next to the same statistic on the data with its period-swapped
    copy, which is never positive; ``excess`` is the part of the fall that
    selection alone does not explain. See ``proof("rtmhs")``.

    Parameters
    ----------
    x1, x2 : counts by place in the first and second periods; when ``x1``,
        ``x2`` (and ``w``) are all named with unique names, they are matched
        by name.
    cut : the selection cut: places with ``x1 > cut`` are selected.
    w : None for equal weights, or one non-negative weight per place.

    Returns
    -------
    ``nsel`` (the weight selected), ``change`` (the weighted mean of
    ``x2 - x1`` at the selected places), ``mirror`` (the mean of ``x1 - x2``
    at places with ``x2 > cut``), ``sym`` (the change in the data with its
    swapped copy; never positive), ``excess`` (``change - sym``), ``low``
    (the mean change at places with ``x1 < cut``) and ``lowsym`` (its
    swapped-copy version; never negative). NaN where no place qualifies.


    .. rdoc begin

    Notes
    -----

    Notation: places :math:`i` with counts :math:`x_{1i}`, :math:`x_{2i}` and weights
    :math:`w_i` (1 without ``w``); ``nsel`` :math:`= \\sum_{x_{1i} > c} w_i`, ``mirror``
    :math:`= \\sum_{x_{2i} > c} w_i (x_{1i} - x_{2i}) / \\sum_{x_{2i} > c} w_i`, ``excess`` :math:`=`
    ``change`` :math:`-` ``sym``. The assumption behind "never positive" is
    exchangeability of the two periods (no trend, no treatment); the statistics are
    closed forms with no variance. One pass.

    Errors: non-finite counts or cut, a negative weight, lengths or names that do not
    match, no place with weight above the cut.

    **References**

    Barnett, A. G., van der Pols, J. C. and Dobson, A. J. (2005). Regression to the
    mean: what it is and how to deal with it. *International Journal of Epidemiology*,
    34(1), 215-220. `https://doi.org/10.1093/ije/dyh299
    <https://doi.org/10.1093/ije/dyh299>`__

    .. rdoc end

    Examples
    --------
    >>> {k: round(v, 4) for k, v in rtmhs([10, 2, 7], [6, 3, 8], 6).items()}
    {'nsel': 2.0, 'change': -1.5, 'mirror': -1.0, 'sym': -1.3333,
     'excess': -0.1667, 'low': 1.0, 'lowsym': 0.0}
    """
    (a, b, c), _ = named("rtmhs", [("x1", x1), ("x2", x2), ("w", w)], strict=False)
    return vec(_clab.rtmhs(a, b, cut, c))


def sqrtlw(area: float, units: float, busy: float = 0, metric: str = "euclid",
           speed: float | None = None) -> Record:
    """Kolesar and Blum's square-root law of response distance.

    With available units spread like a random (Poisson) pattern over a
    region of area ``area``, the mean distance from a call to the nearest
    available unit is ``c sqrt(A / (u (1 - b)))`` for ``units`` u of which
    a share ``busy`` b is busy; ``c = 1/2`` in straight lines and
    ``sqrt(2 pi) / 4`` (about 0.627) on a rectangular street grid. See
    ``proof("sqrtlw")``.

    Parameters
    ----------
    area : the area served, positive (squared distance units).
    units : the units deployed, positive.
    busy : the share of units busy, from 0, below 1.
    metric : ``"euclid"`` (straight lines) or ``"grid"`` (right-angle
        streets).
    speed : None, or the travel speed (distance per unit time), positive.

    Returns
    -------
    ``dist`` (the mean distance), ``const`` (the constant c), ``avail`` (the
    units available) and ``time`` (the mean travel time; None without
    ``speed``).


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    :math:`A` the area, :math:`u` the units, :math:`b` the busy share, :math:`c` the
    metric's constant, :math:`D` the mean distance to the nearest available unit.

    **Algorithm**

    A closed form.

    **Assumptions**

    The available units form a homogeneous Poisson pattern over a large region and the
    calls fall independently of it; edge effects, road networks and stations are
    ignored.

    **References**

    Kolesar, P. and Blum, E. H. (1973). Square root laws for fire engine response
    distances. *Management Science*, 19(12), 1368-1378.
    `https://doi.org/10.1287/mnsc.19.12.1368
    <https://doi.org/10.1287/mnsc.19.12.1368>`__

    .. rdoc end

    Examples
    --------
    >>> r = sqrtlw(100, 8, busy=0.3, metric="grid", speed=0.5)
    >>> round(r["dist"], 4), round(r["time"], 4)
    (2.6481, 5.2962)
    """
    return rec(_clab.sqrtlw(area, units, busy, metric, speed))

