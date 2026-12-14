# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Decisions against rules (R/flgcmp.R, R/lckbox.R, R/jdgbal.R, R/cntrct.R,
R/rernkr.R, R/jdgdm.R, R/prxaud.R), through clab_jrun().

Each function takes the arguments of the R function of its name, with the
same defaults (None stands for an argument left out, R's default), checks
them in R's words and returns R's result. Outside R a function that draws
needs ``seed``. Labels are sorted byte by byte (JSON has no factor levels).
The R help pages give every formula; the Notes below repeat the
definitions."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def flgcmp(a: Any, b: Any, y: Any, top: Any = None, obs: Any = None, w: Any = None,
           more: Any = None, grp: Any = None, strata: Any = None, nperm: Any = 0,
           seed: Any = None, narm: Any = False) -> Any:
    r"""Do two (or K) scores flag the same cases?

    For each top share ``q``, the sets each score flags, their overlap and
    the observed outcome rate among those flagged by both, by one only and
    by each (Kleinberg et al. 2018, Table II); with ``more``, the share
    flagged by all K systems against independence, by group, with a
    permutation test (algorithmic monoculture).


    .. rdoc begin

    Parameters
    ----------
    a
        The first score: numbers, one per case; larger flags first.
    b
        The second score: numbers, one per case.
    y
        The outcome: 0 or 1 (or ``FALSE``/``TRUE``), one per case; ``NA`` where it is
        unknown.
    top
        The top shares: numbers above 0 and at most 1. Default
        ``c(0.01, 0.05, 0.1, 0.25)``.
    obs
        ``NULL`` (the outcome is known where ``y`` is not missing), or
        ``TRUE``/``FALSE`` per case: whether the outcome is known (released cases,
        say); ``y`` must not be missing where it is ``TRUE``.
    w
        ``NULL`` for equal weights, or one non-negative weight per case.
    more
        ``NULL``, or further scores: a numeric matrix or data frame, one column per
        system, one row per case.
    grp
        ``NULL``, or a group of each case (labels) for ``sys``.
    strata
        ``NULL``, or the strata within which flags are permuted: labels.
    nperm
        The permutations of the test of ``sys``: a whole number from 0 (no test).
        Default ``0``.
    seed
        ``NULL`` (drawn from R's generator) or a whole number from 0.
    narm
        ``FALSE`` refuses missing scores, weights, groups or strata; ``TRUE`` drops
        those cases.

    Returns
    -------
    A list of class ``flgcmp``: ``tab``, a data frame with one row per top share
    (``top``, ``na``, ``nb``, ``nab``, ``ovl``, ``both``, ``aonly``, ``bonly``, ``a``,
    ``b``, ``oboth``, ``oaonly``, ``obonly``, as defined above); ``sys``, a data frame
    with a row per top share and group (``top``, ``grp`` (``"all"`` for all cases),
    ``n`` the weight, ``k`` the systems, ``all``, ``indep``, ``ratio``, ``p``, ``NA``
    without ``nperm``); ``n``, the cases used; ``ndrop``, the cases dropped by
    ``narm``; ``seed`` (``NULL`` without permutations).

    .. rdoc end

    Notes
    -----
    With weights :math:`w_i` and :math:`W = \sum_i w_i`, the cut of score
    :math:`a` is :math:`t_a(q) = \max\{t : \sum_{a_i \ge t} w_i \ge qW\}`
    and :math:`A_q = \{i : a_i \ge t_a(q)\}` (ties at the cut all flagged).
    ``ovl`` is :math:`W(A_q \cap B_q)/W(A_q)`; a rate over a set :math:`S`
    is :math:`\sum_S o_i w_i y_i / \sum_S o_i w_i` with :math:`o_i` whether
    the outcome is known. ``sys``: :math:`\mathrm{all} = W(\cap_k F_k \cap
    g)/W_g`, :math:`\mathrm{indep} = \prod_k W(F_k \cap g)/W_g`; the
    permutation p-value :math:`(1 + \#\{b: \mathrm{all}^{(b)} \ge
    \mathrm{all}\})/(1 + \mathrm{nperm})`, each system's flags permuted
    within strata. References: Kleinberg, Lakkaraju, Leskovec, Ludwig and
    Mullainathan (2018), QJE 133(1), 237-293; Kleinberg and Raghavan
    (2021), PNAS 118(22), e2018340118.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` with weights :math:`w_i \ge 0` (1 when ``w`` is ``NULL``),
    scores :math:`a_i` and :math:`b_i` (a larger score flags first), an outcome
    :math:`y_i \in \{0, 1\}` known for the cases with :math:`o_i = 1` (``obs``; by default
    those with a non-missing ``y``), and :math:`W = \sum_i w_i`. Everything is a
    description of these :math:`n` cases: no population quantity is estimated.

    **Estimator**

    For a top share :math:`q` the cut of score :math:`a` is the largest value whose
    upper tail holds a share :math:`q` of the weight,

    .. math::

       t_a(q) = \max\Big\{t : \sum_{i : a_i \ge t} w_i \ge q W\Big\}, \qquad A_q = \{i : a_i \ge t_a(q)\},

    and likewise :math:`B_q` from :math:`b`. With unit weights :math:`t_a(q)` is the
    :math:`\lceil q n \rceil`-th largest score. For a set :math:`S` write
    :math:`W(S) = \sum_{i \in S} w_i` and

    .. math::

       \bar y(S) = \frac{\sum_{i \in S} o_i w_i y_i}{\sum_{i \in S} o_i w_i}.

    The table gives ``na`` :math:`= W(A_q)`, ``nb`` :math:`= W(B_q)`, ``nab``
    :math:`= W(A_q \cap B_q)`, ``ovl`` :math:`= W(A_q \cap B_q) / W(A_q)`, and the rates
    ``both`` :math:`= \bar y(A_q \cap B_q)`, ``aonly`` :math:`= \bar y(A_q \setminus B_q)`,
    ``bonly`` :math:`= \bar y(B_q \setminus A_q)`, ``a`` :math:`= \bar y(A_q)` and ``b``
    :math:`= \bar y(B_q)`; ``oboth``, ``oaonly`` and ``obonly`` count the cases with a
    known outcome and a positive weight behind the first three rates.

    **Systemic failure across K systems**

    With the scores :math:`s^{(1)} = a`, :math:`s^{(2)} = b` and the columns of ``more``,
    :math:`F_k` the set system :math:`k` flags at the top share :math:`q` (as above)
    and, for a group :math:`g` of ``grp`` (and for all cases), :math:`W_g` its weight,
    ``sys`` gives

    .. math::

       \mathrm{all} = \frac{W(\bigcap_k F_k \cap g)}{W_g}, \qquad \mathrm{indep} = \prod_{k=1}^K \frac{W(F_k \cap g)}{W_g}, \qquad \mathrm{ratio} = \mathrm{all} / \mathrm{indep},

    the share flagged by every system and what it would be if the systems flagged
    independently of each other at their own rates in that group. With ``nperm`` above
    0, each system's flags are permuted at random among the cases of each stratum
    (``strata``), independently across systems, ``nperm`` times, and
    :math:`p = (1 + \#\{b : \mathrm{all}^{(b)} \ge \mathrm{all}\}) / (1 + \mathrm{nperm})` (ties
    within :math:`10^{-9}`): the one-sided test of the null hypothesis that, within
    strata, the systems' flags are independent, exact in size as a randomisation test.
    Replicate :math:`b` draws ``cunif(K n, s_b)`` (:math:`s_b` from ``cunif(nperm, seed)``
    as in ``jdgbal()``); system :math:`k` uses the :math:`k`-th block of :math:`n`
    uniforms. With unequal weights a permutation also moves weight between flagged and
    unflagged cases, so the flag rates vary slightly across replicates. Kleinberg and
    Raghavan's welfare analysis is not done.

    **Variance, intervals and tests**

    No intervals. The permutation test of ``sys`` is described above. The rates are
    binomial proportions on the counts reported, and the two sets share cases, so an
    interval for a difference between ``a`` and ``b`` would have to allow for the
    overlap.

    **Algorithm**

    One sort of each score, :math:`O(n \log n)`, then one pass per top share.

    **Assumptions**

    None for the description itself. Read as evidence about the scores, the rates rest
    on the cases with a known outcome standing for all the flagged cases: where
    outcomes are seen only for the released, a rate describes the flagged cases that
    were released (Kleinberg et al. restrict the comparison to them), not the flagged
    cases that were detained.

    **Edge cases and conventions**

    Ties at the cut are all flagged, so a set can hold more than the share :math:`q`
    (``na`` and ``nb`` show how much); the rule does not depend on the order of the
    rows. A rate with no known outcome is ``NaN``. Cases with weight 0 count for
    nothing. A missing score or weight is refused unless ``narm = TRUE``, which drops
    those cases; a missing ``y`` only marks the outcome as unknown.

    **Relation to other functions**

    ``fair()`` gives the error rates of one score at one cut by group; ``sellab()``,
    ``cntrct()`` and ``rernkr()`` evaluate a release rule built on a score when
    outcomes are seen only for the released.

    **References**

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    Kleinberg, J. and Raghavan, M. (2021). Algorithmic monoculture and social welfare.
    *Proceedings of the National Academy of Sciences*, 118(22), e2018340118.
    `https://doi.org/10.1073/pnas.2018340118
    <https://doi.org/10.1073/pnas.2018340118>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = flgcmp(a=[10, 9, 8, 1, 0.5, 0.4, 0.3, 0.2, 0.1, 0],
    ...            b=[1, 9, 8, 10, 0.5, 0.4, 0.3, 0.2, 0.1, 0],
    ...            y=[1, 1, 0, 1, 0, 0, 0, 0, 0, 0], top=0.3)
    >>> round(r["tab"]["ovl"][0], 4), r["tab"]["both"][0]
    (0.6667, 0.5)
    """
    return jcall("flgcmp", a=a, b=b, y=y, top=top, obs=obs, w=w, more=more, grp=grp,
                 strata=strata, nperm=nperm, seed=seed, narm=narm)


def lckbox(n: Any = None, clus: Any = None, time: Any = None, after: Any = None,
           hold: Any = None, parts: Any = None, seed: Any = 1) -> Any:
    r"""A lock-box hold-out by decision-maker and time, and a random split.


    .. rdoc begin

    Parameters
    ----------
    n
        ``NULL`` (the default: the length of ``clus`` or ``time``), or the number of
        cases: a whole number from 1.
    clus
        ``NULL`` (the default) for no clusters, or the cluster of each case: labels.
    time
        ``NULL`` (the default) for no times, or the time of each case: numbers or
        dates.
    after
        ``NULL`` (the default, only without ``time``), or one time of the class of
        ``time``: cases after it are held.
    hold
        The shares held: a named vector with ``clus`` and ``case`` (either may be left
        out, 0), each from 0 to 1. Default ``c(clus = 0.1, case = 0.1)``.
    parts
        The parts of the rest and their shares: a named vector of positive numbers,
        distinct names other than ``"lock"``. Default
        ``c(train = 0.4, imp = 0.4, test = 0.2)``.
    seed
        The seed: a whole number from 0 to 2147483647. Default ``1``.

    Returns
    -------
    A list of class ``lckbox``: ``part``, the part of each case (``"lock"`` or a name
    of ``parts``); ``tab``, a data frame (``part``, ``n``); ``held``, the clusters
    held; ``seed``.

    .. rdoc end

    Notes
    -----
    With :math:`[z] = \lfloor z + 1/2 \rfloor`: :math:`[h_c G]` clusters
    drawn at random go wholly to the lock-box, then every case with time
    after ``after``, then :math:`[h_k m]` of the :math:`m` cases left; the
    rest are dealt in random order into ``parts`` by largest remainder
    (each part within one case of its share). One draw ``cunif(G + 2n,
    seed)`` gives every random choice. Reference: Kleinberg et al. (2018),
    II.B.


    .. rdoc begin

    From the R help page:

    **Definition**

    Cases :math:`i = 1, \dots, n`, clusters :math:`c_i` (``clus``, :math:`G` distinct
    labels), times :math:`t_i`. With :math:`h_c` and :math:`h_k` the shares
    ``hold["clus"]`` and ``hold["case"]`` and :math:`[z] = \lfloor z + 1/2 \rfloor`:

    - :math:`[h_c G]` clusters are drawn at random without replacement; all their cases go to the lock-box;
    - every case with :math:`t_i >` ``after`` goes to the lock-box;
    - of the :math:`m` cases left, :math:`[h_k m]` drawn at random without replacement go to the lock-box (the share is of the cases left, not of all);
    - the :math:`r` cases left are dealt in random order into the parts: part :math:`j` with share :math:`\pi_j` (the shares scaled to sum to 1) gets :math:`\lfloor \pi_j r \rfloor` cases, and the :math:`r - \sum_j \lfloor \pi_j r \rfloor` left over go one each to the parts with the largest fractional parts :math:`\pi_j r - \lfloor \pi_j r \rfloor` (ties to the earlier part), so every size is within one case of :math:`\pi_j r`.

    **Randomness**

    One draw ``u = cunif(G + 2 n, seed)``: the clusters, in sorted label order, take
    ``u[1:G]`` and those with the smallest values are held; case :math:`i` takes
    ``u[G + i]`` for step 3 (the smallest held) and ``u[G + n + i]`` for step 4 (dealt in
    ascending order). The command line and Python give the same parts for the same
    seed.

    **What is not done**

    No stratification of the random parts (see ``strsmp()``); the split guards against
    fitting to the data that judge a model, not against a model that does not transfer
    to other times or places.

    **Edge cases**

    A missing cluster label puts a case in no cluster (it can still be held by time or
    at random); a missing time is never after ``after``. With no ``clus``, no ``time``
    or a zero share, that step is skipped; ``time`` and ``after`` are given together or
    not at all.

    **Algorithm**

    The four steps of the definition, in order, with the uniforms of the randomness
    section; :math:`O(n \log n)` for the sorts.

    **Assumptions**

    None: the split is a design. The lock-box guards the evaluation only if no one
    looks at it before the final analysis.

    **References**

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    .. rdoc end

    Examples
    --------
    >>> r = lckbox(clus=["j%d" % (k // 4) for k in range(40)],
    ...            hold={"clus": 0.2, "case": 0}, seed=3)
    >>> r["tab"]["n"]
    [8.0, 13.0, 13.0, 6.0]
    """
    return jcall("lckbox", n=n, clus=clus, time=time, after=after, hold=hold, parts=parts,
                 seed=seed)


def jdgbal(idx: Any, len: Any = None, strata: Any = None, dm: Any = None,  # noqa: A002
           rel: Any = None, q: Any = 5, minj: Any = None, nperm: Any = 1000,
           seed: Any = None, narm: Any = False) -> Any:
    r"""Balance of cases across leniency groups within cells.


    .. rdoc begin

    Parameters
    ----------
    idx
        The index of baseline risk: numbers, one per case.
    len
        ``NULL`` (the groups are then formed from ``dm`` and ``rel``), or the leniency
        group of each case: labels.
    strata
        ``NULL`` (one cell), or the cell of each case: labels.
    dm
        ``NULL``, or the decision-maker of each case: labels (to form the groups with
        ``rel``).
    q
        The number of leniency groups formed in each cell: a whole number from 2.
        Default ``5``.
    minj
        The fewest decision-makers a cell needs for groups: ``NULL`` (``q``) or a whole
        number from 2.
    nperm
        The most arrangements enumerated, and the random permutations otherwise: a
        whole number from 1 to 1e6. Default ``1000``.
    seed
        ``NULL`` (drawn from R's generator) or a whole number from 0.
    narm
        ``FALSE`` refuses missing values; ``TRUE`` drops those cases. Default
        ``FALSE``.

    Returns
    -------
    A list of class ``jdgbal``: ``cells``, a data frame with a row per cell tested
    (``cell``, ``n``, ``groups``, ``f``, ``p``, ``exact``, ``nperm`` the arrangements
    or permutations used); ``ks``, a named vector (``d``, ``p``, ``m``); ``hist``, the
    counts of p-values in (0, 0.1], ..., (0.9, 1]; ``nout`` the cases in no group,
    ``ncell`` the cells without groups, ``nskip`` the cells not tested, ``ndrop``, and
    ``seed``.

    .. rdoc end

    Notes
    -----
    In each cell, the one-way ANOVA statistic of the index on the groups,
    :math:`F_c = [\sum_g n_{cg}(\bar x_{cg} - \bar x_c)^2/(G_c - 1)] /
    [\sum_g \sum_{i \in g}(x_i - \bar x_{cg})^2/(n_c - G_c)]`, referred to
    the permutation distribution of the labels in the cell: exact over the
    :math:`n_c!/\prod_g n_{cg}!` arrangements when there are at most
    ``nperm`` of them, else :math:`(1 + \#\{F^{(b)} \ge F\})/(1 +
    \mathrm{nperm})`. ``ks``: the one-sample Kolmogorov-Smirnov statistic
    of the p-values against the uniform and its asymptotic p-value.
    Reference: Kleinberg et al. (2018), IV.B, Figure III.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i` in cells :math:`c = 1, \dots, K`; in cell :math:`c`, :math:`n_c` cases
    with an index :math:`x_i` (``idx``: the prediction of the outcome from
    characteristics alone, so that the covariates are weighted by how much they
    predict) and a leniency group :math:`g_i` taking :math:`G_c \ge 2` values with
    :math:`n_{cg}` cases each. The null hypothesis of a cell is that the group labels
    are exchangeable given the cell's cases (random assignment within the cell). Cases
    are not weighted.

    **Test statistic**

    With :math:`\bar x_{cg}` and :math:`\bar x_c` the group and cell means,

    .. math::

       F_c = \frac{\sum_g n_{cg} (\bar x_{cg} - \bar x_c)^2 / (G_c - 1)}{\sum_g \sum_{g_i = g} (x_i - \bar x_{cg})^2 / (n_c - G_c)},

    the :math:`F` statistic of the regression of :math:`x` on the group indicators
    against the constant (Kleinberg et al.'s "F-test statistic for the null hypothesis
    that the judge leniency indicators are jointly zero"). Its reference distribution
    is the permutation distribution: the p-value is
    :math:`p_c = \#\{\pi : F_c(\pi) \ge F_c\} / A_c` over all :math:`A_c = n_c! / \prod_g n_{cg}!`
    distinct arrangements of the labels when :math:`A_c \le` ``nperm`` (exact), and
    otherwise :math:`p_c = (1 + \#\{b : F_c^{(b)} \ge F_c\}) / (1 + \mathrm{nperm})` over ``nperm``
    random permutations (Kleinberg et al. use 1,000), exact in size as a randomisation
    test. Values within :math:`10^{-9} (1 + F_c)` of :math:`F_c` count as ties. The
    :math:`F` distribution is not used. Over the cells,

    .. math::

       D = \max_{k} \max\Big(\frac{k}{m} - p_{(k)},\ p_{(k)} - \frac{k - 1}{m}\Big)

    is the one-sample Kolmogorov-Smirnov statistic of the :math:`m` p-values against
    the uniform on (0, 1), with the asymptotic p-value :math:`P(K > \sqrt m D)` of
    Kolmogorov's distribution (as ``ks.test(p, "punif", exact = FALSE)``). It is only a
    guide: the permutation p-values are discrete, which the uniform law ignores, and a
    uniform histogram is what random assignment predicts, not a proof of it.

    **Algorithm**

    Random permutation :math:`b` draws ``cunif(n, s_b)`` for the cases of the cells
    tested (in cell order, then row order), :math:`s_b = \lfloor 2^{52} u_b \rfloor` with
    :math:`u_b` the :math:`b`-th of ``cunif(nperm, seed)``, and gives the labels of each
    cell, in row order, to its cases in ascending order of their uniforms, as
    ``jdgdsp()`` permutes decisions; the command line and Python give the same
    p-values. Exact arrangements are enumerated in lexicographic order. Cost
    :math:`O(n \cdot \mathrm{nperm})`.

    **Assumptions and what is not done**

    The test has power only against imbalance in the index: cases may differ in what
    the index does not capture. Cells are tested separately and not combined into one
    p-value beyond the Kolmogorov-Smirnov guide.

    **Edge cases and conventions**

    A cell is tested when it has at least two groups and more cases than groups and its
    :math:`F_c` is defined; a cell whose index is constant within groups and differs
    between them has :math:`F_c = \infty`; one whose index is constant has none (``f``
    ``NaN``, not tested). Cases with no group (missing ``len``, or cells with fewer
    than ``minj`` decision-makers when the groups are formed here as in ``cntrct()``)
    take no part. Missing ``idx``, ``strata``, ``dm`` or ``rel`` is refused unless
    ``narm = TRUE``.

    **References**

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    Marsaglia, G., Tsang, W. W. and Wang, J. (2003). Evaluating Kolmogorov's
    distribution. *Journal of Statistical Software*, 8(18).
    `https://doi.org/10.18637/jss.v008.i18 <https://doi.org/10.18637/jss.v008.i18>`__

    .. rdoc end

    Examples
    --------
    >>> r = jdgbal(idx=[1, 2, 3, 4], len=["a", "a", "b", "b"], seed=1)
    >>> r["cells"]["f"], round(r["cells"]["p"][0], 6)
    ([8.0], 0.333333)
    """
    return jcall("jdgbal", idx=idx, len=len, strata=strata, dm=dm, rel=rel, q=q, minj=minj,
                 nperm=nperm, seed=seed, narm=narm)


def cntrct(y: Any, rel: Any, pri: Any, len: Any = None, dm: Any = None,  # noqa: A002
           strata: Any = None, q: Any = 5, minj: Any = None, ref: Any = None,
           grp: Any = None, bins: Any = 20, w: Any = None, nboot: Any = 0,
           seed: Any = None, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Contraction of a lenient decision-maker's released set.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: 0 or 1 (or ``FALSE``/``TRUE``), one per case; read only where
        ``rel`` is ``TRUE`` (elsewhere it may be ``NA``).
    rel
        Released: ``TRUE``/``FALSE`` (or 1/0), one per case.
    pri
        The priority for detention: numbers, one per case; larger is detained first
        (predicted risk).
    len
        ``NULL``, or the leniency group of each case: labels (``NA`` for none).
    dm
        ``NULL``, or the decision-maker of each case: labels. Needed to form the groups
        when ``len`` is ``NULL``, and for intervals.
    q
        The number of leniency groups formed in each cell: a whole number from 2.
        Default ``5``.
    minj
        The fewest decision-makers a cell needs for groups: ``NULL`` (``q``) or a whole
        number from 2.
    ref
        ``NULL`` (the most lenient group), or the label of the reference group.
    grp
        ``NULL`` (no columns on a group of cases), or two groups of cases (race, say):
        labels; the second in sorted order is the one followed.
    bins
        The bins of ``marg``: a whole number from 1. Default ``20``.
    w
        ``NULL`` for equal weights, or one non-negative weight per case.
    nboot
        The bootstrap replicates: a whole number from 0. Default ``0``.
    seed
        ``NULL`` (drawn from R's generator) or a whole number from 0: the seed of the
        bootstrap.
    level
        The level of the intervals: one number in (0, 1). Default ``0.95``.
    narm
        ``FALSE`` refuses missing values; ``TRUE`` drops those cases. Default
        ``FALSE``.

    Returns
    -------
    A list of class ``cntrct``: ``curve``, a data frame (``jail`` :math:`x`,
    ``release``, ``crime`` :math:`C(x)`, ``random``, and with ``grp`` ``fjail``
    :math:`B(x)`); ``cmp``, a data frame with a row per other group (``grp``, ``n`` its
    weight, ``rel`` :math:`R_h`, ``crime`` :math:`C_h`, ``djail`` :math:`\Delta_h`,
    ``dcrime`` :math:`C_L - C_h`, ``cjail``, ``rcrime``, ``xcrime``, ``jratio``,
    ``cratio``, ``random``, ``tail``, ``intail``, and with ``grp`` ``fjail``,
    ``fshare``, ``frule``, ``fcrime``, ``xcap``, ``ccap``); ``marg``, a data frame
    (``bin``, ``grp``, ``n``, ``rate``, ``diff`` the reference rate less the group's);
    ``ci``, with ``nboot``, a data frame (``grp``, ``stat``, ``est``, ``lo``, ``hi``),
    else ``NULL``; ``ref``, ``nl`` :math:`N_L`, ``rl`` :math:`R_L`, ``cl`` :math:`C_L`;
    ``ncase`` the cases in groups, ``nout`` those in none, ``ncell`` the cells without
    groups, ``ndrop`` the cases dropped by ``narm``; ``nboot``, ``level`` and ``seed``
    (``NULL`` without replicates).

    .. rdoc end

    Notes
    -----
    With :math:`N_L` the cases of the reference (most lenient) group,
    :math:`R_L` its release rate and :math:`C_L` its outcome rate per case
    heard, detaining its released cases in descending ``pri`` (ties in
    equal proportion) gives :math:`x` (extra detention) and
    :math:`C(x)`. For a stricter group :math:`h`, :math:`\Delta_h = R_L -
    R_h`: ``cjail`` :math:`= C(\Delta_h)`, ``xcrime`` :math:`= \min\{x :
    C(x) \le C_h\}`, ``jratio`` :math:`= \mathrm{xcrime}/\Delta_h`,
    ``cratio`` :math:`= (C_L - C(\Delta_h))/(C_L - C_h)`, ``random``
    :math:`= C_L(1 - \Delta_h/R_L)`. Intervals (``nboot``) resample
    decision-makers within cells; they are not in the paper. Reference:
    Kleinberg et al. (2018), IV.B, Tables III and VI, Figure VI.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` with weights :math:`w_i \ge 0` (1 when ``w`` is ``NULL``),
    the decision :math:`r_i = 1` for released (``rel``), the outcome
    :math:`y_i \in \{0, 1\}` (failure: a new arrest, a missed court date) seen when
    :math:`r_i = 1`, a priority :math:`s_i` (``pri``; larger is detained first) and a
    leniency group :math:`g_i \in \{1, \dots, G\}` (or none). For a group :math:`h` write
    :math:`N_h = \sum_{g_i = h} w_i` for its cases heard,

    .. math::

       R_h = \frac{1}{N_h} \sum_{g_i = h} w_i r_i, \qquad C_h = \frac{1}{N_h} \sum_{g_i = h} w_i r_i y_i

    for its release rate and its outcome rate per case heard (not per case released, so
    that rules with different release rates compare). The reference group :math:`L` is
    ``ref``, by default the most lenient (the largest :math:`R_h`; group ``"1"`` when
    the groups are formed here). The estimands are those of the cases at hand: the
    outcome rate a stricter rule applied to :math:`L`'s caseload would give; they speak
    for the other groups only under the assumptions below.

    **Estimator**

    Order :math:`L`'s released cases by :math:`s` from the largest; cases with equal
    :math:`s` form one block, detained together in equal proportion. Detaining released
    cases of total weight :math:`k` gives the jailing increase :math:`x = k / N_L`, the
    release rate :math:`R_L - x` and

    .. math::

       C(x) = \frac{1}{N_L} \Big(\sum_{i \in L} w_i r_i y_i - \sum_{i \in L,\ \mathrm{detained}} w_i y_i\Big),

    a function that is linear within each block and is given (``curve``) at the block
    ends, :math:`0 \le x \le R_L`; ``random`` is its expectation when the detained are
    drawn at random from :math:`L`'s released, :math:`C_L (1 - x / R_L)`. For each stricter
    group :math:`h` (:math:`\Delta_h = R_L - R_h > 0`):

    .. math::

       \begin{aligned} \mathrm{cjail} &= C(\Delta_h), & \mathrm{rcrime} &= C_L - C(\Delta_h), \\ \mathrm{xcrime} &= \min\{x : C(x) \le C_h\}, & \mathrm{jratio} &= \mathrm{xcrime} / \Delta_h, \\ \mathrm{cratio} &= \frac{C_L - C(\Delta_h)}{C_L - C_h}, & \mathrm{random} &= C_L (1 - \Delta_h / R_L): \end{aligned}

    the outcome rate at the same detention as :math:`h`, the jailing needed for
    :math:`h`'s outcome rate, and their ratios to what :math:`h` achieved (Table III: a
    ``jratio`` below 1 or a ``cratio`` above 1 means the rule does better than
    :math:`h`). Since :math:`C(R_L) = 0`, ``xcrime`` always exists. Misranking (Figure
    VI): with :math:`c_h` the priority of the block at which the contraction reaches
    :math:`\Delta_h` and :math:`T_h = \{i : s_i \ge c_h\}`, ``tail`` is the share
    :math:`N_L^{-1} \sum_{i \in L \cap T_h} w_i` of :math:`L`'s caseload in that top tail of
    priority, and ``intail`` the share of :math:`h`'s extra detention that lies in it,

    .. math::

       \frac{1}{\Delta_h} \Big(\frac{1}{N_h} \sum_{g_i = h,\ i \in T_h} w_i (1 - r_i) - \frac{1}{N_L} \sum_{i \in L \cap T_h} w_i (1 - r_i)\Big).

    ``marg`` gives, in ``bins`` bins of equal weight of :math:`s` over all cases in
    groups (bin 1 the lowest), each group's release rate and its difference from
    :math:`L`'s.

    With ``grp`` (two groups of cases, the second in sorted order, :math:`b_i = 1`, the
    one followed), the judges' extra detention of that group per case heard is
    :math:`\mathrm{fjail} = N_h^{-1} \sum_{g_i = h} w_i (1 - r_i) b_i - N_L^{-1} \sum_{i \in L} w_i (1 - r_i) b_i`,
    ``fshare`` :math:`= \mathrm{fjail} / \Delta_h`; the rule's, :math:`B(x)` (the detained
    of group 2 per case heard of :math:`L`), at the same detention (``frule``
    :math:`= B(\Delta_h)`) and at the same outcome rate (``fcrime``
    :math:`= B(\mathrm{xcrime})`); and the rule stopped at whichever comes first of the
    judges' total or group-2 detention (Table VI), ``xcap``
    :math:`= \min(\Delta_h, \min\{x : B(x) \ge \mathrm{fjail}\})` and its outcome rate
    ``ccap`` :math:`= C(\mathrm{xcap})`.

    **Variance and intervals**

    Kleinberg et al. give no standard errors for these simulations. With ``nboot``
    above 0 (an addition, not in the paper), the decision-makers are resampled with
    replacement within each cell (``strata``), as many as the cell holds, each case's
    weight multiplied by the times its decision-maker is drawn; the leniency group of
    every case is kept as in the data (the intervals are conditional on the groups).
    ``ci`` holds the percentile interval (type-7 quantiles at
    :math:`(1 - \mathrm{level}) / 2` and :math:`(1 + \mathrm{level}) / 2` of the finite
    replicates, ``NA`` with fewer than two) of ``cjail``, ``xcrime``, ``jratio`` and
    ``cratio``. Replicate :math:`b` draws its units by the uniforms of ``cunif()`` at a
    seed of its own, :math:`\lfloor 2^{52} u_b \rfloor` with :math:`u_b` the :math:`b`-th
    of ``cunif(nboot, seed)``, so the command line and Python give the same replicates.
    No test is made.

    **Algorithm**

    One sort of the reference group's released cases, :math:`O(n \log n)`; the
    comparisons read the piecewise linear curve. The bootstrap repeats the computation
    ``nboot`` times.

    **Assumptions**

    The comparison with group :math:`h` is a like-for-like one only if (a) the groups
    hear cases drawn from the same distribution (quasi-random assignment within cells:
    check with ``jdgbal()``) and (b) decision-makers of different leniency select alike
    on what the data do not show (Kleinberg et al.'s :math:`\bar z_1(x, l) = \bar z_2(x, l)`:
    check by calibrating a model trained on :math:`L`'s released within each stricter
    group, as ``rskval()`` can). Neither follows from the result. The groups are pooled
    over cells as in the paper; groups whose cases are spread over cells unlike
    :math:`L`'s compare caseloads of a different mix. The outcome of a detained case is
    taken as 0 (incapacitation), as in the paper.

    **Edge cases and conventions**

    Ties in ``pri`` are detained as one block (linear interpolation within it); the
    result does not depend on the order of the rows. A group with :math:`R_h \ge R_L` is
    not stricter: its comparisons are ``NA``. A reference group that releases no case
    gives a curve of one point. Missing ``rel``, ``pri``, ``w``, ``dm``, ``strata`` or
    ``grp``, or a missing ``y`` of a released case, is refused unless ``narm = TRUE``,
    which drops those cases (``ndrop``); ``y`` of a detained case is not read. A case
    with no leniency group (missing ``len``, or in a cell with fewer than ``minj``
    decision-makers) takes no part (``nout``).

    **Leniency groups**

    Without ``len``, the groups are formed from ``dm``, ``rel`` and ``strata``: in each
    cell the :math:`J` decision-makers of positive weight are ordered by weighted
    release rate, largest first (equal rates by label in byte order), and the one in
    position :math:`p` gets group :math:`\lceil q p / J \rceil` (group 1 the most lenient);
    a cell with fewer than ``minj`` decision-makers (default ``q``) gets no group
    (``ncell`` counts them). Kleinberg et al. use within-cell quintiles in cells of
    five judges or more; their exact construction is not published in the text, and
    this rule (quantile groups of the decision-makers, not of the cases) is this
    package's.

    **Relation to other functions**

    ``rernkr()`` evaluates a rule that may release cases the decision-maker detained,
    under an imputation and a sensitivity bound; ``sellab()`` gives the assumption-free
    interval for such a rule; ``jdgdsp()`` measures the disparity between
    decision-makers; ``jdgdm()`` uses the contraction's companion, reranking, to
    decompose the gap.

    **References**

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J. and Mullainathan, S. (2017).
    The selective labels problem: evaluating algorithmic predictions in the presence of
    unobservables. *Proceedings of the 23rd ACM SIGKDD International Conference on
    Knowledge Discovery and Data Mining*, 275-284.
    `https://doi.org/10.1145/3097983.3098066
    <https://doi.org/10.1145/3097983.3098066>`__

    .. rdoc end

    Examples
    --------
    >>> r = cntrct(y=[1, 1, 0, 1, 0, 0, 0, 0, None, None, 1, 1, 0, 0, 0, 0, None,
    ...               None, None, None],
    ...            rel=[True] * 8 + [False] * 2 + [True] * 6 + [False] * 4,
    ...            pri=[0.9, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.95, 0.7, 0.9, 0.2,
    ...                 0.3, 0.4, 0.5, 0.6, 0.1, 0.2, 0.3, 0.4],
    ...            len=["a"] * 10 + ["b"] * 10)
    >>> round(r["cmp"]["cjail"][0], 6), round(r["cmp"]["xcrime"][0], 6)
    (0.1, 0.1)
    """
    return jcall("cntrct", y=y, rel=rel, pri=pri, len=len, dm=dm, strata=strata, q=q,
                 minj=minj, ref=ref, grp=grp, bins=bins, w=w, nboot=nboot, seed=seed,
                 level=level, narm=narm)


def rernkr(y: Any, rel: Any, risk: Any, imp: Any = None, rule: Any = None,
           alpha: Any = None, rmax: Any = None, bins: Any = 100, len: Any = None,  # noqa: A002
           dm: Any = None, strata: Any = None, q: Any = 5, minj: Any = None,
           by: Any = None, w: Any = None, nboot: Any = 0, seed: Any = None,
           level: Any = 0.95, narm: Any = False) -> Any:
    r"""A release rule that reranks everyone, with imputation and a bound.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: 0 or 1, one per case, or several outcomes as named columns (a
        matrix or data frame); read only where ``rel`` is ``TRUE``.
    rel
        Released: ``TRUE``/``FALSE`` (or 1/0), one per case.
    risk
        The rule's score: numbers, one per case; the lowest is released first.
    imp
        ``NULL`` (``risk``), or the imputed risk of each case: numbers from 0 to 1, one
        column per outcome.
    rule
        ``NULL``, or the rule's release set: ``TRUE``/``FALSE`` per case.
    alpha
        The bound's factors: numbers from 1, ``Inf`` allowed. Default
        ``c(1, 1.25, 1.5, 2, 3, Inf)``.
    rmax
        ``NULL``, or the most lenient release rate in each bin: ``bins`` numbers from 0
        to 1.
    bins
        The bins of imputed risk: a whole number from 1. Default 100.
    len
        ``NULL``, or the leniency group of each case: labels (``NA`` for none).
    strata
        ``NULL`` (one cell), or the cell of each case within which cases are assigned
        as if at random: labels.
    q
        The number of leniency groups formed in each cell: a whole number from 2.
        Default ``5``.
    minj
        The fewest decision-makers a cell needs for groups: ``NULL`` (``q``) or a whole
        number from 2.
    by
        ``NULL``, or labels: the evaluation is repeated on each subset.
    w
        ``NULL`` for equal weights, or one non-negative weight per case.
    nboot
        The bootstrap replicates: a whole number from 0. Default ``0``.
    seed
        ``NULL`` (drawn from R's generator) or a whole number from 0: the seed of the
        bootstrap.
    level
        The level of the intervals: one number in (0, 1). Default ``0.95``.
    narm
        ``FALSE`` refuses missing values; ``TRUE`` drops those cases. Default
        ``FALSE``.

    Returns
    -------
    A list of class ``rernkr``: ``tab``, a data frame with a row per subset, outcome
    and :math:`\alpha` (``by`` with ``by``, ``y``, ``alpha``, ``rj`` :math:`R_j`,
    ``cj`` :math:`C_j`; without ``rule`` ``crel``, ``unobs``, ``rcrime``; with ``rule``
    ``rrule``, ``crule``, ``unobs``; with ``nboot`` ``lo``, ``hi``, and without
    ``rule`` ``rlo``, ``rhi``); ``n``, ``ndrop``, ``nboot``, ``level``, ``seed``.

    .. rdoc end

    Notes
    -----
    A detained case the rule releases contributes :math:`t_i v_i + (w_i -
    t_i)\min(1, \alpha v_i)`, :math:`t_i` the part of its weight within
    its bin's budget :math:`\max(0, \rho_b N_b - Q_b)` (the most lenient
    release rate in the bin of imputed risk), taken in ascending order of
    (risk, imp); a released case contributes :math:`w_i y_i`; the outcome
    rate is per case heard. ``crel`` is the rate at the decision-makers'
    release rate, ``rcrime`` the largest release rate at their outcome
    rate. :math:`\alpha = \infty` gives sellab's upper bound per case
    heard. Reference: Kleinberg et al. (2018), IV.C, Table IV.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` with weights :math:`w_i \ge 0`, :math:`W = \sum_i w_i`, the
    decision :math:`r_i` (1 for released, ``rel``), the outcome :math:`y_i \in \{0, 1\}`
    seen when :math:`r_i = 1`, the rule's score :math:`m_i` (``risk``; the rule releases
    the lowest first) and an imputed risk :math:`v_i \in [0, 1]` (``imp``), the prediction
    of :math:`E[y \mid x, r = 1]` from a model fitted on other cases (Kleinberg et al. fit
    it on a separate imputation set; ``risk`` itself is used when ``imp`` is ``NULL``,
    which they report gives similar results). The decision-makers release
    :math:`R_j = W^{-1} \sum_i w_i r_i` with outcome rate per case heard
    :math:`C_j = W^{-1} \sum_i w_i r_i y_i`. The estimand is the outcome rate per case heard
    that the rule would produce on these cases, :math:`W^{-1} \sum_{i \in M} w_i y_i(1)`,
    with :math:`M` its released set.

    **Estimator**

    Cut the cases into ``bins`` bins of equal weight of :math:`v` (bin :math:`b`
    holding weight :math:`N_b`, of which :math:`Q_b` released), let :math:`\rho_b` be
    the most lenient release rate in the bin (``rmax``: given per bin, or the weighted
    release rate of the reference leniency group (``len``, or groups formed from ``dm``
    as in ``cntrct()``) in the bin, or, with neither, :math:`Q_b / N_b`), and give each
    bin the budget :math:`B_b = \max(0, \rho_b N_b - Q_b)` of detained weight that may be
    proxied by :math:`v`. The rule's detained cases are taken in ascending order of
    :math:`(m_i, v_i)`; a case receives the budget left in its bin,
    :math:`t_i = \min(w_i, \max(0, B_b - D_i))` with :math:`D_i` the detained weight of the
    bin taken before it, and contributes

    .. math::

       c_i = \begin{cases} w_i y_i & r_i = 1, \\ t_i v_i + (w_i - t_i) \min(1, \alpha v_i) & r_i = 0, \end{cases}

    with :math:`\min(1, \infty \cdot v) = 1` for every :math:`v`, the worst case. The rule's
    outcome rate is :math:`C(M) = W^{-1} \sum_{i \in M} c_i`. Releasing by :math:`m` from the
    lowest, cases with equal :math:`m` form a block released in equal proportion, so
    :math:`C` as a function of the release rate :math:`s` is piecewise linear with
    knots at the block ends; ``crel`` :math:`= C(R_j)`, ``unobs`` the detained weight
    released at :math:`R_j` over :math:`W`, and ``rcrime``
    :math:`= \max\{s : C(s) \le C_j\}`, the most the rule can release at the
    decision-makers' outcome rate. With ``rule``, :math:`M` is that set: ``rrule``
    :math:`= W^{-1} \sum_{i \in M} w_i`, ``crule`` :math:`= C(M)`.

    With ``rmax = NULL`` and no groups, :math:`\alpha = \infty` gives the upper end of the
    assumption-free interval of ``sellab()``, per case heard: ``crule`` equals
    ``sellab(y, rel, rule)["upper"]`` times ``rrule``.

    **Variance and intervals**

    The paper gives none. With ``nboot`` above 0 (an addition, not in the paper) the
    decision-makers (``dm``) are resampled within cells as in ``cntrct()``, bins,
    budgets and the rule recomputed, and ``lo`` and ``hi`` are percentile limits of
    ``crel`` (or ``crule``); ``rlo`` and ``rhi`` of ``rcrime``. The imputation model is
    held fixed: its own error is not counted.

    **Algorithm**

    One sort by :math:`(m, v)`, :math:`O(n \log n)` per outcome, subset and replicate; the
    budgets are cumulative sums within bins.

    **Assumptions**

    At :math:`\alpha = 1` the imputation assumes that within a bin the detained cases a
    rule releases fail at the rate of comparable released ones (selection on
    observables, up to the lenient rate). The budget :math:`\rho_b` rests on the
    leniency groups hearing comparable cases, the evidence for which Kleinberg et al.
    take from the calibration of a model trained on the most lenient group's released
    within the stricter groups. Larger :math:`\alpha` lets the unseen fail more often;
    nothing in the data bounds them below 1. The outcome of a detained case is 0.

    **Edge cases and conventions**

    The result does not depend on the order of the rows. A rule that releases no
    detained case is scored exactly (every :math:`\alpha` gives the same). ``alpha``
    below 1 is refused. Missing values are refused unless ``narm = TRUE`` (``y`` is read
    only for released cases). With ``by`` (decision-maker, say) the computation is
    repeated on each subset: its own :math:`R_j`, :math:`C_j`, bins and budgets.

    **Relation to other functions**

    ``cntrct()`` compares without imputation by only detaining more of the lenient
    group's released; ``sellab()`` gives the assumption-free interval; ``jdgdm()``
    decomposes the gap between decision-makers and the rule with this evaluation.

    **References**

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    .. rdoc end

    Examples
    --------
    >>> r = rernkr(y=[1, 0, 0, 0, 0, 1, 0, None, None, None], rel=[True] * 7 + [False] * 3,
    ...            risk=[0.1, 0.11, 0.12, 0.13, 0.14, 0.8, 0.9, 0.3, 0.5, 0.95],
    ...            alpha=[1, 2, "Inf"])
    >>> [round(v, 6) for v in r["tab"]["crel"]]
    [0.18, 0.26, 0.3]
    """
    return jcall("rernkr", y=y, rel=rel, risk=risk, imp=imp, rule=rule, alpha=alpha,
                 rmax=rmax, bins=bins, len=len, dm=dm, strata=strata, q=q, minj=minj, by=by,
                 w=w, nboot=nboot, seed=seed, level=level, narm=narm)


def jdgdm(y: Any, rel: Any, risk: Any, jhat: Any, imp: Any = None, cells: Any = 100,
          alpha: Any = 1, rmax: Any = None, bins: Any = 100, len: Any = None,  # noqa: A002
          dm: Any = None, strata: Any = None, q: Any = 5, minj: Any = None, nq: Any = 5,
          w: Any = None, narm: Any = False) -> Any:
    r"""The predicted decision-maker and a decomposition of the gap.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: 0 or 1, one per case; read where ``rel`` is ``TRUE``.
    rel
        Released: ``TRUE``/``FALSE`` (or 1/0), one per case.
    risk
        The rule's score: numbers, one per case; the lowest is released first.
    jhat
        The predicted probability of release: numbers, one per case.
    imp
        ``NULL`` (``risk``), or the imputed risk: numbers from 0 to 1.
    cells
        The cells of ``jhat``: a whole number from 1. Default ``100``.
    alpha
        The bound's factor of ``rernkr()``: one number from 1. Default ``1``.
    rmax
        ``NULL``, or the most lenient release rate in each bin: ``bins`` numbers from 0
        to 1.
    bins
        The bins of imputed risk: a whole number from 1. Default 100.
    len
        ``NULL``, or the leniency group of each case: labels (``NA`` for none).
    strata
        ``NULL`` (one cell), or the cell of each case within which cases are assigned
        as if at random: labels.
    q
        The number of leniency groups formed in each cell: a whole number from 2.
        Default ``5``.
    minj
        The fewest decision-makers a cell needs for groups: ``NULL`` (``q``) or a whole
        number from 2.
    nq
        The bins of risk of ``spread``: a whole number from 1. Default ``5``.
    w
        ``NULL`` for equal weights, or one non-negative weight per case.
    narm
        ``FALSE`` refuses missing values; ``TRUE`` drops those cases. Default
        ``FALSE``.

    Returns
    -------
    A list of class ``jdgdm``: ``c``, a named vector (``cj``, ``cJ``, ``cG``, ``cd``);
    ``share`` (``incon``, ``order``, ``struct``); ``spread``, a data frame (``bin``,
    ``n``, ``risk`` the mean risk, ``mean``, ``sd``); ``rj``, ``alpha``, ``n``,
    ``ndrop``.

    .. rdoc end

    Notes
    -----
    Four outcome rates at the decision-makers' release rate, each scored as
    by ``rernkr``: :math:`C_j` (the decision-makers), :math:`C_J` (release
    the highest predicted release probability), :math:`C_G` (cells of it
    ordered by mean risk), :math:`C_d` (release by risk). Shares:
    :math:`(C_j - C_J)/(C_j - C_d)`, :math:`(C_J - C_G)/(C_j - C_d)`,
    :math:`(C_G - C_d)/(C_j - C_d)`. Reference: Kleinberg et al. (2018),
    VI.C.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i` with weights :math:`w_i`, :math:`W = \sum_i w_i`, decisions
    :math:`r_i`, outcomes :math:`y_i` (seen when :math:`r_i = 1`), predicted risk
    :math:`m_i` (``risk``), imputed risk :math:`v_i` (``imp``) and :math:`\hat J_i`
    (``jhat``), all three from models fitted on other cases (cross-fitted, say). The
    decision-makers' release rate is :math:`R_j`. For a score :math:`u`, :math:`C[u]`
    is the outcome rate per case heard of the rule that releases by :math:`u` from the
    lowest up to :math:`R_j`, scored as in ``rernkr()`` at the factor ``alpha`` (1:
    selection on observables).

    **Estimator**

    .. math::

       \begin{aligned} C_j &= W^{-1} \textstyle\sum_i w_i r_i y_i, & C_J &= C[-\hat J], \\ C_G &= C[\bar m_{k(i)}], & C_d &= C[m], \end{aligned}

    where :math:`k(i)` is the cell of case :math:`i` among ``cells`` bins of equal
    weight of :math:`\hat J` and :math:`\bar m_k` the weighted mean of :math:`m` in cell
    :math:`k` (Kleinberg et al.'s :math:`E[m(x) \mid \hat J(x)]`): :math:`C_G` keeps the
    predicted decision-maker's grouping of cases and orders the groups by risk. The
    shares are

    .. math::

       \mathrm{incon} = \frac{C_j - C_J}{C_j - C_d}, \quad \mathrm{order} = \frac{C_J - C_G}{C_j - C_d}, \quad \mathrm{struct} = \frac{C_G - C_d}{C_j - C_d},

    which sum to 1: the part of the gap removed by acting consistently, the further
    part removed by ordering the decision-makers' own groups by risk, and the rest,
    which needs a different grouping of cases. Kleinberg et al. report 25.9%, 10.5% and
    63.6%. ``spread`` gives, in ``nq`` bins of equal weight of :math:`m`, the weighted
    mean and standard deviation :math:`\sqrt{\sum w (\hat J - \bar J)^2 / \sum w}` of
    :math:`\hat J` (their Figure A.7).

    **Variance**

    None is computed; ``rernkr()`` gives intervals for each :math:`C` by resampling
    decision-makers. A share is a ratio of differences and is unstable when
    :math:`C_j - C_d` is small.

    **Algorithm**

    Four sorts and the imputation of ``rernkr()``, :math:`O(n \log n)`.

    **Assumptions**

    Those of ``rernkr()``; and :math:`\hat J` only approximates the decision-makers'
    rule, so the decomposition is approximate (as the paper says). The shares are
    descriptive, not causal.

    **Edge cases and conventions**

    Ties in a score are released as a block, in equal proportion. With :math:`C_j = C_d`
    the shares are ``NaN``. Missing values are refused unless ``narm = TRUE``.

    **References**

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    .. rdoc end

    Examples
    --------
    >>> r = jdgdm(y=[1, 0, 0, None, None, None], rel=[True] * 3 + [False] * 3,
    ...           risk=[0.6, 0.1, 0.2, 0.3, 0.4, 0.5], jhat=[0.8, 0.3, 0.6, 0.5, 0.4, 0.7],
    ...           cells=2, bins=1)
    >>> [round(v, 6) for v in r["share"].values()]
    [-0.714286, 1.142857, 0.571429]
    """
    return jcall("jdgdm", y=y, rel=rel, risk=risk, jhat=jhat, imp=imp, cells=cells,
                 alpha=alpha, rmax=rmax, bins=bins, len=len, dm=dm, strata=strata, q=q,
                 minj=minj, nq=nq, w=w, narm=narm)


def prxaud(x: Any, y: Any, grp: Any, drop: Any = None, lrn: Any = "forest", nfold: Any = 5,
           cut: Any = None, ntree: Any = 500, seed: Any = 1, nperm: Any = 0,
           strata: Any = None, narm: Any = False) -> Any:
    r"""Proxy audit: how far the predictors stand in for a protected attribute.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or a data frame of numbers, one row per case;
        column names are used for ``drop``.
    y
        The outcome: 0 or 1, one per case.
    grp
        The protected attribute: labels, exactly two groups.
    drop
        ``NULL`` (each column in turn), or the columns to drop: names or numbers, each
        dropped in turn, or a list of such sets.
    lrn
        The learner: ``"forest"`` (the default) or ``"logit"``.
    nfold
        The folds: a whole number from 2 to ``n``. Default 5.
    cut
        ``NULL`` (the share of ``y`` equal to 1), or the cut: one number.
    ntree
        The trees of the forest: a whole number from 1. Default 500.
    seed
        The seed of the folds, the forest and the permutations: a whole number from 0.
        Default 1.
    nperm
        The permutations of the test of recovery: a whole number from 0 (no test, the
        default).
    strata
        ``NULL``, or the strata within which ``grp`` is permuted (precinct, say):
        labels.
    narm
        ``FALSE`` refuses missing values; ``TRUE`` drops those cases. Default
        ``FALSE``.

    Returns
    -------
    A list of class ``prxaud``: ``auc``, the recovery of ``grp``; ``pperm``, its
    permutation p-value (``NA`` without ``nperm``); ``nperm``; ``tab``, a data frame
    with a row for the full model (``drop`` ``""``) and one per set dropped (``drop``
    the names joined by ``+``, ``brier``, ``auc``, ``gflag``, ``gfpr``, ``gfnr``,
    ``dbrier``, ``dauc``, ``dflag``, ``dfpr``, ``dfnr``); ``cut``, ``lrn``, ``nfold``,
    ``seed``, ``n``, ``ndrop``.

    .. rdoc end

    Notes
    -----
    Cross-fitted on folds dealt from ``cunif(n, seed)``: (a) the AUC of the
    model of ``grp`` on ``x``, with a permutation p-value (``nperm``;
    labels permuted within strata, the model refitted: Ojala and Garriga
    2010, test 1); (b) for the full model and each set of columns dropped,
    the Brier score :math:`n^{-1}\sum(\hat p_i - y_i)^2`, the AUC and the
    gaps between groups in the flagged share, false positive and false
    negative rates at ``cut``, with their changes. A matrix ``x`` has
    columns named x1, x2, ... outside R; give a mapping of columns to
    name them.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` with predictors :math:`x_i \in \mathbb{R}^p`, an outcome
    :math:`y_i \in \{0, 1\}` and a group :math:`a_i \in \{0, 1\}` (``grp``: the second label
    in sorted order is 1). The cases are cut into :math:`K` folds (``nfold``) of sizes
    differing by at most one; :math:`\hat f^{(-k)}` is the learner fitted without fold
    :math:`k`, and :math:`\hat p_i = \hat f^{(-k(i))}(x_i)` the out-of-fold prediction.
    Learners: ``"logit"``, the logistic regression of ``lgtreg()`` (with an intercept),
    :math:`\hat p = 1 / (1 + e^{-x^\top \hat\beta})`; ``"forest"``, the regression forest of
    ``rfor()`` on the 0/1 outcome with ``ntree`` trees and its other defaults, seed
    ``seed``.

    **Quantities**

    (a) ``auc``: :math:`\mathrm{AUC}(\hat q, a)` with :math:`\hat q` the out-of-fold
    prediction of :math:`a` from all of :math:`x`; 0.5 is no recovery, 1 perfect. (b)
    For the full model and each set :math:`S` dropped, from :math:`\hat p` fitted on the
    other columns:

    .. math::

       \mathrm{brier} = \frac1n \sum_i (\hat p_i - y_i)^2, \qquad \mathrm{auc} = \frac{\sum_{y_i = 1} \mathrm{rk}_i - n_1 (n_1 + 1) / 2}{n_1 n_0},

    with :math:`\mathrm{rk}` the midranks of :math:`\hat p` (ties count one half), and
    at the cut :math:`t` (``cut``; by default the share of :math:`y = 1`), with
    :math:`f_i = 1(\hat p_i \ge t)`, the gaps group 1 less group 0 in the flagged share, the
    false positive rate :math:`P(f = 1 \mid y = 0)` and the false negative rate
    :math:`P(f = 0 \mid y = 1)` (``gflag``, ``gfpr``, ``gfnr``; the measures of ``fair()``
    and ``fairdf()``); the ``d`` columns are each row less the full model's.

    **Test of recovery**

    The null hypothesis is that :math:`x` and :math:`a` are independent (within strata,
    with ``strata``). The statistic is the cross-fitted ``auc`` of (a). With ``nperm``
    above 0, the labels :math:`a` are permuted at random among the cases of each
    stratum ``nperm`` times, the model of :math:`a` on :math:`x` refitted on the same
    folds, and

    .. math::

       p = \frac{1 + \#\{b : \mathrm{AUC}^{(b)} \ge \mathrm{AUC}\}}{1 + \mathrm{nperm}}

    (Ojala and Garriga's test 1; ties within :math:`10^{-9}`), one-sided and exact in
    size as a randomisation test. Replicate :math:`b` draws ``cunif(n, s_b)``,
    :math:`s_b` from ``cunif(nperm, seed)`` as in ``jdgbal()``, and gives the labels of
    each stratum, in row order, to its cases in ascending order of their uniforms. Only
    two groups and the AUC are handled (no multiclass accuracy). Cost: ``nperm`` times
    :math:`K` fits.

    **Variance and algorithm**

    No standard errors: a change smaller than the fold-to-fold noise (try another
    ``seed``) is not a finding. The folds come from ``cunif(n, seed)``: the cases in
    ascending order of their uniforms are dealt to folds 1, 2, ..., K, 1, 2, ... in
    turn, so the command line and Python use the same folds. Cost:
    :math:`K (2 + \#\mathrm{sets})` fits.

    **Assumptions**

    Cross-fitting estimates the accuracy of the learner trained on :math:`(K - 1) / K` of
    the data. A low ``auc`` in (a) means these predictors, with this learner, do not
    recover the attribute well; it does not mean another learner could not.

    **Edge cases**

    Columns that are linear combinations of others (with the intercept) are refused for
    ``"logit"``, naming the column; a fold whose logistic fit does not converge
    (separated outcomes) is refused, naming the model and the fold (``"forest"`` has no
    such failure). Missing values are refused unless ``narm = TRUE``. No case weights.

    **References**

    Berk, R. A. and Hyatt, J. (2015). Machine learning forecasts of risk to inform
    sentencing decisions. *Federal Sentencing Reporter*, 27(4), 222-228.
    `https://doi.org/10.1525/fsr.2015.27.4.222
    <https://doi.org/10.1525/fsr.2015.27.4.222>`__

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    Ojala, M. and Garriga, G. C. (2010). Permutation tests for studying classifier
    performance. *Journal of Machine Learning Research*, 11, 1833-1863.

    Datta, A., Tschantz, M. C. and Datta, A. (2015). Automated experiments on ad
    privacy settings. *Proceedings on Privacy Enhancing Technologies*, 2015(1), 92-112.
    `https://doi.org/10.1515/popets-2015-0007
    <https://doi.org/10.1515/popets-2015-0007>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    """
    return jcall("prxaud", x=x, y=y, grp=grp, drop=drop, lrn=lrn, nfold=nfold, cut=cut,
                 ntree=ntree, seed=seed, nperm=nperm, strata=strata, narm=narm)
