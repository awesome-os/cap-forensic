# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Fairness and causal audits of decisions: Gelbach decomposition, natural
and controlled direct and indirect effects, counterfactual fairness, the
search for a less discriminatory alternative, the predictive-policing
feedback loop, recourse, Roemer's equality of opportunity, Feldman's
repair and the Ladder leaderboard, through clab_jrun() (cli/jfml.inc):
the functions of R of the same names, as in ``_j``.

Outside R: labels are sorted numerically when all are numbers and byte by
byte otherwise; a list of label vectors (intersections) is not taken;
``nboot`` above 0 is refused (the bootstraps draw from R's generator);
``fbloop`` draws from the package's own xorshift64* stream and needs
``seed``; ``cfair`` takes the score as coefficients only."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def gelbd(y: Any, grp: Any, x: Any, keep: Any = None, blocks: Any = None, base: Any = None,
          w: Any = None, clus: Any = None, level: Any = 0.95, nboot: Any = 0, seed: Any = None,
          narm: Any = False) -> Any:
    r"""Gelbach decomposition of a group coefficient.

    The arguments and the result are those of R's ``gelbd()``: see its help
    page.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcomes: numbers, one per case.
    grp
        The group of each case: labels (text, numbers or a factor), or a list of such
        vectors (their intersections).
    x
        The covariates whose contribution is split: a numeric vector, a matrix or a
        data frame (factor and text columns become indicators of every level but the
        first), one row per case.
    keep
        ``NULL``, or covariates in both fits: in the forms of ``x``.
    blocks
        ``NULL`` (each column of ``x`` its own block), or a named list of character
        vectors of column names of ``x``, every column in exactly one block.
    base
        The base group: ``NULL`` for the first, its label, or its position.
    w
        ``NULL`` (every weight 1), or weights of the least squares fits: numbers from
        0.
    clus
        ``NULL``, or cluster labels for the cluster-robust variance and the cluster
        bootstrap.
    level
        The confidence level of the intervals, between 0 and 1. Default ``0.95``.
    nboot
        0 for the delta-method standard errors, or the number of bootstrap replicates.
        Default ``0``.
    seed
        ``NULL`` to use R's generator as it stands, or one whole number for the
        bootstrap (the caller's stream is restored).
    narm
        ``TRUE`` to drop cases with a missing value in any input. Default ``FALSE``.

    Returns
    -------
    An object of class ``gelbd``, a list: ``gap``, one row per non-base group:
    ``group``, ``base`` and ``basese`` (the base fit's coefficient and se), ``full``
    and ``fullse``, ``diff`` (base minus full) with ``se``, ``lo``, ``hi``, ``p``;
    ``parts``, one row per group and block: ``group``, ``block``, ``delta``, ``se``,
    ``lo``, ``hi``, ``p``, ``share``; ``aux``, the matrix :math:`\hat\Gamma` (groups by
    columns of ``x``); ``coef``, :math:`\hat\gamma`; ``n``, ``ndrop``, ``base`` (its
    label), ``vce`` (``"hc1"``, ``"cluster"`` or ``"boot"``), ``nboot`` and ``nfail``.

    .. rdoc end

    Notes
    -----
    Setting. Cases :math:`i = 1, \dots, n`, outcome :math:`y_i`, weights
    :math:`w_i`; :math:`D` the indicators of the non-base groups,
    :math:`X_1` the constant and ``keep``, :math:`X_2` the columns of ``x``
    (text columns as indicators), each in one block :math:`k`.

    Estimator. Weighted least squares of :math:`y` on :math:`[D, X_1]`
    (:math:`\hat\beta^b`) and on :math:`[D, X_1, X_2]` (:math:`\hat\beta^f`,
    :math:`\hat\gamma`), and of each column :math:`X_{2j}` on :math:`[D, X_1]`
    (:math:`\hat\Gamma_{\cdot j}`). Exactly,
    :math:`\hat\beta^b - \hat\beta^f = \sum_k \hat\delta_k`,
    :math:`\hat\delta_k = \sum_{j \in k} \hat\Gamma_{\cdot j}\hat\gamma_j`.

    Variance. Delta method on the stacked influence rows
    :math:`\psi_i = (X'WX)^{-1} x_i w_i e_i` of the full fit and
    :math:`[(Z'WZ)^{-1} z_i w_i]_D u_{ij}` of the auxiliary fits:
    :math:`\psi^{\delta_k}_i = \sum_{j \in k}(\psi^{\Gamma_j}_i\hat\gamma_j +
    \hat\Gamma_{\cdot j}\psi^{\gamma_j}_i)`, variance :math:`c\sum_i\psi_i^2`
    with :math:`c = n/(n-q)` (HC1) or, summed within clusters,
    :math:`G/(G-1)\,(n-1)/(n-q)`. Normal intervals and two-sided p-values.

    Assumptions. The identity is algebra; a part is the contribution of a
    block to the omitted-variable bias, not a causal effect. Linear outcome
    model only (the identity fails for logit). Collinear columns are refused
    by name.

    References. Gelbach, J. B. (2016), Journal of Labor Economics 34(2),
    509-543. Barocas, Hardt and Narayanan (2023), Fairness and Machine
    Learning, MIT Press.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` with outcome :math:`y_i`, group :math:`g_i` among
    :math:`K` groups (the levels of ``grp``), weights :math:`w_i \ge 0` (``w``, 1 by
    default). :math:`D` is the :math:`n \times (K - 1)` matrix of indicators of the groups
    other than the base group ``base``; :math:`X_1` holds the constant and the columns
    of ``keep`` (always included); :math:`X_2` (:math:`n \times p`) the columns of ``x``,
    a factor or text column expanded into indicators of every level but its first, each
    column in one block :math:`k = 1, \dots, B` (``blocks``; by default each input column
    is its own block). :math:`Z = [D, X_1]` and :math:`X = [Z, X_2]`. All fits are weighted
    least squares with weights :math:`w_i`; the regressors are fixed, the outcomes
    random.

    **Estimator**

    The base and full fits

    .. math::

       y = D\beta^{b} + X_1 a + e^{b}, \qquad y = D\beta^{f} + X_1 c + X_2\gamma + e

    and the auxiliary fits of each column of :math:`X_2` on :math:`Z`,
    :math:`X_{2j} = D\Gamma_{\cdot j} + X_1 h_j + u_j`, give the omitted-variable identity,
    exact in every sample:

    .. math::

       \hat\beta^{b} - \hat\beta^{f} = \hat\Gamma\hat\gamma = \sum_{k=1}^{B} \hat\delta_k, \qquad \hat\delta_k = \sum_{j \in k} \hat\Gamma_{\cdot j}\,\hat\gamma_j .

    It holds because the full-fit residual is orthogonal (in the weighted inner
    product) to every column of :math:`X`. :math:`\hat\delta_k` (one value per non-base
    group) is the part of the change in the group coefficients that block :math:`k`
    accounts for; ``share`` is :math:`\hat\delta_k / (\hat\beta^b - \hat\beta^f)`. Adding
    the blocks one after another instead gives parts that depend on the order; this
    split does not.

    **Variance**

    With :math:`A = (X'WX)^{-1}` and :math:`A_Z = (Z'WZ)^{-1}`, the influence rows of the
    full fit are :math:`\psi_i = A x_i w_i e_i` and those of the auxiliary coefficients
    :math:`\psi^{\Gamma_j}_i = [A_Z z_i w_i]_D\,u_{ij}`. By the delta method on the
    bilinear form,

    .. math::

       \psi^{\delta_k}_i = \sum_{j \in k} \big(\psi^{\Gamma_j}_i \hat\gamma_j + \hat\Gamma_{\cdot j}\,\psi^{\gamma_j}_i\big), \qquad \widehat{\mathrm{Var}}(\hat\delta_k) = c \sum_i \big(\psi^{\delta_k}_i\big)^2,

    which takes the covariance of :math:`\hat\Gamma` and :math:`\hat\gamma` (estimated
    on the same cases) into account and leaves out the product of two influence terms
    (of smaller order). The change ``diff`` takes the sum over blocks of these rows (it
    equals the difference of the base and full rows of the group coefficient), the base
    and full coefficients their own rows. :math:`c = n / (n - q)` (HC1, :math:`q` the
    coefficients of the full fit); with clusters ``clus``, the rows are first summed
    within each of the :math:`G` clusters and :math:`c = G/(G-1) \cdot (n-1)/(n-q)`, the
    factor Stata's ``vce(cluster)`` uses. Intervals are
    :math:`\hat\theta \pm z_{(1+\mathrm{level})/2}\,\mathrm{se}`; ``p`` is the two-sided
    normal p-value of :math:`\hat\theta / \mathrm{se}` for the hypothesis that the part
    is 0 (asymptotic). With ``nboot`` :math:`> 0` the standard errors are those of
    ``nboot`` pairs bootstrap replicates (cases, or whole clusters, drawn with
    replacement) and the intervals their percentile intervals; ``p`` then uses the
    bootstrap standard error.

    **Algorithm**

    Each fit is a QR decomposition (tolerance :math:`10^{-9}`) of :math:`W^{1/2}X`:
    :math:`O(n q^2)`. A column that is a linear combination of the others is refused by
    name. A bootstrap replicate in which that happens (a group drawn empty, say) is
    dropped and counted in ``nfail``.

    **Assumptions and what is not done**

    The identity is algebra and holds whatever the truth; the parts are interpretable
    as the contribution of each block to the omitted-variable bias of :math:`\beta^b`
    only when the full model is the one of interest. A part is not a causal effect of
    the block, and a group coefficient that survives the controls is not by itself
    discrimination (included-variable bias: a control can carry earlier unequal
    treatment). The outcome model is linear: a 0/1 outcome is fitted as a linear
    probability model, because the identity fails for logit and probit (their
    coefficients are not collapsible). The variance formula is derived here by the
    delta method on the joint influence functions; that it reproduces each detail of
    Gelbach's (2016) section 3 was not checked against the article.

    **Edge cases**

    Missing or non-finite values in any input: refused unless ``narm = TRUE``, which
    drops those cases (``ndrop``). A column whose group means are equal (given
    ``keep``) has :math:`\hat\Gamma = 0` and adds nothing to its block's part; a column
    constant within every group is a combination of the group indicators and is refused
    as collinear. Groups are sorted as ``fair()`` sorts them (a factor's levels,
    otherwise sorted values); a list of label vectors gives their intersections.

    **Relation to other functions**

    ``oaxbd()`` decomposes a gap in mean outcome between two groups by group means of
    the covariates; ``gelbd()`` decomposes the change in a conditional group
    coefficient. With one block the part equals the change in the coefficient, as
    ``lm()`` with and without the block gives it.

    **References**

    Gelbach, J. B. (2016). When do covariates matter? And which ones, and how much?
    *Journal of Labor Economics*, 34(2), 509-543. `https://doi.org/10.1086/683668
    <https://doi.org/10.1086/683668>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = gelbd(y=[1, 0, 1, 1, 0, 1, 1, 1, 0, 1], grp=[0, 0, 0, 0, 0, 1, 1, 1, 1, 1],
    ... x={"x1": [0, 0, 1, 1, 0, 1, 2, 2, 1, 2], "x2": [1, 0, 0, 1, 0, 0, 1, 1, 0, 1]})
    >>> list(r)
    ['gap', 'parts', 'aux', 'coef', 'n', 'ndrop', 'base', 'vce', 'nboot', 'nfail']
    """
    return jcall("gelbd", y=y, grp=grp, x=x, keep=keep, blocks=blocks, base=base, w=w,
                 clus=clus, level=level, nboot=nboot, seed=seed, narm=narm)


def medpth(y: Any, a: Any, m: Any, x: Any = None, n: Any = None, ref: Any = None,
           mval: Any = None, est: Any = "plug", w: Any = None, level: Any = 0.95, nboot: Any = 0,
           seed: Any = None, narm: Any = False) -> Any:
    r"""Controlled and natural direct and indirect effects of a group.

    The arguments and the result are those of R's ``medpth()``: see its help
    page.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcomes: numbers, one per case; with ``n``, counts of 1s.
    a
        The group of each case: labels, or a list of label vectors.
    m
        The mediator: labels for ``"plug"`` (numbers are taken as labels), numbers for
        ``"reg"``.
    x
        ``NULL``, or pre-group covariates: labels (or a list of them) for ``"plug"``, a
        numeric vector, matrix or data frame for ``"reg"``.
    n
        ``NULL``, or for ``"plug"`` the people of each row, ``y`` then counting the
        outcomes equal to 1 (from 0 to ``n``).
    ref
        The reference group: ``NULL`` for the first, a label or a position.
    mval
        ``NULL`` or mediator values for the controlled direct effects: by default every
        level for ``"plug"``, none for ``"reg"``.
    est
        ``"plug"`` (mediation formula on cells, the default) or ``"reg"`` (linear
        regressions).
    w
        ``NULL``, or frequency weights: numbers from 0.
    level
        The confidence level, between 0 and 1. Default 0.95.
    nboot
        0 (the default) for the delta method, or the bootstrap replicates.
    seed
        ``NULL`` to use R's generator as it stands, or one whole number (the caller's
        stream is restored).
    narm
        ``TRUE`` to drop cases with a missing value.

    Returns
    -------
    An object of class ``medpth``, a list: ``eff``, one row per non-reference group and
    effect (``te``, ``nde0``, ``nie1``, ``nde1``, ``nie0``, ``int``, then ``cde`` at
    each of ``mval``): ``group``, ``effect``, ``mval``, ``est``, ``se``, ``lo``,
    ``hi``, ``p``, ``pm``; ``cells`` for ``"plug"`` (``a``, ``m``, ``x``, ``w`` the
    people, ``mean`` of ``y``, ``share`` of the mediator level within group and
    covariate cell) or the two fits' coefficients ``coef`` for ``"reg"``; ``assum``,
    the assumptions in words; ``ref``, ``est``, ``n`` (people), ``ndrop``, ``nboot``,
    ``nfail``.

    .. rdoc end

    Notes
    -----
    Setting. :math:`\Psi(a, a^*) = E[Y(a, M(a^*))]`; for a group :math:`a_1`
    against the reference :math:`a_0`: ``te`` :math:`=\Psi(a_1,a_1)-\Psi(a_0,a_0)`,
    ``nde0`` :math:`=\Psi(a_1,a_0)-\Psi(a_0,a_0)`, ``nie1``
    :math:`=\Psi(a_1,a_1)-\Psi(a_1,a_0)`, ``nde1``
    :math:`=\Psi(a_1,a_1)-\Psi(a_0,a_1)`, ``nie0``
    :math:`=\Psi(a_0,a_1)-\Psi(a_0,a_0)`, ``int`` = ``nde1`` - ``nde0``,
    ``cde`` :math:`(m) = E[Y(a_1,m)-Y(a_0,m)]`. ``nde0`` and ``nie0`` are the
    natural direct and indirect effects of Barocas, Hardt and Narayanan
    (2023, ch. 5): 0.0759 and -0.1337 on their Berkeley table.

    Estimator. ``"plug"``: the mediation formula
    :math:`\hat\Psi(a,a^*)=\sum_c\hat P(c)\sum_m\hat\mu(a,m,c)\hat p(m\mid a^*,c)`
    on weighted cells (``n``: ``y`` counts of 1s among ``n``). ``"reg"``:
    :math:`E[Y\mid a,m,c]=\theta_0+\theta_1'd+\theta_2m+\theta_3'dm+\theta_4'c`,
    :math:`E[M\mid a,c]=\beta_0+\beta_1'd+\beta_2'c`;
    ``nde0`` :math:`=\theta_{1g}+\theta_{3g}b`, ``nie1``
    :math:`=\beta_{1g}(\theta_2+\theta_{3g})`, ``nie0`` :math:`=\beta_{1g}\theta_2`,
    :math:`b=\beta_0+\beta_2'\bar c` (VanderWeele 2015).

    Variance. Delta method: the efficient influence function of the
    mediation functional (Tchetgen Tchetgen and Shpitser 2012) with
    :math:`\widehat{\mathrm{Var}} = \sum_i w_i\hat\phi_i^2/N^2`, or the stacked
    HC0 influence rows of the two fits and of :math:`\bar c`. Normal
    intervals, two-sided p-values.

    Assumptions. No unmeasured confounding of group-outcome, mediator-outcome
    and group-mediator given ``x``; no mediator-outcome confounder affected by
    the group (natural effects); positivity. Empty cells give NA with a
    warning. ``clrsmp`` gives Kitagawa's split, which is neither natural
    split.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` with outcome :math:`y_i`, group :math:`A_i` (``a``),
    mediator :math:`M_i` (``m``) and pre-group covariates :math:`C_i` (``x``), each
    case standing for :math:`w_i` people (``w``: frequency weights, 1 by default;
    :math:`N = \sum_i w_i`). :math:`a_0` is the reference group ``ref``, :math:`a_1` each
    other group in turn. :math:`Y(a, m)` is the outcome under group :math:`a` and
    mediator :math:`m`, :math:`M(a)` the mediator under group :math:`a`, and

    .. math::

       \Psi(a, a^*) = E\big[Y(a, M(a^*))\big].

    The estimands, for the contrast :math:`a_1` against :math:`a_0`:

    .. math::

       \begin{aligned} \mathrm{te} &= \Psi(a_1, a_1) - \Psi(a_0, a_0), \\ \mathrm{nde0} &= \Psi(a_1, a_0) - \Psi(a_0, a_0), & \mathrm{nie1} &= \Psi(a_1, a_1) - \Psi(a_1, a_0), \\ \mathrm{nde1} &= \Psi(a_1, a_1) - \Psi(a_0, a_1), & \mathrm{nie0} &= \Psi(a_0, a_1) - \Psi(a_0, a_0), \\ \mathrm{int} &= \mathrm{nde1} - \mathrm{nde0} = \mathrm{nie1} - \mathrm{nie0}, & \mathrm{cde}(m) &= E[Y(a_1, m) - Y(a_0, m)], \end{aligned}

    so that :math:`\mathrm{te} = \mathrm{nde0} + \mathrm{nie1} = \mathrm{nde1} + \mathrm{nie0}`
    exactly. ``nde0`` and ``nie0`` are the pure natural direct and indirect effects,
    the "natural direct effect" :math:`E[Y_{X:=1, Z:=Z_{X:=0}} - Y_{X:=0, Z:=Z_{X:=0}}]`
    and "natural indirect effect" :math:`E[Y_{X:=0, Z:=Z_{X:=1}} - Y_{X:=0, Z:=Z_{X:=0}}]`
    of Barocas, Hardt and Narayanan (2023, ch. 5); these two do not add up to ``te``
    unless ``int`` is 0. ``nie1`` is the total indirect effect, the one that completes
    ``nde0`` to ``te``. ``pm`` is each row over ``te`` (the share mediated, for
    ``nie1`` and ``nie0``).

    **Estimator est = "plug"**

    Discrete :math:`M` and :math:`C`: with cell means :math:`\hat\mu(a, m, c)` of
    :math:`y`, mediator shares :math:`\hat p(m \mid a, c)`, group shares
    :math:`\hat P(a \mid c)` and covariate shares :math:`\hat P(c)`, all weighted by
    :math:`w`, the mediation formula (Pearl 2001)

    .. math::

       \begin{aligned} \hat\Psi(a, a^*) &= \sum_c \hat P(c) \sum_m \hat\mu(a, m, c)\, \hat p(m \mid a^*, c), \\ \widehat{\mathrm{cde}}(m) &= \sum_c \hat P(c) \big(\hat\mu(a_1, m, c) - \hat\mu(a_0, m, c)\big). \end{aligned}

    With ``n``, ``y`` is the count of outcomes equal to 1 among ``n`` people of the row
    (a cell table): the row becomes two rows of outcome 1 and 0 with weights :math:`w y`
    and :math:`w (n - y)`.

    **Estimator est = "reg"**

    Numeric :math:`M` (and numeric or factor columns :math:`C`): weighted least squares
    fits of

    .. math::

       \begin{aligned} E[Y \mid a, m, c] &= \theta_0 + \theta_1' d + \theta_2 m + \theta_3' d\, m + \theta_4' c, \\ E[M \mid a, c] &= \beta_0 + \beta_1' d + \beta_2' c, \end{aligned}

    :math:`d` the indicators of the non-reference groups. For group :math:`g` with
    :math:`\bar c` the weighted mean of :math:`C` and :math:`b = \beta_0 + \beta_2'\bar c`
    (VanderWeele 2015, ch. 2, averaged over :math:`C` at its mean because the formulas
    are linear in :math:`c`):

    .. math::

       \begin{aligned} \mathrm{nde0} &= \theta_{1g} + \theta_{3g} b, & \mathrm{nie1} &= \beta_{1g} (\theta_2 + \theta_{3g}), \\ \mathrm{nde1} &= \theta_{1g} + \theta_{3g} (b + \beta_{1g}), & \mathrm{nie0} &= \beta_{1g} \theta_2, \\ \mathrm{int} &= \theta_{3g} \beta_{1g}, & \mathrm{cde}(m) &= \theta_{1g} + \theta_{3g} m . \end{aligned}

    Only the mean of :math:`M` given :math:`a, c` enters, so a 0/1 mediator fitted as a
    linear probability model is allowed; the outcome is on the difference scale (a 0/1
    outcome as a linear probability model). The logistic forms of VanderWeele (2015)
    and weighting estimators are not implemented.

    **Variance and tests**

    Delta method on influence functions. For ``"plug"``, the plug-in is the
    nonparametric maximum likelihood estimate and its influence function is the
    efficient one (Tchetgen Tchetgen and Shpitser 2012):

    .. math::

       \begin{aligned} \phi_i(a, a^*) ={}& \frac{1\{A_i = a\}\, p(M_i \mid a^*, C_i)}{P(a \mid C_i)\, p(M_i \mid a, C_i)} \big(y_i - \mu(a, M_i, C_i)\big) \\ &+ \frac{1\{A_i = a^*\}}{P(a^* \mid C_i)} \big(\mu(a, M_i, C_i) - \eta(C_i)\big) + \eta(C_i) - \Psi(a, a^*), \end{aligned}

    :math:`\eta(c) = \sum_m \mu(a, m, c) p(m \mid a^*, c)`; an effect's function is the
    difference of those of its two terms (for ``cde(m)``:
    :math:`1\{A_i = a_1, M_i = m\}/(P(a_1, m \mid C_i))(y_i - \mu(a_1, m, C_i))` minus the same at
    :math:`a_0`, plus :math:`\mu(a_1, m, C_i) - \mu(a_0, m, C_i) - \mathrm{cde}(m)`), and
    :math:`\widehat{\mathrm{Var}} = \sum_i w_i \hat\phi_i^2 / N^2`. For ``"reg"``, the
    influence rows of the two fits, :math:`(X'WX)^{-1} x_i w_i e_i`, and of :math:`\bar c`,
    :math:`w_i (c_i - \bar c) / N`, are stacked and multiplied by the gradient of each effect
    (HC0: no small-sample factor; the two fits' covariance is kept). Intervals
    :math:`\hat\theta \pm z_{(1+\mathrm{level})/2}\,\mathrm{se}`; ``p`` is the two-sided
    normal p-value for the hypothesis that the effect is 0 (asymptotic). With ``nboot``
    :math:`> 0`: for ``"plug"`` each replicate draws :math:`N` people with replacement
    (multinomial weights; whole weights needed), for ``"reg"`` cases with replacement;
    standard errors are the replicates' standard deviation and intervals their
    percentile intervals.

    **Algorithm**

    Closed form: cell sums (:math:`O(n)`) or two QR fits (:math:`O(n q^2)`).

    **Assumptions**

    The effects are causal only under: (1) no unmeasured confounding of group and
    outcome given :math:`C`; (2) of mediator and outcome given group and :math:`C`; (3)
    of group and mediator given :math:`C`; (4) no confounder of mediator and outcome
    that the group itself affects (the cross-world assumption the natural effects need;
    the controlled effect does not). The book's example: a state of residence that
    drives both the department applied to and admission breaks (2), and conditioning on
    the department then opens a path through it. Group membership is not an
    intervention; read the effects as a decomposition of a disparity (Jackson and
    VanderWeele 2018). Positivity: every mediator value given under :math:`a^*` must
    occur under :math:`a` in each covariate cell. For a confounder the data do not
    hold, see ``evlx()`` for a sensitivity bound; none is applied here.

    **Edge cases**

    A cell needed by an estimand that holds no one (an empty :math:`(a, m, c)`) makes
    that row ``NA``, with a warning naming the cells. Missing values: refused unless
    ``narm = TRUE``, which drops the cases (``ndrop``). Groups and mediator levels are
    sorted as ``fair()`` sorts groups; ``a`` and ``x`` may be lists of label vectors
    (their intersections).

    **Relation to other functions**

    ``clrsmp()`` splits a change of aggregate rate by Kitagawa's (1955) midpoint
    weights: its rate effect weighs the within-cell differences by the mean of the two
    groups' mediator shares and its mix effect the shift of shares by the mean of the
    two groups' cell rates. That split is a symmetric average of the two natural
    splits, not either of them. On the Berkeley admissions of 1973 (the book's Table
    5.1, women against men, departments as :math:`M`) ``te`` is -0.1332, ``nde0``
    0.0759 and ``nie0`` -0.1337 (the book's natural direct and indirect effects),
    ``nie1`` -0.2091 and ``nde1`` 0.0005; ``clrsmp()`` gives a rate effect of 0.0382
    and a mix effect of -0.1714. With one level of :math:`C` and the reference group's
    mediator shares, ``nde0`` is direct standardisation (``dastd()``).

    **References**

    Pearl, J. (2001). Direct and indirect effects. *Proceedings of the 17th Conference
    on Uncertainty in Artificial Intelligence*, 411-420.

    VanderWeele, T. J. (2015). *Explanation in Causal Inference: Methods for Mediation
    and Interaction*. New York: Oxford University Press.

    Tchetgen Tchetgen, E. J. and Shpitser, I. (2012). Semiparametric theory for causal
    mediation analysis: efficiency bounds, multiple robustness and sensitivity
    analysis. *Annals of Statistics*, 40(3), 1816-1845.
    `https://doi.org/10.1214/12-AOS990 <https://doi.org/10.1214/12-AOS990>`__

    Jackson, J. W. and VanderWeele, T. J. (2018). Decomposition analysis to identify
    intervention targets for reducing disparities. *Epidemiology*, 29(6), 825-835.
    `https://doi.org/10.1097/ede.0000000000000901
    <https://doi.org/10.1097/ede.0000000000000901>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = medpth(y=[1, 0, 1, 1, 0, 1, 1, 0], a=[0, 0, 0, 0, 1, 1, 1, 1],
    ... m=["u", "v", "u", "v", "u", "v", "u", "v"])
    >>> list(r)[:2]
    ['eff', 'assum']
    """
    return jcall("medpth", y=y, a=a, m=m, x=x, n=n, ref=ref, mval=mval, est=est, w=w,
                 level=level, nboot=nboot, seed=seed, narm=narm)


def cfair(data: Any, dag: Any, a: Any, f: Any, to: Any = None, paths: Any = None,
          link: Any = "identity", tol: Any = 0.01, nboot: Any = 0, seed: Any = None,
          level: Any = 0.95, narm: Any = False) -> Any:
    r"""Counterfactual fairness of a score under a linear causal model.

    The arguments and the result are those of R's ``cfair()``: see its help
    page; ``f`` is a dict of coefficients (``"(const)"`` the constant).


    .. rdoc begin

    Parameters
    ----------
    data
        A data frame with the group, the modelled variables and their parents.
    dag
        The model: a named list, one element per modelled variable (numeric column),
        giving the names of its parents (columns of ``data``, ``a`` among them where
        the group is a parent).
    a
        The name of the group column (labels).
    f
        The score: a function taking a data frame like ``data`` and returning one
        number per row, or a named numeric vector of coefficients of numeric columns
        (``"(const)"`` the constant).
    to
        ``NULL`` (for two groups, each row moves to the other) or the target level.
    paths
        ``NULL`` (every path), or the names (modelled variables and possibly ``a``)
        whose paths carry the change.
    link
        For coefficients ``f``: ``"identity"`` (the default) or ``"logit"``.
    tol
        The size of a difference counted in ``share``. Default ``0.01``.
    nboot
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    seed
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    level
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    narm
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.

    Returns
    -------
    An object of class ``cfair``, a list: ``rows``, one row per input row: ``group``,
    ``to``, ``fact`` and ``cf`` (the scores), ``diff`` (``NA`` for rows already at
    ``to``); ``sum``, a data frame: ``group`` (``"all"`` first), ``n``, ``mean``,
    ``meanabs``, ``maxabs``, ``share``; ``boot`` (with ``nboot``): ``stat``, ``est``,
    ``se``, ``lo``, ``hi``; ``coef``, a list of each modelled variable's coefficients;
    ``cfdata``, the counterfactual data; ``order``, the topological order; ``ndrop``.

    .. rdoc end

    Notes
    -----
    Model. :math:`V_j = \alpha_j + \sum_{k\in\mathrm{pa}(j)}\beta_{jk}\mathrm{pa}_k + U_j`,
    acyclic, the group :math:`A` a root entering through indicators,
    additive noise, coefficients by least squares.

    Estimand. Abduction, action, prediction:
    :math:`V_{ij}(a') = V_{ij} + \sum_k\hat\beta_{jk}(\mathrm{pa}_{ik}(a')-\mathrm{pa}_{ik})`
    in topological order; :math:`\Delta_i = f(V_i,a_i) - f(V_i(a'),a')` with
    :math:`f = c_0 + \sum c_v v` or its logistic transform. With ``paths``,
    variables outside it keep their factual values (path-specific
    counterfactual, Chiappa 2019). Summaries: mean, mean absolute, largest
    absolute difference and the share above ``tol``.

    Assumptions. Graph, linearity and additive noise are assumed, not
    tested; two-valued modelled variables are refused.

    References. Kusner, Loftus, Russell and Silva (2017), NeurIPS 30,
    4069-4079. Chiappa (2019), AAAI 33, 7801-7808.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Rows :math:`i = 1, \dots, n` of ``data``; :math:`A` the group (column ``a``,
    :math:`K \ge 2` levels, the first the reference of its indicators :math:`d(A)`);
    :math:`V_1, \dots, V_J` the modelled variables (the names of ``dag``), each numeric,
    with parents :math:`\mathrm{pa}(j)` among :math:`A`, the other modelled variables
    and observed root columns. The structural causal model is

    .. math::

       V_j = \alpha_j + \sum_{k \in \mathrm{pa}(j)} \beta_{jk}\, \mathrm{pa}_k + U_j, \qquad j = 1, \dots, J,

    with :math:`A` entering through :math:`d(A)`, the graph acyclic, :math:`A` without
    parents (a root), the root columns fixed and the :math:`U_j` additive. The score is
    :math:`\hat Y = f(V, A)`: an R function of the data frame, or coefficients :math:`c`
    (named by columns, ``"(const)"`` the constant) with :math:`f = c_0 + \sum_v c_v v`
    (``link = "identity"``) or its logistic transform (``"logit"``).

    **Estimand**

    For row :math:`i` and target level :math:`a'` (``to``; for two levels the other
    one), the counterfactual :math:`V_i(a')` by abduction, action and prediction (Pearl
    2009, sec. 7.1): :math:`\hat U_{ij} = V_{ij} - \hat V_{ij}`, then in topological order

    .. math::

       V_{ij}(a') = V_{ij} + \sum_{k \in \mathrm{pa}(j)} \hat\beta_{jk} \big(\mathrm{pa}_{ik}(a') - \mathrm{pa}_{ik}\big),

    the parent :math:`A` moving from :math:`d(a_i)` to :math:`d(a')`. The row's
    difference is :math:`\Delta_i = f(V_i, a_i) - f(V_i(a'), a')`; the score is
    counterfactually fair at row :math:`i` when :math:`\Delta_i = 0`. Summaries over the
    rows not already at :math:`a'`, overall and by group: ``mean`` of :math:`\Delta_i`
    (the counterfactual parity gap), ``meanabs``, ``maxabs``, and ``share`` with
    :math:`|\Delta_i| >` ``tol``. With ``paths``, a modelled variable outside ``paths``
    keeps its factual value (it is not recomputed), and :math:`A` reaches :math:`f`
    directly only when ``a`` is in ``paths``: the change then travels only along
    directed paths from :math:`A` to :math:`f` whose intermediate variables are all in
    ``paths``, the path-specific counterfactual of Chiappa (2019) for a linear model.

    **Estimator and variance**

    :math:`\alpha_j, \beta_{jk}` by least squares of each :math:`V_j` on its parents. No
    analytic variance: with ``nboot`` :math:`> 0`, rows are drawn with replacement, the
    model refitted and the summaries recomputed; ``boot`` gives the replicates'
    standard deviation and their percentile interval for the overall ``mean`` and
    ``meanabs``.

    **Algorithm**

    Kahn's topological sort (a cycle is refused), one QR fit per modelled variable, one
    pass in topological order: :math:`O(n \sum_j |\mathrm{pa}(j)|^2)` plus two
    evaluations of :math:`f`.

    **Assumptions and what is not done**

    The answer is a property of the model: the graph, linearity, additive noise and the
    absence of hidden common causes of the modelled variables are assumptions the data
    do not check. Abduction recovers each :math:`U_{ij}` exactly only under additive
    noise, so a 0/1 or two-valued modelled variable is refused (a latent-variable model
    would be needed; not implemented). Simulation from the fitted model is not
    implemented. A group with parents is refused: the book (Barocas, Hardt and
    Narayanan 2023, ch. 5) discusses why intervening on a social category is itself a
    modelling choice. Changing only the group column, as ``xpcp()`` does, is an
    attribute flip, not this counterfactual: it misses every path through the variables
    the group affects.

    **Edge cases**

    Missing values in the columns used: refused unless ``narm = TRUE`` (rows dropped,
    ``ndrop``). Columns of ``data`` that are not modelled keep their values. Levels of
    ``a`` are sorted as ``fair()`` sorts groups.

    **References**

    Kusner, M. J., Loftus, J. R., Russell, C. and Silva, R. (2017). Counterfactual
    fairness. *Advances in Neural Information Processing Systems 30*, 4069-4079.

    Chiappa, S. (2019). Path-specific counterfactual fairness. *Proceedings of the AAAI
    Conference on Artificial Intelligence*, 33(01), 7801-7808.
    `https://doi.org/10.1609/aaai.v33i01.33017801
    <https://doi.org/10.1609/aaai.v33i01.33017801>`__

    Pearl, J. (2009). *Causality: Models, Reasoning, and Inference* (2nd ed.).
    Cambridge: Cambridge University Press. `https://doi.org/10.1017/CBO9780511803161
    <https://doi.org/10.1017/CBO9780511803161>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = cfair(data={"g": [0, 0, 0, 1, 1, 1], "x": [0.5, 1, 1.5, 2.5, 3, 3.5]},
    ... dag={"x": ["g"]}, a="g", f={"(const)": -2, "x": 1}, link="logit")
    >>> list(r)
    ['rows', 'sum', 'coef', 'cfdata', 'order', 'ndrop']
    """
    return jcall("cfair", data=data, dag=dag, a=a, f=f, to=to, paths=paths, link=link,
                 tol=tol, nboot=nboot, seed=seed, level=level, narm=narm)


def ldasrc(pred: Any, y: Any, grp: Any, eps: Any = 0.01, loss: Any = "brier",
           disp: Any = "dfpr", cut: Any = 0.5, base: Any = None, cost: Any = None,
           nboot: Any = 0, seed: Any = None, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Search for a less discriminatory alternative among candidate models.

    The arguments and the result are those of R's ``ldasrc()``: see its help
    page.


    .. rdoc begin

    Parameters
    ----------
    pred
        The candidate models' predictions: a numeric matrix or data frame, one column
        per model, one row per case (probabilities from 0 to 1, or 0/1).
    y
        The outcomes: 0 or 1.
    grp
        The groups: labels, or a list of label vectors.
    eps
        The tolerance on the loss defining the near-optimal set. Default ``0.01``.
    loss
        ``"brier"``, ``"err"`` or ``"cost"``. Default ``"brier"``.
    disp
        ``"dfpr"``, ``"dtpr"``, ``"dp"`` or ``"di"``. Default ``"dfpr"``.
    cut
        The cut: a case is flagged when its prediction is at least ``cut``. Default
        ``0.5``.
    base
        The base group: ``NULL`` for the first, a label or a position.
    cost
        The costs of a false positive and a false negative, for ``loss = "cost"``: two
        numbers from 0 (named ``fp``, ``fn``, or in that order). Default
        ``c(fp = 1, fn = 1)``.
    nboot
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    seed
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    level
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    narm
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.

    Returns
    -------
    An object of class ``ldasrc``, a list: ``tab``, one row per model: ``model``,
    ``loss``, ``disp``, ``near`` (in the near-optimal set), ``best``, ``alt``; ``best``
    and ``alt``, the two models' names; ``range``, the smallest and largest disparity
    in the near-optimal set; ``gaps``, a matrix of the gaps (models by non-base
    groups); ``boot`` with ``nboot``; ``base``, ``n``, ``ndrop``.

    .. rdoc end

    Notes
    -----
    Losses: Brier :math:`n^{-1}\sum(p_{ij}-y_i)^2`, error rate, or cost
    :math:`n^{-1}\sum(c_{fp}\delta_{ij}(1-y_i)+c_{fn}(1-\delta_{ij})y_i)`,
    :math:`\delta_{ij}=1\{p_{ij}\ge t\}`. Disparity: the gap (or ratio, for
    ``"di"``) of the share flagged, true or false positive rate against the
    base group; the largest in size over groups. Near-optimal set
    :math:`S_\varepsilon=\{j: L_j\le\min_k L_k+\varepsilon\}`; the alternative
    minimises the disparity's size within it (ties: smaller loss, then
    first). Predictions are taken as given (out of sample); nothing is
    refitted.

    Reference. Black, Raghavan and Barocas (2022), FAccT '22, 850-863.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` with outcome :math:`y_i \in \{0, 1\}`, group :math:`g_i`
    (base group :math:`b`), and :math:`J` candidate models with predictions
    :math:`p_{ij}` (column :math:`j` of ``pred``; probabilities, or 0/1 decisions),
    decisions :math:`\delta_{ij} = 1\{p_{ij} \ge t\}`, :math:`t` = ``cut``. The predictions
    should be out of sample (held-out or cross-fitted): ``ldasrc()`` takes them as
    given and does not refit anything.

    **Estimator**

    Loss of model :math:`j`: ``"brier"`` :math:`L_j = n^{-1}\sum_i (p_{ij} - y_i)^2`;
    ``"err"`` :math:`n^{-1}\sum_i 1\{\delta_{ij} \ne y_i\}`; ``"cost"``
    :math:`n^{-1}\sum_i (c_{fp} \delta_{ij}(1 - y_i) + c_{fn} (1 - \delta_{ij}) y_i)`. Disparity
    of model :math:`j` for group :math:`g`: with :math:`r_g` the share flagged
    (``"dp"``, ``"di"``), the true positive rate (``"dtpr"``) or the false positive
    rate (``"dfpr"``) of group :math:`g`, the gap :math:`r_g - r_b` or, for ``"di"``, the
    ratio :math:`r_g / r_b`; with more than two groups the model's disparity :math:`D_j`
    is the gap of largest size (for ``"di"``, the ratio farthest from 1 on the log
    scale), signed. The near-optimal set

    .. math::

       S_\varepsilon = \{j : L_j \le \min_k L_k + \varepsilon\},

    the best model :math:`j^* = \arg\min L_j` (the first on ties) and the alternative
    :math:`j^\dagger = \arg\min_{j \in S_\varepsilon} |D_j|` (:math:`|\log D_j|` for
    ``"di"``; ties broken by the smaller loss, then the first). ``range`` is the
    smallest and largest :math:`D_j` over :math:`S_\varepsilon`.

    **Variance**

    With ``nboot`` :math:`> 0`, cases are drawn with replacement (paired: the same cases
    for every model) and ``boot`` gives, for the alternative against the best model,
    the difference in loss ``dloss`` :math:`= L_{j^\dagger} - L_{j^*}` and in disparity
    ``ddisp``, with the replicates' standard deviation, percentile interval and the
    normal p-value of est / se. The models compared are those chosen on the full data
    (the selection itself is not redone in each replicate, so the interval does not
    account for it).

    **Assumptions and what is not done**

    The search covers only the candidates given: a model outside them may be better on
    both counts. Whether an alternative is legally "less discriminatory" and "equally
    effective" is a legal question the numbers inform but do not settle. Losses on the
    data used to fit the models favour overfitted ones.

    **Edge cases**

    A rate with an empty denominator (no case with :math:`y = 0` in a group, for
    ``"dfpr"``) makes the disparity ``NaN``; such a model is never the alternative.
    Missing values: refused unless ``narm = TRUE``. Groups are sorted as ``fair()`` sorts
    them.

    **Relation to other functions**

    The disparities are the gaps ``dp``, ``dtpr``, ``dfpr`` and ratio ``di`` of
    ``fairdf()`` (against a fixed base group).

    **Algorithm**

    The loss and disparity of every model in closed form (:math:`O(n J)`), the set and
    the choices by the rules above; with ``nboot``, each replicate one draw of
    :math:`n` case indices (from ``seed``) applied to both chosen models.

    **References**

    Black, E., Raghavan, M. and Barocas, S. (2022). Model multiplicity: opportunities,
    concerns, and solutions. *Proceedings of the 2022 ACM Conference on Fairness,
    Accountability, and Transparency*, 850-863.
    `https://doi.org/10.1145/3531146.3533149
    <https://doi.org/10.1145/3531146.3533149>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = ldasrc(pred={"m1": [1, 1, 1, 0, 1, 1, 1, 0], "m2": [1, 1, 0, 0, 1, 1, 0, 0]},
    ... y=[1, 1, 0, 0, 1, 0, 1, 0], grp=["a"] * 4 + ["b"] * 4, eps=0, loss="err")
    >>> r["alt"]
    'm1'
    """
    return jcall("ldasrc", pred=pred, y=y, grp=grp, eps=eps, loss=loss, disp=disp, cut=cut,
                 base=base, cost=cost, nboot=nboot, seed=seed, level=level, narm=narm)


def fbloop(lambda_: Any, days: Any = 365, prior: Any = 1, fix: Any = False, nrep: Any = 100,
           seed: Any = None, level: Any = 0.9) -> Any:
    r"""Runaway feedback in predictive policing: the urn model.

    The arguments and the result are those of R's ``fbloop()`` (``lambda_``
    is R's ``lambda``); ``seed`` is needed, and the draws are the package's
    own, not R's.


    .. rdoc begin

    Parameters
    ----------
    lambda_
        The discovery rates of the regions: at least two numbers from 0 to 1, at least
        one above 0, named or not.
    days
        The days simulated: a whole number from 1. Default ``365``.
    prior
        The initial urn weights: one positive number or one per region. Default ``1``.
    fix
        ``TRUE`` for the inverse-probability update. Default ``FALSE``.
    nrep
        The runs: a whole number from 1. Default ``100``.
    seed
        ``NULL`` to use R's generator as it stands, or one whole number (the caller's
        stream is restored).
    level
        The coverage of the bands. Default ``0.9``.

    Returns
    -------
    An object of class ``fbloop``, a list: ``share``, a data frame with one row per day
    and region (``day``, ``region``, ``mean``, ``lo``, ``hi``); ``tab``, one row per
    region: ``region``, ``lambda``, ``target``, ``mean``, ``sd``, ``lo``, ``hi`` of the
    final share; ``final``, the final shares (runs by regions); ``fix``, ``days``,
    ``nrep``.

    .. rdoc end

    Notes
    -----
    Each day one patrol goes to region :math:`r` with probability
    :math:`p_r = n_r/\sum_k n_k`, discovers an incident with probability
    :math:`\lambda_r`, and a discovery adds 1 (urn) or :math:`1/p_r`
    (``fix``) to :math:`n_r`. With the fix the shares tend to
    :math:`\lambda_r/\sum_k\lambda_k`; without it they run away to the
    highest rate (Ensign et al. 2018, PMLR 81, 160-171). Bands are
    percentiles over runs.


    .. rdoc begin

    From the R help page:

    **Setting, notation and model**

    Regions :math:`r = 1, \dots, R` with discovery rates :math:`\lambda_r \in [0, 1]`
    (``lambda``: the chance that a patrol in region :math:`r` discovers an incident on
    a day). The urn holds weights :math:`n_r(0)` (``prior``). On day
    :math:`t = 1, \dots, T` (``days``) one patrol goes to region :math:`r` with probability
    :math:`p_r(t) = n_r(t-1) / \sum_k n_k(t-1)`; it discovers an incident with probability
    :math:`\lambda_r`, and a discovery adds to the patrolled region's weight

    .. math::

       n_r(t) = n_r(t-1) + \begin{cases} 1 & \text{fix = FALSE (the Polya urn)}, \\ 1 / p_r(t) & \text{fix = TRUE (inverse-probability weighting)}. \end{cases}

    The expected daily addition to region :math:`r` is :math:`p_r \lambda_r` without the
    fix and :math:`\lambda_r` with it, so with the fix the shares :math:`p_r(t)` tend
    to :math:`\lambda_r / \sum_k \lambda_k` (``target``); without it, with equal rates the
    shares converge to a random limit (that of a Pólya urn) and with unequal rates the
    region of highest rate takes all the patrols (Ensign et al. 2018).

    **Output and Monte Carlo error**

    ``nrep`` independent runs. ``share`` gives, for each day and region, the mean of
    :math:`p_r(t+1)` (the share after day :math:`t`) over the runs and its ``level``
    percentile band over the runs (the spread of the process, not a confidence
    interval); ``tab`` gives the final shares' mean, standard deviation and band; the
    Monte Carlo standard error of a mean is its sd over :math:`\sqrt{}```nrep``).

    **Algorithm**

    Two uniforms per run and day from R's generator:
    :math:`O(T \cdot \mathrm{nrep} \cdot R)` time, :math:`O(\mathrm{nrep} \cdot R)` memory
    beyond the output.

    **Assumptions**

    The conclusions hold under the model: one patrol a day, discoveries only where the
    patrol goes, a constant chance :math:`\lambda_r` of discovery, days independent
    given the urn. The simulation is exact for that model; the limits quoted above are
    long-run properties of it, approached slowly (the shares at ``days`` are what is
    reported).

    **What is not done**

    The model has one patrol a day and no incidents reported by the public (Ensign et
    al. also treat reported incidents); its corrected update here is the
    inverse-probability weight, the form of their correction that keeps every discovery
    (they also describe keeping a discovery with a probability instead; its long-run
    shares are the same). It is a model of the mechanism, not an estimate for a real
    city.

    **References**

    Ensign, D., Friedler, S. A., Neville, S., Scheidegger, C. and Venkatasubramanian,
    S. (2018). Runaway feedback loops in predictive policing. *Proceedings of the 1st
    Conference on Fairness, Accountability and Transparency*, PMLR 81, 160-171.

    Lum, K. and Isaac, W. (2016). To predict and serve? *Significance*, 13(5), 14-19.
    `https://doi.org/10.1111/j.1740-9713.2016.00960.x
    <https://doi.org/10.1111/j.1740-9713.2016.00960.x>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = fbloop([0.1, 0.1], days=10, nrep=5, seed=1)
    >>> list(r)
    ['share', 'tab', 'final', 'fix', 'days', 'nrep']
    """
    return jcall("fbloop", lambda_=lambda_, days=days, prior=prior, fix=fix, nrep=nrep,
                 seed=seed, level=level)


def rcours(x: Any, w: Any, b: Any = 0, t: Any = 0, act: Any = None, lo: Any = None,
           hi: Any = None, step: Any = None, cost: Any = None, grp: Any = None,
           maxcomb: Any = 1e6) -> Any:
    r"""Recourse for a linear or points score.

    The arguments and the result are those of R's ``rcours()``: see its help
    page.


    .. rdoc begin

    Parameters
    ----------
    x
        The features: a numeric vector (one person), matrix or data frame (one row per
        person).
    w
        The score's weights: one per column of ``x`` (matched by name when both are
        named).
    b
        The score's constant. Default 0.
    t
        The cut: a person is flagged when the score is above it. Default 0.
    act
        ``NULL`` (all features actionable), or the actionable features: names,
        positions or one logical per feature.
    lo
        ``NULL`` (no bound), or one bound per feature (``-Inf``, ``Inf`` for none).
    hi
        ``NULL`` (no bound), or one bound per feature (``-Inf``, ``Inf`` for none).
    step
        ``NULL`` (all continuous), or one step per feature (0 for continuous).
    cost
        ``NULL`` (1 each), or one cost per unit per feature, from 0.
    grp
        ``NULL``, or group labels for the summary.
    maxcomb
        The most step combinations enumerated for one person. Default ``1e6``.

    Returns
    -------
    An object of class ``rcours``, a list: ``tab``, one row per person: ``group``,
    ``score``, ``flag``, ``feasible``, ``cost``, ``new`` (the score after the change);
    ``delta``, the changes (people by features); ``sum``, by group (``"all"`` first):
    ``n``, ``nflag``, ``ninf`` (flagged without recourse), ``shinf`` (their share of
    the flagged), ``cost`` (mean over flagged people with recourse).

    .. rdoc end

    Notes
    -----
    For a person flagged (:math:`b + w'x > t`):
    :math:`\min\sum_{j\in A}c_j|\Delta_j|` subject to :math:`b+w'(x+\Delta)\le t`,
    bounds, whole multiples of ``step`` and :math:`\Delta_j=0` off ``act``.
    Solved exactly: a fractional knapsack in the order of :math:`c_j/|w_j|`
    for continuous features, every count of steps enumerated for stepped
    ones (Ustun, Spangher and Liu 2019, FAT* 10-19). Features are treated
    as independent.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    People :math:`i = 1, \dots, n` with features :math:`x_i \in \mathbb{R}^p` (rows of
    ``x``); the score :math:`s(x) = b + w'x` flags :math:`i` when :math:`s(x_i) > t`.
    :math:`A` is the set of actionable features (``act``), :math:`[l_j, u_j]` their
    bounds (``lo``, ``hi``), :math:`h_j \ge 0` their steps (``step``; 0 for a continuous
    feature) and :math:`c_j \ge 0` the cost of one unit of change (``cost``).

    **Estimand**

    For a flagged person, the recourse problem

    .. math::

       \begin{aligned} &\min_{\Delta} \sum_{j \in A} c_j |\Delta_j| \quad \text{s.t.} \quad b + w'(x_i + \Delta) \le t,\ l_j \le x_{ij} + \Delta_j \le u_j, \\ &\Delta_j \in h_j \mathbb{Z} \ (h_j > 0),\ \Delta_j = 0\ (j \notin A). \end{aligned}

    Reaching the cut exactly counts as not flagged. Its optimal cost is ``cost``;
    ``feasible`` is ``FALSE`` when no :math:`\Delta` satisfies the constraints
    (``cost`` ``Inf``).

    **Algorithm**

    A change against the direction of :math:`-\mathrm{sign}(w_j)` raises both score and
    cost, so each feature moves one way only, by at most its room to the bound
    :math:`r_j` (:math:`x_{ij} - l_j` when :math:`w_j > 0`, :math:`u_j - x_{ij}` when
    :math:`w_j < 0`). With continuous features only, the problem is a fractional
    knapsack: with the needed reduction :math:`g = s(x_i) - t`, features are used in order
    of :math:`c_j / |w_j|`, each up to its room, until :math:`g` is covered: exact (the
    linear programme has one constraint besides the boxes). With stepped features,
    every count of steps
    :math:`k_j \in \{0, \dots, \min(\lfloor r_j / h_j \rfloor, \lceil g / (|w_j| h_j) \rceil)\}` is
    enumerated and the rest covered by the continuous features as above: exact, at a
    cost of the product of the counts per person (refused above ``maxcomb``).

    **What is not done**

    Features are treated as independent: a change in one does not move another (no
    causal model), and every actionable change is assumed feasible for the person.
    Costs are linear in units; percentile-shift costs are not implemented. A recourse
    is a property of the score, not a claim that the person's risk changes.

    **Edge cases**

    People not flagged have cost 0. A feature with :math:`w_j = 0`, a cost of 0, or a
    person outside a bound (no room that way) are handled as the formulas say. Missing
    values in ``x`` are refused.

    **References**

    Ustun, B., Spangher, A. and Liu, Y. (2019). Actionable recourse in linear
    classification. *Proceedings of the Conference on Fairness, Accountability, and
    Transparency*, 10-19. `https://doi.org/10.1145/3287560.3287566
    <https://doi.org/10.1145/3287560.3287566>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = rcours(x={"prior": 4, "prog": 0}, w={"prior": 0.3, "prog": -0.8}, b=-1, act="prog")
    >>> list(r)
    ['tab', 'delta', 'sum']
    """
    return jcall("rcours", x=x, w=w, b=b, t=t, act=act, lo=lo, hi=hi, step=step, cost=cost,
                 grp=grp, maxcomb=maxcomb)


def roemer(y: Any, type: Any, effort: Any = None, probs: Any = None, w: Any = None,
           nboot: Any = 0, seed: Any = None, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Roemer's equality of opportunity.

    The arguments and the result are those of R's ``roemer()``: see its help
    page (``probs`` None is R's ``seq(0.1, 0.9, 0.1)``).


    .. rdoc begin

    Parameters
    ----------
    y
        The outcomes: numbers.
    type
        The types: labels, or a list of label vectors.
    effort
        ``NULL``, or a measure of effort: numbers.
    probs
        The effort quantiles: numbers in (0, 1]. Default ``seq(0.1, 0.9, 0.1)``.
    w
        ``NULL``, or weights: numbers from 0.
    nboot
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    seed
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    level
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.
    narm
        As in ``gelbd()``. Defaults ``nboot = 0``, ``level = 0.95``, ``narm = FALSE``.

    Returns
    -------
    An object of class ``roemer``, a list: ``q``, a data frame with one row per
    quantile: ``prob``, one column per type, ``range``, ``low``; ``sum``, named numbers
    ``iop`` and ``value``; ``boot`` (with ``nboot``): ``stat``, ``est``, ``se``,
    ``lo``, ``hi``, ``p``; ``n`` (people per type), ``ndrop``.

    .. rdoc end

    Notes
    -----
    :math:`q_\tau(\pi)` the weighted type-1 :math:`\pi`-quantile of the
    outcome within type :math:`\tau` (or, with ``effort``, the mean outcome
    at the type's :math:`\pi`-quantile of effort); ``range``
    :math:`=\max_\tau q_\tau(\pi)-\min_\tau q_\tau(\pi)`, ``iop`` its mean
    over ``probs``, ``value`` the mean of :math:`\min_\tau q_\tau(\pi)`
    (Roemer 1998, Equality of Opportunity, Harvard University Press).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    People :math:`i = 1, \dots, n` with outcome :math:`y_i`, type :math:`\tau_i`
    (``type``), optional effort :math:`e_i` (``effort``) and weights :math:`w_i`. For a
    type :math:`\tau` and :math:`\pi \in (0, 1]` (``probs``), the weighted type-1 quantile
    of a variable :math:`v` within :math:`\tau` is
    :math:`Q_\tau^v(\pi) = \min\{v_i : \tau_i = \tau,\, F_\tau^v(v_i) \ge \pi\}` with
    :math:`F_\tau^v` the weighted distribution function of :math:`v` in :math:`\tau`
    (no interpolation; :math:`F \ge \pi` is tested as :math:`F \ge \pi - 10^{-12}`, so that a
    cumulative weight equal to :math:`\pi` up to rounding counts).

    **Estimand and estimator**

    The outcome of type :math:`\tau` at effort quantile :math:`\pi`: without
    ``effort``, Roemer's identification of effort with the rank of the outcome within
    type, :math:`q_\tau(\pi) = Q_\tau^y(\pi)`; with ``effort``, the weighted mean of
    :math:`y` over the people of :math:`\tau` whose effort equals
    :math:`Q_\tau^e(\pi)`. Then

    .. math::

       \mathrm{range}(\pi) = \max_\tau q_\tau(\pi) - \min_\tau q_\tau(\pi), \quad \mathrm{iop} = \frac{1}{|P|} \sum_{\pi \in P} \mathrm{range}(\pi), \quad \mathrm{value} = \frac{1}{|P|} \sum_{\pi \in P} \min_\tau q_\tau(\pi),

    :math:`P` the set ``probs``: ``iop`` is the mean gap between the best- and
    worst-placed types at equal effort, ``value`` Roemer's objective (the average over
    effort levels of the worst-off type's outcome, which an equal-opportunity policy
    maximises).

    **Variance**

    With ``nboot`` :math:`> 0`, people are drawn with replacement within each type (type
    sizes fixed) and ``boot`` gives the replicates' standard deviation and percentile
    intervals of ``iop`` and ``value``.

    **Algorithm**

    Within each type the values are ordered (``order()``), their weights cumulated and
    divided by the type's total, and :math:`Q(\pi)` is the first ordered value whose
    cumulative share reaches :math:`\pi - 10^{-12}`; :math:`O(n \log n)`, no iteration. A
    bootstrap replicate draws, within each type, as many people as it has uniformly
    with replacement by R's ``sample.int()`` (the weights travel with the people drawn;
    they do not change the draw), from R's generator at ``seed``, restored afterwards
    as in ``gelbd()``.

    **Assumptions and what is not done**

    The split into types (circumstances) and effort is a normative choice the data
    cannot make; identifying effort with the within-type rank of the outcome assumes
    that, within a type, a higher outcome means more effort. Inequality measures other
    than the range (Gini, variance of log outcomes across types) are not computed.

    **Edge cases**

    A type with one person gives that person's outcome at every quantile. Missing
    values: refused unless ``narm = TRUE``. Types are sorted as ``fair()`` sorts groups.

    **References**

    Roemer, J. E. (1998). *Equality of Opportunity*. Cambridge, MA: Harvard University
    Press. `https://doi.org/10.4159/9780674042872
    <https://doi.org/10.4159/9780674042872>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> r = roemer(y=[10, 12, 15, 20, 5, 8, 9, 14], type=["t1"] * 4 + ["t2"] * 4,
    ... probs=[0.25, 0.5, 0.75, 1])
    >>> list(r)
    ['q', 'sum', 'n', 'ndrop']
    """
    return jcall("roemer", y=y, type=type, effort=effort, probs=probs, w=w, nboot=nboot,
                 seed=seed, level=level, narm=narm)


def fdrep(x: Any, grp: Any, lambda_: Any = 1, narm: Any = False) -> Any:
    r"""Repair of features so that groups share one distribution.

    The arguments and the result are those of R's ``fdrep()`` (``lambda_``
    is R's ``lambda``).


    .. rdoc begin

    Parameters
    ----------
    x
        The features: a numeric vector, matrix or data frame.
    grp
        The groups: labels, or a list of label vectors.
    lambda_
        The amount of repair, from 0 (none) to 1 (full). Default ``1``.
    narm
        ``TRUE`` to leave rows with a missing group unchanged. Default ``FALSE``.

    Returns
    -------
    A list of class ``fdrep``: ``x``, the repaired features in the form of the input;
    ``cols``, the names of the repaired columns; ``lambda``.

    .. rdoc end

    Notes
    -----
    :math:`u_i=\mathrm{rank}_g(x_i)/n_g` (average ranks),
    :math:`\tilde x_i=\mathrm{median}_g Q_g(u_i)` with :math:`Q_g` the type-1
    quantile function, :math:`x_i^{(\lambda)}=(1-\lambda)x_i+\lambda\tilde x_i`
    (Feldman et al. 2015, KDD, 259-268). Features are repaired one at a
    time.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    People :math:`i = 1, \dots, n` in groups :math:`g = 1, \dots, K`; for one numeric feature
    :math:`x`, :math:`n_g` the non-missing values of group :math:`g` and
    :math:`Q_g(u) = \min\{x_i : g_i = g,\, F_g(x_i) \ge u\}` its type-1 quantile function
    (:math:`F_g` the empirical distribution function).

    **Estimator**

    Each person's within-group quantile level is :math:`u_i = \mathrm{rank}_g(x_i) / n_g`
    (ties get their average rank), and

    .. math::

       \tilde x_i = \mathrm{median}_{g = 1, \dots, K}\, Q_g(u_i), \qquad x_i^{(\lambda)} = (1 - \lambda)\, x_i + \lambda\, \tilde x_i,

    the median over groups being R's ``median()`` (the mean of the two middle values
    for an even number of groups). With :math:`\lambda = 1` (full repair) and no ties
    every group's repaired values have the same distribution when the groups are of
    equal size; with :math:`\lambda < 1` each value moves the fraction :math:`\lambda` of
    the way (the geometric partial repair of Feldman et al.). Ranks within groups are
    kept, so a model that uses only within-group order is unaffected.

    **Algorithm**

    For each numeric column: the within-group ranks (average ranks on ties); for every
    value its level :math:`u_i`; :math:`Q_g(u_i) = x_{g,(\lceil u_i n_g \rceil)}`, the
    :math:`\lceil u_i n_g \rceil`-th smallest value of group :math:`g` (a fuzz of
    :math:`10^{-9}` so that a level that is a multiple of :math:`1 / n_g` up to rounding
    is not pushed up); the median across groups; the mixture. A closed form,
    :math:`O(n K)` per column after the sorts.

    **Assumptions**

    None for the computation. Reading the repaired feature as free of group information
    assumes the group carries its information through the marginal distribution of that
    feature alone, and full equality of the repaired distributions needs groups of
    equal size without ties.

    **What is not done**

    Features are repaired one at a time: dependence between features that carries group
    information is left. The balanced error rate of predicting the group from the
    features, Feldman et al.'s certificate of disparate impact, is not computed here
    (see ``prxaud()`` for predicting the group from features). Repairing features
    changes what a model is trained on; it does not by itself make its decisions fair
    under any of the criteria of ``fairdf()``.

    **Edge cases**

    Non-numeric columns are returned unchanged and not listed in ``cols``. Missing
    values in a feature stay missing and are left out of that feature's ranks; a
    missing group label is refused unless ``narm = TRUE``, which leaves that person's row
    unchanged. A group with one value maps it to the median of the groups' maxima.

    **References**

    Feldman, M., Friedler, S. A., Moeller, J., Scheidegger, C. and Venkatasubramanian,
    S. (2015). Certifying and removing disparate impact. *Proceedings of the 21st ACM
    SIGKDD International Conference on Knowledge Discovery and Data Mining*, 259-268.
    `https://doi.org/10.1145/2783258.2783311
    <https://doi.org/10.1145/2783258.2783311>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> list(fdrep([1, 2, 3, 4, 3, 4, 5, 6], ["a"] * 4 + ["b"] * 4))
    ['x', 'cols', 'lambda']
    """
    return jcall("fdrep", x=x, grp=grp, lambda_=lambda_, narm=narm)


def ladrbd(loss: Any, eta: Any = 0.01) -> Any:
    r"""The Ladder leaderboard.

    The arguments and the result are those of R's ``ladrbd()``.


    .. rdoc begin

    Parameters
    ----------
    loss
        The submissions' holdout losses, in order: finite numbers.
    eta
        The margin: one positive number. Default ``0.01``.

    Returns
    -------
    An object of class ``ladrbd``, a list: ``tab``, a data frame with one row per
    submission (``t``, ``loss``, ``released``, ``new``); ``best``, the last released
    value; ``eta``.

    .. rdoc end

    Notes
    -----
    :math:`R_0=\infty`; :math:`R_t=\eta\,\mathrm{round}(L_t/\eta)` when
    :math:`L_t<R_{t-1}-\eta`, else :math:`R_{t-1}` (Blum and Hardt 2015,
    ICML, PMLR 37, 1006-1014).


    .. rdoc begin

    From the R help page:

    **Mechanism**

    Losses :math:`L_1, \dots, L_T` of the submissions in order (``loss``, each computed
    on the same holdout set) and a margin :math:`\eta > 0` (``eta``). With
    :math:`R_0 = \infty` and :math:`[x]_\eta = \eta\, \mathrm{round}(x / \eta)`,

    .. math::

       R_t = \begin{cases} [L_t]_\eta & L_t < R_{t-1} - \eta, \\ R_{t-1} & \text{otherwise,} \end{cases}

    and :math:`R_t` is released after submission :math:`t` (``released``; ``new`` is
    ``TRUE`` when it changed). The first submission is always released (rounded). Blum
    and Hardt (2015) show that the released values track the best true loss among the
    submissions with an error that grows only slowly with the number of adaptive
    submissions.

    **What is not done**

    The parameter-free variant of Blum and Hardt (which sets the margin by a paired
    test on the per-case losses) is not implemented. ``round()`` is R's (an exact half
    goes to the even multiple).

    **Algorithm**

    One pass over the submissions, the recursion above.

    **Assumptions**

    The guarantee of Blum and Hardt assumes a holdout set drawn independently of the
    submissions and losses bounded in :math:`[0, 1]`; the mechanism itself needs
    neither.

    **References**

    Blum, A. and Hardt, M. (2015). The Ladder: a reliable leaderboard for machine
    learning competitions. *Proceedings of the 32nd International Conference on Machine
    Learning*, PMLR 37, 1006-1014.

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press.

    .. rdoc end

    Examples
    --------
    >>> ladrbd([0.30, 0.29, 0.295, 0.25, 0.249, 0.20])["best"]
    0.2
    """
    return jcall("ladrbd", loss=loss, eta=eta)
