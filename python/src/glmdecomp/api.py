"""Public interface: :func:`decompose` and the :class:`Decomposition` it returns."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from .core import FAMILIES, decompose_arrays
from .design import build_design

_SCALE = {"gaussian": "coefficient", "poisson": "log ratio", "logit": "log odds ratio"}


def _codes(s: pd.Series) -> np.ndarray:
    return pd.factorize(s, sort=True)[0]


def decompose(data: pd.DataFrame, outcome: str, focal: str, groups: Mapping[str, Sequence[str] | str],
              base: Sequence[str] | None = None, family: str = "poisson", game: str = "omit",
              weights: str | None = None, weight_type: str = "pweight", offset: str | None = None,
              exposure: str | None = None, vce: str = "robust", cluster: str | Sequence[str] | None = None,
              strata: str | None = None, psu: str | None = None, permutations: int = 0,
              seed: int | None = None, maxexact: int = 12, level: float = 95, se: bool = True) -> "Decomposition":
    """Decompose the change in a focal coefficient between a base and a full GLM.

    The base model regresses ``outcome`` on ``focal`` and ``base``; the full model
    adds the covariates in ``groups``. The change ``b_base - b_full`` in the focal
    coefficient is split into one contribution per group: the Shapley value of
    the *omission game*, in which groups are switched off one at a time while the
    other groups keep their full-model coefficients (Henderson, "Which covariates
    account for the change?"). The contributions sum exactly to the change, do
    not depend on the order of the groups or on how covariates are coded, and
    equal Gelbach's (2016) decomposition when ``family="gaussian"``.

    Parameters
    ----------
    data : pandas.DataFrame
        The data. Rows with a missing value in any variable used are dropped,
        so the base and full models use the same sample.
    outcome : str
        The dependent variable. Non-negative for ``"poisson"`` (counts, rates,
        binary outcomes for prevalence ratios, or trade flows for PPML); in
        [0, 1] for ``"logit"``.
    focal : str
        The term whose coefficient is decomposed. It must give one column,
        for example a 0/1 variable, a continuous variable, or ``"C(x)"`` for a
        two-level categorical variable.
    groups : dict
        Ordered mapping from group names to lists of terms, for example
        ``{"bmi": ["bmi", "I(bmi**2)"], "place": ["C(region)", "rural"]}``.
        The order is used only for display.
    base : list of str, optional
        Covariates in both models besides the focal term (an intercept is
        always included).
    family : {"poisson", "logit", "gaussian"}
        Canonical-link family: Poisson / PPML (log link), logit, or least
        squares (identity link, which gives Gelbach's decomposition).
    game : {"omit", "include"}
        ``"omit"`` (default) switches groups off from the full model;
        ``"include"`` switches them on from the base model's linear index and is
        offered as a sensitivity analysis.
    weights : str, optional
        Column of observation weights.
    weight_type : {"pweight", "aweight", "fweight"}
        ``"pweight"`` and ``"aweight"`` are treated as sampling weights in the
        variance; ``"fweight"`` as frequency weights.
    offset, exposure : str, optional
        Column added to the linear index with coefficient one, or a positive
        exposure whose logarithm is so added. Specify at most one.
    vce : {"robust", "cluster", "survey"}
        Variance estimator. ``"cluster"`` needs ``cluster`` (one or two
        columns; two gives two-way clustering). ``"survey"`` needs ``psu`` and
        normally ``strata`` and sampling ``weights``; it uses Taylor
        linearisation with design degrees of freedom (#PSUs - #strata).
    cluster : str or list of str, optional
        Cluster column(s) for ``vce="cluster"``.
    strata, psu : str, optional
        Survey design columns for ``vce="survey"``.
    permutations : int
        0 (default) computes exact Shapley values from all 2**K subsets.
        A positive number estimates them from that many random orders of
        removal and reports the Monte Carlo standard error; adding up remains
        exact.
    seed : int, optional
        Seed for the random orders.
    maxexact : int
        Largest number of groups for exact computation (default 12).
    level : float
        Confidence level, in percent.
    se : bool
        Set to False to skip standard errors (for use inside a bootstrap or
        jackknife of your own).

    Returns
    -------
    Decomposition
        Contributions, standard errors, the variance matrix, the secant
        allocation and comparison quantities. ``print()`` it for a table.

    Examples
    --------
    >>> import glmdecomp as gd
    >>> d = gd.load_icecream()          # simulated data shipped with the package
    >>> res = gd.decompose(d, "sales", focal="beach",
    ...                    groups={"tourists": ["tourists"], "sunshine": ["sunshine"],
    ...                            "region": ["C(region)"]})
    >>> print(res)
    """
    family = family.lower()
    if family not in FAMILIES:
        raise ValueError("family must be 'gaussian', 'poisson' or 'logit'")
    if game not in ("omit", "include"):
        raise ValueError("game must be 'omit' or 'include'")
    if weight_type not in ("pweight", "aweight", "fweight"):
        raise ValueError("weight_type must be 'pweight', 'aweight' or 'fweight'")
    if offset is not None and exposure is not None:
        raise ValueError("specify offset or exposure, not both")
    if not 1 < level < 100:
        raise ValueError("level is in percent, for example 95")
    groups = {str(k): ([v] if isinstance(v, str) else list(v)) for k, v in groups.items()}
    K = len(groups)
    if K > maxexact and permutations == 0:
        raise ValueError(f"{K} groups: exact Shapley values need 2**{K} fits; set permutations or raise maxexact")

    clusters = [] if cluster is None else ([cluster] if isinstance(cluster, str) else list(cluster))
    if vce == "cluster" and len(clusters) not in (1, 2):
        raise ValueError("vce='cluster' needs one or two cluster columns")
    if vce == "survey" and psu is None:
        raise ValueError("vce='survey' needs psu (and normally strata and sampling weights)")
    if vce not in ("robust", "cluster", "survey"):
        raise ValueError("vce must be 'robust', 'cluster' or 'survey'")

    extra = [weights, offset, exposure, *clusters] + ([strata, psu] if vce == "survey" else [])
    d = build_design(data, outcome, focal, base, groups, extra_columns=extra)
    sub = data.loc[d.sample]

    w = sub[weights].to_numpy(float) if weights else None
    if w is not None and np.any(w <= 0):
        raise ValueError("weights must be positive")
    o = None
    if offset:
        o = sub[offset].to_numpy(float)
    elif exposure:
        e = sub[exposure].to_numpy(float)
        if np.any(e <= 0):
            raise ValueError("exposure must be positive")
        o = np.log(e)

    kind, c1, c2, c12, st, ps = "robust", None, None, None, None, None
    if vce == "cluster":
        c1 = _codes(sub[clusters[0]])
        kind = "cluster"
        if len(clusters) == 2:
            c2 = _codes(sub[clusters[1]])
            c12 = _codes(pd.Series(list(zip(c1, c2)), index=sub.index).astype(str))
            kind = "cluster2"
    elif vce == "survey":
        kind = "survey"
        st = _codes(sub[strata]) if strata else np.zeros(len(sub), int)
        ps = _codes(sub[psu])

    rng = np.random.default_rng(seed) if permutations else None
    core = decompose_arrays(d.y, d.X, d.Z, d.sizes, w=w, o=o, family=family, game=game, vce=kind,
                            c1=c1, c2=c2, c12=c12, strata=st, psu=ps,
                            fweights=(weights is not None and weight_type == "fweight"),
                            permutations=permutations, rng=rng, se=se)
    vlab = {"robust": "robust", "cluster": f"cluster({clusters[0] if clusters else ''})",
            "cluster2": f"two-way cluster({', '.join(clusters)})", "survey": "survey linearisation"}[kind]
    return Decomposition(names=list(groups), core=core, family=family, game=game, focal=d.focal_name,
                         vce=vlab, level=level, permutations=permutations, n=len(sub))


@dataclass
class Decomposition:
    """Result of :func:`decompose`.

    Attributes
    ----------
    names : list of str
        Group names, in the order given.
    contrib : pandas.Series
        Contributions (Shapley values of the omission or inclusion game).
    se : pandas.Series
        Their standard errors.
    V : pandas.DataFrame
        Variance matrix of the contributions and the change (last row/column).
    change, se_change : float
        The change ``b_base - b_full`` and its standard error.
    b_base, b_full : float
        Focal coefficient in the base and full models.
    secant : pandas.Series
        The secant allocation: a second exact split, from the base and full
        fits alone, offered as a check.
    alone : pandas.Series
        Singletons: the change when each group alone is switched off.
    naive : pandas.Series
        Product-of-coefficients shortcut (Gelbach's formula applied to the
        linear index, ignoring the GLM weights); need not sum to the change.
    wlin : pandas.Series
        Weighted linearisation around the full model; need not sum to the change.
    nonadditivity : float
        ``change - sum(alone)``: how much the choice of allocation rule matters.
    check : float
        Numerical check of moment matching: the base model refitted to the full
        model's fitted values minus the base estimate (should be about 0).
    df : float
        Design degrees of freedom (finite for survey designs only; intervals
        then use the t distribution).
    mcse : float
        Largest Monte Carlo standard error when ``permutations`` was used.
    n : int
        Number of observations used.
    """
    names: list
    core: object
    family: str
    game: str
    focal: str
    vce: str
    level: float
    permutations: int
    n: int

    def __post_init__(self):
        c = self.core
        K = len(self.names)
        idx = pd.Index(self.names, name="group")
        self.contrib = pd.Series(c.contrib, index=idx, name="contribution")
        self.V = pd.DataFrame(c.V, index=list(self.names) + ["change"], columns=list(self.names) + ["change"])
        sd = np.sqrt(np.diag(c.V))
        self.se = pd.Series(sd[:K], index=idx, name="se")
        self.se_change = float(sd[K])
        self.b_base, self.b_full = c.b_base, c.b_full
        self.change = c.b_base - c.b_full
        self.secant = pd.Series(c.secant, index=idx, name="secant")
        self.alone = pd.Series(c.alone, index=idx, name="alone")
        self.naive = pd.Series(c.naive, index=idx, name="naive")
        self.wlin = pd.Series(c.wlin, index=idx, name="wlin")
        self.nonadditivity = float(self.change - c.alone.sum())
        self.check, self.df, self.mcse = c.check, c.df, c.mcse

    # ---------------------------------------------------------------- helpers
    @property
    def crit(self) -> float:
        a = (100 - self.level) / 200
        return float(stats.t.isf(a, self.df) if np.isfinite(self.df) else stats.norm.isf(a))

    def conf_int(self) -> pd.DataFrame:
        """Confidence intervals for the contributions and the change."""
        est = pd.concat([self.contrib, pd.Series({"change": self.change})])
        sd = pd.concat([self.se, pd.Series({"change": self.se_change})])
        return pd.DataFrame({"lower": est - self.crit * sd, "upper": est + self.crit * sd})

    def shares(self) -> pd.DataFrame:
        """Contributions as percentages of the change, with delta-method intervals.

        Report shares only when the interval for the change excludes zero:
        they are ratios and behave badly when the change is near zero.
        """
        K = len(self.names)
        V = self.V.to_numpy()
        s = self.contrib.to_numpy() / self.change
        var = (np.diag(V)[:K] - 2 * s * V[:K, K] + s ** 2 * V[K, K]) / self.change ** 2
        sd = np.sqrt(np.maximum(var, 0))
        return pd.DataFrame({"share": 100 * s, "lower": 100 * (s - self.crit * sd),
                             "upper": 100 * (s + self.crit * sd)}, index=self.contrib.index)

    def to_frame(self) -> pd.DataFrame:
        """One row per group (and a total row) with every reported quantity."""
        ci = self.conf_int()
        sh = self.shares()
        t = pd.DataFrame({"contribution": self.contrib, "se": self.se,
                          "lower": ci["lower"].iloc[:-1], "upper": ci["upper"].iloc[:-1],
                          "ratio": np.exp(self.contrib) if self.family != "gaussian" else np.nan,
                          "share": sh["share"], "share_lower": sh["lower"], "share_upper": sh["upper"],
                          "secant": self.secant, "alone": self.alone, "naive": self.naive, "wlin": self.wlin})
        total = pd.DataFrame({"contribution": [self.change], "se": [self.se_change],
                              "lower": [ci["lower"].iloc[-1]], "upper": [ci["upper"].iloc[-1]],
                              "ratio": [np.exp(self.change) if self.family != "gaussian" else np.nan],
                              "share": [100.0], "share_lower": [np.nan], "share_upper": [np.nan],
                              "secant": [self.secant.sum()], "alone": [self.alone.sum()],
                              "naive": [self.naive.sum()], "wlin": [self.wlin.sum()]}, index=["Total"])
        return pd.concat([t, total])

    def summary(self) -> str:
        """Text table in the layout of the Stata command."""
        L = []
        L.append(f"Decomposition of the change in {self.focal} ({self.family}, {_SCALE[self.family]} scale; game: {self.game})")
        dfs = f" (df = {int(self.df)})" if np.isfinite(self.df) else ""
        L.append(f"Observations: {self.n:,}   Std. err.: {self.vce}{dfs}")
        L.append(f"Base {self.b_base:9.5f}   full {self.b_full:9.5f}   change (base - full) {self.change:9.5f} (se {self.se_change:7.5f})")
        if self.family != "gaussian":
            L.append(f"As ratios: base {np.exp(self.b_base):7.4f}   full {np.exp(self.b_full):7.4f}   base/full {np.exp(self.change):7.4f}")
        L.append("-" * 78)
        L.append(f"{'Group':<16}{'Contribution':>12}{'Std. err.':>10}{'[' + format(self.level, 'g') + '% conf. interval]':>22}{'Share %':>8}{'Secant':>10}")
        L.append("-" * 78)
        ci = self.conf_int()
        # shares are ratios to the change: show them only when its interval excludes zero
        show = not np.isfinite(self.se_change) or abs(self.change) > self.crit * self.se_change
        for g in self.names:
            p, s = self.contrib[g], self.se[g]
            share = f"{100 * p / self.change:.1f}" if show else "-"
            L.append(f"{g[:15]:<16}{p:12.5f}{s:10.5f}{ci.loc[g, 'lower']:11.5f}{ci.loc[g, 'upper']:11.5f}{share:>8}{self.secant[g]:10.5f}")
        L.append("-" * 78)
        if not show:
            L.append("Shares not shown: the confidence interval for the change includes zero.")
        L.append("Secant: a second exact split, as a check; it should be close to Contribution.")
        L.append(f"Non-additivity: {self.nonadditivity:.5f}   Moment-matching check (should be near 0): {abs(self.check):.1e}")
        if self.permutations:
            L.append(f"Shapley values from {self.permutations} random orders; largest Monte Carlo SE {self.mcse:.1e}")
        return "\n".join(L)

    def __str__(self):
        return self.summary()

    def __repr__(self):
        return self.summary()
