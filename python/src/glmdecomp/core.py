"""Numerical core of the decomposition.

Everything here works on plain NumPy arrays. The routines follow the Stata
command ``glmdecomp`` step for step, so the two give the same
numbers: the same Newton iterations and starting values, the same influence
functions (on the sum scale) and the same finite-sample factors in the
variances.

Notation (as in the paper)
--------------------------
X      base design, focal column first and intercept last (n x p)
Z      added covariates, groups stacked column-wise (n x q)
D      full design (X, Z)
w      weights, o offset
h_k    group k's index: its columns of Z times their full-model coefficients
v(S)   movement of the focal coefficient when the groups in S are switched off
phi_k  Shapley value of v: the contribution of group k
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import lgamma, exp

import numpy as np

GAUSSIAN, POISSON, LOGIT = 0, 1, 2
FAMILIES = {"gaussian": GAUSSIAN, "poisson": POISSON, "logit": LOGIT}


class ConvergenceError(RuntimeError):
    """A model fit failed (separation, overflow or no convergence)."""


# ----------------------------------------------------------------------------- links
def mu(eta: np.ndarray, fam: int) -> np.ndarray:
    """Inverse link of the canonical-link family."""
    if fam == GAUSSIAN:
        return eta
    if fam == POISSON:
        with np.errstate(over="ignore"):
            return np.exp(eta)
    return 1.0 / (1.0 + np.exp(-eta))


def dmu(eta: np.ndarray, fam: int) -> np.ndarray:
    """Derivative of the inverse link (the GLM weight)."""
    if fam == GAUSSIAN:
        return np.ones_like(eta)
    if fam == POISSON:
        with np.errstate(over="ignore"):
            return np.exp(eta)
    m = 1.0 / (1.0 + np.exp(-eta))
    return m * (1.0 - m)


def _objective(m, eta, w, fam):
    """Quasi-log-likelihood whose score is sum w (m - mu(eta)) x."""
    if not np.all(np.isfinite(eta)):
        return np.nan
    if fam == GAUSSIAN:
        return -np.sum(w * (m - eta) ** 2) / 2
    if fam == POISSON:
        with np.errstate(over="ignore"):
            e = np.exp(eta)
        if not np.all(np.isfinite(e)):
            return np.nan
        return np.sum(w * (m * eta - e))
    return np.sum(w * (m * eta - (np.maximum(eta, 0) + np.log1p(np.exp(-np.abs(eta))))))


def ginv(A: np.ndarray) -> np.ndarray:
    """Inverse of a symmetric positive (semi-)definite matrix after scaling it to
    unit diagonal, so that conditioning does not depend on the units of the data."""
    d = np.diag(A).copy()
    d = 1.0 / np.sqrt(d + (d <= 0))
    S = d[:, None] * A * d[None, :]
    try:
        Si = np.linalg.inv(S)
    except np.linalg.LinAlgError:
        Si = np.linalg.pinv(S, hermitian=True)
    return d[:, None] * Si * d[None, :]


def _cross(A, w, B):
    """A' diag(w) B."""
    return A.T @ (w[:, None] * B)


# ----------------------------------------------------------------------------- fitting
def fit(m, X, o, w, b0, fam):
    """Solve sum_i w_i {m_i - mu(o_i + x_i'b)} x_i = 0 for b.

    The target ``m`` may be the outcome or any vector in the range of the mean
    (the full model's fitted values, for example). Under the log link the
    target is rescaled by its weighted mean first, which only shifts the
    offset and keeps the objective on a well-conditioned scale.
    """
    if fam == GAUSSIAN:
        return ginv(_cross(X, w, X)) @ (X.T @ (w * (m - o)))
    if fam == POISSON:
        c = np.sum(w * m) / np.sum(w)
        if c > 0:
            return _newton(m / c, X, o - np.log(c), w, b0, fam)
    return _newton(m, X, o, w, b0, fam)


def _newton(m, X, o, w, b0, fam):
    b = np.asarray(b0, dtype=float).copy()
    relprev = np.inf
    for _ in range(300):
        eta = X @ b + o
        sc = X.T @ (w * (m - mu(eta, fam)))
        step = ginv(_cross(X, w * dmu(eta, fam), X)) @ sc
        if not np.all(np.isfinite(step)):
            raise ConvergenceError("fitted means overflow (extreme values?)")
        rel = np.max(np.abs(step) / (1 + np.abs(b)))
        if rel < 1e-10:
            return b + step
        # near the optimum the objective's rounding error exceeds the gain from a
        # step, so a line search cannot verify it; take full Newton steps there
        if rel < 1e-4:
            if rel < 1e-6 and rel >= relprev:
                return b + step
            b = b + step
            relprev = rel
            continue
        q = _objective(m, eta, w, fam)
        t, ok = 1.0, False
        while t > 1e-14:
            bn = b + t * step
            qn = _objective(m, X @ bn + o, w, fam)
            if np.isfinite(qn) and qn >= q - 1e-12 * (1 + abs(q)):
                ok = True
                break
            t /= 2
        if not ok:
            raise ConvergenceError("line search failed (separation or extreme values?)")
        b = bn
    raise ConvergenceError("Newton iterations did not converge")


def start_values(y, X, o, w, fam):
    """Intercept-only starting values (the intercept is the last column of X)."""
    b = np.zeros(X.shape[1])
    ybar = np.sum(w * y) / np.sum(w)
    if fam == POISSON:
        b[-1] = np.log(max(ybar, 1e-8)) - np.mean(o)
    elif fam == LOGIT:
        p = min(max(ybar, 1e-6), 1 - 1e-6)
        b[-1] = np.log(p / (1 - p)) - np.mean(o)
    return b


def shifted_start(b0, X, o, w, target, fam):
    """Full-model coefficients with the intercept moved so that the starting fit
    reproduces the weighted mean of the target."""
    b = np.asarray(b0, dtype=float).copy()
    if fam == GAUSSIAN:
        return b
    eta = X @ b + o
    if fam == POISSON:
        mx = np.max(eta)
        b[-1] += np.log(np.sum(w * target)) - (mx + np.log(np.sum(w * np.exp(eta - mx))))
    else:
        tbar = min(max(np.sum(w * target) / np.sum(w), 1e-6), 1 - 1e-6)
        b[-1] += np.log(tbar / (1 - tbar)) - np.sum(w * eta) / np.sum(w)
    return b


# ----------------------------------------------------------------------------- variances
def _vclu(F, ids):
    _, inv = np.unique(ids, return_inverse=True)
    S = np.zeros((inv.max() + 1, F.shape[1]))
    np.add.at(S, inv, F)
    G = S.shape[0]
    return (G / (G - 1)) * (S.T @ S)


def variance(F, vt, w, fweights=False, c1=None, c2=None, c12=None, strata=None, psu=None):
    """Variance of linear statistics with sum-scale influence matrix ``F``.

    vt: "robust", "cluster" (one way), "cluster2" (two way) or "survey".
    Returns (V, df); df is finite only for survey designs.
    """
    if vt == "robust":
        if fweights:
            n = np.sum(w)
            return (n / (n - 1)) * (F.T @ (F / w[:, None])), np.inf
        n = F.shape[0]
        return (n / (n - 1)) * (F.T @ F), np.inf
    if vt == "cluster":
        return _vclu(F, c1), np.inf
    if vt == "cluster2":
        return _vclu(F, c1) + _vclu(F, c2) - _vclu(F, c12), np.inf
    # survey linearisation: sum within PSUs, centre within strata
    st = np.zeros(F.shape[0], dtype=int) if strata is None else strata
    keys = np.stack([st, psu], axis=1)
    ukeys, inv = np.unique(keys, axis=0, return_inverse=True)
    inv = np.asarray(inv).ravel()
    S = np.zeros((ukeys.shape[0], F.shape[1]))
    np.add.at(S, inv, F)
    V = np.zeros((F.shape[1], F.shape[1]))
    hs = ukeys[:, 0]
    strata_levels = np.unique(hs)
    df = ukeys.shape[0] - strata_levels.size
    for h in strata_levels:
        Sh = S[hs == h]
        nh = Sh.shape[0]
        if nh < 2:
            # like svy's default: a single-PSU stratum gives no variance estimate
            return np.full_like(V, np.nan), df
        Sh = Sh - Sh.mean(axis=0)
        V += (nh / (nh - 1)) * (Sh.T @ Sh)
    return V, df


# ----------------------------------------------------------------------------- decomposition
@dataclass
class CoreResult:
    """Raw output of :func:`decompose_arrays`; see :class:`glmdecomp.Decomposition`."""
    contrib: np.ndarray
    V: np.ndarray            # (K+1) x (K+1): contributions, then the change
    b_base: float
    b_full: float
    check: float
    alone: np.ndarray
    naive: np.ndarray
    wlin: np.ndarray
    secant: np.ndarray
    df: float
    mcse: float
    values: dict = field(default_factory=dict)   # v(S) by bitmask, for the subsets computed
    n: int = 0


def decompose_arrays(y, X, Z, sizes, w=None, o=None, family="poisson", game="omit",
                     vce="robust", c1=None, c2=None, c12=None, strata=None, psu=None,
                     fweights=False, permutations=0, rng=None, se=True) -> CoreResult:
    """Decompose the change in the focal coefficient (column 0 of ``X``).

    Parameters
    ----------
    y : (n,) outcome.
    X : (n, p) base design; focal variable first, intercept last.
    Z : (n, q) added covariates; groups occupy consecutive columns.
    sizes : number of columns in each group, in order (sum must equal q).
    w, o : weights and offset (default ones and zeros).
    family : "gaussian", "poisson" or "logit".
    game : "omit" (the omission game; default) or "include".
    vce : "robust", "cluster", "cluster2" or "survey".
    c1, c2, c12 : integer cluster codes (first, second, and their intersection).
    strata, psu : integer survey codes (psu codes need only be unique within strata).
    fweights : treat ``w`` as frequency weights in the robust variance.
    permutations : 0 for exact Shapley values; otherwise the number of random orders.
    rng : numpy Generator for the random orders.
    se : compute influence functions and the variance matrix.
    """
    fam = FAMILIES[family]
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    Z = np.asarray(Z, float)
    n, p = X.shape
    w = np.ones(n) if w is None else np.asarray(w, float)
    o = np.zeros(n) if o is None else np.asarray(o, float)
    sizes = list(sizes)
    K = len(sizes)
    D = np.hstack([X, Z])
    starts = np.concatenate([[0], np.cumsum(sizes)[:-1]]).astype(int)
    j = 0
    include = game == "include"

    bbase = fit(y, X, o, w, start_values(y, X, o, w, fam), fam)
    theta = fit(y, D, o, w, np.concatenate([bbase, np.zeros(Z.shape[1])]), fam)
    eta = D @ theta + o
    muh, dmuh = mu(eta, fam), dmu(eta, fam)
    beta = theta[:p]
    check = fit(muh, X, o, w, bbase, fam)[j] - bbase[j]

    IFth = None
    if se:
        IFth = ((w * (y - muh))[:, None] * D) @ ginv(_cross(D, w * dmuh, D))

    H = np.zeros((n, K))
    gcols = []
    for k in range(K):
        idx = np.arange(p + starts[k], p + starts[k] + sizes[k])
        gcols.append(idx)
        H[:, k] = D[:, idx] @ theta[idx]

    vv = {0: 0.0}
    IFS = {0: np.zeros(n)} if se else {}

    def coalition(s):
        """Value v(S) and its influence function for subset bitmask s."""
        colT = np.zeros(D.shape[1], bool)
        colO = np.zeros(D.shape[1], bool)
        colT[:p] = True
        oS = o.copy()
        if not include:
            for k in range(K):
                colT[gcols[k]] = True
                if not (s >> k) & 1:
                    oS = oS + H[:, k]
                    colO[gcols[k]] = True
            target, dtarget = muh, dmuh
        else:
            etaT = X @ beta + o
            for k in range(K):
                if (s >> k) & 1:
                    colT[gcols[k]] = True
                    etaT = etaT + H[:, k]
            target, dtarget = mu(etaT, fam), dmu(etaT, fam)
        b = fit(target, X, oS, w, shifted_start(beta, X, oS, w, target, fam), fam)
        vv[s] = b[j] - beta[j]
        if not se:
            return
        etab = X @ b + oS
        dmub = dmu(etab, fam)
        a = ginv(_cross(X, w * dmub, X))[:, j]
        C = _cross(X, w * dtarget, D * colT) - _cross(X, w * dmub, D * colO)
        g = (w * (target - mu(etab, fam)))[:, None] * X
        IFS[s] = g @ a + IFth @ (C.T @ a) - IFth[:, j]

    nS = 2 ** K
    phi = np.zeros(K)
    IFphi = np.zeros((n, K)) if se else None
    mcse = np.nan
    if permutations == 0:
        for s in range(1, nS):
            coalition(s)
        for s in range(nS):
            size = bin(s).count("1")
            for k in range(K):
                if not (s >> k) & 1:
                    wgt = exp(lgamma(size + 1) + lgamma(K - size) - lgamma(K + 1))
                    s2 = s | (1 << k)
                    phi[k] += wgt * (vv[s2] - vv[s])
                    if se:
                        IFphi[:, k] += wgt * (IFS[s2] - IFS[s])
    else:
        rng = np.random.default_rng() if rng is None else rng
        draws = np.zeros((permutations, K))
        for pp in range(permutations):
            s = 0
            for k in rng.permutation(K):
                s2 = s | (1 << int(k))
                if s2 not in vv:
                    coalition(s2)
                draws[pp, k] = vv[s2] - vv[s]
                if se:
                    IFphi[:, k] += (IFS[s2] - IFS[s]) / permutations
                s = s2
        phi = draws.mean(axis=0)
        if permutations > 1:
            mcse = float(np.max(draws.std(axis=0, ddof=1) / np.sqrt(permutations)))
    if nS - 1 not in vv:
        coalition(nS - 1)

    # singletons and the three one-step allocations
    Pu = ginv(_cross(X, w, X))
    Pw = ginv(_cross(X, w * dmuh, X))
    etab = X @ bbase + o
    de = eta - etab
    near = np.abs(de) < 1e-8 * (1 + np.abs(eta))
    with np.errstate(divide="ignore", invalid="ignore"):
        sec = np.where(near, dmu((eta + etab) / 2, fam), (mu(eta, fam) - mu(etab, fam)) / np.where(near, 1, de))
    Psec = ginv(_cross(X, w * sec, X))
    alone, naive, wlin, secant = (np.zeros(K) for _ in range(4))
    for k in range(K):
        s = 1 << k
        if s not in vv:
            coalition(s)
        alone[k] = vv[s]
        naive[k] = (Pu @ (X.T @ (w * H[:, k])))[j]
        wlin[k] = (Pw @ (X.T @ (w * dmuh * H[:, k])))[j]
        secant[k] = (Psec @ (X.T @ (w * sec * H[:, k])))[j]

    if se:
        F = np.column_stack([IFphi, IFS[nS - 1]])
        V, df = variance(F, vce, w, fweights, c1, c2, c12, strata, psu)
    else:
        V, df = np.full((K + 1, K + 1), np.nan), np.inf

    return CoreResult(contrib=phi, V=V, b_base=float(bbase[j]), b_full=float(beta[j]),
                      check=float(check), alone=alone, naive=naive, wlin=wlin, secant=secant,
                      df=float(df), mcse=mcse, values=dict(vv), n=n)
