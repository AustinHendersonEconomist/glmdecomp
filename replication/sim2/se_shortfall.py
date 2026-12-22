"""Why are the analytic standard errors too small in the strong-effects and
heavy-tailed designs?  (Round-4 check, December 2026.)

For each design and sample size, compares three things for every contribution
and for the total change:
  sd        the actual sampling standard deviation over many replicates
  asy       the asymptotic standard deviation, sqrt(E[IF^2]/n), from large samples
  se        the usual (HC1-type) influence-function standard error
  se3       the same with each residual divided by (1 - leverage) of its own fit
            (the one-step approximation to the delete-one jackknife, as in HC3)
  sej       a delete-a-group jackknife (optional; 50 random groups)
The designs are those of sim2_programs.do, written in NumPy.

usage: python sim2/se_shortfall.py SCEN N REPS [jack]
"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import time
from math import factorial
from multiprocessing import Pool
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for sub in ("../python/src",):
    sys.path.insert(0, str(ROOT / sub))
from glmdecomp.core import fit, start_values, shifted_start, ginv, _cross

SIZES = {"strong": [1, 1, 2, 1], "heavy": [1, 1, 2, 1], "count": [1, 1, 2, 1]}
ex = lambda v: 1 / (1 + np.exp(-v))


def draw(rng, n, scen):
    age = 1 + np.floor(3 * rng.random(n))
    u = rng.standard_normal(n)
    if scen in ("strong", "count"):
        s = 2 if scen == "strong" else 1
        x = (rng.random(n) < ex(-0.7 + 0.9 * u)) * 1.0
        z1 = 0.5 * s * u + 0.4 * s * x + rng.standard_normal(n)
        z2 = (rng.random(n) < ex(-0.5 + 0.6 * s * u + 0.5 * s * x)) * 1.0
        z3 = 1.0 + (rng.random(n) < ex(-0.3 + 0.5 * s * u)) + (rng.random(n) < ex(-0.8 + 0.6 * s * x))
        z4 = rng.standard_normal(n)
        lin = 0.4 * x + 0.25 * s * z1 + 0.4 * s * z2 + 0.2 * s * (z3 == 2) + 0.4 * s * (z3 == 3) + 0.3 * z4 + 0.1 * age
        y = rng.poisson(np.exp(-0.5 + lin) * rng.gamma(1.0, 1.0, n)).astype(float)
    else:
        x = (rng.random(n) < ex(-0.5 + 1.0 * u)) * 1.0
        z1 = 0.9 * u + 0.6 * x + 0.6 * rng.standard_normal(n)
        z2 = 0.7 * z1 + 0.5 * x + 0.6 * rng.standard_normal(n)
        z3 = 1.0 + (rng.random(n) < ex(-0.3 + 1.0 * u)) + (rng.random(n) < ex(-0.8 + 1.0 * z1))
        z4 = 0.5 * z2 + rng.standard_normal(n)
        lin = 0.4 * x + 0.8 * z1 + 0.6 * z2 + 0.6 * (z3 == 2) + 1.2 * (z3 == 3) + 0.4 * z4 + 0.1 * age
        y = rng.poisson(np.exp(-1 + lin)).astype(float)
    X = np.column_stack([x, age == 2, age == 3, np.ones(n)]).astype(float)
    Z = np.column_stack([z1, z2, z3 == 2, z3 == 3, z4]).astype(float)
    return y, X, Z


def decomp(y, X, Z, sizes, se=True):
    """Contributions, then the change; influence matrices without and with the
    leverage correction. Poisson, no weights or offset, exact Shapley values."""
    n, p = X.shape
    K = len(sizes)
    w, o = np.ones(n), np.zeros(n)
    D = np.hstack([X, Z])
    bb = fit(y, X, o, w, start_values(y, X, o, w, 1), 1)
    th = fit(y, D, o, w, np.concatenate([bb, np.zeros(Z.shape[1])]), 1)
    mu = np.exp(D @ th)
    st = np.concatenate([[0], np.cumsum(sizes)[:-1]]).astype(int) + p
    cols = [np.arange(st[k], st[k] + sizes[k]) for k in range(K)]
    H = np.column_stack([D[:, c] @ th[c] for c in cols])
    if se:
        Hi = ginv(_cross(D, mu, D))
        lev = mu * np.einsum("ij,jk,ik->i", D, Hi, D)
        T = ((y - mu)[:, None] * D) @ Hi
        T3 = T / (1 - lev)[:, None]
    v = np.zeros(2 ** K)
    I = np.zeros((2 ** K, n)); I3 = np.zeros((2 ** K, n))
    for s in range(1, 2 ** K):
        keep = [k for k in range(K) if not (s >> k) & 1]
        r = H[:, keep].sum(1)
        b = fit(mu, X, r, w, shifted_start(th[:p], X, r, w, mu, 1), 1)
        v[s] = b[0] - th[0]
        if se:
            ms = np.exp(X @ b + r)
            Ai = ginv(_cross(X, ms, X))
            a = X @ Ai[:, 0]
            lv = ms * np.einsum("ij,jk,ik->i", X, Ai, X)
            c = np.concatenate([cols[k] for k in keep]) if keep else np.array([], int)
            B = (a * ms) @ D[:, c]
            e = (y - ms) * a
            I[s] = e - T[:, c] @ B - T[:, 0]
            I3[s] = e / (1 - lv) - T3[:, c] @ B - T3[:, 0]
    phi = np.zeros(K + 1); F = np.zeros((n, K + 1)); F3 = np.zeros((n, K + 1))
    for s in range(2 ** K):
        m = bin(s).count("1")
        for k in range(K):
            if not (s >> k) & 1:
                g = factorial(m) * factorial(K - m - 1) / factorial(K)
                q = s | 1 << k
                phi[k] += g * (v[q] - v[s])
                if se:
                    F[:, k] += g * (I[q] - I[s]); F3[:, k] += g * (I3[q] - I3[s])
    phi[K] = v[-1]; F[:, K] = I[-1]; F3[:, K] = I3[-1]
    return phi, F, F3


def one(a):
    scen, n, seed, jack = a
    rng = np.random.default_rng([seed, n, len(scen)])
    y, X, Z = draw(rng, n, scen)
    sz = SIZES[scen]
    phi, F, F3 = decomp(y, X, Z, sz)
    se = np.sqrt((F ** 2).sum(0) * n / (n - 1)); se3 = np.sqrt((F3 ** 2).sum(0))
    sq = F[:, -1] ** 2
    top = np.sort(sq)[::-1][: max(1, n // 100)].sum() / sq.sum()
    sej = np.full(len(phi), np.nan)
    if jack:
        G = 50
        g = rng.permutation(n) % G
        P = np.array([decomp(y[g != h], X[g != h], Z[g != h], sz, se=False)[0] for h in range(G)])
        sej = np.sqrt((G - 1) / G * ((P - phi) ** 2).sum(0))
    return np.concatenate([phi, se, se3, sej, [top]])


def asy(a):
    scen, seed = a
    n = 400_000
    y, X, Z = draw(np.random.default_rng([99, seed, len(scen)]), n, scen)
    phi, F, _ = decomp(y, X, Z, SIZES[scen])
    return np.concatenate([phi, n * (F ** 2).sum(0), n * n * (F ** 4).mean(0) * n / 1.0 / n])


if __name__ == "__main__":
    scen, n, reps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    jack = len(sys.argv) > 4
    out = ROOT / "sim2" / "results"
    t = time.time()
    with Pool(int(os.environ.get("WORKERS", 10))) as pool:
        f = out / f"seshort_asy_{scen}.npy"
        if n == 0:
            A = np.array(pool.map(asy, [(scen, i) for i in range(reps)])); np.save(f, A)
            print(scen, "asy", np.sqrt(A[:, 5:10].mean(0)).round(4), "spread", (A[:, 5:10].std(0) / A[:, 5:10].mean(0)).round(3), round(time.time() - t))
            sys.exit()
        R = np.array(pool.map(one, [(scen, n, i, jack) for i in range(reps)], chunksize=8))
    np.save(out / f"seshort_{scen}_{n}{'_jack' if jack else ''}.npy", R)
    est, se, se3, sej = R[:, :5], R[:, 5:10], R[:, 10:15], R[:, 15:20]
    sd = est.std(0, ddof=1)
    print(f"{scen} n={n} reps={reps} {time.time()-t:.0f}s top1%share={R[:,20].mean():.2f}")
    for nm, s in (("se", se), ("se3", se3), ("sej", sej)):
        if np.isnan(s).all(): continue
        print(f"  {nm:4s} mean ratio", (s.mean(0) / sd).round(3), "rms ratio", (np.sqrt((s ** 2).mean(0)) / sd).round(3),
              "cover", (100 * (abs(est - est.mean(0)) < 1.96 * s).mean(0)).round(1))
