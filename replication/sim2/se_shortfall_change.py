"""Standard error of the total change: how the shortfall behaves with n, and why.

Total change only (two fits per replicate), so many replicates are cheap.
For each design and n it stores, per replicate:
  est    the change
  se     the usual sandwich standard error (as in glmdecomp)
  se0    the same formula at the population parameters and population matrices:
         no estimation error, so any shortfall of se0 is tail sampling alone
  se3    residuals divided by (1 - leverage), the HC3-type jackknife approximation
  sej    a delete-a-group jackknife with 50 groups (only if JACK is given)
  top    share of the estimated variance from the 1% of observations with the
         largest squared influence
usage: python sim2/se_shortfall_change.py SCEN N REPS [jack]
       python sim2/se_shortfall_change.py SCEN pop 40     (run first)
"""
import os, sys, time
from multiprocessing import Pool
import numpy as np
from se_shortfall import draw, ROOT
from glmdecomp.core import fit, start_values, ginv, _cross
OUT = ROOT / "sim2" / "results"
ones = np.ones


def two(y, X, D):
    n = len(y); w = ones(n); o = np.zeros(n); p = X.shape[1]
    b = fit(y, X, o, w, start_values(y, X, o, w, 1), 1)
    t = fit(y, D, o, w, np.concatenate([b, np.zeros(D.shape[1] - p)]), 1)
    return b, t


def infl(y, X, D, b, t, Ai=None, Hi=None):
    """Influence values of the change; matrices on the per-observation scale."""
    n = len(y); mb = np.exp(X @ b); mf = np.exp(D @ t)
    if Ai is None:
        Ai = ginv(_cross(X, mb, X) / n); Hi = ginv(_cross(D, mf, D) / n)
    f0 = (y - mb) * (X @ Ai[:, 0]); f1 = (y - mf) * (D @ Hi[:, 0])
    return f0 - f1, f0, f1, mb, mf, Ai, Hi


def pop(a):
    scen, s = a
    y, X, Z = draw(np.random.default_rng([7, s, len(scen)]), 500_000, scen)
    D = np.hstack([X, Z]); b, t = two(y, X, D)
    f, *_, Ai, Hi = infl(y, X, D, b, t)
    return b, t, Ai, Hi, (f ** 2).mean(), (f ** 4).mean()


def one(a):
    scen, n, s, jack = a
    rng = np.random.default_rng([11, s, n, len(scen)])
    y, X, Z = draw(rng, n, scen); D = np.hstack([X, Z])
    b, t = two(y, X, D)
    f, f0, f1, mb, mf, Ai, Hi = infl(y, X, D, b, t)
    lb = mb * ((X @ Ai) * X).sum(1) / n; lf = mf * ((D @ Hi) * D).sum(1) / n
    f3 = f0 / (1 - lb) - f1 / (1 - lf)
    g = infl(y, X, D, PB, PT, PA, PH)[0]
    sq = f ** 2; k = n // 100
    sej = np.nan
    if jack:
        G = 50; id = rng.permutation(n) % G
        v = np.empty(G)
        for h in range(G):
            i = id != h; bb, tt = two(y[i], X[i], D[i]); v[h] = bb[0] - tt[0]
        sej = np.sqrt((G - 1) / G * ((v - (b[0] - t[0])) ** 2).sum())
    return b[0] - t[0], np.sqrt(sq.sum() / n / (n - 1)), np.sqrt((g ** 2).mean() / n), np.sqrt((f3 ** 2).sum()) / n, sej, np.partition(sq, n - k)[n - k:].sum() / sq.sum()


def init(scen):
    global PB, PT, PA, PH
    z = np.load(OUT / f"sechange_pop_{scen}.npz"); PB, PT, PA, PH = z["b"], z["t"], z["A"], z["H"]


if __name__ == "__main__":
    scen, W = sys.argv[1], int(os.environ.get("WORKERS", 8))
    t0 = time.time()
    if sys.argv[2] == "pop":
        with Pool(W) as p: r = p.map(pop, [(scen, i) for i in range(int(sys.argv[3]))])
        m = [np.mean([x[j] for x in r], axis=0) for j in range(6)]
        np.savez(OUT / f"sechange_pop_{scen}.npz", b=m[0], t=m[1], A=m[2], H=m[3], v=m[4], v4=m[5], vs=[x[4] for x in r])
        print(scen, "asy sd*sqrt(n)", np.sqrt(m[4]).round(4), "kurtosis of influence", (m[5] / m[4] ** 2).round(0), f"{time.time()-t0:.0f}s"); sys.exit()
    n, reps, jack = int(sys.argv[2]), int(sys.argv[3]), len(sys.argv) > 4
    with Pool(W, initializer=init, initargs=(scen,)) as p:
        A = np.array(p.map(one, [(scen, n, i, jack) for i in range(reps)], chunksize=16))
    np.save(OUT / f"sechange_{scen}_{n}{'_jack' if jack else ''}.npy", A)
    e = A[:, 0]; sd = e.std(ddof=1); asy = float(np.sqrt(np.load(OUT / f"sechange_pop_{scen}.npz")["v"] / n))
    k = ((e - e.mean()) ** 4).mean() / e.var() ** 2; mc = np.sqrt((k - 1) / 4 / reps)
    print(f"{scen} n={n} reps={reps} {time.time()-t0:.0f}s sd/asy {sd/asy:.3f} (mc {mc:.3f}) top1% {A[:,5].mean():.2f}")
    for nm, s in zip(("se", "se0", "se3", "sej"), A[:, 1:5].T):
        if np.isfinite(s).all(): print(f"  {nm:4s} mean/sd {s.mean()/sd:.3f} rms/sd {np.sqrt((s**2).mean())/sd:.3f} mean/asy {s.mean()/asy:.3f} median/asy {np.median(s)/asy:.3f} P(<asy) {(s<asy).mean():.2f} cover {100*(abs(e-e.mean())<1.96*s).mean():.1f}")
