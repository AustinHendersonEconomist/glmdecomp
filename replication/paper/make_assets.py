"""Generate every number, table and figure the paper uses from the saved results.

Single source of truth: the manuscript never types a result. It \\input{}s
latex/numbers.tex (macros), latex/tables/*.tex and latex/figures/*.pdf, all
written here from sim2/results and applications/results (round 2, glmdecomp 0.4.3).
"""
from pathlib import Path
import json
import re
import sys
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import expit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent.parent
SR, AR = ROOT / "sim2" / "results", ROOT / "applications" / "results"
L = ROOT / "paper" / "latex"
(L / "tables").mkdir(parents=True, exist_ok=True)
(L / "figures").mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "sim2"))
import summarise_sim2  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.edgecolor": "#5b6670", "axes.linewidth": 0.6,
                     "xtick.color": "#3b444b", "ytick.color": "#3b444b", "text.color": "#1d2327"})
# Categorical hues in fixed order, one per method
C = {"phi": "#2a78d6", "inc": "#1f9e89", "alone": "#7a5cc4", "wlin": "#d08a00", "naive": "#d1495b"}
macros = {}


def m(name, val):
    macros[name] = val


def num(x, d=3):
    if x is None or not np.isfinite(x):
        return "--"
    if abs(x) < 0.5 * 10 ** (-d):
        x = 0.0
    s = f"{x:.{d}f}"
    return "$-$" + s[1:] if s.startswith("-") else s


def pct(x, d=1):
    return num(x, d)


def ints(x):
    return f"{int(round(x)):,}"


def sim_assets():
    global P, Q, X, E
    # ============================ simulation ============================
    summarise_sim2.main()
    P = pd.read_csv(SR / "summary_perf.csv")
    Q = pd.read_csv(SR / "summary_pop.csv").set_index("scen")
    X = json.loads((SR / "summary_extra.json").read_text())

    LAB = {"bin15": "Binary, 15\\%", "common": "Binary, 40\\%", "count": "Overdispersed counts",
           "strong": "Strong effects (counts)", "logit": "Binary, logit link", "rare": "Binary, 3\\%",
           "smalln": "Binary, 15\\%, small $n$", "confound": "Pure confounding", "mediate": "Pure mediation",
           "ordered": "Ordered mediators", "heavy": "Heavy-tailed (PPML-like)", "many": "Ten groups",
           "cluster": "Clustered", "survey": "Survey (2 PSUs/stratum)",
           "basecont": "Continuous base covariate"}
    ORDER = ["bin15", "common", "rare", "smalln", "count", "strong", "heavy", "logit", "confound", "mediate",
             "ordered", "basecont", "cluster", "survey", "many"]
    have = [s for s in ORDER if s in Q.index]
    DESC = {"bin15": ("Log", "Mixed"), "common": ("Log", "Mixed"), "rare": ("Log", "Mixed"), "smalln": ("Log", "Mixed"),
            "count": ("Log", "Mixed"), "strong": ("Log", "Mixed, effects doubled"), "heavy": ("Log", "Correlated chain, large effects"),
            "logit": ("Logit", "Mixed"), "confound": ("Log", "$z\\to x_j$, $z\\to y$"), "mediate": ("Log", "$x_j\\to z\\to y$"),
            "ordered": ("Log", "$x_j\\to z_1\\to z_2\\to y$, $x_j\\to z_2$"), "cluster": ("Log", "Mixed, $x_j$ by cluster"),
            "basecont": ("Log", "Mixed, continuous base covariate"),
            "survey": ("Log", "Mixed, strata $\\times$ 2 PSUs, weights"), "many": ("Log", "Mixed, $K=10$")}
    with open(L / "tables" / "sim_design.tex", "w") as f:
        f.write("\\begin{tabular}{@{}llllrr@{}}\n\\toprule\nScenario & Link & Structure & $K$ & $n$ & Replicates\\\\\n\\midrule\n")
        for s in have:
            ns = sorted(int(k.split("_")[1]) for k in X if k.startswith(s + "_"))
            reps = sorted({X[f"{s}_{n}"]["reps"] for n in ns})
            f.write(f"{LAB[s]} & {DESC[s][0]} & {DESC[s][1]} & {int(Q.loc[s, 'K'])} & "
                    f"{', '.join(f'{n:,}' for n in ns)} & {', '.join(f'{r:,}' for r in reps)}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")

    with open(L / "tables" / "sim_targets.tex", "w") as f:
        f.write("\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\nScenario & $\\Delta^\\circ$ & $\\phi^\\circ_1$ & $\\phi^\\circ_2$ & $\\phi^\\circ_3$ & $\\phi^\\circ_4$ & Largest MCSE\\\\\n\\midrule\n")
        for s in have:
            if s == "many":
                continue
            K = int(Q.loc[s, "K"])
            cells = [num(Q.loc[s, f"phi{k}"], 4) if k <= K else "" for k in range(1, 5)]
            mc = max([Q.loc[s, "change_mcse"]] + [Q.loc[s, f"phi{k}_mcse"] for k in range(1, K + 1)])
            f.write(f"{LAB[s]} & {num(Q.loc[s, 'change'], 4)} & " + " & ".join(cells) + f" & {num(mc, 4)}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    m("simPopDraws", str(int(Q["draws"].max())))

    # --- performance of the proposed estimator
    rows = []
    for (s, n), d in P.groupby(["scen", "n"]):
        ch = d[d.item == "change"].iloc[0]
        g = d[d.item != "change"]
        T = abs(Q.loc[s, "change"])
        rows.append(dict(scen=s, n=n, reps=int(ch.reps), ch_bias=ch.rel_bias, ch_ratio=ch.se_ratio, ch_cov=100 * ch.coverage,
                         g_bias=g.rel_bias.abs().max(), g_ratio_lo=g.se_ratio.min(), g_ratio_hi=g.se_ratio.max(),
                         g_cov_lo=100 * g.coverage.min(), g_cov_hi=100 * g.coverage.max(), g_rmse=g.rel_rmse.mean()))
    R = pd.DataFrame(rows)
    R["o"] = R.scen.map({s: i for i, s in enumerate(ORDER)})
    R = R.sort_values(["o", "n"])
    with open(L / "tables" / "sim_perf.tex", "w") as f:
        f.write("\\begin{tabular}{@{}lrrrrrrrr@{}}\n\\toprule\n")
        f.write(" & & \\multicolumn{3}{c}{Total change $\\hat\\Delta$} & \\multicolumn{4}{c}{Group contributions $\\hat\\phi_k$}\\\\\n")
        f.write("\\cmidrule(lr){3-5}\\cmidrule(l){6-9}\n")
        f.write("Scenario & $n$ & Bias & SE ratio & Cover. & Max $|$bias$|$ & SE ratio & Coverage & RMSE\\\\\n\\midrule\n")
        for r in R.itertuples():
            f.write(f"{LAB[r.scen]} & {r.n:,} & {pct(r.ch_bias)} & {num(r.ch_ratio, 2)} & {pct(r.ch_cov)} & {pct(r.g_bias)} & "
                    f"{num(r.g_ratio_lo, 2)}--{num(r.g_ratio_hi, 2)} & {pct(r.g_cov_lo)}--{pct(r.g_cov_hi)} & {pct(r.g_rmse)}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    gp = P[P.item != "change"]
    relmc = 100 * P.bias_mcse / P.scen.map(lambda s: abs(Q.loc[s, "change"]))
    m("simMaxAbsBias", pct(P.rel_bias.abs().max()))
    m("simMaxBiasMcse", pct(relmc.max()))
    big = P[P.n >= 1000]
    m("simCovLo", pct(100 * big.coverage.min()))
    m("simCovHi", pct(100 * big.coverage.max()))
    # excluding the group whose contribution is zero by construction (z4 in the
    # mixed, confounding and mediation scenarios)
    null = (big.item == "g4") & ~big.scen.isin(["heavy", "many", "ordered"])
    m("simCovNonnullLo", pct(100 * big[~null].coverage.min()))
    m("simCovNonnullHi", pct(100 * big[~null].coverage.max()))
    m("simRatioLo", num(big.se_ratio.min(), 2))
    m("simRatioHi", num(big.se_ratio.max(), 2))
    lo = big.loc[big.se_ratio.idxmin()]
    m("simRatioLoScen", LAB[lo.scen].lower().replace("ppml", "PPML") + f" scenario ($n={int(lo.n):,}$)")
    m("simRatioRmsLo", num(big.se_ratio_rms.min(), 2))
    st = P[(P.scen == "strong") & (P.item == "change")].set_index("n")
    if len(st) == 2:
        m("simStrongRatioChOne", num(st.loc[1000, "se_ratio"], 2))
        m("simStrongRatioChFive", num(st.loc[5000, "se_ratio"], 2))
        m("simStrongRmsChFive", num(st.loc[5000, "se_ratio_rms"], 2))
    sv = P[P.scen == "survey"]
    m("simSurveyCovLo", pct(100 * sv.coverage.min()))
    m("simSurveyCovHi", pct(100 * sv.coverage.max()))
    m("simReps", ints(P.reps.max()))
    m("simCovMcse", pct(100 * np.sqrt(0.95 * 0.05 / P.reps.max())))
    for s in ("smalln", "heavy", "rare", "logit"):
        d = P[P.scen == s]
        if len(d):
            t = s.capitalize()
            m(f"sim{t}CovLo", pct(100 * d.coverage.min()))
            m(f"sim{t}CovHi", pct(100 * d.coverage.max()))
            m(f"sim{t}RatioLo", num(d.se_ratio.min(), 2))
            m(f"sim{t}RatioHi", num(d.se_ratio.max(), 2))
            m(f"sim{t}MaxBias", pct(d.rel_bias.abs().max()))
    chk = max(v["max_check"] for k, v in X.items() if k != "svyboot")
    mant, ex = f"{chk:.0e}".split("e")
    m("simMaxCheck", f"{mant}\\times 10^{{{int(ex)}}}")
    m("simSecsMedian", num(np.median([v["secs_median"] for k, v in X.items() if k != "svyboot" and not k.startswith("many")]), 2))
    capped = [Q.loc[s, "capped"] for s in Q.index if Q.loc[s, "capped"] > 0]
    m("simCapMax", pct(100 * max(capped) if capped else 0, 2))

    # --- estimands: how far each alternative lies from the Shapley target (population values)
    EST = [s for s in ["bin15", "common", "rare", "count", "strong", "heavy", "logit", "confound", "mediate", "ordered",
                       "basecont"] if s in Q.index]
    ALT = ["inc", "alone", "wlin", "naive", "first", "last"]
    SEC = {}
    for f in SR.glob("secpop_*.dta"):
        d = pd.read_stata(f)
        SEC[d.scen.iloc[0]] = d
    def secdep(sc):
        d = SEC.get(sc)
        if d is None:
            return np.nan
        return 100 * (d.secant - d.phi).abs().max() / abs(d.change.iloc[0])
    est_rows = []
    with open(L / "tables" / "sim_estimands.tex", "w") as f:
        f.write("\\begin{tabular}{@{}lrrrrrrrrrr@{}}\n\\toprule\n")
        f.write(" & & \\multicolumn{7}{c}{Largest $|$departure from $\\phi^\\circ_k|$, \\% of $|\\Delta^\\circ|$} & \\multicolumn{2}{c}{Error in the sum, \\%}\\\\\n")
        f.write("\\cmidrule(lr){3-9}\\cmidrule(l){10-11}\n")
        f.write("Scenario & Non-add. & Secant & Incl. & Single & W.\\ lin. & Prod. & First & Last & W.\\ lin. & Prod.\\\\\n\\midrule\n")
        for s in EST:
            K = int(Q.loc[s, "K"])
            T = abs(Q.loc[s, "change"])
            nonadd = 100 * (Q.loc[s, "change"] - sum(Q.loc[s, f"alone{k}"] for k in range(1, K + 1))) / T
            dep = {a: 100 * max(abs(Q.loc[s, f"{a}{k}"] - Q.loc[s, f"phi{k}"]) for k in range(1, K + 1)) / T for a in ALT}
            sums = {a: 100 * (sum(Q.loc[s, f"{a}{k}"] for k in range(1, K + 1)) - Q.loc[s, "change"]) / T for a in ("wlin", "naive")}
            est_rows.append(dict(scen=s, nonadd=nonadd, **{f"d_{a}": v for a, v in dep.items()}, **{f"s_{a}": v for a, v in sums.items()}))
            est_rows[-1]["d_secant"] = secdep(s)
            f.write(f"{LAB[s]} & {pct(nonadd)} & {pct(secdep(s))} & " + " & ".join(pct(dep[a]) for a in ALT) +
                    f" & {pct(sums['wlin'])} & {pct(sums['naive'])}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    E = pd.DataFrame(est_rows).set_index("scen")
    if "d_secant" in E and E.d_secant.notna().any():
        modsec = [x for x in ["bin15", "common", "rare", "count", "confound", "mediate"] if x in E.index]
        m("simSecModMax", pct(E.loc[modsec, "d_secant"].max()))
        m("simSecMax", pct(E.d_secant.max()))
        m("simSecMaxScen", LAB[E.d_secant.idxmax()].lower().replace("ppml", "PPML"))
    mod = [s for s in ["bin15", "common", "rare", "count", "confound", "mediate"] if s in E.index]
    if mod:
        m("simNaiveModMax", pct(E.loc[mod, "d_naive"].max()))
        m("simWlinModMax", pct(E.loc[mod, "d_wlin"].max()))
        m("simIncModMax", pct(E.loc[mod, "d_inc"].max()))
        m("simNonaddModMax", pct(E.loc[mod, "nonadd"].abs().max()))
    for s, t in (("heavy", "Heavy"), ("strong", "Strong"), ("logit", "Logit"), ("basecont", "Basecont")):
        if s in E.index:
            for c in ("d_naive", "d_wlin", "d_inc", "d_alone", "nonadd", "s_naive", "s_wlin"):
                m(f"sim{t}{c.replace('_', '').capitalize()}", pct(E.loc[s, c]))
                if c.startswith("s_"):
                    m(f"sim{t}{c.replace('_', '').capitalize()}Abs", pct(abs(E.loc[s, c])))
    gap = []
    for s in E.index:
        K = int(Q.loc[s, "K"])
        if np.isfinite(Q.loc[s].get("first1", np.nan)):
            gap += [100 * abs(Q.loc[s, f"first{k}"] - Q.loc[s, f"last{k}"]) / abs(Q.loc[s, "change"]) for k in range(1, K + 1)]
    if gap:
        m("simOrderGapMax", pct(max(gap)))
        m("simOrderGapMed", pct(np.median(gap)))
    for s, tag in (("bin15", "Pois"), ("logit", "Logit")):
        if s in Q.index:
            m(f"simZfour{tag}", num(Q.loc[s, "phi4"], 4))
            m(f"simZfour{tag}Pct", pct(100 * Q.loc[s, "phi4"] / Q.loc[s, "change"]))
            m(f"simZfour{tag}Mcse", num(Q.loc[s, "phi4_mcse"], 4))

    # --- mediation truths (closed form and Gauss-Hermite quadrature; the 0.99 probability cap is ignored)
    gh_x, gh_w = np.polynomial.hermite_e.hermegauss(80)
    gh_w = gh_w / gh_w.sum()


    def Ez(fn):
        return float(np.sum(gh_w * fn(gh_x)))


    p2 = lambda x: expit(-0.5 + 0.8 * x)
    q1 = lambda x: expit(-0.3 + 0.5 * x)
    q2 = lambda x: expit(-0.8 + 0.7 * x)
    E3 = lambda x: (1 - q1(x)) * (1 - q2(x)) + (q1(x) * (1 - q2(x)) + (1 - q1(x)) * q2(x)) * np.exp(0.2) + q1(x) * q2(x) * np.exp(0.4)
    med = {1: 0.25 * 0.6, 2: np.log((1 - p2(1) + p2(1) * np.exp(0.4)) / (1 - p2(0) + p2(0) * np.exp(0.4))),
           3: np.log(E3(1) / E3(0)), 4: 0.0}
    g2 = lambda xx, m1: expit(-1 + 0.8 * m1 + 0.3 * xx)
    Yo = lambda m1, pm2: np.exp(0.3 * m1) * (1 - pm2 + pm2 * np.exp(0.6))
    E0 = Ez(lambda e: Yo(e, g2(0, e)))
    E1 = Ez(lambda e: Yo(0.8 + e, g2(0, e)))
    D1 = Ez(lambda e: Yo(0.8 + e, g2(0, 0.8 + e)))
    E2 = Ez(lambda e: Yo(0.8 + e, g2(1, 0.8 + e)))
    ordt = dict(proxone=np.log(E1 / E0), proxtwo=np.log(E2 / E1), distone=np.log(D1 / E0), disttwo=np.log(E2 / D1), tot=np.log(E2 / E0))
    if "mediate" in Q.index:
        q = Q.loc["mediate"]
        with open(L / "tables" / "sim_mediation.tex", "w") as f:
            dsm = SEC.get("mediate")
            # secant population value: the Shapley target plus the secant-Shapley
            # difference within one sample (removes that sample's own noise)
            secv = lambda k: q[f"phi{k}"] + dsm.secant.iloc[k - 1] - dsm.phi.iloc[k - 1]
            msec = lambda k: num(secv(k), 4) if dsm is not None else "--"
            if dsm is not None:
                m("simMedSecMaxErr", num(max(abs(secv(k) - med[k]) for k in range(1, 5)), 4))
                m("simMedSecDiff", num(max(abs(dsm.secant.iloc[k - 1] - dsm.phi.iloc[k - 1]) for k in range(1, 5)), 5))
            f.write("\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\n")
            f.write("Mediator & True $\\log\\mathrm{IE}_k$ & $\\phi^\\circ_k$ & Secant & Inclusion & W.\\ lin. & Product\\\\\n\\midrule\n")
            names = ["$z_1$ (continuous)", "$z_2$ (binary)", "$z_3$ (3 levels)", "$z_4$ (not a mediator)"]
            for k in range(1, 5):
                f.write(f"{names[k-1]} & {num(med[k], 4)} & {num(q[f'phi{k}'], 4)} & {msec(k)} & {num(q[f'inc{k}'], 4)} & "
                        f"{num(q[f'wlin{k}'], 4)} & {num(q[f'naive{k}'], 4)}\\\\\n")
            f.write(f"\\midrule\nTotal & {num(sum(med.values()), 4)} & {num(q['change'], 4)} & & & & \\\\\n")
            f.write("\\bottomrule\n\\end{tabular}\n")
        m("simMedMaxErr", num(max(abs(q[f"phi{k}"] - med[k]) for k in range(1, 5)), 4))
        m("simMedTotTrue", num(sum(med.values()), 3))
        m("simMedTot", num(q["change"], 3))
        m("simMedNaiveMaxErr", num(max(abs(q[f"naive{k}"] - med[k]) for k in range(1, 5)), 4))
    if "ordered" in Q.index:
        o = Q.loc["ordered"]
        for k, v in ordt.items():
            m(f"simOrd{k.capitalize()}", num(v, 3))
        m("simOrdPhiOne", num(o["phi1"], 3))
        m("simOrdPhiTwo", num(o["phi2"], 3))
        m("simOrdChange", num(o["change"], 3))
        m("simOrdFirstOne", num(o["first1"], 3))
        m("simOrdLastOne", num(o["last1"], 3))
        m("simOrdFirstTwo", num(o["first2"], 3))
        m("simOrdLastTwo", num(o["last2"], 3))
    if "confound" in Q.index:
        m("simConfChange", num(Q.loc["confound", "change"], 3))
        for k, w in zip(range(1, 5), ("One", "Two", "Three", "Four")):
            m(f"simConfPhi{w}", num(Q.loc["confound", f"phi{k}"], 3))

    # --- design-based inference and many groups
    with open(L / "tables" / "sim_inference.tex", "w") as f:
        f.write("\\begin{tabular}{@{}llrr@{}}\n\\toprule\nSetting & Variance estimator & $\\hat\\Delta$ & $\\hat\\phi_k$ (range)\\\\\n\\midrule\n")
        d = P[P.scen == "cluster"]
        if len(d):
            ch, g = d[d.item == "change"].iloc[0], d[d.item != "change"]
            f.write(f"Clustered, $n=2{{,}}000$ & Cluster-robust (analytic) & {pct(100 * ch.coverage)} & {pct(100 * g.coverage.min())}--{pct(100 * g.coverage.max())}\\\\\n")
            f.write(f" & Robust, ignoring clusters & {pct(100 * ch.coverage_robust)} & {pct(100 * g.coverage_robust.min())}--{pct(100 * g.coverage_robust.max())}\\\\\n")
            m("simCluRobLo", pct(100 * min(ch.coverage_robust, g.coverage_robust.min())))
            m("simCluRobHi", pct(100 * max(ch.coverage_robust, g.coverage_robust.max())))
            m("simCluLo", pct(100 * min(ch.coverage, g.coverage.min())))
            m("simCluHi", pct(100 * max(ch.coverage, g.coverage.max())))
        if "svyboot" in X:
            sb = X["svyboot"]
            gl = [sb[f"g{k}"] for k in range(1, 5)]
            allv = [sb["change"]] + gl
            f.write(f"Survey, 2 PSUs per stratum & Linearisation, $t$ with design df & {pct(100 * sb['change']['lin'])} & "
                    f"{pct(100 * min(x['lin'] for x in gl))}--{pct(100 * max(x['lin'] for x in gl))}\\\\\n")
            f.write(f" & Stratified PSU bootstrap (percentile) & {pct(100 * sb['change']['boot'])} & "
                    f"{pct(100 * min(x['boot'] for x in gl))}--{pct(100 * max(x['boot'] for x in gl))}\\\\\n")
            m("simSvyReps", ints(sb["change"]["reps"]))
            m("simSvyBootLo", pct(100 * min(x["boot"] for x in allv)))
            m("simSvyBootHi", pct(100 * max(x["boot"] for x in allv)))
            m("simSvyLinLo", pct(100 * min(x["lin"] for x in allv)))
            m("simSvyLinHi", pct(100 * max(x["lin"] for x in allv)))
            m("simSvyWidthRatio", num(np.mean([x["boot_width"] / x["lin_width"] for x in allv]), 2))
            m("simSvyMcse", pct(100 * np.sqrt(0.95 * 0.05 / sb["change"]["reps"])))
        f.write("\\bottomrule\n\\end{tabular}\n")
    if "many" in Q.index:
        m("simManyChange", num(Q.loc["many", "change"], 3))
        m("simManyChangeMcse", num(Q.loc["many", "change_mcse"], 4))
        m("simManyPhiMcseMax", num(max(Q.loc["many", f"phi{k}_mcse"] for k in range(1, 11)), 4))
    dm = P[(P.scen == "many") & (P.item != "change")]
    if len(dm):
        m("simManyMcRel", pct(100 * (dm.mc_rmse / dm.emp_se).max()))
        xm = X["many_2000"]
        m("simManySecs", num(xm["secs_median"], 1))
        m("simManySecsMc", num(xm["secs_mc_median"], 1))
        m("simManyCovLo", pct(100 * P[P.scen == "many"].coverage.min()))
        m("simManyCovHi", pct(100 * P[P.scen == "many"].coverage.max()))

    # --- figure: departures of alternative estimands from the Shapley target
    show = [s for s in ["bin15", "rare", "count", "strong", "heavy", "logit", "confound", "mediate"] if s in Q.index]
    if show:
        alts = [("inc", "Inclusion game", "o"), ("alone", "Singleton", "s"), ("wlin", "Weighted linearisation", "^"),
                ("naive", "Product of coefficients", "D")]
        fig, axes = plt.subplots(1, 4, figsize=(7.2, 0.32 * len(show) + 1.1), sharey=True)
        y = np.arange(len(show))[::-1]
        for j, k in enumerate(range(1, 5)):
            ax = axes[j]
            ax.axvline(0, color="#8a949c", lw=0.8, zorder=0)
            for i, (a, lab, mk) in enumerate(alts):
                vals = [100 * (Q.loc[s, f"{a}{k}"] - Q.loc[s, f"phi{k}"]) / abs(Q.loc[s, "change"]) for s in show]
                ax.scatter(vals, y + (i - 1.5) * 0.17, s=15, marker=mk, facecolors=C[a] if mk == "o" else "white",
                           edgecolors=C[a], linewidths=1.0, label=lab, zorder=3)
            ax.set_title(f"Group {k}", fontsize=8)
            ax.grid(axis="x", color="#e6eaee", lw=0.6, zorder=0)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            if j == 0:
                ax.set_yticks(y)
                ax.set_yticklabels([LAB[s].replace("\\%", "%").replace("$n$", "n") for s in show])
        fig.supxlabel("Departure from the Shapley target $\\phi^\\circ_k$, % of $|\\Delta^\\circ|$ (population values)", fontsize=8)
        h, lab = axes[0].get_legend_handles_labels()
        fig.legend(h, lab, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.55, 1.03))
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        fig.savefig(L / "figures" / "sim_estimands.pdf", bbox_inches="tight")
        plt.close(fig)



def app_assets():
    # ============================ applications ============================
    APPS = [("docvis", "Doctor visits: women vs men (rate ratio)"), ("nhanes", "High blood pressure: Black vs white adults (PR)"),
            ("gravity", "Trade: common language (PPML)"), ("gravityfe", "Trade: common language, fixed effects (PPML)")]
    TAG = {"docvis": "Doc", "nhanes": "Nh", "gravity": "Grav", "gravityfe": "Grfe"}
    GNAME = {"work": "Work status", "family": "Family", "income": "Household income", "education": "Education",
             "bmi": "BMI", "metabolic": "Diabetes, cholesterol", "place": "Region, rurality", "household": "Household size",
             "geography": "Geography", "remoteness": "Remoteness", "colonial": "Colonial ties", "agreements": "Trade agreements",
             "distance": "Distance", "border": "Shared border"}
    apps = {k: pd.read_stata(AR / f"app2_{k}.dta") for k, _ in APPS if (AR / f"app2_{k}.dta").exists()}
    LET = "ABCD"
    for key, a in apps.items():
        t = TAG[key]
        tot = a[a.group == "TOTAL"].iloc[0]
        g = a[a.group != "TOTAL"].reset_index(drop=True)
        qm = stats.t.ppf(0.975, tot.dfm) if np.isfinite(tot.dfm) else stats.norm.ppf(0.975)
        excl0 = tot.lo > 0 or tot.hi < 0
        m(f"app{t}N", f"{int(tot.N):,}")
        for nm, b, se in (("Base", tot.b_base, tot.se_base), ("Full", tot.b_full, tot.se_full)):
            m(f"app{t}Ratio{nm}", num(np.exp(b), 2))
            m(f"app{t}Ratio{nm}Lo", num(np.exp(b - qm * se), 2))
            m(f"app{t}Ratio{nm}Hi", num(np.exp(b + qm * se), 2))
        m(f"app{t}Change", num(tot.est, 3))
        m(f"app{t}ChangeSe", num(tot.se, 3))
        m(f"app{t}ChangeLo", num(tot.lo, 3))
        m(f"app{t}ChangeHi", num(tot.hi, 3))
        m(f"app{t}ChangeRatio", num(np.exp(tot.est), 2))
        m(f"app{t}PctAtten", pct(100 * (np.exp(tot.b_base) - np.exp(tot.b_full)) / (np.exp(tot.b_base) - 1), 0))
        m(f"app{t}PctBaseLog", pct(100 * tot.est / tot.b_base, 0))
        if np.isfinite(tot.df):
            m(f"app{t}Df", str(int(tot.df)))
        for i, r in g.iterrows():
            Lt = LET[i]
            for c, v in (("Est", r.est), ("Lo", r.lo), ("Hi", r.hi), ("Se", r.se)):
                m(f"app{t}{Lt}{c}", num(v, 3))
            m(f"app{t}{Lt}Ratio", num(np.exp(r.est), 3))
            m(f"app{t}{Lt}Share", pct(100 * r.est / tot.est, 0))
            sh = r.est / tot.est
            sh_se = np.sqrt(max(r.se ** 2 - 2 * sh * r.cov_ch + sh ** 2 * tot.se ** 2, 0)) / abs(tot.est)
            qq = stats.t.ppf(0.975, tot.df) if np.isfinite(tot.df) else stats.norm.ppf(0.975)
            m(f"app{t}{Lt}ShareLo", pct(100 * (sh - qq * sh_se), 0))
            m(f"app{t}{Lt}ShareHi", pct(100 * (sh + qq * sh_se), 0))
            m(f"app{t}{Lt}ShareBase", pct(100 * r.est / tot.b_base, 0))
            for c in ("inc", "alone", "naive", "wlin", "seq_min", "seq_max", "refit_shap"):
                m(f"app{t}{Lt}{c.replace('_', '').capitalize()}", num(r[c], 3))
                # the same quantity as a percentage of the change, for "what the alternative would conclude"
                m(f"app{t}{Lt}{c.replace('_', '').capitalize()}Share", pct(100 * r[c] / tot.est, 0))
            if "jk_se" in a.columns:
                m(f"app{t}{Lt}JkSe", num(a.loc[i + 1, "jk_se"], 3))
        nsum, wsum = g.naive.sum(), g.wlin.sum()
        m(f"app{t}NaiveSum", num(nsum, 3))
        m(f"app{t}NaiveErr", pct(100 * abs(nsum - tot.est) / abs(tot.est), 0))
        m(f"app{t}WlinSum", num(wsum, 3))
        m(f"app{t}WlinErr", pct(100 * abs(wsum - tot.est) / abs(tot.est), 0))
        m(f"app{t}SingleSum", num(g.alone.sum(), 3))
        m(f"app{t}SecMaxDiff", num((g.secant - g.est).abs().max(), 3))
        m(f"app{t}ShortMaxDiff", num(max((g.naive - g.est).abs().max(), (g.wlin - g.est).abs().max()), 3))
        for i2, r2 in g.iterrows():
            m(f"app{t}{LET[i2]}Secant", num(r2.secant, 3))
        m(f"app{t}Nonadd", pct(100 * (tot.est - g.alone.sum()) / abs(tot.est), 1))
        if "jk_se" in a.columns:
            m(f"app{t}JkSe", num(a.loc[0, "jk_se"], 3))
            m(f"app{t}JkRatioMax", num(max(a.jk_se.iloc[j] / a.se.iloc[j] for j in range(len(a))), 2))
            m(f"app{t}JkRatioMin", num(min(a.jk_se.iloc[j] / a.se.iloc[j] for j in range(len(a))), 2))
        with open(L / "tables" / f"app_{key}_full.tex", "w") as f:
            f.write("\\begin{tabular}{@{}lrrrrrrrrrr@{}}\n\\toprule\n")
            f.write(" & \\multicolumn{4}{c}{Proposed (omission game)} & \\multicolumn{4}{c}{Alternatives} & \\multicolumn{2}{c}{Refitting}\\\\\n")
            f.write("\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(l){10-11}\n")
            f.write("Group & $\\hat\\phi_k$ (SE) & 95\\% CI & $e^{\\hat\\phi_k}$ & Share (95\\% CI) & Incl. & Secant & W.\\ lin. & Prod. & Shapley & Range\\\\\n\\midrule\n")
            for i, r in g.iterrows():
                sh = r.est / tot.est
                sh_se = np.sqrt(max(r.se ** 2 - 2 * sh * r.cov_ch + sh ** 2 * tot.se ** 2, 0)) / abs(tot.est)
                qq = stats.t.ppf(0.975, tot.df) if np.isfinite(tot.df) else stats.norm.ppf(0.975)
                share = (f"{pct(100 * sh, 0)} ({pct(100 * (sh - qq * sh_se), 0)}, {pct(100 * (sh + qq * sh_se), 0)})"
                         if excl0 else "--")
                f.write(f"{GNAME.get(r.group, r.group)} & {num(r.est)} ({num(r.se)}) & {num(r.lo)}, {num(r.hi)} & {num(np.exp(r.est), 3)} & {share} & "
                        f"{num(r.inc)} & {num(r.secant)} & {num(r.wlin)} & {num(r.naive)} & {num(r.refit_shap)} & {num(r.seq_min)}, {num(r.seq_max)}\\\\\n")
            f.write("\\midrule\n")
            f.write(f"Total $\\hat\\Delta$ & {num(tot.est)} ({num(tot.se)}) & {num(tot.lo)}, {num(tot.hi)} & {num(np.exp(tot.est), 3)} & "
                    f"{'100' if excl0 else '--'} & & {num(g.secant.sum())} & {num(wsum)} & {num(nsum)} & & \\\\\n")
            rb = [np.exp(tot.b_base + z * qm * tot.se_base) for z in (0, -1, 1)]
            rf = [np.exp(tot.b_full + z * qm * tot.se_full) for z in (0, -1, 1)]
            f.write("\\midrule\n\\multicolumn{11}{@{}l}{Base-model ratio " + f"{num(rb[0], 2)} (95\\% CI {num(rb[1], 2)}, {num(rb[2], 2)}); "
                    f"full-model ratio {num(rf[0], 2)} ({num(rf[1], 2)}, {num(rf[2], 2)}); $n={format(int(tot.N), ',').replace(',', '{{,}}')}$.}}\\\\\n")
            f.write("\\bottomrule\n\\end{tabular}\n")
        # main-text table: the result and the checks an applied reader needs
        with open(L / "tables" / f"app_{key}.tex", "w") as f:
            f.write("\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\n")
            f.write("Group & $\\hat\\phi_k$ (SE) & 95\\% CI & $e^{\\hat\\phi_k}$ & Share of change, \\% (95\\% CI) & Secant & Sequential range\\\\\n\\midrule\n")
            f.write(f"\\multicolumn{{7}}{{@{{}}l}}{{Base-model ratio {num(rb[0], 2)} (95\\% CI {num(rb[1], 2)}, {num(rb[2], 2)}); "
                    f"full-model ratio {num(rf[0], 2)} ({num(rf[1], 2)}, {num(rf[2], 2)}); $n={format(int(tot.N), ',').replace(',', '{{,}}')}$}}\\\\\n\\midrule\n")
            qq = stats.t.ppf(0.975, tot.df) if np.isfinite(tot.df) else stats.norm.ppf(0.975)
            for i, r in g.iterrows():
                sh = r.est / tot.est
                sh_se = np.sqrt(max(r.se ** 2 - 2 * sh * r.cov_ch + sh ** 2 * tot.se ** 2, 0)) / abs(tot.est)
                share = (f"{pct(100 * sh, 0)} ({pct(100 * (sh - qq * sh_se), 0)}, {pct(100 * (sh + qq * sh_se), 0)})"
                         if excl0 else "--")
                f.write(f"{GNAME.get(r.group, r.group)} & {num(r.est)} ({num(r.se)}) & {num(r.lo)}, {num(r.hi)} & {num(np.exp(r.est), 3)} & {share} & "
                        f"{num(r.secant)} & {num(r.seq_min)}, {num(r.seq_max)}\\\\\n")
            f.write("\\midrule\n")
            f.write(f"Total $\\hat\\Delta$ & {num(tot.est)} ({num(tot.se)}) & {num(tot.lo)}, {num(tot.hi)} & {num(np.exp(tot.est), 3)} & "
                    f"{'100' if excl0 else '--'} & {num(g.secant.sum())} & \\\\\n")
            f.write("\\bottomrule\n\\end{tabular}\n")

    # main-text trade table: the result beside what the existing approaches would have reported
    if "gravityfe" in apps:
        a = apps["gravityfe"]
        tot, g = a[a.group == "TOTAL"].iloc[0], a[a.group != "TOTAL"].reset_index(drop=True)
        z = stats.norm.ppf(0.975) if not np.isfinite(tot.df) else stats.t.ppf(0.975, tot.df)
        with open(L / "tables" / "app_trade_main.tex", "w") as f:
            f.write("\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\n")
            f.write(" & \\multicolumn{3}{c}{This paper} & \\multicolumn{3}{c}{Existing approaches}\\\\\n")
            f.write("\\cmidrule(lr){2-4}\\cmidrule(l){5-7}\n")
            f.write("Group & Contribution (SE) & 95\\% CI & Share, \\% (95\\% CI) & \\shortstack[r]{Product of\\\\coefficients} & "
                    "\\shortstack[r]{Re-estimated\\\\(averaged)} & \\shortstack[r]{Sequential\\\\range}\\\\\n\\midrule\n")
            for r in g.itertuples():
                sh = r.est / tot.est
                sh_se = np.sqrt(max(r.se ** 2 - 2 * sh * r.cov_ch + sh ** 2 * tot.se ** 2, 0)) / abs(tot.est)
                f.write(f"{GNAME[r.group]} & {num(r.est)} ({num(r.se)}) & {num(r.lo)}, {num(r.hi)} & "
                        f"{pct(100 * sh, 0)} ({pct(100 * (sh - z * sh_se), 0)}, {pct(100 * (sh + z * sh_se), 0)}) & "
                        f"{num(r.naive)} & {num(r.refit_shap)} & {num(r.seq_min)}, {num(r.seq_max)}\\\\\n")
            f.write(f"\\midrule\nTotal change & {num(tot.est)} ({num(tot.se)}) & {num(tot.lo)}, {num(tot.hi)} & 100 & "
                    f"{num(g.naive.sum())} & {num(g.refit_shap.sum())} & \\\\\n\\bottomrule\n\\end{{tabular}}\n")

        fig, ax = plt.subplots(figsize=(6.6, 2.5))
        y = np.arange(len(g))[::-1].astype(float)
        for yi, r in zip(y, g.itertuples()):
            ax.add_patch(plt.Rectangle((r.seq_min, yi - 0.33), r.seq_max - r.seq_min, 0.66, color="#e3e7eb", lw=0, zorder=1))
            ax.plot([r.lo, r.hi], [yi + 0.15] * 2, color=C["phi"], lw=1.8, solid_capstyle="round", zorder=2)
        ax.scatter(g.est, y + 0.15, s=32, color=C["phi"], edgecolors="white", linewidths=0.9, zorder=5, label="This paper, with 95% CI")
        ax.scatter(g.naive, y - 0.15, s=20, marker="D", facecolors="white", edgecolors=C["naive"], linewidths=1.1, zorder=4,
                   label="Product of coefficients")
        ax.scatter(g.refit_shap, y - 0.15, s=24, marker="s", facecolors="white", edgecolors=C["inc"], linewidths=1.1, zorder=4,
                   label="Re-estimated on every subset, averaged")
        ax.axvline(0, color="#8a949c", lw=0.8, zorder=1.5)
        ax.set_yticks(y)
        ax.set_yticklabels([GNAME[s] for s in g.group])
        ax.set_ylim(-0.55, len(g) - 0.45)
        ax.set_xlabel("Contribution to the change in the common-language coefficient (log points)")
        ax.grid(axis="x", color="#eef1f4", lw=0.6, zorder=0)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        h, lab = ax.get_legend_handles_labels()
        h.append(Patch(color="#e3e7eb"))
        lab.append("One group at a time: range over all orders")
        fig.legend(h, lab, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.55, 1.0))
        fig.tight_layout(rect=(0, 0, 1, 0.84))
        fig.savefig(L / "figures" / "trade.pdf", bbox_inches="tight")
        plt.close(fig)

    if apps:
        keys = [k for k, _ in APPS if k in apps]
        nrow = [len(apps[k]) - 1 for k in keys]
        fig, axes = plt.subplots(len(keys), 1, figsize=(7.0, 0.42 * sum(nrow) + 0.55 * len(keys) + 0.6),
                                 gridspec_kw={"height_ratios": nrow})
        axes = np.atleast_1d(axes)
        for ax, key in zip(axes, keys):
            a = apps[key]
            g = a[a.group != "TOTAL"].reset_index(drop=True)
            y = np.arange(len(g))[::-1].astype(float)
            for yi, r in zip(y, g.itertuples()):
                ax.add_patch(plt.Rectangle((min(r.seq_min, r.seq_max), yi - 0.32), abs(r.seq_max - r.seq_min), 0.64,
                                           color="#e3e7eb", lw=0, zorder=1))
                ax.plot([r.lo, r.hi], [yi, yi], color=C["phi"], lw=1.8, solid_capstyle="round", zorder=2)
            ax.scatter(g.est, y, s=28, color=C["phi"], edgecolors="white", linewidths=0.9, zorder=5, label="Proposed, 95% CI")
            ax.scatter(g.inc, y + 0.2, s=14, marker="o", facecolors="white", edgecolors=C["inc"], linewidths=1.0, zorder=4, label="Inclusion game")
            ax.scatter(g.wlin, y - 0.2, s=14, marker="^", facecolors="white", edgecolors=C["wlin"], linewidths=1.0, zorder=4, label="Weighted linearisation")
            ax.scatter(g.naive, y - 0.2, s=14, marker="D", facecolors="white", edgecolors=C["naive"], linewidths=1.0, zorder=4, label="Product of coefficients")
            ax.axvline(0, color="#8a949c", lw=0.8, zorder=0)
            ax.set_yticks(y)
            ax.set_yticklabels([GNAME.get(s, s) for s in g.group])
            ax.set_ylim(-0.6, len(g) - 0.4)
            ax.set_title(dict(APPS)[key], fontsize=8, loc="left")
            ax.grid(axis="x", color="#eef1f4", lw=0.6, zorder=0)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
        axes[-1].set_xlabel("Contribution to the change in the focal log ratio (base $-$ full)")
        h, lab = axes[0].get_legend_handles_labels()
        h.append(Patch(color="#e3e7eb"))
        lab.append("Change-in-estimate range over orders")
        fig.legend(h, lab, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.55, 1.03))
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(L / "figures" / "applications.pdf", bbox_inches="tight")
        plt.close(fig)

    # NHANES stratified by sex (women F, men M)
    for s, t in (("f", "F"), ("m", "M")):
        f = AR / f"app2_nhanes_{s}.dta"
        if not f.exists():
            continue
        a = pd.read_stata(f)
        tot, bmi = a[a.group == "TOTAL"].iloc[0], a[a.group == "bmi"].iloc[0]
        qm = stats.t.ppf(0.975, tot.dfm)
        m(f"appNh{t}N", f"{int(tot.N):,}")
        m(f"appNh{t}RatioBase", num(np.exp(tot.b_base), 2))
        m(f"appNh{t}RatioBaseLo", num(np.exp(tot.b_base - qm * tot.se_base), 2))
        m(f"appNh{t}RatioBaseHi", num(np.exp(tot.b_base + qm * tot.se_base), 2))
        m(f"appNh{t}RatioFull", num(np.exp(tot.b_full), 2))
        for c, v in (("Change", tot.est), ("ChangeLo", tot.lo), ("ChangeHi", tot.hi),
                     ("Bmi", bmi.est), ("BmiLo", bmi.lo), ("BmiHi", bmi.hi)):
            m(f"appNh{t}{c}", num(v, 3))

    f = AR / "app2_nhanes_extra.dta"
    if f.exists():
        ex = pd.read_stata(f).iloc[0]
        qx = stats.t.ppf(0.975, ex.df)
        for nm, est, se in (("Ctx", ex.ctx, ex.ctxse), ("Body", ex.bod, ex.bodse), ("BmiFive", ex.bmi5, ex.bmi5se)):
            m(f"appNh{nm}", num(est, 3))
            m(f"appNh{nm}Lo", num(est - qx * se, 3))
            m(f"appNh{nm}Hi", num(est + qx * se, 3))
        m("appNhDiaFive", num(ex.dia5, 3))
        m("appNhChoFive", num(ex.cho5, 3))
    f = AR / "app2_nhanes_sexdiff.dta"
    if f.exists():
        dd = pd.read_stata(f).iloc[0]
        qd = stats.t.ppf(0.975, dd.df)
        m("appNhSexDiff", num(dd.est, 3))
        m("appNhSexDiffLo", num(dd.est - qd * dd.se, 3))
        m("appNhSexDiffHi", num(dd.est + qd * dd.se, 3))

    # data descriptions (sample flow, outcome distributions)
    dv = pd.read_stata(ROOT / "applications" / "rwm1984.dta")
    m("appDocAgeMin", str(int(dv.age.min())))
    m("appDocAgeMax", str(int(dv.age.max())))
    m("appDocMean", num(dv.docvis.mean(), 2))
    m("appDocVar", num(dv.docvis.var(), 1))
    m("appDocZeros", pct(100 * (dv.docvis == 0).mean(), 0))
    nh = pd.read_stata(ROOT / "applications" / "nhanes2.dta", convert_categoricals=False)
    m("appNhNall", ints(len(nh)))
    nh = nh[nh.race.isin([1, 2])]
    m("appNhNbw", ints(len(nh)))
    cc = nh.dropna(subset=["highbp", "black", "age", "female", "bmi", "diabetes", "tcresult", "region", "rural", "hsizgp"])
    m("appNhNmiss", ints(len(nh) - len(cc)))
    for b, t in ((1, "Black"), (0, "White")):
        s = cc[cc.black == b]
        m(f"appNhPrev{t}", pct(100 * np.average(s.highbp, weights=s.finalwgt), 1))
    m("appNhStrata", str(cc.strata.nunique()))
    m("appNhPsu", str(cc.groupby("strata").psu.nunique().sum()))
    m("appNhAgeMin", str(int(cc.age.min())))
    m("appNhAgeMax", str(int(cc.age.max())))


def toy_assets():
    """The eight country pairs of the introduction, decomposed by brute force."""
    sys.path.insert(0, str(ROOT.parent / "python" / "src"))
    import glmdecomp as gd
    lang = [1, 1, 1, 1, 0, 0, 0, 0]
    near = [1, 1, 0, 0, 1, 0, 0, 0]
    bord = [1, 1, 0, 0, 0, 1, 0, 0]
    d = pd.DataFrame(dict(lang=lang, near=near, bord=bord))
    d["trade"] = 10.0 * 2.0 ** (d.near + d.bord)
    r = gd.decompose(d, "trade", focal="lang", groups={"near": ["near"], "border": ["bord"]})
    first, total = float(r.alone["near"]), float(r.change)
    assert abs(r.contrib["near"] - r.contrib["border"]) < 1e-9 and abs(r.b_full) < 1e-9
    m("simToyPct", pct(100 * (np.exp(total) - 1), 0))
    m("simToyFirst", num(np.exp(first), 2))
    m("simToySecond", num(np.exp(total - first), 2))
    m("simToyNaive", pct(100 * r.naive.sum() / total, 0))


def se_assets():
    """Why the standard errors run small in skewed designs (sim2/se_shortfall_change.py)."""
    # columns: est, se, se at population values, leverage-corrected se, jackknife se, share of top 1%
    runs = [("strong", "Strong effects (counts)", [1000, 5000, 20000, 100000]), ("heavy", "Heavy-tailed (PPML-like)", [2000, 10000, 50000])]
    W = {1000: "One", 5000: "Five", 20000: "Twenty", 100000: "Hundred", 2000: "Two", 10000: "Ten", 50000: "Fifty"}
    top, small = [], []
    with open(L / "tables" / "sim_se.tex", "w") as f:
        f.write("\\begin{tabular}{@{}lrrrrrrr@{}}\n\\toprule\n")
        f.write(" & & & \\multicolumn{3}{c}{SE divided by the true SD} & & \\\\\n\\cmidrule(lr){4-6}\n")
        f.write("Design & $n$ & Replicates & Mean & Median & \\% below 1 & Coverage & \\shortstack[r]{Variance from\\\\top 1\\%, \\%}\\\\\n\\midrule\n")
        for s, lab, ns in runs:
            for n in ns:
                A = np.load(SR / f"sechange_{s}_{n}.npy")
                e, se = A[:, 0], A[:, 1]
                sd = e.std(ddof=1)
                cov = 100 * (np.abs(e - e.mean()) < 1.96 * se).mean()
                k = ((e - e.mean()) ** 4).mean() / e.var() ** 2
                mc = np.sqrt((k - 1) / 4 / len(e)) * se.mean() / sd
                t = f"simSe{s.capitalize()}{W[n]}"
                m(t, num(se.mean() / sd, 2))
                m(t + "Mc", num(mc, 3))
                m(t + "Below", pct(100 * (se < sd).mean(), 0))
                m(t + "Median", num(np.median(se) / sd, 2))
                m(t + "Lev", num(A[:, 3].mean() / sd, 2))
                m(t + "PopMedian", num(np.median(A[:, 2]) / sd, 2))
                m(t + "PopRms", num(np.sqrt((A[:, 2] ** 2).mean()) / sd, 2))
                m(t + "Cov", pct(cov))
                top.append(100 * A[:, 5].mean())
                small.append(100 * (se < sd).mean())
                f.write(f"{lab} & {n:,} & {len(e):,} & {num(se.mean() / sd, 2)} & {num(np.median(se) / sd, 2)} & {pct(100 * (se < sd).mean(), 0)} & "
                        f"{pct(cov)} & {pct(100 * A[:, 5].mean(), 0)}\\\\\n")
                lab = ""
            if s == "strong":
                f.write("\\addlinespace\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    for s, d in (("strong", -2), ("heavy", -2)):
        z = np.load(SR / f"sechange_pop_{s}.npz")
        m(f"simSe{s.capitalize()}Kurt", f"{int(round(float(z['v4'] / z['v'] ** 2), d)):,}")
    e = pd.concat([pd.read_stata(SR / f"secheck_{j}.dta") for j in (1, 2, 3, 4)]).change
    m("simSeStataReps", ints(len(e)))
    m("simSeStataRatio", num(np.load(SR / "sechange_strong_5000.npy")[:, 1].mean() / e.std(), 2))
    m("simShortMax", pct(100 * (1 - P[P.n >= 1000].se_ratio.min()), 0))
    m("simSeTopLo", pct(min(top), 0))
    m("simSeTopHi", pct(max(top), 0))
    m("simSeBelowLo", pct(min(small), 0))
    m("simSeBelowHi", pct(max(small), 0))
    for s, n in (("strong", 5000), ("heavy", 2000)):
        A = np.load(SR / f"sechange_{s}_{n}_jack.npy")
        sd = A[:, 0].std(ddof=1)
        m(f"simSe{s.capitalize()}JackBase", num(A[:, 1].mean() / sd, 2))
        m(f"simSe{s.capitalize()}Jack", num(A[:, 4].mean() / sd, 2))
        m(f"simSe{s.capitalize()}JackReps", ints(len(A)))


for fn in (sim_assets, app_assets, toy_assets, se_assets):
    try:
        fn()
    except Exception as e:  # partial results: report and continue
        import traceback
        traceback.print_exc()
        print(f'WARNING: {fn.__name__} incomplete: {e}')

with open(L / "numbers.tex", "w", encoding="utf-8") as f:
    f.write("% Generated by paper/make_assets.py. Do not edit.\n")
    for k, v in sorted(macros.items()):
        v = re.sub(r"(?<=\d),(?=\d{3})", "{,}", v)   # no space after the comma in maths mode
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(f"{len(macros)} macros written")
