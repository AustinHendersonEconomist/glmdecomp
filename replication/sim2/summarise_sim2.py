"""Summarise the revised simulation (ADEMP performance measures, Morris et al. 2019).

Targets are population quantities: the mean over independent samples of 10^6
(pop_<scen>.dta), with the spread across those samples giving the target's own
Monte Carlo error. For each scenario, sample size and group:
  bias       mean(estimate) - target                (MCSE: sd / sqrt(R))
  emp_se     sd(estimate)
  mod_se     mean model-based SE                     (ratio mod_se / emp_se)
  rmse       sqrt(mean((estimate - target)^2))
  coverage   share of 95% CIs (t with design df for the survey design) covering
             the target                              (MCSE: sqrt(p(1-p)/R))
All absolute measures are also reported relative to |change target| (%).
Population values of the other summaries (inclusion game, singletons, naive and
weighted linearisations, refitted first/last) are estimands, not estimators of
the Shapley target, and are reported as such.

Writes sim2/results/summary_perf.csv, summary_pop.csv and summary_extra.json.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats

R = Path(__file__).resolve().parent / "results"
SCEN = [("bin15", (1000, 5000)), ("common", (1000, 5000)), ("count", (1000, 5000)),
        ("strong", (1000, 5000)), ("logit", (1000, 5000)), ("rare", (2000,)),
        ("smalln", (300,)), ("confound", (2000,)), ("mediate", (2000,)),
        ("ordered", (2000,)), ("heavy", (2000,)), ("many", (2000,)),
        ("cluster", (2000,)), ("survey", (2000,)), ("basecont", (2000,))]


def cover(est, se, target, df):
    q = np.where(np.isfinite(df), stats.t.ppf(0.975, np.where(np.isfinite(df), df, 1)), stats.norm.ppf(0.975))
    return (np.abs(est - target) <= q * se).astype(float)


def main():
    perf, popr, extra = [], [], {}
    for sc, ns in SCEN:
        pf = R / f"pop_{sc}.dta"
        if not pf.exists():
            continue
        pop = pd.read_stata(pf)
        K = int(pop["K"].iloc[0])
        T = pop["change"].mean()
        row = dict(scen=sc, K=K, draws=len(pop), change=T, change_mcse=pop["change"].std() / np.sqrt(len(pop)),
                   capped=pop["capped"].mean())
        for k in range(1, K + 1):
            for m in ("phi", "inc", "alone", "naive", "wlin", "first", "last"):
                c = f"{m}{k}"
                if c in pop and pop[c].notna().all():
                    row[c] = pop[c].mean()
                    row[c + "_mcse"] = pop[c].std() / np.sqrt(len(pop))
        popr.append(row)
        for n in ns:
            f = R / f"sim2_{sc}_{n}.dta"
            if not f.exists():
                continue
            d = pd.read_stata(f)
            Rn = len(d)
            df = d["df"].to_numpy(dtype=float)
            items = [("change", "change", "se_change", T)] + \
                    [(f"g{k}", f"phi{k}", f"se{k}", row[f"phi{k}"]) for k in range(1, K + 1)]
            for name, ec, sc_, tgt in items:
                x = d[ec].to_numpy(dtype=float)
                s = d[sc_].to_numpy(dtype=float)
                cv = cover(x, s, tgt, df)
                p = cv.mean()
                r = dict(scen=sc, n=n, reps=Rn, item=name, target=tgt,
                         bias=x.mean() - tgt, bias_mcse=x.std(ddof=1) / np.sqrt(Rn),
                         emp_se=x.std(ddof=1), mod_se=s.mean(),
                         rmse=np.sqrt(((x - tgt) ** 2).mean()),
                         coverage=p, coverage_mcse=np.sqrt(p * (1 - p) / Rn),
                         rel_bias=100 * (x.mean() - tgt) / abs(T),
                         rel_rmse=100 * np.sqrt(((x - tgt) ** 2).mean()) / abs(T))
                r["se_ratio"] = r["mod_se"] / r["emp_se"]
                # root-mean-square model SE: the sandwich is unbiased for the variance, not the SD
                r["se_ratio_rms"] = np.sqrt((s ** 2).mean()) / r["emp_se"]
                # Same-replicate comparators: their mean minus the Shapley target
                if name != "change":
                    k = int(name[1:])
                    for m in ("inc", "alone", "naive", "wlin"):
                        r[m + "_diff"] = d[f"{m}{k}"].mean() - tgt
                    if sc == "cluster":
                        r["coverage_robust"] = cover(x, d[f"ser{k}"].to_numpy(dtype=float), tgt, df).mean()
                        r["se_robust"] = d[f"ser{k}"].mean()
                    if sc == "many":
                        r["mc_rmse"] = np.sqrt(((d[f"mc{k}"] - d[f"phi{k}"]) ** 2).mean())
                elif sc == "cluster":
                    r["coverage_robust"] = cover(x, d["ser_change"].to_numpy(dtype=float), tgt, df).mean()
                    r["se_robust"] = d["ser_change"].mean()
                perf.append(r)
            extra[f"{sc}_{n}"] = dict(reps=Rn, secs_median=float(d["secs"].median()),
                                      max_check=float(d["check"].abs().max()),
                                      capped=float(d["capped"].mean()),
                                      secs_mc_median=float(d["secs_mc"].median()) if "secs_mc" in d else None)
    # Survey: linearisation vs the naive stratified-PSU bootstrap
    sb = [pd.read_stata(f) for f in sorted(R.glob("svyboot_*.dta"))]
    if sb and (R / "pop_survey.dta").exists():
        sb = pd.concat(sb, ignore_index=True)
        prow = next(p for p in popr if p["scen"] == "survey")
        res = {}
        for name, ec, sc_, lo, hi, tgt in [("change", "change", "se_change", "blo5", "bhi5", prow["change"])] + \
                [(f"g{k}", f"phi{k}", f"se{k}", f"blo{k}", f"bhi{k}", prow[f"phi{k}"]) for k in range(1, 5)]:
            lin = cover(sb[ec].to_numpy(float), sb[sc_].to_numpy(float), tgt, sb["df"].to_numpy(float)).mean()
            boot = ((sb[lo] <= tgt) & (sb[hi] >= tgt)).mean()
            q = stats.t.ppf(0.975, sb["df"].to_numpy(float))
            res[name] = dict(lin=float(lin), boot=float(boot), reps=len(sb),
                             lin_width=float((2 * q * sb[sc_]).mean()), boot_width=float((sb[hi] - sb[lo]).mean()))
        extra["svyboot"] = res
    pd.DataFrame(perf).to_csv(R / "summary_perf.csv", index=False)
    pd.DataFrame(popr).to_csv(R / "summary_pop.csv", index=False)
    (R / "summary_extra.json").write_text(json.dumps(extra, indent=1))
    pd.set_option("display.width", 200)
    P = pd.DataFrame(perf)
    if not len(P):
        return
    print(P[["scen", "n", "reps", "item", "target", "rel_bias", "bias_mcse", "se_ratio", "coverage", "rel_rmse"]].round(3).to_string())
    print(json.dumps(extra, indent=1)[:3000])


if __name__ == "__main__":
    main()
