"""Reproduce the paper's three applications and compare with the Stata command.

Run from this folder after ``pip install ..`` (or with PYTHONPATH=../src):

    python validate_against_stata.py

Reads the application data and the saved Stata results from the ``validation``
folder (see its README for how to obtain the data). The gravity model with exporter and importer fixed
effects is the slow one (a few minutes).
"""
import pathlib
import time

import numpy as np
import pandas as pd

import glmdecomp as gd

VAL = pathlib.Path(__file__).resolve().parents[2] / "validation"
read = lambda f: pd.read_csv(VAL / f, float_precision="round_trip")


def compare(name, r, results_file):
    s = read(results_file).set_index("group")
    est = np.abs(np.r_[r.contrib.values, r.change] - np.r_[s.est.iloc[1:].values, s.est.iloc[0]]).max()
    se = np.abs(np.r_[r.se.values, r.se_change] - np.r_[s.se.iloc[1:].values, s.se.iloc[0]]).max()
    sec = np.abs(r.secant.values - s.secant.iloc[1:].values).max()
    print(f"{name:<12} largest difference from Stata: estimates {est:.1e}, standard errors {se:.1e}, secant {sec:.1e}")


def main():
    t = time.time()
    d = read("docvis.csv")
    r = gd.decompose(d, "docvis", "female", base=["age", "I(age**2)"],
                     groups={"work": ["outwork", "self"], "family": ["married", "kids"],
                             "income": ["hhninc"], "education": ["C(edlevel)"]})
    print(r, "\n")
    compare("doctor visits", r, "stata_docvis.csv")

    d = read("nhanes.csv")
    r = gd.decompose(d, "highbp", "black", base=["age", "I(age**2)", "female"],
                     groups={"bmi": ["bmi", "I(bmi**2)"], "metabolic": ["diabetes", "tcresult"],
                             "place": ["C(region)", "rural"], "household": ["C(hsizgp)"]},
                     weights="finalwgt", vce="survey", strata="strata", psu="psu")
    compare("NHANES II", r, "stata_nhanes.csv")

    g = read("gravity.csv")
    r = gd.decompose(g, "trade", "comlang", base=["C(ex_feenstra)", "C(im_feenstra)"],
                     groups={"distance": ["ldist"], "border": ["border"], "colonial": ["colony"],
                             "agreements": ["comfrt_wto"]},
                     vce="cluster", cluster=["ex_feenstra", "im_feenstra"])
    compare("trade (FE)", r, "stata_gravityfe.csv")
    print(f"\nfinished in {time.time() - t:.0f} s")


if __name__ == "__main__":
    main()
