"""Tests for glmdecomp. Run with ``python -m unittest discover tests`` (or pytest)."""
import pathlib
import unittest

import numpy as np
import pandas as pd

import glmdecomp as gd

VAL = pathlib.Path(__file__).resolve().parents[2] / "validation"   # data and saved Stata results


def simulate(n=1500, seed=1, family="poisson"):
    rng = np.random.default_rng(seed)
    u = rng.normal(size=n)
    x = (rng.uniform(size=n) < 1 / (1 + np.exp(0.3 - 0.9 * u))).astype(float)
    z1 = 0.7 * u + 0.5 * x + rng.normal(size=n)
    z2 = (rng.uniform(size=n) < 1 / (1 + np.exp(0.2 - 0.8 * u - 0.4 * x))).astype(float)
    z3 = 0.5 * z1 + rng.normal(size=n)
    region = rng.choice(["north", "south", "west"], size=n)
    c = rng.normal(size=n)
    eta = -0.5 + 0.4 * x + 0.1 * c + 0.4 * z1 + 0.5 * z2 + 0.3 * z3 + 0.2 * (region == "west")
    if family == "poisson":
        y = rng.poisson(np.exp(eta))
    elif family == "logit":
        y = (rng.uniform(size=n) < 1 / (1 + np.exp(-eta))).astype(float)
    else:
        y = eta + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "c": c, "z1": z1, "z2": z2, "z3": z3, "region": region,
                         "cl": rng.integers(0, 60, size=n), "w": rng.uniform(0.5, 2, size=n)})


GROUPS = {"g1": ["z1"], "g2": ["z2"], "g3": ["z3", "C(region)"]}


ICE = {"tourists": ["tourists"], "sunshine": ["sunshine"], "region": ["C(region)"]}


class TestExample(unittest.TestCase):
    """The shipped example gives the same numbers as the Stata and R packages."""

    def test_icecream(self):
        r = gd.decompose(gd.load_icecream(), "sales", "beach", ICE)
        np.testing.assert_allclose(r.contrib, [0.28646357168746184, 0.191346629731747, 0.0004996904136267593], atol=1e-9)
        np.testing.assert_allclose(r.se, [0.025009603242934268, 0.022398175568052188, 0.001820103989754952], atol=1e-9)
        self.assertNotIn("Shares not shown", str(r))

    def test_no_shares_when_change_may_be_zero(self):
        r = gd.decompose(gd.load_icecream(), "sales", "beach", {"region": ["C(region)"]})
        self.assertIn("Shares not shown", str(r))

    def test_level_is_percent(self):
        with self.assertRaises(ValueError):
            gd.decompose(gd.load_icecream(), "sales", "beach", ICE, level=0.95)


class TestCore(unittest.TestCase):
    def test_adding_up_all_families(self):
        for fam in ("poisson", "logit", "gaussian"):
            r = gd.decompose(simulate(family=fam), "y", "x", GROUPS, base=["c"], family=fam)
            self.assertAlmostEqual(r.contrib.sum(), r.change, places=10, msg=fam)
            self.assertAlmostEqual(r.secant.sum(), r.change, places=10, msg=fam)
            self.assertLess(abs(r.check), 1e-9, msg=fam)

    def test_gelbach_under_least_squares(self):
        r = gd.decompose(simulate(family="gaussian"), "y", "x", GROUPS, base=["c"], family="gaussian")
        for other in (r.naive, r.secant, r.alone, r.wlin):
            np.testing.assert_allclose(r.contrib.values, other.values, atol=1e-10)
        self.assertAlmostEqual(r.nonadditivity, 0.0, places=10)

    def test_order_invariance(self):
        d = simulate()
        a = gd.decompose(d, "y", "x", GROUPS, base=["c"])
        b = gd.decompose(d, "y", "x", {k: GROUPS[k] for k in ("g3", "g1", "g2")}, base=["c"])
        np.testing.assert_allclose(a.contrib[["g1", "g2", "g3"]].values, b.contrib[["g1", "g2", "g3"]].values, atol=1e-10)
        np.testing.assert_allclose(a.se[["g1", "g2", "g3"]].values, b.se[["g1", "g2", "g3"]].values, atol=1e-10)

    def test_coding_invariance(self):
        for fam in ("poisson", "logit"):
            d = simulate(family=fam)
            a = gd.decompose(d, "y", "x", GROUPS, base=["c"], family=fam)
            d2 = d.assign(z1=d.z1 + 5.0, region=d.region.map({"north": "c_north", "south": "a_south", "west": "b_west"}))
            b = gd.decompose(d2, "y", "x", GROUPS, base=["c"], family=fam)
            np.testing.assert_allclose(a.contrib.values, b.contrib.values, atol=1e-8, err_msg=fam)

    def test_inclusion_game_adds_up(self):
        r = gd.decompose(simulate(), "y", "x", GROUPS, base=["c"], game="include")
        self.assertAlmostEqual(r.contrib.sum(), r.change, places=10)

    def test_random_orders(self):
        d = simulate()
        exact = gd.decompose(d, "y", "x", GROUPS, base=["c"])
        mc = gd.decompose(d, "y", "x", GROUPS, base=["c"], permutations=400, seed=3)
        self.assertAlmostEqual(mc.contrib.sum(), mc.change, places=10)
        np.testing.assert_allclose(mc.contrib.values, exact.contrib.values, atol=6 * mc.mcse + 1e-12)
        again = gd.decompose(d, "y", "x", GROUPS, base=["c"], permutations=400, seed=3)
        np.testing.assert_allclose(mc.contrib.values, again.contrib.values)

    def test_frequency_weights_equal_expanded_data(self):
        d = simulate(n=400).assign(f=lambda t: (t.index % 3) + 1)
        a = gd.decompose(d, "y", "x", GROUPS, base=["c"], weights="f", weight_type="fweight")
        big = d.loc[d.index.repeat(d.f)].reset_index(drop=True)
        b = gd.decompose(big, "y", "x", GROUPS, base=["c"])
        np.testing.assert_allclose(a.contrib.values, b.contrib.values, atol=1e-9)
        np.testing.assert_allclose(a.se.values, b.se.values, rtol=1e-8)

    def test_clustered_and_survey_run(self):
        d = simulate()
        r = gd.decompose(d, "y", "x", GROUPS, base=["c"], vce="cluster", cluster="cl")
        self.assertTrue(np.all(np.isfinite(r.se)))
        d = d.assign(stratum=d.cl // 2, unit=d.cl % 2)
        s = gd.decompose(d, "y", "x", GROUPS, base=["c"], weights="w", vce="survey", strata="stratum", psu="unit")
        self.assertEqual(s.df, d.cl.nunique() - d.stratum.nunique())
        lone = d.assign(unit=np.where(d.stratum == 0, 0, d.unit))
        t = gd.decompose(lone, "y", "x", GROUPS, base=["c"], weights="w", vce="survey", strata="stratum", psu="unit")
        self.assertTrue(np.all(np.isnan(t.se)))

    def test_offset_and_exposure_agree(self):
        d = simulate().assign(t=lambda t: np.exp(t.c / 3))
        a = gd.decompose(d.assign(lt=np.log(d.t)), "y", "x", GROUPS, offset="lt")
        b = gd.decompose(d, "y", "x", GROUPS, exposure="t")
        np.testing.assert_allclose(a.contrib.values, b.contrib.values, atol=1e-12)

    def test_input_errors(self):
        d = simulate()
        with self.assertRaises(ValueError):
            gd.decompose(d, "y", "C(region)", GROUPS)            # focal with two columns
        with self.assertRaises(ValueError):
            gd.decompose(d, "y", "x", {"bad": ["x:z1"]})         # interaction with the focal variable
        with self.assertRaises(ValueError):
            gd.decompose(d, "y", "x", GROUPS, base=["z1"])       # variable in base and a group
        with self.assertRaises(ValueError):
            gd.decompose(d, "y", "x", GROUPS, vce="survey")      # survey without psu

    def test_table_and_shares(self):
        r = gd.decompose(simulate(), "y", "x", GROUPS, base=["c"])
        t = r.to_frame()
        self.assertEqual(list(t.index), ["g1", "g2", "g3", "Total"])
        self.assertAlmostEqual(r.shares()["share"].sum(), 100.0, places=8)
        self.assertIn("Contribution", str(r))


@unittest.skipUnless((VAL / "docvis.csv").exists(), "application data not available (see validation/README.md)")
class TestAgainstStata(unittest.TestCase):
    """The paper's applications, compared with saved results of the Stata command."""

    def compare(self, r, results_file, tol=1e-9):
        s = pd.read_csv(VAL / results_file, float_precision="round_trip").set_index("group")
        np.testing.assert_allclose(np.r_[r.contrib.values, r.change], np.r_[s.est.iloc[1:].values, s.est.iloc[0]], atol=tol)
        np.testing.assert_allclose(np.r_[r.se.values, r.se_change], np.r_[s.se.iloc[1:].values, s.se.iloc[0]], atol=tol)
        np.testing.assert_allclose(r.secant.values, s.secant.iloc[1:].values, atol=tol)

    def test_doctor_visits_robust(self):
        d = pd.read_csv(VAL / "docvis.csv", float_precision="round_trip")
        r = gd.decompose(d, "docvis", "female", base=["age", "I(age**2)"],
                         groups={"work": ["outwork", "self"], "family": ["married", "kids"],
                                 "income": ["hhninc"], "education": ["C(edlevel)"]})
        self.compare(r, "stata_docvis.csv")

    def test_nhanes_survey(self):
        d = pd.read_csv(VAL / "nhanes.csv", float_precision="round_trip")
        r = gd.decompose(d, "highbp", "black", base=["age", "I(age**2)", "female"],
                         groups={"bmi": ["bmi", "I(bmi**2)"], "metabolic": ["diabetes", "tcresult"],
                                 "place": ["C(region)", "rural"], "household": ["C(hsizgp)"]},
                         weights="finalwgt", vce="survey", strata="strata", psu="psu")
        self.assertEqual(r.df, 31)
        self.compare(r, "stata_nhanes.csv")


if __name__ == "__main__":
    unittest.main()
