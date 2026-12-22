# glmdecomp (Python)

You add controls to a regression and the coefficient you care about moves. `glmdecomp` tells you how much of that movement belongs to each group of controls, with standard errors.

**It works for** Poisson regression (including PPML, and Poisson models for prevalence ratios), logit and least squares. **It does not cover** probit, negative binomial, log-binomial, Cox or other survival models. For prevalence or rate ratios from a log-binomial or negative binomial model, a Poisson model with robust standard errors estimates the same ratio and can be decomposed.

Adding the controls one group at a time does not answer the question: when the groups are correlated, the credit each one gets depends on the order. Gelbach (2016) solved this for least squares. `glmdecomp` extends his decomposition to Poisson and logit models. The contributions add up exactly to the change, do not depend on the order in which you list the groups, and equal Gelbach's under least squares.

Stata and R versions give the same numbers.

## Installation

```bash
pip install "git+https://github.com/AustinHendersonEconomist/glmdecomp#subdirectory=python"
```

Without internet access, download the repository and run `pip install .` in its `python` folder. It needs NumPy, pandas and SciPy.

## Example

Do ice-cream stands on the beach sell more because of the tourists, the sunshine or the region? The data are simulated and come with the package.

```python
import glmdecomp as gd

d = gd.load_icecream()
res = gd.decompose(d, "sales", focal="beach",
                   groups={"tourists": ["tourists"], "sunshine": ["sunshine"],
                           "region": ["C(region)"]})
print(res)
```

```
Decomposition of the change in beach (poisson, log ratio scale; game: omit)
Observations: 1,000   Std. err.: robust
Base   0.76628   full   0.28797   change (base - full)   0.47831 (se 0.03665)
As ratios: base  2.1517   full  1.3337   base/full  1.6133
------------------------------------------------------------------------------
Group           Contribution Std. err.  [95% conf. interval] Share %    Secant
------------------------------------------------------------------------------
tourists             0.28646   0.02501    0.23745    0.33548    59.9   0.28634
sunshine             0.19135   0.02240    0.14745    0.23525    40.0   0.19150
region               0.00050   0.00182   -0.00307    0.00407     0.1   0.00047
------------------------------------------------------------------------------
Secant: a second exact split, as a check; it should be close to Contribution.
Non-additivity: 0.01044   Moment-matching check (should be near 0): 1.1e-16
```

### Reading the output

- **The change.** Stands on the beach sell 2.15 times as much as others in the base model and 1.33 times as much in the full model. Adding the three groups lowers the log ratio by 0.478.
- **Contribution.** Tourists contribute 0.286 of that, or 60%, and sunshine 0.191, or 40%. Region has no effect on sales in these data, and its interval includes zero. A *positive* contribution means that adjusting for the group lowers the coefficient; a *negative* one means that it raises it.
- **Share %.** The contribution as a percentage of the change. Shares can exceed 100% when other groups move the coefficient the other way. They are not shown when the interval for the change includes zero.
- **Secant.** A second exact way of splitting the change. It should be close to the main column; if it is not, the answer depends on the method of splitting, and you should report both.
- **Non-additivity.** How far the change exceeds the sum of the groups' effects when each is switched off alone. When it is small, any reasonable method of splitting gives about the same answer.
- **Moment-matching check.** A numerical check on the method. It should be around 1e-10 or smaller.

`res.to_frame()` returns every quantity as a data frame, one row per group plus a total.

## How it works

Start from the full model and switch one group off: set its coefficients to zero, keep every other group exactly as the full model has it, and refit the base coefficients. The coefficient of interest moves. How far it moves depends on which groups are already off, so `glmdecomp` averages over every order of switching off (a Shapley value). This is not the same as dropping the group and re-estimating, which would let the remaining controls change and take over its role.

## More examples

A survey design (NHANES II, Black and white adults, high blood pressure):

```python
gd.decompose(nh, "highbp", focal="black", base=["age", "I(age**2)", "female"],
             groups={"bmi": ["bmi", "I(bmi**2)"], "metabolic": ["diabetes", "tcresult"],
                     "place": ["C(region)", "rural"], "household": ["C(hsizgp)"]},
             weights="finalwgt", vce="survey", strata="strata", psu="psu")
```

A gravity model with exporter and importer fixed effects and two-way clustering:

```python
gd.decompose(g, "trade", focal="comlang", base=["C(ex_feenstra)", "C(im_feenstra)"],
             groups={"distance": ["ldist"], "border": ["border"], "colonial": ["colony"],
                     "agreements": ["comfrt_wto"]},
             vce="cluster", cluster=["ex_feenstra", "im_feenstra"])
```

## Specifying the model

| Argument | Meaning |
|---|---|
| `outcome` | Dependent variable. Non-negative for `poisson` (counts, rates, trade flows, or a 0/1 outcome for prevalence ratios); in [0, 1] for `logit`. |
| `focal` | The term whose coefficient is decomposed. Must give one column: a 0/1 or continuous variable, or `"C(x)"` for a two-level categorical. |
| `base` | Terms in both models besides the focal term. An intercept is always included. |
| `groups` | Mapping from group names to lists of terms, e.g. `{"bmi": ["bmi", "I(bmi**2)"], "place": ["C(region)", "rural"]}`. |
| `family` | `"poisson"` (log link; default), `"logit"` or `"gaussian"` (least squares: Gelbach's decomposition). |
| `game` | `"omit"` (default) or `"include"` (groups switched on from the base model; a sensitivity analysis). |

**Terms.** A term is a column name; `"C(x)"` for a categorical (one dummy per level except the lowest; columns of dtype category, object, string or bool are treated as categorical automatically); `"I(expr)"` for an expression evaluated by `DataFrame.eval` in floating point, such as `"I(age**2)"`; or `"a:b"` for an interaction. Interactions with the focal variable are rejected, because they change what its coefficient means. Constant columns are dropped, and so are columns that are linear combinations of earlier ones (the base design first, then each group in turn).

**Sample.** Rows with a missing value in any variable used (including weights, offset and design variables) are dropped, so both models use the same observations.

## Weights, offsets and standard errors

| Argument | Meaning |
|---|---|
| `weights`, `weight_type` | Observation weights; `"pweight"` (default) and `"aweight"` are treated as sampling weights, `"fweight"` as frequency weights. |
| `offset` / `exposure` | A term with coefficient one in the linear index, or a positive exposure whose log is used. |
| `vce="robust"` | Heteroskedasticity-robust (default), with the factor n/(n-1). |
| `vce="cluster"`, `cluster=` | One cluster column, or two for two-way clustering (Cameron, Gelbach and Miller 2011). |
| `vce="survey"`, `strata=`, `psu=` | Taylor linearisation with design degrees of freedom (#PSUs − #strata); intervals use the t distribution. A stratum with a single PSU gives missing standard errors, as in Stata's `svy`. |
| `level` | Confidence level in percent (default 95). |
| `se=False` | Skip standard errors, e.g. inside your own bootstrap or jackknife. |

## Many groups

Exact Shapley values need 2^K model fits. Up to `maxexact` groups (default 12) they are computed exactly. Beyond that, set `permutations` to estimate them from that many random orders of removal (`seed` makes this reproducible). Every order's steps sum to the change, so adding up stays exact; the largest Monte Carlo standard error is reported as `mcse`.

## What the result contains

| Attribute | Content |
|---|---|
| `contrib`, `se` | Contributions and standard errors (pandas Series indexed by group). |
| `change`, `se_change` | The change `b_base - b_full` and its standard error. |
| `b_base`, `b_full` | The focal coefficient in each model. |
| `V` | Variance matrix of the contributions and the change. |
| `conf_int()` | Confidence intervals. |
| `shares()` | Contributions as % of the change with delta-method intervals. Report shares only when the interval for the change excludes zero. |
| `secant` | The secant allocation: a second exact split from the base and full fits alone, weighting each observation by the average slope of the inverse link between them. Use it as a check. |
| `alone` | Singletons: the change when each group alone is switched off. |
| `nonadditivity` | `change - sum(alone)`; when small, the allocation rule hardly matters. |
| `naive` | Product-of-coefficients shortcut (Gelbach's formula on the linear index). Need not sum to the change. |
| `wlin` | Weighted linearisation around the full model. Need not sum to the change. |
| `check` | Numerical check of moment matching (should be about 1e-15). |
| `df`, `mcse`, `n` | Design degrees of freedom, Monte Carlo SE, observations used. |

## Names in the paper and in the code

| In the paper | Attribute | What it is |
|---|---|---|
| Contribution | `contrib` | Exact. The main result. |
| Change (base minus full) | `change` | What is being split. |
| Secant allocation | `secant` | Exact. A check. |
| Singletons | `alone` | Each group switched off alone. Need not add up. |
| Non-additivity | `nonadditivity` | The change minus the sum of the singletons. |
| Product of coefficients | `naive` | A shortcut that ignores the model's weights. Need not add up. |
| Weighted linearisation | `wlin` | A first-order shortcut. Need not add up. |
| Moment-matching check | `check` | Should be about 1e-15. |

## What the contributions do not tell you

Contributions describe how two fitted models differ. They are not causal effects. If one group causes another, the path they share is credited to the group closest to the outcome; use a mediation analysis to separate causal pathways. Under the log link (Poisson), a group unrelated to the focal variable and to the other controls receives zero in the population. Under the logit link it need not, because odds ratios change whenever a predictor of the outcome is added; for ratios, prefer Poisson.

## Large models

Every dummy variable becomes a column in memory, and the exact calculation refits the base model 2^K times for K groups. A gravity model with 18,360 observations, 272 exporter and importer effects, four groups and two-way clustering took about three minutes on a laptop. The same model takes 20 seconds in Stata. With tens of thousands of fixed effects (exporter-year, importer-year), expect to run out of memory: the packages do not absorb fixed effects.

## Lower-level access

`glmdecomp.decompose_arrays(y, X, Z, sizes, ...)` takes NumPy arrays directly: `X` is the base design with the focal column first and an intercept last, and `Z` holds the groups' columns side by side, with `sizes` giving the number of columns in each group.

## Tests

```bash
python -m unittest discover tests
```

The tests check adding up, Gelbach's case, order and coding invariance, random orders, frequency weights, offsets and the design-based variances. `examples/validate_against_stata.py` reproduces the paper's three applications and compares them with the Stata command; it needs the application data (see `validation/README.md` in the repository).

## Citation

Henderson, A. *Which covariates account for the change? An exact, order-invariant decomposition of coefficient change in Poisson and other generalized linear models.* Working paper.

Gelbach, J. B. (2016). When do covariates matter? And which ones, and how much? *Journal of Labor Economics*, 34(2), 509–543.

## Licence

MIT (see `LICENSE`): free for anyone to use, copy, modify and redistribute, with the copyright notice kept. Contact: Austin Henderson, austin.henderson@otago.ac.nz.
