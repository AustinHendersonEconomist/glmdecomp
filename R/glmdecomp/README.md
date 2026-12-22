# glmdecomp (R)

You add controls to a regression and the coefficient you care about moves. `glmdecomp` tells you how much of that movement belongs to each group of controls, with standard errors.

**It works for** Poisson regression (including PPML, and Poisson models for prevalence ratios), logit and least squares. **It does not cover** probit, negative binomial, log-binomial, Cox or other survival models. For prevalence or rate ratios from a log-binomial or negative binomial model, a Poisson model with robust standard errors estimates the same ratio and can be decomposed.

Adding the controls one group at a time does not answer the question: when the groups are correlated, the credit each one gets depends on the order. Gelbach (2016) solved this for least squares. `glmdecomp` extends his decomposition to Poisson and logit models. The contributions add up exactly to the change, do not depend on the order in which you list the groups, and equal Gelbach's under least squares.

The package uses base R only, so it runs in restricted research environments. Stata and Python versions give the same numbers.

## Installation

```r
# install.packages("remotes")
remotes::install_github("AustinHendersonEconomist/glmdecomp", subdir = "R/glmdecomp")
```

Without internet access, download the repository and run `install.packages("R/glmdecomp", repos = NULL, type = "source")` from its top folder.

## Example

Do ice-cream stands on the beach sell more because of the tourists, the sunshine or the region? The data are simulated and come with the package.

```r
library(glmdecomp)
res <- glmdecomp(icecream, "sales", focal = ~ beach,
                 groups = list(tourists = ~ tourists, sunshine = ~ sunshine,
                               region = ~ factor(region)))
res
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

`summary(res)` returns a data frame with every quantity; `shares(res)` gives shares with confidence intervals; `coef`, `vcov` and `confint` work as usual. (`glmdecomp()` takes `level` in percent, as Stata does. `confint()` accepts `0.95` or `95`.)

## How it works

Start from the full model and switch one group off: set its coefficients to zero, keep every other group exactly as the full model has it, and refit the base coefficients. The coefficient of interest moves. How far it moves depends on which groups are already off, so `glmdecomp` averages over every order of switching off (a Shapley value). This is not the same as dropping the group and re-estimating, which would let the remaining controls change and take over its role.

## More examples

A survey design (NHANES II, Black vs white adults, high blood pressure):

```r
glmdecomp(nh, "highbp", ~ black, base = ~ age + I(age^2) + female,
          groups = list(bmi = ~ bmi + I(bmi^2), metabolic = ~ diabetes + tcresult,
                        place = ~ factor(region) + rural, household = ~ factor(hsizgp)),
          weights = "finalwgt", vce = "survey", strata = "strata", psu = "psu")
```

A gravity model with exporter and importer fixed effects and two-way clustering:

```r
glmdecomp(g, "trade", ~ comlang, base = ~ factor(ex_feenstra) + factor(im_feenstra),
          groups = list(distance = ~ ldist, border = ~ border, colonial = ~ colony,
                        agreements = ~ comfrt_wto),
          vce = "cluster", cluster = c("ex_feenstra", "im_feenstra"))
```

## Arguments in brief

| Argument | Meaning |
|---|---|
| `focal` | One-sided formula for the term whose coefficient is decomposed; it must give one column. |
| `base` | Covariates in both models (an intercept is always included). |
| `groups` | Named list of one-sided formulas, one per group of added covariates. Interactions with the focal variable are rejected. |
| `family` | `"poisson"` (default), `"logit"` or `"gaussian"` (Gelbach's decomposition). |
| `game` | `"omit"` (default) or `"include"` (sensitivity analysis). |
| `weights`, `weight_type` | Sampling (`"pweight"`, `"aweight"`) or frequency (`"fweight"`) weights. |
| `offset`, `exposure` | Offset, or a positive exposure whose log is used. |
| `vce` | `"robust"`, `"cluster"` (`cluster` = one or two variables) or `"survey"` (`strata`, `psu`). |
| `permutations`, `seed` | Estimate Shapley values from random orders when there are many groups (`maxexact`, default 12). |

See `?glmdecomp` for the full documentation, including what each returned quantity means and how to interpret the contributions.

## Names in the paper and in the code

| In the paper | In the result | What it is |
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

Every dummy variable becomes a column in memory, and the exact calculation refits the base model 2^K times for K groups. A gravity model with 18,360 observations, 272 exporter and importer effects, four groups and two-way clustering took about six minutes on a laptop. The same model takes three minutes in Python and 20 seconds in Stata. With tens of thousands of fixed effects (exporter-year, importer-year), expect to run out of memory: the packages do not absorb fixed effects.

## Tests

`R CMD check glmdecomp` runs `tests/test-glmdecomp.R`. Set the environment variable `GLMDECOMP_VALIDATION` to the folder holding the validation CSV files to include the comparisons with the Stata command (see `validation/README.md` in the repository).

## Citation

Henderson, A. *Which covariates account for the change? An exact, order-invariant decomposition of coefficient change in Poisson and other generalized linear models.* Working paper.

Gelbach, J. B. (2016). When do covariates matter? And which ones, and how much? *Journal of Labor Economics*, 34(2), 509–543.

## Licence

MIT (see `LICENSE`): free for anyone to use, copy, modify and redistribute, with the copyright notice kept. Contact: Austin Henderson, austin.henderson@otago.ac.nz.
