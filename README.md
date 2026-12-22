# glmdecomp

**When you add controls to a regression and a coefficient moves, which controls moved it?**

`glmdecomp` splits the movement into one contribution per group of controls, with standard errors. The contributions add up exactly to the change and do not depend on the order in which you list the groups. It works for

- Poisson regression, including PPML gravity models and Poisson models for prevalence or rate ratios,
- logit, and
- least squares, where it gives the decomposition of [Gelbach (2016)](https://doi.org/10.1086/683668).

There are three versions, for **Stata**, **R** and **Python**. They give the same numbers.

**Read the paper:** [Which covariates account for the change?](paper/Henderson_2026_glmdecomp_v1.1.pdf) (version 1.1, 22 December 2026) and its [online appendix](paper/Henderson_2026_glmdecomp_v1.1_appendix.pdf). Also on [SSRN](https://ssrn.com/abstract=7853838).

## Install

**Stata** (14 or later, no other packages needed)

```stata
net install glmdecomp, from("https://raw.githubusercontent.com/AustinHendersonEconomist/glmdecomp/main/stata")
```

**R** (base R only)

```r
# install.packages("remotes")
remotes::install_github("AustinHendersonEconomist/glmdecomp", subdir = "R/glmdecomp")
```

**Python** (NumPy, pandas, SciPy)

```bash
pip install "git+https://github.com/AustinHendersonEconomist/glmdecomp#subdirectory=python"
```

Working in a data lab without internet access? Download this repository as a zip file and take the folder you need. The [R](R/glmdecomp/README.md) and [Python](python/README.md) pages have the details; in Stata, use `net install glmdecomp, from("<folder>/stata")`.

## Two-minute example

Ice-cream stands on the beach sell 2.15 times as much as other stands. Is that the tourists, the sunshine or the region? (The data are simulated and come with each version.)

```stata
sysuse icecream, clear
glmdecomp sales, focal(i.beach) groups(tourists: tourists | sunshine: sunshine | region: i.region)
```

```
Decomposition of the change in 1.beach (poisson, log ratio scale; game: omit)
Observations:        1,000   Std. err.: robust
Base   0.76628   full   0.28797   change (base - full)   0.47831 (se 0.03665)
As ratios: base  2.1517   full  1.3337   base/full  1.6133
------------------------------------------------------------------------------
Group           Contribution Std. err.  [95% conf. interval] Share %    Secant
------------------------------------------------------------------------------
tourists             0.28646   0.02501    0.23745    0.33548    59.9   0.28634
sunshine             0.19135   0.02240    0.14745    0.23525    40.0   0.19150
region               0.00050   0.00182   -0.00307    0.00407     0.1   0.00047
------------------------------------------------------------------------------
```

With all three groups in the model the ratio falls from 2.15 to 1.33. Tourists account for 60% of that fall in logs, sunshine for 40%, and region for none of it.

The same example in R and in Python:

```r
library(glmdecomp)
glmdecomp(icecream, "sales", focal = ~ beach,
          groups = list(tourists = ~ tourists, sunshine = ~ sunshine, region = ~ factor(region)))
```

```python
import glmdecomp as gd
gd.decompose(gd.load_icecream(), "sales", focal="beach",
             groups={"tourists": ["tourists"], "sunshine": ["sunshine"], "region": ["C(region)"]})
```

## Why not add the controls one at a time?

Because the answer depends on the order. In the gravity model of Santos Silva and Tenreyro (2006), controls cut the effect of a common language on trade from a ratio of 2.98 to 1.47. The grey bars show the credit each group can get when controls are added one at a time, over every possible order. The blue points are the decomposition.

![Four ways to divide the change in the common-language coefficient](docs/trade.png)

## How it works

1. Fit the full model. Its fitted values, used as the outcome, give exactly the same base-model coefficients as the original data do.
2. Switch a group off: set its coefficients to zero, hold every other group's coefficients at their full-model values, and refit the base coefficients to those fitted values. Record how far the coefficient of interest moves.
3. In a nonlinear model the answer depends on which groups are already off, so average over every order of switching off (the Shapley value).

Switching all the groups off gives back the base model, so the contributions add up to the whole change. Standard errors come from influence functions and can be robust, clustered (one or two ways) or design-based for surveys.

## Before you use it

- **It is a description, not a causal effect.** The contributions say how two fitted models differ. If one group of controls causes another, the path they share is credited to the group closest to the outcome.
- **It needs a Poisson, logit or least-squares model.** Probit, negative binomial, log-binomial and Cox models are not covered. For ratios from a log-binomial or negative binomial model, a Poisson model with robust standard errors estimates the same ratio and can be decomposed.
- **Under logit, unrelated controls can get a contribution,** because odds ratios change when any predictor of the outcome is added. For ratios, prefer Poisson.
- **If a few observations are very influential, treat the intervals as approximate.** This is common in trade data.
- **Many fixed effects are slow.** They enter as dummy variables. A gravity model with 272 of them takes about 20 seconds in Stata, three minutes in Python and six in R.

## What is here

| Folder | Contents |
|---|---|
| `paper/` | working paper and online appendix |
| `stata/` | command, help file, example data, tests |
| `R/glmdecomp/` | R package |
| `python/` | Python package |
| `validation/` | comparison of the three versions on the paper's applications |
| `replication/` | code and saved results for the paper's simulations and applications |

## Cite

> Henderson, A. (2026). Which covariates account for the change? An exact, order-invariant decomposition of coefficient change in Poisson and other generalized linear models. Working paper, version 1.1 (22 December 2026), University of Otago. https://ssrn.com/abstract=7853838

GitHub's "Cite this repository" button gives this in BibTeX.

## Questions and problems

Please [open an issue](https://github.com/AustinHendersonEconomist/glmdecomp/issues) or write to austin.henderson@otago.ac.nz.

MIT licence: free to use, change and share, with the copyright notice kept.
