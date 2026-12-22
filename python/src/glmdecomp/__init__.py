"""glmdecomp: an exact, order-invariant decomposition of coefficient change in
Poisson, logit and least-squares regressions.

When controls are added to a regression, the coefficient of interest moves.
``glmdecomp`` splits that movement into one contribution per group of added
controls. For least squares it gives Gelbach's (2016) decomposition. For
Poisson (including PPML) and logit models it gives the Shapley value of the
omission game of Henderson, "Which covariates account for the change? An
exact, order-invariant decomposition of coefficient change in Poisson and
other generalized linear models": groups are switched off one at a time from
the full model, with the other groups held at their full-model coefficients,
and each group's movement is averaged over all orders of removal.

Main entry point: :func:`decompose`. Example data: :func:`load_icecream`.
Array-level access: :func:`decompose_arrays`.
"""
from pathlib import Path as _Path

import pandas as _pd

from .api import Decomposition, decompose
from .core import ConvergenceError, decompose_arrays

__all__ = ["decompose", "Decomposition", "decompose_arrays", "load_icecream", "ConvergenceError"]
__version__ = "0.5.0"


def load_icecream() -> _pd.DataFrame:
    """Simulated data on 1,000 ice-cream stands, used in the documentation.

    Columns: ``sales`` (ice creams sold per hour), ``beach`` (1 if the stand is
    on the beach), ``tourists`` (hundreds nearby), ``sunshine`` (hours per day)
    and ``region`` (1-3; no effect on sales). Stands on the beach sell more,
    partly because the beach has more tourists and more sunshine. The Stata and
    R packages ship the same data.
    """
    return _pd.read_csv(_Path(__file__).parent / "data" / "icecream.csv")
