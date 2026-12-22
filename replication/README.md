# Replication files

Code and saved results for *Which covariates account for the change?* Run everything from this folder. The Stata code here needs version 19 (the command itself needs 14); the Python scripts need NumPy, pandas, SciPy and Matplotlib.

**Quick check.** `python paper/make_assets.py` rebuilds every number, table and figure in the paper from the saved results, in under a minute. It writes them to `paper/latex/`.

## Applications

1. `do get_data.do` downloads the three data sets.
2. `do applications/run_app2.do NAME`, where `NAME` is `docvis`, `gravity`, `gravityfe`, `nhanes` or `nhanes_sex`.
3. `do applications/worked_example.do` runs the worked example in the online appendix.

Results go to `applications/results/`.

## Simulations

Each file in `sim2/jobs/` is one part of the study and can run at the same time as the others. All of them together take several hours on a laptop.

| Files | What they do |
|---|---|
| `jobs/j_*.do` | the 15 scenarios |
| `jobs/sp_*.do` | population values of the secant allocation |
| `jobs/sb_*.do` | survey bootstrap comparison |
| `jobs/se_check_*.do` | Stata check of the standard-error study |
| `se_shortfall.py`, `se_shortfall_change.py` | why standard errors run small in skewed designs |
| `summarise_sim2.py` | performance measures from the saved replicates |

`verify_version.do`, `verify_version2.do` and `verify_version.py` confirm that later versions of the command reproduce the stored replicates.

The seeds are in the job files, so the results reproduce exactly.
