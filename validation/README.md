# Do the three versions agree?

The `stata_*.csv` files are the Stata command's saved results for the three applications in the paper. The R and Python versions reproduce them to better than 1e-12. To check this yourself:

1. **Get the data.** They belong to their sources, so they are not in this repository. In Stata, change to the `replication` folder and run `do get_data.do`. It downloads the three data sets and writes `docvis.csv`, `nhanes.csv` and `gravity.csv` here.
2. **Python:** `python python/examples/validate_against_stata.py` (about one to three minutes).
3. **R:** from the repository's top folder, `Rscript R/validate_against_stata.R` (about six minutes).

| File | Application | Standard errors |
|---|---|---|
| `docvis` | gender and doctor visits, German Socio-Economic Panel 1984 | robust |
| `nhanes` | race and high blood pressure, NHANES II | survey |
| `gravity` | common language and trade, with exporter and importer effects | two-way clustered |
