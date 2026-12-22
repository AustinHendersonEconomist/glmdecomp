# Reproduce the paper's three applications and compare with the Stata command's saved results.
# Run from the top folder:  Rscript R/validate_against_stata.R
# (needs the package installed; the trade model takes several minutes with R's reference BLAS)
library(glmdecomp)
cmp <- function(r, f) {
  s <- read.csv(f)
  c(est = max(abs(c(r$contrib, r$change) - c(s$est[-1], s$est[1]))),
    se = max(abs(c(r$se, r$se_change) - c(s$se[-1], s$se[1]))),
    secant = max(abs(r$secant - s$secant[-1])))
}
d <- read.csv("validation/docvis.csv")
r1 <- glmdecomp(d, "docvis", ~ female, base = ~ age + I(age^2),
                groups = list(work = ~ outwork + self, family = ~ married + kids,
                              income = ~ hhninc, education = ~ factor(edlevel)))
print(r1)
print(cmp(r1, "validation/stata_docvis.csv"))
n <- read.csv("validation/nhanes.csv")
t0 <- Sys.time()
r2 <- glmdecomp(n, "highbp", ~ black, base = ~ age + I(age^2) + female,
                groups = list(bmi = ~ bmi + I(bmi^2), metabolic = ~ diabetes + tcresult,
                              place = ~ factor(region) + rural, household = ~ factor(hsizgp)),
                weights = "finalwgt", vce = "survey", strata = "strata", psu = "psu")
print(Sys.time() - t0); cat("df", r2$df, "\n")
print(cmp(r2, "validation/stata_nhanes.csv"))
print(shares(r2))
print(confint(r2))
g <- read.csv("validation/gravity.csv")
t0 <- Sys.time()
r3 <- glmdecomp(g, "trade", ~ comlang, base = ~ factor(ex_feenstra) + factor(im_feenstra),
                groups = list(distance = ~ ldist, border = ~ border, colonial = ~ colony, agreements = ~ comfrt_wto),
                vce = "cluster", cluster = c("ex_feenstra", "im_feenstra"))
print(Sys.time() - t0)
print(cmp(r3, "validation/stata_gravityfe.csv"))
