# Tests for glmdecomp, in base R (run by R CMD check, or with Rscript from this folder).
library(glmdecomp)

near <- function(a, b, tol = 1e-8) isTRUE(all(abs(unname(a) - unname(b)) < tol))

simulate <- function(n = 1500, seed = 1, family = "poisson") {
  set.seed(seed)
  u <- rnorm(n)
  x <- rbinom(n, 1, plogis(-0.3 + 0.9 * u))
  z1 <- 0.7 * u + 0.5 * x + rnorm(n)
  z2 <- rbinom(n, 1, plogis(-0.2 + 0.8 * u + 0.4 * x))
  z3 <- 0.5 * z1 + rnorm(n)
  region <- sample(c("north", "south", "west"), n, TRUE)
  cc <- rnorm(n)
  eta <- -0.5 + 0.4 * x + 0.1 * cc + 0.4 * z1 + 0.5 * z2 + 0.3 * z3 + 0.2 * (region == "west")
  y <- switch(family, poisson = rpois(n, exp(eta)), logit = rbinom(n, 1, plogis(eta)), gaussian = eta + rnorm(n))
  data.frame(y, x, cc, z1, z2, z3, region, cl = sample(0:59, n, TRUE), w = runif(n, 0.5, 2))
}
G <- list(g1 = ~ z1, g2 = ~ z2, g3 = ~ z3 + region)

# adding up, secant check and moment matching, all families
for (fam in c("poisson", "logit", "gaussian")) {
  r <- glmdecomp(simulate(family = fam), "y", ~ x, G, base = ~ cc, family = fam)
  stopifnot(near(sum(r$contrib), r$change, 1e-10), near(sum(r$secant), r$change, 1e-10), abs(r$check) < 1e-9)
}

# Gelbach under least squares: every allocation agrees and the game is additive
r <- glmdecomp(simulate(family = "gaussian"), "y", ~ x, G, base = ~ cc, family = "gaussian")
stopifnot(near(r$contrib, r$naive, 1e-10), near(r$contrib, r$secant, 1e-10), near(r$contrib, r$alone, 1e-10),
          abs(r$nonadditivity) < 1e-10)

# order invariance
d <- simulate()
a <- glmdecomp(d, "y", ~ x, G, base = ~ cc)
b <- glmdecomp(d, "y", ~ x, G[c("g3", "g1", "g2")], base = ~ cc)
stopifnot(near(a$contrib, b$contrib[names(a$contrib)], 1e-10), near(a$se, b$se[names(a$se)], 1e-10))

# coding invariance: recentring and a different reference category
for (fam in c("poisson", "logit")) {
  d <- simulate(family = fam)
  a <- glmdecomp(d, "y", ~ x, G, base = ~ cc, family = fam)
  d2 <- transform(d, z1 = z1 + 5, region = c(north = "c", south = "a", west = "b")[region])
  b <- glmdecomp(d2, "y", ~ x, G, base = ~ cc, family = fam)
  stopifnot(near(a$contrib, b$contrib, 1e-8))
}

# inclusion game adds up
r <- glmdecomp(simulate(), "y", ~ x, G, base = ~ cc, game = "include")
stopifnot(near(sum(r$contrib), r$change, 1e-10))

# random orders: exact adding up, close to the exact values, reproducible with a seed
d <- simulate()
ex <- glmdecomp(d, "y", ~ x, G, base = ~ cc)
mc <- glmdecomp(d, "y", ~ x, G, base = ~ cc, permutations = 400, seed = 3)
mc2 <- glmdecomp(d, "y", ~ x, G, base = ~ cc, permutations = 400, seed = 3)
stopifnot(near(sum(mc$contrib), mc$change, 1e-10), all(abs(mc$contrib - ex$contrib) < 6 * mc$mcse + 1e-12),
          near(mc$contrib, mc2$contrib, 1e-15))

# frequency weights equal expanded data
d <- simulate(n = 400); d$f <- (seq_len(nrow(d)) %% 3) + 1
a <- glmdecomp(d, "y", ~ x, G, base = ~ cc, weights = "f", weight_type = "fweight")
big <- d[rep(seq_len(nrow(d)), d$f), ]
b <- glmdecomp(big, "y", ~ x, G, base = ~ cc)
stopifnot(near(a$contrib, b$contrib, 1e-9), near(a$se / b$se, 1, 1e-8))

# clustered and survey designs
d <- simulate()
r <- glmdecomp(d, "y", ~ x, G, base = ~ cc, vce = "cluster", cluster = "cl")
stopifnot(all(is.finite(r$se)))
d$stratum <- d$cl %/% 2; d$unit <- d$cl %% 2
s <- glmdecomp(d, "y", ~ x, G, base = ~ cc, weights = "w", vce = "survey", strata = "stratum", psu = "unit")
stopifnot(s$df == length(unique(d$cl)) - length(unique(d$stratum)))
d$unit[d$stratum == 0] <- 0
t1 <- glmdecomp(d, "y", ~ x, G, base = ~ cc, weights = "w", vce = "survey", strata = "stratum", psu = "unit")
stopifnot(all(is.na(t1$se)))

# offset and exposure agree
d <- simulate(); d$t <- exp(d$cc / 3); d$lt <- log(d$t)
stopifnot(near(glmdecomp(d, "y", ~ x, G, offset = "lt")$contrib, glmdecomp(d, "y", ~ x, G, exposure = "t")$contrib, 1e-12))

# input errors
d <- simulate()
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(err(glmdecomp(d, "y", ~ region, G)),                 # focal with two columns
          err(glmdecomp(d, "y", ~ x, list(bad = ~ x:z1))),     # interaction with the focal variable
          err(glmdecomp(d, "y", ~ x, G, base = ~ z1)),         # variable in base and a group
          err(glmdecomp(d, "y", ~ x, G, vce = "survey")))      # survey without psu

# tables and shares
r <- glmdecomp(simulate(), "y", ~ x, G, base = ~ cc)
tab <- summary(r)
stopifnot(identical(rownames(tab), c("g1", "g2", "g3", "Total")), near(sum(shares(r)$share), 100, 1e-8),
          identical(dim(vcov(r)), c(4L, 4L)), nrow(confint(r)) == 4)

# the shipped example: the same numbers as the Stata and Python packages
IG <- list(tourists = ~ tourists, sunshine = ~ sunshine, region = ~ factor(region))
r <- glmdecomp(icecream, "sales", ~ beach, IG)
stopifnot(near(r$contrib, c(0.28646357168746184, 0.191346629731747, 0.0004996904136267593), 1e-9),
          near(r$se, c(0.025009603242934268, 0.022398175568052188, 0.001820103989754952), 1e-9))

# shares are printed only when the interval for the change excludes zero
stopifnot(!any(grepl("Shares not shown", capture.output(print(r)))),
          any(grepl("Shares not shown", capture.output(print(glmdecomp(icecream, "sales", ~ beach, IG["region"]))))))

# confint() takes a proportion or a percentage; glmdecomp() insists on percent
stopifnot(identical(confint(r, level = 0.9), confint(r, level = 90)), near(confint(r), confint(r, level = 0.95), 1e-12),
          inherits(try(glmdecomp(icecream, "sales", ~ beach, IG, level = 0.95), silent = TRUE), "try-error"))

# the paper's applications against the Stata command, when the validation data are present
vdir <- Sys.getenv("GLMDECOMP_VALIDATION", "../../../validation")
if (file.exists(file.path(vdir, "docvis.csv"))) {
  cmp <- function(r, f, tol = 1e-9) {
    s <- read.csv(file.path(vdir, f))
    stopifnot(near(c(r$contrib, r$change), c(s$est[-1], s$est[1]), tol),
              near(c(r$se, r$se_change), c(s$se[-1], s$se[1]), tol),
              near(r$secant, s$secant[-1], tol))
  }
  d <- read.csv(file.path(vdir, "docvis.csv"))
  cmp(glmdecomp(d, "docvis", ~ female, base = ~ age + I(age^2),
                groups = list(work = ~ outwork + self, family = ~ married + kids,
                              income = ~ hhninc, education = ~ factor(edlevel))), "stata_docvis.csv")
  d <- read.csv(file.path(vdir, "nhanes.csv"))
  r <- glmdecomp(d, "highbp", ~ black, base = ~ age + I(age^2) + female,
                 groups = list(bmi = ~ bmi + I(bmi^2), metabolic = ~ diabetes + tcresult,
                               place = ~ factor(region) + rural, household = ~ factor(hsizgp)),
                 weights = "finalwgt", vce = "survey", strata = "strata", psu = "psu")
  stopifnot(r$df == 31)
  cmp(r, "stata_nhanes.csv")
  cat("Stata comparisons passed\n")
}
cat("all tests passed\n")
