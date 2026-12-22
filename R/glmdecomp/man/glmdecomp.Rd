\name{glmdecomp}
\alias{glmdecomp}
\title{Decompose the change in a coefficient between a base and a full GLM}
\description{
You add controls to a regression and the coefficient you care about moves.
\code{glmdecomp} tells you how much of that movement belongs to each group of
controls, with standard errors.

It works for Poisson regression (including PPML, and Poisson models for
prevalence ratios), logit and least squares. For least squares it gives the
decomposition of Gelbach (2016). It does not cover probit, negative binomial,
log-binomial, Cox or other survival models.

A group's contribution is how far the coefficient moves when that group is
switched off, with the other groups held exactly as the full model has them,
averaged over every order in which the groups could be switched off (a Shapley
value). The contributions add up exactly to the change \code{b_base - b_full}
and do not depend on the order in which the groups are listed.
}
\usage{
glmdecomp(data, outcome, focal, groups, base = NULL,
          family = c("poisson", "logit", "gaussian"), game = c("omit", "include"),
          weights = NULL, weight_type = c("pweight", "aweight", "fweight"),
          offset = NULL, exposure = NULL, vce = c("robust", "cluster", "survey"),
          cluster = NULL, strata = NULL, psu = NULL, permutations = 0, seed = NULL,
          maxexact = 12, level = 95, se = TRUE)
}
\arguments{
  \item{data}{A data frame. Rows with a missing value in any variable used are
    dropped, so the base and full models use the same sample.}
  \item{outcome}{Name of the dependent variable. Non-negative for
    \code{"poisson"} (counts, rates, trade flows, or a 0/1 outcome for
    prevalence ratios); in [0, 1] for \code{"logit"}.}
  \item{focal}{One-sided formula (or variable name) for the term whose
    coefficient is decomposed, e.g. \code{~ female}. It must give a single
    column: a 0/1 or continuous variable, or a two-level factor.}
  \item{groups}{Named list of one-sided formulas, one per group of added
    covariates, e.g.
    \code{list(bmi = ~ bmi + I(bmi^2), place = ~ factor(region) + rural)}.
    Factors use treatment contrasts with the first level as reference.
    Interactions with the focal variable are rejected, because they change
    what its coefficient means.}
  \item{base}{Optional one-sided formula for covariates in both models besides
    the focal term. An intercept is always included.}
  \item{family}{\code{"poisson"} (log link, including Poisson
    pseudo-maximum likelihood and modified Poisson for prevalence ratios),
    \code{"logit"}, or \code{"gaussian"} (least squares).}
  \item{game}{\code{"omit"} (default) or \code{"include"}, which switches groups
    on from the base model's linear index; a sensitivity analysis.}
  \item{weights}{Optional name of a weight variable.}
  \item{weight_type}{\code{"pweight"} (default) and \code{"aweight"} are treated
    as sampling weights in the variance; \code{"fweight"} as frequency weights.}
  \item{offset, exposure}{Optional name of an offset variable (coefficient one
    in the linear index) or of a positive exposure whose log is used.}
  \item{vce}{\code{"robust"} (default; heteroskedasticity-robust with factor
    \eqn{n/(n-1)}), \code{"cluster"} (one cluster variable, or two for two-way
    clustering) or \code{"survey"} (Taylor linearisation within strata, with
    design degrees of freedom equal to the number of PSUs minus the number of
    strata; a stratum with a single PSU gives missing standard errors).}
  \item{cluster}{Name of one cluster variable, or a character vector of two.}
  \item{strata, psu}{Names of the survey design variables.}
  \item{permutations}{0 (default) for exact Shapley values from all
    \eqn{2^K} subsets of groups; a positive number to estimate them from that
    many random orders of removal. Adding up remains exact, and the largest
    Monte Carlo standard error is returned as \code{mcse}.}
  \item{seed}{Optional random seed for the random orders.}
  \item{maxexact}{Largest number of groups for exact computation (default 12).}
  \item{level}{Confidence level in percent.}
  \item{se}{Compute standard errors (set \code{FALSE} inside your own bootstrap
    or jackknife).}
}
\section{Reading the output}{
A positive contribution means that adjusting for the group lowers the
coefficient; a negative one means that it raises it. \emph{Share} is the
contribution as a percentage of the change. Shares can exceed 100 percent when
other groups move the coefficient the other way, and are not printed when the
interval for the change includes zero. \emph{Secant} is a second exact split of
the change; it should be close to the main column, and if it is not, report
both. \emph{Non-additivity} is how far the change exceeds the sum of the groups'
effects when each is switched off alone; when it is small, any reasonable method
of splitting gives about the same answer. The \emph{moment-matching check}
should be near zero.
}
\details{
For a subset \eqn{S} of groups, the value \eqn{v(S)} is the movement of the
focal coefficient when the base model is re-estimated on the full model's
fitted values with the groups in \eqn{S} switched off and the others held at
their full-model coefficients (as an offset). For canonical links this is the
same as a constrained regression of the outcome itself, because fitting the
outcome and fitting the full model's fitted values give the same estimates.
The contribution of group \eqn{k} is its Shapley value: the average of
\eqn{v(S \cup \{k\}) - v(S)} over all orders of removal. Each such step is a
weighted least-squares regression of the group's index on the base
regressors, with each observation weighted by the slope of the inverse link
averaged between the two fits (its secant weight).

Standard errors come from influence functions: each refit is a GLM with an
offset built from estimated coefficients, so its influence function is the
usual one plus a correction for those coefficients.

Contributions describe how two fitted models differ. They are built from the
groups' full-model coefficients, which are not causal effects in general;
describe a contribution as the amount by which adjustment for a group "is
associated with a reduction" in the coefficient. If one group causes another,
the shared path is credited to the group closest to the outcome. Under the log
link a group independent of the focal variable and of the other covariates
receives zero in the population; under the logit link it need not, because the
odds ratio is non-collapsible.

The function follows the Stata command \code{glmdecomp} step
for step and reproduces its results to machine precision.
}
\value{
An object of class \code{"glmdecomp"}, a list with elements
\item{contrib, se}{Named vectors of contributions and standard errors.}
\item{change, se_change}{The change \code{b_base - b_full} and its standard error.}
\item{b_base, b_full}{The focal coefficient in the base and full models.}
\item{V}{Variance matrix of the contributions and the change (last row and column).}
\item{secant}{The secant allocation: a second exact split from the base and
  full fits alone; a check on the main result.}
\item{alone}{Singletons: the change when each group alone is switched off.}
\item{nonadditivity}{\code{change - sum(alone)}; when small, the allocation
  rule hardly matters.}
\item{naive}{Product-of-coefficients shortcut (Gelbach's formula applied to the
  linear index, ignoring the GLM weights); need not sum to the change.}
\item{wlin}{Weighted linearisation around the full model; need not sum to the change.}
\item{check}{Numerical check of moment matching (should be about \eqn{10^{-15}}).}
\item{df}{Design degrees of freedom (finite for survey designs only; intervals
  then use the t distribution).}
\item{mcse}{Largest Monte Carlo standard error when \code{permutations} is used.}
\item{n}{Number of observations used.}
and the settings used. See \code{\link{glmdecomp-methods}} and \code{\link{shares}}.
}
\references{
Gelbach, J. B. (2016). When do covariates matter? And which ones, and how much?
\emph{Journal of Labor Economics}, 34(2), 509--543.

Henderson, A. Which covariates account for the change? An exact,
order-invariant decomposition of coefficient change in Poisson and other
generalized linear models. Working paper.
}
\seealso{\code{\link{shares}}, \code{\link{glmdecomp-methods}}, \code{\link{glmdecomp_fit}}}
\examples{
# Do ice-cream stands on the beach sell more because of the tourists, the
# sunshine or the region?  (simulated data)
res <- glmdecomp(icecream, "sales", focal = ~ beach,
                 groups = list(tourists = ~ tourists, sunshine = ~ sunshine,
                               region = ~ factor(region)))
res
shares(res)
summary(res)

# Gelbach's decomposition: least squares
glmdecomp(icecream, "sales", focal = ~ beach,
          groups = list(tourists = ~ tourists, sunshine = ~ sunshine,
                        region = ~ factor(region)),
          family = "gaussian")
}
\keyword{regression}
