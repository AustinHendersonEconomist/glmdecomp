\name{glmdecomp_fit}
\alias{glmdecomp_fit}
\title{Decompose from design matrices}
\description{
Lower-level interface used by \code{\link{glmdecomp}}: takes the design
matrices directly. Most users want \code{\link{glmdecomp}}.
}
\usage{
glmdecomp_fit(y, X, Z, sizes, w = NULL, o = NULL, family = "poisson", game = "omit",
              vce = "robust", c1 = NULL, c2 = NULL, c12 = NULL, strata = NULL, psu = NULL,
              fweights = FALSE, permutations = 0L, se = TRUE)
}
\arguments{
  \item{y}{Outcome vector.}
  \item{X}{Base design matrix with the focal column first and the intercept last.}
  \item{Z}{Added covariates; the columns of each group are consecutive.}
  \item{sizes}{Number of columns in each group, in order.}
  \item{w, o}{Weights and offset (default ones and zeros).}
  \item{family}{\code{"poisson"}, \code{"logit"} or \code{"gaussian"}.}
  \item{game}{\code{"omit"} or \code{"include"}.}
  \item{vce}{\code{"robust"}, \code{"cluster"}, \code{"cluster2"} or \code{"survey"}.}
  \item{c1, c2, c12}{Integer cluster identifiers: first, second, and their intersection.}
  \item{strata, psu}{Survey design identifiers.}
  \item{fweights}{Treat \code{w} as frequency weights in the robust variance.}
  \item{permutations}{0 for exact Shapley values, otherwise the number of random orders.}
  \item{se}{Compute standard errors.}
}
\value{A list of raw results (unnamed vectors); see \code{\link{glmdecomp}} for their meaning.}
\keyword{internal}
