\name{shares}
\alias{shares}
\title{Shares of the change}
\description{
Contributions as percentages of the change, with delta-method confidence
intervals. Report shares only when the confidence interval for the change
excludes zero: they are ratios and behave badly when the change is near zero.
Shares can exceed 100 percent when other groups move the coefficient the other
way.
}
\usage{shares(object)}
\arguments{\item{object}{A \code{"glmdecomp"} object.}}
\value{A data frame with columns \code{share}, \code{lower} and \code{upper}, in percent.}
\seealso{\code{\link{glmdecomp}}}
