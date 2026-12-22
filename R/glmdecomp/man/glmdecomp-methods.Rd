\name{glmdecomp-methods}
\alias{glmdecomp-methods}
\alias{print.glmdecomp}
\alias{summary.glmdecomp}
\alias{coef.glmdecomp}
\alias{vcov.glmdecomp}
\alias{confint.glmdecomp}
\alias{as.data.frame.glmdecomp}
\title{Methods for glmdecomp objects}
\description{
\code{print} shows the decomposition table in the layout of the Stata command.
\code{summary} and \code{as.data.frame} return every reported quantity as a
data frame, one row per group and a total row. \code{coef}, \code{vcov} and
\code{confint} return the contributions, their variance matrix (with the change
in the last row and column) and confidence intervals for the contributions and
the change.
}
\usage{
\method{print}{glmdecomp}(x, ...)
\method{summary}{glmdecomp}(object, ...)
\method{coef}{glmdecomp}(object, ...)
\method{vcov}{glmdecomp}(object, ...)
\method{confint}{glmdecomp}(object, parm, level = NULL, ...)
\method{as.data.frame}{glmdecomp}(x, row.names = NULL, optional = FALSE, ...)
}
\arguments{
  \item{x, object}{A \code{"glmdecomp"} object.}
  \item{parm}{Ignored; all contributions and the change are returned.}
  \item{level}{Confidence level, as a proportion (\code{0.95}, the usual R form) or in
    percent (\code{95}, as in \code{\link{glmdecomp}}); defaults to the level used
    in the fit.}
  \item{row.names, optional}{Ignored.}
  \item{...}{Ignored.}
}
\value{
\code{summary} and \code{as.data.frame}: a data frame with columns
\code{contribution}, \code{se}, \code{lower}, \code{upper}, \code{ratio}
(\eqn{e^{\phi}}, for the log and logit links), \code{share},
\code{share_lower}, \code{share_upper}, \code{secant}, \code{alone},
\code{naive} and \code{wlin}.
}
\seealso{\code{\link{glmdecomp}}, \code{\link{shares}}}
