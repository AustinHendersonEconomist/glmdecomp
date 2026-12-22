#' Decompose the change in a coefficient between a base and a full GLM
#'
#' The base model regresses \code{outcome} on the focal term and \code{base};
#' the full model adds the covariates in \code{groups}. The change
#' \code{b_base - b_full} in the focal coefficient is split into one
#' contribution per group: the Shapley value of the \emph{omission game}, in
#' which groups are switched off one at a time from the full model while the
#' other groups keep their full-model coefficients. The contributions sum
#' exactly to the change, do not depend on the order of the groups or on how
#' covariates are coded, and equal Gelbach's (2016) decomposition when
#' \code{family = "gaussian"}.
#'
#' @param data A data frame. Rows with a missing value in any variable used
#'   are dropped, so the base and full models use the same sample.
#' @param outcome Name of the dependent variable. Non-negative for
#'   \code{"poisson"} (counts, rates, trade flows, or a 0/1 outcome for
#'   prevalence ratios); in [0, 1] for \code{"logit"}.
#' @param focal One-sided formula or variable name for the term whose
#'   coefficient is decomposed, e.g. \code{~ female}. It must give a single
#'   column (a 0/1 or continuous variable, or a two-level factor).
#' @param groups Named list of one-sided formulas, one per group of added
#'   covariates, e.g. \code{list(bmi = ~ bmi + I(bmi^2), place = ~ factor(region) + rural)}.
#' @param base Optional one-sided formula for covariates in both models
#'   besides the focal term. An intercept is always included.
#' @param family \code{"poisson"} (log link, including PPML and modified
#'   Poisson for prevalence ratios), \code{"logit"}, or \code{"gaussian"}
#'   (least squares: Gelbach's decomposition).
#' @param game \code{"omit"} (default) or \code{"include"} (groups switched on
#'   from the base model's linear index; a sensitivity analysis).
#' @param weights Optional name of a weight variable.
#' @param weight_type \code{"pweight"} (default) or \code{"aweight"}, treated
#'   as sampling weights in the variance, or \code{"fweight"}, frequency weights.
#' @param offset,exposure Optional name of an offset variable (coefficient
#'   one in the linear index) or of a positive exposure whose log is used.
#' @param vce \code{"robust"} (default), \code{"cluster"} (needs
#'   \code{cluster}) or \code{"survey"} (needs \code{psu}, and normally
#'   \code{strata} and sampling \code{weights}).
#' @param cluster Name of one cluster variable, or two for two-way clustering.
#' @param strata,psu Names of the survey design variables.
#' @param permutations 0 (default) for exact Shapley values from all
#'   \eqn{2^K} subsets; a positive number to estimate them from that many
#'   random orders (adding up remains exact).
#' @param seed Optional random seed for the random orders.
#' @param maxexact Largest number of groups for exact computation (default 12).
#' @param level Confidence level in percent.
#' @param se Compute standard errors (set \code{FALSE} inside your own
#'   bootstrap or jackknife).
#'
#' @return An object of class \code{"glmdecomp"}: a list with elements
#' \describe{
#'   \item{contrib, se}{Named vectors of contributions and standard errors.}
#'   \item{change, se_change}{The change \code{b_base - b_full} and its standard error.}
#'   \item{b_base, b_full}{The focal coefficient in the base and full models.}
#'   \item{V}{Variance matrix of the contributions and the change.}
#'   \item{secant}{The secant allocation: a second exact split from the base
#'     and full fits alone (each observation weighted by the average slope of
#'     the inverse link between them); a check on the main result.}
#'   \item{alone}{Singletons: the change when each group alone is switched off.}
#'   \item{nonadditivity}{\code{change - sum(alone)}; when small, the
#'     allocation rule hardly matters.}
#'   \item{naive}{Product-of-coefficients shortcut (Gelbach's formula applied
#'     to the linear index); need not sum to the change.}
#'   \item{wlin}{Weighted linearisation around the full model; need not sum to the change.}
#'   \item{check}{Numerical check of moment matching (should be about 1e-15).}
#'   \item{df}{Design degrees of freedom (finite for survey designs only;
#'     intervals then use the t distribution).}
#'   \item{mcse}{Largest Monte Carlo standard error when \code{permutations} is used.}
#'   \item{n}{Number of observations used.}
#' }
#' Methods: \code{print}, \code{summary}, \code{coef}, \code{vcov},
#' \code{confint} and \code{as.data.frame}; shares with delta-method
#' intervals from \code{\link{shares}}.
#'
#' @details Contributions describe how two fitted models differ. They are
#' built from the groups' full-model coefficients, which are not causal
#' effects in general; describe a contribution as the amount by which
#' adjustment for a group "is associated with a reduction" in the
#' coefficient. If one group causes another, the shared path is credited to
#' the group closest to the outcome.
#'
#' @references
#' Gelbach, J. B. (2016). When do covariates matter? And which ones, and how
#' much? \emph{Journal of Labor Economics}, 34(2), 509--543.
#'
#' Henderson, A. Which covariates account for the change? An exact,
#' order-invariant decomposition of coefficient change in Poisson and other
#' generalized linear models. Working paper.
#'
#' @examples
#' res <- glmdecomp(icecream, "sales", focal = ~ beach,
#'                  groups = list(tourists = ~ tourists, sunshine = ~ sunshine,
#'                                region = ~ factor(region)))
#' res
#' shares(res)
#' @export
glmdecomp <- function(data, outcome, focal, groups, base = NULL,
                      family = c("poisson", "logit", "gaussian"), game = c("omit", "include"),
                      weights = NULL, weight_type = c("pweight", "aweight", "fweight"),
                      offset = NULL, exposure = NULL, vce = c("robust", "cluster", "survey"),
                      cluster = NULL, strata = NULL, psu = NULL, permutations = 0, seed = NULL,
                      maxexact = 12, level = 95, se = TRUE) {
  family <- match.arg(family); game <- match.arg(game)
  weight_type <- match.arg(weight_type); vce <- match.arg(vce)
  level <- .percent(level, "glmdecomp")
  if (!is.data.frame(data)) stop("data must be a data frame", call. = FALSE)
  if (!is.null(offset) && !is.null(exposure)) stop("specify offset or exposure, not both", call. = FALSE)
  if (is.character(focal)) focal <- stats::reformulate(focal)
  if (is.character(base)) base <- stats::reformulate(base)
  if (!is.list(groups) || is.null(names(groups)) || any(names(groups) == ""))
    stop("groups must be a named list of one-sided formulas", call. = FALSE)
  groups <- lapply(groups, function(g) if (is.character(g)) stats::reformulate(g) else g)
  K <- length(groups)
  if (K > maxexact && permutations == 0)
    stop(sprintf("%d groups: exact Shapley values need 2^%d fits; set permutations or raise maxexact", K, K), call. = FALSE)
  if (vce == "cluster" && !(length(cluster) %in% 1:2)) stop("vce = 'cluster' needs one or two cluster variables", call. = FALSE)
  if (vce == "survey" && is.null(psu)) stop("vce = 'survey' needs psu (and normally strata and sampling weights)", call. = FALSE)

  # variables used, checks, and the complete-case sample
  fv <- all.vars(focal)
  bv <- if (is.null(base)) character(0) else all.vars(base)
  gv <- lapply(groups, all.vars)
  for (g in names(groups)) {
    if (length(intersect(fv, gv[[g]]))) stop(sprintf("group '%s' uses the focal variable; interactions with the focal variable change what its coefficient means", g), call. = FALSE)
    if (length(intersect(bv, gv[[g]]))) stop(sprintf("%s appear in both the base model and group '%s'", paste(intersect(bv, gv[[g]]), collapse = ", "), g), call. = FALSE)
  }
  extra <- c(weights, offset, exposure, cluster, if (vce == "survey") c(strata, psu))
  used <- unique(c(outcome, fv, bv, unlist(gv), extra))
  miss <- setdiff(used, names(data))
  if (length(miss)) stop("variables not found in the data: ", paste(miss, collapse = ", "), call. = FALSE)
  d <- data[stats::complete.cases(data[, used, drop = FALSE]), , drop = FALSE]
  if (!nrow(d)) stop("no complete observations", call. = FALSE)

  mm <- function(f) {
    M <- stats::model.matrix(f, stats::model.frame(f, d, na.action = stats::na.pass))
    M <- M[, colnames(M) != "(Intercept)", drop = FALSE]
    M[, apply(M, 2, function(col) length(unique(col)) > 1), drop = FALSE]
  }
  Fm <- mm(focal)
  if (ncol(Fm) != 1) stop("focal must define a single coefficient; got: ", paste(colnames(Fm), collapse = ", "), call. = FALSE)
  Bm <- if (is.null(base)) NULL else mm(base)
  X0 <- cbind(Fm, Bm)
  keep <- .independent(matrix(1, nrow(d), 1), X0)
  if (!(1 %in% keep)) stop("the focal variable is collinear with the intercept", call. = FALSE)
  X <- cbind(X0[, keep, drop = FALSE], `_cons` = 1)
  Zs <- list(); sizes <- integer(0); current <- X
  for (g in names(groups)) {
    G <- mm(groups[[g]])
    kept <- if (ncol(G)) .independent(current, G) else integer(0)
    if (!length(kept)) stop(sprintf("group '%s' has no estimable terms in the sample", g), call. = FALSE)
    G <- G[, kept, drop = FALSE]
    colnames(G) <- paste0(g, ":", colnames(G))
    Zs[[g]] <- G; sizes <- c(sizes, ncol(G)); current <- cbind(current, G)
  }
  Z <- do.call(cbind, Zs)

  w <- if (is.null(weights)) NULL else as.numeric(d[[weights]])
  if (!is.null(w) && any(w <= 0)) stop("weights must be positive", call. = FALSE)
  o <- NULL
  if (!is.null(offset)) o <- as.numeric(d[[offset]])
  if (!is.null(exposure)) {
    e <- as.numeric(d[[exposure]])
    if (any(e <= 0)) stop("exposure must be positive", call. = FALSE)
    o <- log(e)
  }
  kind <- "robust"; c1 <- c2 <- c12 <- st <- ps <- NULL
  codes <- function(v) as.integer(factor(v))
  if (vce == "cluster") {
    c1 <- codes(d[[cluster[1]]]); kind <- "cluster"
    if (length(cluster) == 2) {
      c2 <- codes(d[[cluster[2]]]); c12 <- codes(paste(c1, c2)); kind <- "cluster2"
    }
  } else if (vce == "survey") {
    kind <- "survey"
    st <- if (is.null(strata)) rep(1L, nrow(d)) else codes(d[[strata]])
    ps <- codes(d[[psu]])
  }
  if (permutations > 0 && !is.null(seed)) set.seed(seed)
  r <- glmdecomp_fit(d[[outcome]], X, Z, sizes, w = w, o = o, family = family, game = game, vce = kind,
                     c1 = c1, c2 = c2, c12 = c12, strata = st, psu = ps,
                     fweights = !is.null(weights) && weight_type == "fweight",
                     permutations = permutations, se = se)
  nm <- names(groups)
  sd <- sqrt(diag(r$V))
  dimnames(r$V) <- list(c(nm, "change"), c(nm, "change"))
  vlab <- switch(kind, robust = "robust", cluster = sprintf("cluster(%s)", cluster[1]),
                 cluster2 = sprintf("two-way cluster(%s)", paste(cluster, collapse = ", ")),
                 survey = "survey linearisation")
  structure(list(
    contrib = stats::setNames(r$contrib, nm), se = stats::setNames(sd[seq_len(K)], nm),
    change = unname(r$b_base - r$b_full), se_change = unname(sd[K + 1]), b_base = unname(r$b_base), b_full = unname(r$b_full),
    V = r$V, secant = stats::setNames(r$secant, nm), alone = stats::setNames(r$alone, nm),
    naive = stats::setNames(r$naive, nm), wlin = stats::setNames(r$wlin, nm),
    nonadditivity = unname(r$b_base - r$b_full - sum(r$alone)), check = unname(r$check), df = r$df, mcse = r$mcse,
    n = r$n, family = family, game = game, focal = colnames(Fm), vce = vlab, level = level,
    permutations = permutations, call = match.call()), class = "glmdecomp")
}

# Columns of `new` that add rank to `existing`, in order: an in-order Cholesky
# sweep of the cross-product matrix scaled to unit diagonal (as Stata's invsym).
.independent <- function(existing, new, tol = 1e-10) {
  A <- cbind(existing, new)
  G <- crossprod(A)
  dd <- sqrt(diag(G)); dd[dd == 0] <- 1
  G <- G / outer(dd, dd)
  m <- ncol(existing)
  L <- matrix(0, ncol(G), ncol(G))
  kept <- integer(0); keep_new <- integer(0)
  for (i in seq_len(ncol(G))) {
    if (length(kept)) {
      Li <- forwardsolve(L[kept, kept, drop = FALSE], G[kept, i])
      r <- G[i, i] - sum(Li^2)
    } else {
      Li <- numeric(0); r <- G[i, i]
    }
    if (r > tol) {
      L[i, kept] <- Li; L[i, i] <- sqrt(r)
      kept <- c(kept, i)
      if (i > m) keep_new <- c(keep_new, i - m)
    }
  }
  keep_new
}

# Confidence levels: glmdecomp() takes percent (95), as in Stata; confint() takes
# a proportion (0.95), as in R. Accept percent in confint() too.
.percent <- function(level, caller) {
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 100)
    stop("level must be a single number, such as 95", call. = FALSE)
  if (caller == "glmdecomp" && level <= 1)
    stop(sprintf("level is in percent: use level = %g", 100 * level), call. = FALSE)
  if (caller == "confint" && level < 1) 100 * level else level
}

.crit <- function(x) {
  a <- (100 - x$level) / 200
  if (is.finite(x$df)) stats::qt(a, x$df, lower.tail = FALSE) else stats::qnorm(a, lower.tail = FALSE)
}

#' Shares of the change
#'
#' Contributions as percentages of the change, with delta-method confidence
#' intervals. Report shares only when the interval for the change excludes
#' zero: they are ratios and behave badly when the change is near zero.
#'
#' @param object A \code{"glmdecomp"} object.
#' @return A data frame with columns \code{share}, \code{lower} and \code{upper} (percent).
#' @export
shares <- function(object) {
  K <- length(object$contrib)
  V <- object$V
  s <- object$contrib / object$change
  v <- (diag(V)[seq_len(K)] - 2 * s * V[seq_len(K), K + 1] + s^2 * V[K + 1, K + 1]) / object$change^2
  sdv <- sqrt(pmax(v, 0))
  q <- .crit(object)
  data.frame(share = 100 * s, lower = 100 * (s - q * sdv), upper = 100 * (s + q * sdv),
             row.names = names(object$contrib))
}

#' Methods for glmdecomp objects
#'
#' \code{print} shows the decomposition table; \code{summary} returns every
#' reported quantity as a data frame (one row per group and a total row);
#' \code{coef}, \code{vcov} and \code{confint} return the contributions, their
#' variance matrix (with the change in the last row and column) and confidence
#' intervals.
#'
#' @param x,object A \code{"glmdecomp"} object.
#' @param parm Ignored; all contributions and the change are returned.
#' @param level Confidence level, as a proportion (0.95) or in percent (95);
#'   defaults to the level used in the fit.
#' @param row.names,optional Ignored.
#' @param ... Ignored.
#' @name glmdecomp-methods
NULL

#' @rdname glmdecomp-methods
#' @export
coef.glmdecomp <- function(object, ...) object$contrib

#' @rdname glmdecomp-methods
#' @export
vcov.glmdecomp <- function(object, ...) object$V

#' @rdname glmdecomp-methods
#' @export
confint.glmdecomp <- function(object, parm, level = NULL, ...) {
  if (!is.null(level)) object$level <- .percent(level, "confint")
  q <- .crit(object)
  est <- c(object$contrib, change = object$change)
  sdv <- c(object$se, change = object$se_change)
  pct <- paste(format(c((100 - object$level) / 2, 100 - (100 - object$level) / 2), trim = TRUE), "%")
  structure(cbind(est - q * sdv, est + q * sdv), dimnames = list(names(est), pct))
}

#' @rdname glmdecomp-methods
#' @export
as.data.frame.glmdecomp <- function(x, row.names = NULL, optional = FALSE, ...) {
  ci <- confint(x)
  sh <- shares(x)
  K <- length(x$contrib)
  ratio <- if (x$family == "gaussian") NA_real_ else exp(c(x$contrib, x$change))
  data.frame(contribution = c(x$contrib, x$change), se = c(x$se, x$se_change),
             lower = ci[, 1], upper = ci[, 2], ratio = ratio,
             share = c(sh$share, 100), share_lower = c(sh$lower, NA), share_upper = c(sh$upper, NA),
             secant = c(x$secant, sum(x$secant)), alone = c(x$alone, sum(x$alone)),
             naive = c(x$naive, sum(x$naive)), wlin = c(x$wlin, sum(x$wlin)),
             row.names = c(names(x$contrib), "Total"))
}

#' @rdname glmdecomp-methods
#' @export
summary.glmdecomp <- function(object, ...) as.data.frame(object)

#' @rdname glmdecomp-methods
#' @export
print.glmdecomp <- function(x, ...) {
  scale <- c(gaussian = "coefficient", poisson = "log ratio", logit = "log odds ratio")[[x$family]]
  cat(sprintf("Decomposition of the change in %s (%s, %s scale; game: %s)\n", x$focal, x$family, scale, x$game))
  cat(sprintf("Observations: %s   Std. err.: %s%s\n", format(x$n, big.mark = ","), x$vce,
              if (is.finite(x$df)) sprintf(" (df = %d)", as.integer(x$df)) else ""))
  cat(sprintf("Base %9.5f   full %9.5f   change (base - full) %9.5f (se %7.5f)\n", x$b_base, x$b_full, x$change, x$se_change))
  if (x$family != "gaussian")
    cat(sprintf("As ratios: base %7.4f   full %7.4f   base/full %7.4f\n", exp(x$b_base), exp(x$b_full), exp(x$change)))
  rule <- strrep("-", 78)
  cat(rule, "\n", sep = "")
  cat(sprintf("%-16s%12s%10s%22s%8s%10s\n", "Group", "Contribution", "Std. err.", sprintf("[%g%% conf. interval]", x$level), "Share %", "Secant"))
  cat(rule, "\n", sep = "")
  ci <- confint(x)
  # shares are ratios to the change: show them only when its interval excludes zero
  show <- !is.finite(x$se_change) || abs(x$change) > .crit(x) * x$se_change
  for (g in names(x$contrib))
    cat(sprintf("%-16s%12.5f%10.5f%11.5f%11.5f%8s%10.5f\n", substr(g, 1, 15), x$contrib[[g]], x$se[[g]],
                ci[g, 1], ci[g, 2], if (show) sprintf("%.1f", 100 * x$contrib[[g]] / x$change) else "-", x$secant[[g]]))
  cat(rule, "\n", sep = "")
  if (!show) cat("Shares not shown: the confidence interval for the change includes zero.\n")
  cat("Secant: a second exact split, as a check; it should be close to Contribution.\n")
  cat(sprintf("Non-additivity: %.5f   Moment-matching check (should be near 0): %.1e\n", x$nonadditivity, abs(x$check)))
  if (x$permutations > 0)
    cat(sprintf("Shapley values from %d random orders; largest Monte Carlo SE %.1e\n", as.integer(x$permutations), x$mcse))
  invisible(x)
}
