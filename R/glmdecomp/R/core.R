# Numerical core. Follows the Stata command glmdecomp step for
# step: the same Newton iterations and starting values, influence functions on
# the sum scale, and the same finite-sample factors in the variances.
#
# X: base design, focal column first and intercept last. Z: added covariates,
# groups in consecutive columns. h_k: group k's index (its columns times their
# full-model coefficients). v(S): movement of the focal coefficient when the
# groups in S are switched off. phi_k: Shapley value of v.

.fam_code <- function(family) switch(family, gaussian = 0L, poisson = 1L, logit = 2L)

.mu <- function(eta, fam) {
  if (fam == 0L) return(eta)
  if (fam == 1L) return(exp(eta))
  stats::plogis(eta)
}

.dmu <- function(eta, fam) {
  if (fam == 0L) return(rep(1, length(eta)))
  if (fam == 1L) return(exp(eta))
  m <- stats::plogis(eta)
  m * (1 - m)
}

.objective <- function(m, eta, w, fam) {
  if (any(!is.finite(eta))) return(NA_real_)
  if (fam == 0L) return(-sum(w * (m - eta)^2) / 2)
  if (fam == 1L) {
    e <- exp(eta)
    if (any(!is.finite(e))) return(NA_real_)
    return(sum(w * (m * eta - e)))
  }
  sum(w * (m * eta - (pmax(eta, 0) + log1p(exp(-abs(eta))))))
}

# Inverse of a symmetric positive (semi-)definite matrix after scaling it to
# unit diagonal, so that conditioning does not depend on the units of the data.
.ginv <- function(A) {
  d <- diag(A)
  d <- 1 / sqrt(d + (d <= 0))
  S <- A * outer(d, d)
  Si <- tryCatch(solve(S), error = function(e) {
    s <- svd(S)
    keep <- s$d > max(s$d) * 1e-12
    s$v[, keep, drop = FALSE] %*% (t(s$u[, keep, drop = FALSE]) / s$d[keep])
  })
  Si * outer(d, d)
}

.cross <- function(A, w, B) crossprod(A, w * B)

# Solve sum_i w_i {m_i - mu(o_i + x_i'b)} x_i = 0 for b.
.fit <- function(m, X, o, w, b0, fam) {
  if (fam == 0L) return(drop(.ginv(.cross(X, w, X)) %*% crossprod(X, w * (m - o))))
  if (fam == 1L) {
    cc <- sum(w * m) / sum(w)
    if (cc > 0) return(.newton(m / cc, X, o - log(cc), w, b0, fam))
  }
  .newton(m, X, o, w, b0, fam)
}

.newton <- function(m, X, o, w, b0, fam) {
  b <- b0
  relprev <- Inf
  for (it in seq_len(300)) {
    eta <- drop(X %*% b) + o
    sc <- crossprod(X, w * (m - .mu(eta, fam)))
    step <- drop(.ginv(.cross(X, w * .dmu(eta, fam), X)) %*% sc)
    if (any(!is.finite(step))) stop("glmdecomp: fitted means overflow (extreme values?)", call. = FALSE)
    rel <- max(abs(step) / (1 + abs(b)))
    if (rel < 1e-10) return(b + step)
    # near the optimum the objective's rounding error exceeds the gain from a
    # step, so a line search cannot verify it; take full Newton steps there
    if (rel < 1e-4) {
      if (rel < 1e-6 && rel >= relprev) return(b + step)
      b <- b + step
      relprev <- rel
      next
    }
    q <- .objective(m, eta, w, fam)
    t <- 1
    ok <- FALSE
    while (t > 1e-14) {
      bn <- b + t * step
      qn <- .objective(m, drop(X %*% bn) + o, w, fam)
      if (is.finite(qn) && qn >= q - 1e-12 * (1 + abs(q))) { ok <- TRUE; break }
      t <- t / 2
    }
    if (!ok) stop("glmdecomp: line search failed (separation or extreme values?)", call. = FALSE)
    b <- bn
  }
  stop("glmdecomp: Newton iterations did not converge", call. = FALSE)
}

.start_values <- function(y, X, o, w, fam) {
  b <- numeric(ncol(X))
  ybar <- sum(w * y) / sum(w)
  if (fam == 1L) b[ncol(X)] <- log(max(ybar, 1e-8)) - mean(o)
  if (fam == 2L) b[ncol(X)] <- stats::qlogis(min(max(ybar, 1e-6), 1 - 1e-6)) - mean(o)
  b
}

.shifted_start <- function(b0, X, o, w, target, fam) {
  b <- b0
  if (fam == 0L) return(b)
  eta <- drop(X %*% b) + o
  p <- length(b)
  if (fam == 1L) {
    mx <- max(eta)
    b[p] <- b[p] + log(sum(w * target)) - (mx + log(sum(w * exp(eta - mx))))
  } else {
    tbar <- min(max(sum(w * target) / sum(w), 1e-6), 1 - 1e-6)
    b[p] <- b[p] + stats::qlogis(tbar) - sum(w * eta) / sum(w)
  }
  b
}

.vclu <- function(F, ids) {
  S <- rowsum(F, ids, reorder = FALSE)
  G <- nrow(S)
  (G / (G - 1)) * crossprod(S)
}

# Variance of linear statistics with sum-scale influence matrix F.
.variance <- function(F, vt, w, fweights, c1, c2, c12, strata, psu) {
  if (vt == "robust") {
    if (fweights) {
      n <- sum(w)
      return(list(V = (n / (n - 1)) * crossprod(F, F / w), df = Inf))
    }
    n <- nrow(F)
    return(list(V = (n / (n - 1)) * crossprod(F), df = Inf))
  }
  if (vt == "cluster") return(list(V = .vclu(F, c1), df = Inf))
  if (vt == "cluster2") return(list(V = .vclu(F, c1) + .vclu(F, c2) - .vclu(F, c12), df = Inf))
  # survey linearisation: sum within PSUs, centre within strata
  if (is.null(strata)) strata <- rep(1L, nrow(F))
  u <- as.integer(interaction(strata, psu, drop = TRUE, lex.order = TRUE))
  S <- rowsum(F, u, reorder = TRUE)
  hs <- strata[match(sort(unique(u)), u)]
  V <- matrix(0, ncol(F), ncol(F))
  df <- nrow(S) - length(unique(hs))
  for (h in unique(hs)) {
    Sh <- S[hs == h, , drop = FALSE]
    nh <- nrow(Sh)
    if (nh < 2) {
      # like svy's default: a single-PSU stratum gives no variance estimate
      return(list(V = matrix(NA_real_, ncol(F), ncol(F)), df = df))
    }
    Sh <- sweep(Sh, 2, colMeans(Sh))
    V <- V + (nh / (nh - 1)) * crossprod(Sh)
  }
  list(V = V, df = df)
}

#' Decompose from design matrices
#'
#' Lower-level interface to the decomposition. Most users want
#' \code{\link{glmdecomp}}.
#'
#' @param y Outcome vector.
#' @param X Base design matrix: focal column first, intercept last.
#' @param Z Added covariates; the columns of each group are consecutive.
#' @param sizes Number of columns in each group, in order.
#' @param w,o Weights and offset (default ones and zeros).
#' @param family \code{"poisson"}, \code{"logit"} or \code{"gaussian"}.
#' @param game \code{"omit"} or \code{"include"}.
#' @param vce \code{"robust"}, \code{"cluster"}, \code{"cluster2"} or \code{"survey"}.
#' @param c1,c2,c12 Cluster identifiers (first, second, and their intersection).
#' @param strata,psu Survey design identifiers.
#' @param fweights Treat \code{w} as frequency weights in the robust variance.
#' @param permutations 0 for exact Shapley values, otherwise the number of random orders.
#' @param se Compute standard errors.
#' @return A list of raw results; see \code{\link{glmdecomp}} for their meaning.
#' @keywords internal
#' @export
glmdecomp_fit <- function(y, X, Z, sizes, w = NULL, o = NULL, family = "poisson", game = "omit",
                          vce = "robust", c1 = NULL, c2 = NULL, c12 = NULL, strata = NULL, psu = NULL,
                          fweights = FALSE, permutations = 0L, se = TRUE) {
  fam <- .fam_code(family)
  y <- as.numeric(y); X <- as.matrix(X); Z <- as.matrix(Z)
  n <- nrow(X); p <- ncol(X)
  if (is.null(w)) w <- rep(1, n)
  if (is.null(o)) o <- rep(0, n)
  K <- length(sizes)
  D <- cbind(X, Z)
  starts <- c(0L, cumsum(sizes)[-K])
  j <- 1L
  include <- game == "include"

  bbase <- .fit(y, X, o, w, .start_values(y, X, o, w, fam), fam)
  theta <- .fit(y, D, o, w, c(bbase, numeric(ncol(Z))), fam)
  eta <- drop(D %*% theta) + o
  muh <- .mu(eta, fam); dmuh <- .dmu(eta, fam)
  beta <- theta[seq_len(p)]
  check <- .fit(muh, X, o, w, bbase, fam)[j] - bbase[j]

  IFth <- NULL
  if (se) IFth <- ((w * (y - muh)) * D) %*% .ginv(.cross(D, w * dmuh, D))

  gcols <- lapply(seq_len(K), function(k) p + starts[k] + seq_len(sizes[k]))
  H <- vapply(seq_len(K), function(k) drop(D[, gcols[[k]], drop = FALSE] %*% theta[gcols[[k]]]), numeric(n))
  H <- matrix(H, n, K)

  vv <- new.env()
  IFS <- new.env()
  key <- function(s) as.character(s)
  assign("0", 0, envir = vv)
  if (se) assign("0", numeric(n), envir = IFS)
  has <- function(s) exists(key(s), envir = vv, inherits = FALSE)
  getv <- function(s) get(key(s), envir = vv)
  getIF <- function(s) get(key(s), envir = IFS)
  inS <- function(s, k) bitwAnd(s, bitwShiftL(1L, k - 1L)) != 0L

  coalition <- function(s) {
    colT <- logical(ncol(D)); colO <- logical(ncol(D))
    colT[seq_len(p)] <- TRUE
    oS <- o
    if (!include) {
      for (k in seq_len(K)) {
        colT[gcols[[k]]] <- TRUE
        if (!inS(s, k)) { oS <- oS + H[, k]; colO[gcols[[k]]] <- TRUE }
      }
      target <- muh; dtarget <- dmuh
    } else {
      etaT <- drop(X %*% beta) + o
      for (k in seq_len(K)) if (inS(s, k)) { colT[gcols[[k]]] <- TRUE; etaT <- etaT + H[, k] }
      target <- .mu(etaT, fam); dtarget <- .dmu(etaT, fam)
    }
    b <- .fit(target, X, oS, w, .shifted_start(beta, X, oS, w, target, fam), fam)
    assign(key(s), b[j] - beta[j], envir = vv)
    if (!se) return(invisible())
    etab <- drop(X %*% b) + oS
    dmub <- .dmu(etab, fam)
    a <- .ginv(.cross(X, w * dmub, X))[, j]
    C <- .cross(X, w * dtarget, sweep(D, 2, colT, `*`)) - .cross(X, w * dmub, sweep(D, 2, colO, `*`))
    g <- (w * (target - .mu(etab, fam))) * X
    assign(key(s), drop(g %*% a) + drop(IFth %*% crossprod(C, a)) - IFth[, j], envir = IFS)
    invisible()
  }

  nS <- 2L^K
  phi <- numeric(K)
  IFphi <- if (se) matrix(0, n, K) else NULL
  mcse <- NA_real_
  if (permutations == 0) {
    for (s in seq_len(nS - 1L)) coalition(s)
    for (s in 0:(nS - 1L)) {
      size <- sum(vapply(seq_len(K), function(k) inS(s, k), logical(1)))
      for (k in seq_len(K)) {
        if (!inS(s, k)) {
          wgt <- exp(lfactorial(size) + lfactorial(K - size - 1) - lfactorial(K))
          s2 <- bitwOr(s, bitwShiftL(1L, k - 1L))
          phi[k] <- phi[k] + wgt * (getv(s2) - getv(s))
          if (se) IFphi[, k] <- IFphi[, k] + wgt * (getIF(s2) - getIF(s))
        }
      }
    }
  } else {
    draws <- matrix(0, permutations, K)
    for (pp in seq_len(permutations)) {
      s <- 0L
      for (k in sample.int(K)) {
        s2 <- bitwOr(s, bitwShiftL(1L, k - 1L))
        if (!has(s2)) coalition(s2)
        draws[pp, k] <- getv(s2) - getv(s)
        if (se) IFphi[, k] <- IFphi[, k] + (getIF(s2) - getIF(s)) / permutations
        s <- s2
      }
    }
    phi <- colMeans(draws)
    if (permutations > 1) mcse <- max(apply(draws, 2, stats::sd) / sqrt(permutations))
  }
  if (!has(nS - 1L)) coalition(nS - 1L)

  # singletons and the three one-step allocations
  Pu <- .ginv(.cross(X, w, X))
  Pw <- .ginv(.cross(X, w * dmuh, X))
  etab <- drop(X %*% bbase) + o
  de <- eta - etab
  near <- abs(de) < 1e-8 * (1 + abs(eta))
  sec <- ifelse(near, .dmu((eta + etab) / 2, fam), (.mu(eta, fam) - .mu(etab, fam)) / ifelse(near, 1, de))
  Psec <- .ginv(.cross(X, w * sec, X))
  alone <- naive <- wlin <- secant <- numeric(K)
  for (k in seq_len(K)) {
    s <- bitwShiftL(1L, k - 1L)
    if (!has(s)) coalition(s)
    alone[k] <- getv(s)
    naive[k] <- (Pu %*% crossprod(X, w * H[, k]))[j]
    wlin[k] <- (Pw %*% crossprod(X, w * dmuh * H[, k]))[j]
    secant[k] <- (Psec %*% crossprod(X, w * sec * H[, k]))[j]
  }

  if (se) {
    F <- cbind(IFphi, getIF(nS - 1L))
    vr <- .variance(F, vce, w, fweights, c1, c2, c12, strata, psu)
  } else {
    vr <- list(V = matrix(NA_real_, K + 1, K + 1), df = Inf)
  }
  list(contrib = phi, V = vr$V, df = vr$df, b_base = bbase[j], b_full = beta[j], check = check,
       alone = alone, naive = naive, wlin = wlin, secant = secant, mcse = mcse, n = n)
}
