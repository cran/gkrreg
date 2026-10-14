# ──────────────────────────────────────────────────────────────────────────────
# Heteroskedasticity-consistent covariance estimators for GKRReg
# ──────────────────────────────────────────────────────────────────────────────
#
# At convergence GKRReg solves the generalised M-estimator equations
#
#   Psi(beta) = sum_i k_ii(beta) x_i (y_i - x_i' beta) = 0,
#
# with k_ii(beta) = exp(-(y_i - x_i'beta)^2 / gamma^2).  Because
# dk_ii/dbeta = (2 r_i / gamma^2) k_ii x_i, the negative Jacobian of Psi is
#
#   G = X' W X,    w_i = k_ii * (1 - 2 r_i^2 / gamma^2),
#
# and the sandwich covariance can be written compactly as
#
#   Var(beta_hat) = G^{-1} M G^{-1},   M = X' diag(k_ii^2 r_i^2) X          (HC0)
#
# Finite-sample corrections replace r_i by an inflated residual r_i~ and,
# for internal consistency with a redescending kernel, recompute the weight
# at that residual: k_ii~ = exp(-r_i~^2 / gamma^2).
#
# LEAVE-ONE-OUT EXPANSION.  Deleting observation i and taking one Newton step
# from beta_hat gives, via Sherman-Morrison,
#
#   r_i^(-i) ~= r_i * (1 - m_i + k_ii q_i) / (1 - m_i),
#
#   q_i = x_i' G^{-1} x_i,   m_i = w_i q_i = [X (X'WX)^{-1} X' W]_ii .
#
# Note that (1 - m_i + k_ii q_i) = (1 + 2 k_ii q_i r_i^2 / gamma^2) =: c_i,
# the correction term induced by the dependence of k_ii on beta.  As
# gamma^2 -> Inf we have k_ii -> 1, w_i -> 1, q_i -> h_ii, m_i -> h_ii and
# c_i -> 1, so r_i^(-i) -> r_i / (1 - h_ii): the classical HC family is
# recovered.
#
# CAVEAT.  w_i < 0 whenever |r_i| > gamma / sqrt(2), so W need not be
# positive definite, q_i may be negative and m_i may leave [0, 1].  The
# leverage is therefore truncated at 1 - eps_m, and the alternative
# always-admissible leverage h_GK,ii = [X (X'KX)^{-1} X' K]_ii is provided
# for comparison.
# ──────────────────────────────────────────────────────────────────────────────


.safe_inv <- function(A) tryCatch(solve(A), error = function(e) MASS::ginv(A))


# Core computation: returns every quantity the HC family needs.
.gkrr_hc_parts <- function(X, y, beta, k, gamma2, eps_m = 1e-2) {

  n <- nrow(X)
  p <- ncol(X)
  r <- as.vector(y - X %*% beta)

  # Bread weights and bread matrix (unscaled: G = n * A)
  w    <- k * (1 - 2 * r^2 / gamma2)
  G    <- crossprod(X * w, X)
  Ginv <- .safe_inv(G)

  q <- rowSums((X %*% Ginv) * X)          # x_i' G^{-1} x_i
  m <- w * q                              # weighted leverage (bread)

  # Alternative leverage: diag of the kernel-weighted hat matrix
  Gk    <- crossprod(X * k, X)
  Gkinv <- .safe_inv(Gk)
  h_gk  <- k * rowSums((X %*% Gkinv) * X)

  # Effective sample sizes
  neff_sum  <- sum(k)
  neff_kish <- sum(k)^2 / sum(k^2)

  # c_i, in the numerically stable form 1 - m_i + k_ii q_i
  c_i <- 1 - m + k * q

  list(n = n, p = p, r = r, k = k, w = w, q = q,
       m = m, h_gk = h_gk, c_i = c_i,
       G = G, Ginv = Ginv,
       neff_sum = neff_sum, neff_kish = neff_kish,
       n_wneg = sum(w < 0),
       n_fallback = sum(!is.finite(m) | m < 0 | m >= 1 - eps_m),
       eps_m = eps_m, gamma2 = gamma2)
}


# Inflated residual for one member of the family.
#
# The bread leverage m_i is not confined to [0, 1]: w_i < 0 whenever
# |r_i| > gamma/sqrt(2).  Blind truncation at 1 - eps_m is NOT an adequate
# safeguard, because an observation with m_i slightly above 1 is then
# inflated by 1/eps_m; exact-jackknife checks show errors of two orders of
# magnitude in such cases, and they occur even for observations with high
# kernel weight.  Observations with m_i outside [0, 1 - eps_m) therefore fall
# back to the always-admissible kernel leverage h_GK,ii, with c_i = 1, since
# the identity c_i = 1 - m_i + k_ii q_i is tied to the bread expansion.
.gkrr_hc_resid <- function(parts, type, leverage = "bread", neff = "sum") {

  r  <- parts$r
  p  <- parts$p

  if (identical(leverage, "bread")) {
    lv  <- parts$m
    c_i <- parts$c_i
    bad <- !is.finite(lv) | lv < 0 | lv >= 1 - parts$eps_m
    if (any(bad)) {                      # graceful fallback
      lv[bad]  <- pmin(pmax(parts$h_gk[bad], 0), 1 - parts$eps_m)
      c_i[bad] <- 1
    }
  } else if (identical(leverage, "kernel")) {
    # c_i is tied to the bread expansion and is not applied here.
    lv  <- pmin(pmax(parts$h_gk, 0), 1 - parts$eps_m)
    c_i <- 1
  } else {
    stop("'leverage' must be \"bread\" or \"kernel\"")
  }

  ne <- switch(neff, sum = parts$neff_sum, kish = parts$neff_kish,
               nominal = parts$n,
               stop("'neff' must be \"sum\", \"kish\" or \"nominal\""))

  switch(type,
    HC0 = r,
    HC1 = r,          # HC1 is applied as a scalar factor on the covariance
    HC2 = r / sqrt(1 - lv),
    HC3 = r * c_i / (1 - lv),
    HC4 = {
      delta <- pmin(4, lv / (p / ne))
      r * c_i / (1 - lv)^(delta / 2)
    },
    stop("unknown 'type'")
  )
}


#' Heteroskedasticity-consistent covariance matrices for a GKRReg fit
#'
#' Computes the sandwich covariance matrix of \eqn{\hat\beta} with any member
#' of the GKRReg-HC family of finite-sample corrections.
#'
#' The covariance is \eqn{G^{-1} M G^{-1}} with bread
#' \eqn{G = X' W X}, \eqn{w_i = k_{ii}(1 - 2r_i^2/\gamma^2)}, and meat
#' \eqn{M = X' \mathrm{diag}(\tilde k_{ii}^2 \tilde r_i^2) X}, where
#' \eqn{\tilde r_i} is the inflated residual of the chosen correction and
#' \eqn{\tilde k_{ii} = \exp(-\tilde r_i^2/\gamma^2)} when
#' \code{kernel_update = TRUE}.
#'
#' \code{"HC0"} applies no correction and reproduces the estimator stored in
#' \code{object$sandwich}.  \code{"HC1"} rescales the covariance matrix by
#' \eqn{n_{\mathrm{eff}}/(n_{\mathrm{eff}} - p)}, where the effective sample
#' size is \eqn{\sum_i k_{ii}} (\code{neff = "sum"}) or Kish's
#' \eqn{(\sum_i k_{ii})^2/\sum_i k_{ii}^2} (\code{neff = "kish"}).
#' \code{"HC2"}, \code{"HC3"} and \code{"HC4"} use the weighted leverage: the
#' diagonal of \eqn{X(X'WX)^{-1}X'W} (\code{leverage = "bread"}, the quantity
#' delivered by the leave-one-out expansion) or of
#' \eqn{X(X'KX)^{-1}X'K} (\code{leverage = "kernel"}, always in \eqn{[0,1]}).
#'
#' Because \eqn{w_i < 0} when \eqn{|r_i| > \gamma/\sqrt{2}}, the bread
#' leverage is not confined to \eqn{[0,1]}.  Truncating it at
#' \code{1 - eps_m} is not adequate: an observation with \eqn{m_i} slightly
#' above 1 would then be inflated by \eqn{1/}\code{eps_m}.  Observations
#' with \eqn{m_i} outside \eqn{[0, 1 -} \code{eps_m}\eqn{)} therefore fall
#' back to the kernel leverage, which lies in \eqn{[0,1]} by construction.
#' The number of observations with \eqn{w_i < 0} and the number that used the
#' fallback are returned as attributes and should be reported alongside the
#' standard errors.
#'
#' @param object A \code{"gkrr"} object.
#' @param type   Correction: \code{"HC0"} (default), \code{"HC1"},
#'   \code{"HC2"}, \code{"HC3"} or \code{"HC4"}.
#' @param leverage Weighted leverage used by HC2-HC4: \code{"bread"}
#'   (default) or \code{"kernel"}.
#' @param neff   Effective sample size used by HC1 and HC4: \code{"sum"}
#'   (default), \code{"kish"} or \code{"nominal"}.
#' @param kernel_update Logical; recompute the kernel weight at the inflated
#'   residual (default \code{TRUE}).
#' @param eps_m  Truncation for the weighted leverage (default \code{0.01}).
#' @param ...    Unused.
#'
#' @return A \eqn{p \times p} covariance matrix, with attributes
#'   \code{"type"}, \code{"leverage"}, \code{"neff"}, \code{"neff_value"} and
#'   \code{"n_wneg"}.
#'
#' @seealso \code{\link{gkrr_vcov_all}}, \code{\link{gkrr_jackknife}}
#' @examples
#' data(stars_cyg)
#' fit <- gkrr(log_light ~ log_temp, data = stars_cyg, sigma_method = "s4")
#' sqrt(diag(gkrr_vcov(fit, type = "HC0")))
#' sqrt(diag(gkrr_vcov(fit, type = "HC3")))
#' @export
gkrr_vcov <- function(object,
                      type          = c("HC0", "HC1", "HC2", "HC3", "HC4"),
                      leverage      = c("bread", "kernel"),
                      neff          = c("sum", "kish", "nominal"),
                      kernel_update = TRUE,
                      eps_m         = 1e-2,
                      ...) {

  stopifnot(inherits(object, "gkrr"))
  type     <- match.arg(type)
  leverage <- match.arg(leverage)
  neff     <- match.arg(neff)

  X      <- model.matrix(object$terms, object$model)
  y      <- model.response(object$model, "numeric")
  beta   <- object$coefficients
  k      <- object$weights
  gamma2 <- object$gamma2

  parts <- .gkrr_hc_parts(X, y, beta, k, gamma2, eps_m = eps_m)
  r_t   <- .gkrr_hc_resid(parts, type, leverage = leverage, neff = neff)
  k_t   <- if (isTRUE(kernel_update)) exp(-r_t^2 / gamma2) else k

  M <- crossprod(X * (k_t^2 * r_t^2), X)
  V <- parts$Ginv %*% M %*% parts$Ginv

  # HC1 rescales the covariance matrix by n_eff / (n_eff - p).  It is a
  # degrees-of-freedom correction, not a statement about individual
  # residuals, so it is applied here rather than through r_i~ -- otherwise
  # the recomputed kernel weight would cancel most of it.
  if (identical(type, "HC1")) {
    ne <- switch(neff, sum = parts$neff_sum, kish = parts$neff_kish,
                 nominal = parts$n)
    V  <- V * (max(ne, parts$p + 1) / max(ne - parts$p, 1))
  }

  dimnames(V) <- list(names(beta), names(beta))
  attr(V, "type")       <- type
  attr(V, "leverage")   <- leverage
  attr(V, "neff")       <- neff
  attr(V, "neff_value") <- switch(neff, sum = parts$neff_sum,
                                  kish = parts$neff_kish, nominal = parts$n)
  attr(V, "n_wneg")     <- parts$n_wneg
  attr(V, "n_fallback") <- parts$n_fallback
  V
}


#' Covariance matrix of a GKRReg fit
#'
#' Extracts the sandwich covariance matrix of \eqn{\hat\beta}.  With
#' \code{type = "HC0"} (the default) the matrix computed during model fitting
#' is returned; other values dispatch to \code{\link{gkrr_vcov}}.
#'
#' @param object A \code{"gkrr"} object.
#' @param type   Finite-sample correction; see \code{\link{gkrr_vcov}}.
#' @param ...    Passed to \code{\link{gkrr_vcov}}.
#' @return A \eqn{p \times p} covariance matrix.
#' @export
vcov.gkrr <- function(object, type = "HC0", ...) {
  if (identical(type, "HC0") && length(list(...)) == 0L)
    return(object$sandwich$vcov)
  gkrr_vcov(object, type = type, ...)
}


#' All members of the GKRReg-HC family
#'
#' Computes standard errors for every combination of correction, weighted
#' leverage and effective sample size, for use in simulation studies and for
#' comparing the available corrections on a single fit.
#'
#' @param object A \code{"gkrr"} object.
#' @param types  Corrections to compute (default all five).
#' @param leverages Weighted leverages to compute (default both).
#' @param neffs  Effective sample sizes to compute (default \code{"sum"} and
#'   \code{"kish"}).
#' @param kernel_update Logical vector; recompute the kernel weight at the
#'   inflated residual (default \code{TRUE}).
#' @param eps_m  Truncation for the weighted leverage (default \code{0.01}).
#'
#' @return A list with components
#'   \describe{
#'     \item{\code{se}}{Data frame of standard errors, one row per variant.}
#'     \item{\code{vcov}}{Named list of covariance matrices.}
#'     \item{\code{diagnostics}}{Effective sample sizes, the number of
#'       observations with \eqn{w_i < 0}, and the range of both leverages.}
#'   }
#'
#' @seealso \code{\link{gkrr_vcov}}
#' @examples
#' data(stars_cyg)
#' fit <- gkrr(log_light ~ log_temp, data = stars_cyg, sigma_method = "s4")
#' gkrr_vcov_all(fit)$se
#' @export
gkrr_vcov_all <- function(object,
                          types         = c("HC0", "HC1", "HC2", "HC3", "HC4"),
                          leverages     = c("bread", "kernel"),
                          neffs         = c("sum", "kish"),
                          kernel_update = TRUE,
                          eps_m         = 1e-2) {

  stopifnot(inherits(object, "gkrr"))

  X      <- model.matrix(object$terms, object$model)
  y      <- model.response(object$model, "numeric")
  parts  <- .gkrr_hc_parts(X, y, object$coefficients, object$weights,
                           object$gamma2, eps_m = eps_m)

  grid <- expand.grid(type = types, leverage = leverages, neff = neffs,
                      kernel_update = kernel_update,
                      stringsAsFactors = FALSE)

  # Variants that do not depend on a factor are kept only once:
  # HC0 depends on nothing; HC1 only on neff; HC2/HC3 only on leverage.
  drop <- with(grid,
    (type == "HC0" & (leverage != leverages[1] | neff != neffs[1])) |
    (type == "HC1" & leverage != leverages[1]) |
    (type %in% c("HC2", "HC3") & neff != neffs[1]))
  grid <- grid[!drop, , drop = FALSE]
  rownames(grid) <- NULL

  vc <- vector("list", nrow(grid))
  se <- matrix(NA_real_, nrow(grid), parts$p,
               dimnames = list(NULL, names(object$coefficients)))

  for (i in seq_len(nrow(grid))) {
    V <- gkrr_vcov(object, type = grid$type[i], leverage = grid$leverage[i],
                   neff = grid$neff[i],
                   kernel_update = grid$kernel_update[i], eps_m = eps_m)
    vc[[i]]  <- V
    se[i, ]  <- sqrt(pmax(diag(V), 0))
  }

  lab <- with(grid, ifelse(type == "HC0", "HC0",
              ifelse(type == "HC1", paste0("HC1.", neff),
              ifelse(type %in% c("HC2", "HC3"), paste0(type, ".", leverage),
                     paste0(type, ".", leverage, ".", neff)))))
  lab <- ifelse(grid$kernel_update, lab, paste0(lab, ".fixedk"))
  names(vc) <- lab

  list(
    se   = cbind(grid, as.data.frame(se)),
    vcov = vc,
    diagnostics = list(
      n           = parts$n,
      p           = parts$p,
      neff_sum    = parts$neff_sum,
      neff_kish   = parts$neff_kish,
      n_wneg      = parts$n_wneg,
      n_fallback  = parts$n_fallback,
      range_m     = range(parts$m),
      range_h_gk  = range(parts$h_gk),
      gamma2      = parts$gamma2
    )
  )
}


#' Exact jackknife validation of the leave-one-out expansion
#'
#' Refits the model \eqn{n} times, deleting one observation at a time and
#' running the IRWLS algorithm to convergence with \eqn{\hat\gamma^2} held
#' fixed at its value in the original fit, and compares the exact deleted
#' residual with the one-step approximation used by the HC3 and HC4
#' corrections.
#'
#' Holding \eqn{\hat\gamma^2} fixed is deliberate: the one-step expansion is
#' derived at fixed kernel width, so re-estimating it on each deleted sample
#' would confound the accuracy of the expansion with the variability of the
#' width estimator.
#'
#' @param object A \code{"gkrr"} object.
#' @param leverage Weighted leverage used by the approximation:
#'   \code{"bread"} (default) or \code{"kernel"}.
#' @param eps_m  Truncation for the weighted leverage (default \code{0.01}).
#' @param verbose Logical; report progress (default \code{FALSE}).
#'
#' @return A data frame with one row per observation:
#'   \describe{
#'     \item{\code{i}}{Observation index.}
#'     \item{\code{k}}{Kernel weight at convergence.}
#'     \item{\code{w}}{Bread weight \eqn{w_i}.}
#'     \item{\code{m}}{Weighted leverage (untruncated).}
#'     \item{\code{fallback}}{Whether the kernel-leverage fallback was used.}
#'     \item{\code{r}}{Residual in the full fit.}
#'     \item{\code{r_exact}}{Exact leave-one-out residual.}
#'     \item{\code{r_approx}}{One-step approximation.}
#'     \item{\code{rel_error}}{\code{(r_approx - r_exact) / r_exact}.}
#'     \item{\code{converged}}{Whether the deleted refit converged.}
#'   }
#'
#' @seealso \code{\link{gkrr_vcov}}
#' @examples
#' data(kootenay)
#' fit <- gkrr(newgate ~ libby, data = kootenay, sigma_method = "s3")
#' jk  <- gkrr_jackknife(fit)
#' summary(abs(jk$rel_error))
#' @export
gkrr_jackknife <- function(object, leverage = c("bread", "kernel"),
                           eps_m = 1e-2, verbose = FALSE) {

  stopifnot(inherits(object, "gkrr"))
  leverage <- match.arg(leverage)

  mf     <- object$model
  X      <- model.matrix(object$terms, mf)
  y       <- model.response(mf, "numeric")
  gamma2 <- object$gamma2
  n      <- nrow(X)

  parts <- .gkrr_hc_parts(X, y, object$coefficients, object$weights,
                          gamma2, eps_m = eps_m)
  r_apx <- .gkrr_hc_resid(parts, "HC3", leverage = leverage)

  r_ex  <- rep(NA_real_, n)
  conv  <- rep(NA, n)
  fml   <- formula(object$terms)

  for (i in seq_len(n)) {
    if (verbose && i %% 10L == 0L) message("  deleting ", i, "/", n)
    fit_i <- try(gkrr(fml, data = mf[-i, , drop = FALSE],
                      sigma_method = gamma2,
                      tol = 1e-12, maxit = 500L), silent = TRUE)
    if (inherits(fit_i, "try-error")) next
    b_i     <- coef(fit_i)
    r_ex[i] <- y[i] - sum(X[i, names(b_i)] * b_i)
    conv[i] <- isTRUE(fit_i$converged)
  }

  data.frame(
    i         = seq_len(n),
    k         = parts$k,
    w         = parts$w,
    m         = parts$m,
    fallback  = !is.finite(parts$m) | parts$m < 0 | parts$m >= 1 - eps_m,
    r         = parts$r,
    r_exact   = r_ex,
    r_approx  = r_apx,
    rel_error = (r_apx - r_ex) / r_ex,
    converged = conv
  )
}
