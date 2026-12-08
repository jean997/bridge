#' @title Debias population GWAS estimates using unbiased (family-based) estimates
#'
#' @description Combines unbiased estimates \eqn{\hat\theta^{ub}} (for example, from a family-based GWAS) and
#' biased estimates \eqn{\hat\theta^{b}} (for example, from a population GWAS) of the same effects \eqn{\theta}.
#' The bias \eqn{b} in the biased estimates is modeled with Genetic Factor Analysis (GFA) fit to
#' \eqn{\hat Z = (\hat\theta^b - \hat\theta^{ub})/\tau}, and the estimate is
#' \deqn{\hat\theta = \hat\theta^b - \alpha^*\hat b - (1-\alpha^*)\tau h,}
#' where \eqn{\hat b = \hat\theta^b - \hat\theta^{ub}}, \eqn{h} is the posterior mean of \eqn{b/\tau} and
#' \eqn{\alpha^* = (\sigma^2 - \sigma_{ub,b})/\tau^2}.
#'
#' @param beta_hat_ub,se_ub Matrices (variants by traits) of unbiased effect estimates and their standard errors.
#' @param beta_hat_b,se_b Matrices of biased effect estimates and their standard errors, with the same variants
#' and traits in the same order.
#' @param R Optional \eqn{2T\times 2T} correlation matrix of the estimation errors of
#' \code{cbind(beta_hat_ub, beta_hat_b)}, for \eqn{T} traits. The top-left block is the correlation among the
#' unbiased estimates, the bottom-right block among the biased estimates, and the off-diagonal blocks the
#' correlation between them (non-zero if the samples overlap). If \code{NULL}, it is estimated with
#' \code{\link[GFA]{R_ldsc}} if \code{ld_scores} is given, and with \code{\link[GFA]{R_pt}} otherwise.
#' @param fit_index Indices (or a logical vector) of the variants used to fit the GFA factors.
#' These should be approximately independent (LD-pruned). If \code{NULL}, all variants are used, which is
#' only appropriate if the variants are already approximately independent.
#' @param ld_scores Vector of LD scores, one per variant. Required for \code{ld_bin_refit = TRUE}, for
#' SURE groups by LD bin, and for estimating \code{R} with LD score regression.
#' @param ld_size Number of variants used to compute the LD scores (\eqn{M} in LD score regression).
#' Only used when estimating \code{R}. Defaults to the number of variants.
#' @param N_ub,N_b Sample sizes of the unbiased and biased GWAS (vectors with one value per trait).
#' Only used when estimating \code{R} with LD score regression. If \code{NULL}, they are taken to be
#' the median of \eqn{1/s^2} for each trait, which gives the correct intercepts if effects are on the
#' standardized scale.
#' @param whiten If \code{TRUE} (the default), the loadings of the signal factors are estimated with the
#' error factors and \eqn{\theta} integrated out of the noise (the "whitened" posterior). If \code{FALSE},
#' signal and error loadings are estimated together under the mean-field flash posterior, which can
#' underestimate the posterior variance.
#' @param ld_bin_refit If \code{TRUE}, the GFA model is refit within bins of LD score, so that the
#' prior on the loadings (and the trait-specific variance) can depend on LD score. Requires \code{ld_scores}.
#' @param n_ld_bins Number of LD-score bins (quantile bins). Ignored if \code{ld_bins} is given.
#' @param ld_bins Optional vector assigning each variant to an LD-score bin.
#' @param freeze_F Only used if \code{ld_bin_refit = TRUE}. If \code{TRUE}, the multi-trait factors are fixed at
#' the global estimate within each bin (if the global fit found none, each bin is fit with no multi-trait
#' factors); the single-trait check is still run. If \code{FALSE} (the default), the factors are re-estimated
#' within each bin, initialized at the global estimate, and new factors can be added.
#' @param F_fixed Optional (experimental) matrix (traits by factors) of multi-trait factors for \eqn{b/\tau}.
#' If given, the factors are fixed at \code{F_fixed} instead of estimated: the global fit and the LD-bin refits
#' estimate only the loadings (and the single-trait factors), and \code{freeze_F} is ignored. Only the
#' direction of each column matters.
#' @param reest_posthoc_priors Only used if \code{whiten = TRUE}. If \code{TRUE} (the default), the priors on the
#' signal loadings are re-estimated (point-normal) when computing the whitened posterior. If \code{FALSE},
#' they are fixed at their values in the GFA fit.
#' @param sure If \code{TRUE} (the default), the posterior variance of \eqn{b/\tau} is rescaled by a factor
#' \eqn{k} estimated by Stein's unbiased risk estimate, separately for each trait and LD bin (see Details).
#' @param exact_pval If \code{TRUE}, p-values for \eqn{H_0: \theta = 0} are also computed from the posterior
#' mixture rather than the normal approximation (see Details). Requires \code{whiten = TRUE}.
#' @param nsamp Number of posterior draws of the loadings used for exact p-values.
#' @param gfa_params Parameters passed to \code{\link[GFA]{gfa_fit}}.
#' @param tol Tolerance for refitting the loadings.
#' @param seed Optional random seed for the exact p-value draws.
#' @param verbose If \code{FALSE}, messages from GFA are suppressed.
#'
#' @details
#' \strong{Variance.} With \eqn{\rho} the correlation between the errors of \eqn{\hat\theta^b} and \eqn{\hat b},
#' the variance of the estimate is
#' \deqn{V = \sigma^2(1-\rho^2) + (1-\alpha^*)^2\tau^2 V_h,}
#' where \eqn{V_h} is the posterior variance of \eqn{b/\tau}. The first term is the variance of the part of the
#' error that is independent of \eqn{\hat b}.
#'
#' \strong{SURE.} For each trait \eqn{j} and LD bin \eqn{g}, with \eqn{V_h} rescaled by
#' \deqn{k_{jg} = \frac{\sum_{i\in g} \left[(\hat Z_{ij} - h_{ij})^2 + 2V_{h,ij} - 1\right]}{\sum_{i\in g} V_{h,ij}},}
#' floored at 0.05. This uses the Tweedie identity \eqn{\partial h_{ij}/\partial \hat Z_{ij} = V_{h,ij}}, which
#' holds for the whitened posterior but only approximately for the mean-field posterior. If
#' \code{ld_scores} is not given, there is one group per trait.
#'
#' \strong{Exact p-values.} Given the loadings \eqn{L_i} of the signal factors,
#' \eqn{b_i/\tau_i \mid L_i, \hat Z_i \sim N(MFL_i + G\hat Z_i, D - GD)}, so the estimate is a mixture of normals
#' over the posterior of \eqn{L_i}. The p-value is the average over \code{nsamp} posterior draws of \eqn{L_i}
#' of the two-sided normal tail probability, which is accurate for small p-values. With SURE, the draws are
#' scaled so that the mixture has variance \eqn{V} with \eqn{V_h} replaced by \eqn{kV_h}.
#' Uncertainty in \eqn{F} is included in \eqn{V} but not in the draws.
#'
#' @return An object of class \code{bridge}, a list with elements
#' \describe{
#' \item{est, se, z, p}{Debiased estimates, standard errors (rescaled by SURE if \code{sure = TRUE}),
#' z-scores and normal-approximation p-values for \eqn{H_0: \theta = 0}.}
#' \item{p_exact}{Exact mixture p-values (with SURE if \code{sure = TRUE}), if \code{exact_pval = TRUE}.}
#' \item{se_nosure, sure_k}{Standard errors without SURE, and the SURE factors (variants by traits).}
#' \item{alpha_star, tau, h, V_h}{\eqn{\alpha^*}, \eqn{\tau}, and the posterior mean and variance of \eqn{b/\tau}.}
#' \item{R, R_Zhat}{Noise correlation of \code{cbind(beta_hat_ub, beta_hat_b)} and of \eqn{\hat Z}.}
#' \item{fit, fits_bin}{The global GFA fit and the fits for each LD bin.}
#' \item{ld_bin, settings}{LD bin of each variant and the options used.}
#' }
#' Other elements are used by \code{\link{bridge_ldsc}}.
#' @export
bridge <- function(beta_hat_ub, se_ub, beta_hat_b, se_b,
                   R = NULL,
                   fit_index = NULL,
                   ld_scores = NULL,
                   ld_size = NULL,
                   N_ub = NULL, N_b = NULL,
                   whiten = TRUE,
                   ld_bin_refit = TRUE,
                   n_ld_bins = 5,
                   ld_bins = NULL,
                   freeze_F = FALSE,
                   F_fixed = NULL,
                   reest_posthoc_priors = TRUE,
                   sure = TRUE,
                   exact_pval = TRUE,
                   nsamp = 200,
                   gfa_params = GFA::gfa_default_parameters(),
                   tol = 1e-8,
                   seed = NULL,
                   verbose = FALSE){
  beta_hat_ub <- as.matrix(beta_hat_ub); beta_hat_b <- as.matrix(beta_hat_b)
  se_ub <- as.matrix(se_ub); se_b <- as.matrix(se_b)
  n <- nrow(beta_hat_ub); nT <- ncol(beta_hat_ub)
  for(x in list(se_ub, beta_hat_b, se_b)){
    if(!all(dim(x) == c(n, nT))) stop("beta_hat_ub, se_ub, beta_hat_b and se_b must have the same dimensions.")
  }
  if(any(!is.finite(c(beta_hat_ub, beta_hat_b, se_ub, se_b)))) stop("Missing or infinite values are not supported.")
  if(exact_pval && !whiten) stop("exact_pval = TRUE requires whiten = TRUE.")
  if(!is.null(ld_scores) && length(ld_scores) != n) stop("ld_scores must have one value per variant.")
  if(ld_bin_refit && is.null(ld_scores) && is.null(ld_bins)) stop("ld_bin_refit = TRUE requires ld_scores or ld_bins.")
  if(is.null(fit_index)){
    message("fit_index not given: all variants are used to fit the GFA factors. ",
            "This assumes the variants are approximately independent.")
    fit_index <- seq_len(n)
  }
  if(is.logical(fit_index)) fit_index <- which(fit_index)
  if(!is.null(seed)) set.seed(seed)
  run <- function(expr){
    if(verbose) return(expr)
    out <- NULL
    utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
    out
  }
  trait_names <- colnames(beta_hat_b)
  if(is.null(trait_names)) trait_names <- colnames(beta_hat_ub)
  if(is.null(trait_names)) trait_names <- paste0("trait", seq_len(nT))

  ## ---- noise correlation ----
  if(is.null(R)){
    R <- estimate_R(beta_hat_ub, se_ub, beta_hat_b, se_b, ld_scores, ld_size, N_ub, N_b)
  }
  if(!all(dim(R) == 2*nT)) stop("R must be a ", 2*nT, " x ", 2*nT, " matrix.")
  R_ff <- R[1:nT, 1:nT]; R_fp <- R[1:nT, nT + (1:nT)]; R_pp <- R[nT + (1:nT), nT + (1:nT)]

  ## ---- quantities for each variant ----
  cov_fp <- sweep(se_ub*se_b, 2, diag(R_fp), "*")
  tau <- sqrt(se_b^2 + se_ub^2 - 2*cov_fp)
  alpha_star <- (se_b^2 - cov_fp)/tau^2
  b_hat <- beta_hat_b - beta_hat_ub
  Z_hat <- b_hat/tau
  colnames(Z_hat) <- trait_names
  R_Zhat <- zhat_correlation(se_ub, se_b, tau, R_ff, R_fp, R_pp)

  ## ---- LD bins ----
  if(is.null(ld_bins) && !is.null(ld_scores)){
    ld_bins <- cut(ld_scores, unique(stats::quantile(ld_scores, 0:n_ld_bins/n_ld_bins)),
                   include.lowest = TRUE, labels = FALSE)
  }
  if(!is.null(ld_bins)){
    if(length(ld_bins) != n) stop("ld_bins must have one value per variant.")
    ld_bins <- as.integer(factor(ld_bins))
  }

  ## ---- GFA fits ----
  if(!is.null(F_fixed)){
    F_fixed <- as.matrix(F_fixed)
    if(nrow(F_fixed) != nT) stop("F_fixed must have one row per trait.")
    freeze_F <- TRUE
    fit <- run(GFA::gfa_fit(Z_hat = Z_hat[fit_index, , drop = FALSE], R = R_Zhat, params = gfa_params,
                            F_init = F_fixed, freeze_F = TRUE))
  }else{
    fit <- run(GFA::gfa_fit(Z_hat = Z_hat[fit_index, , drop = FALSE], R = R_Zhat, params = gfa_params))
  }
  n_factors <- if(is.null(fit$F_hat)) 0 else ncol(fit$F_hat)
  if(ld_bin_refit){
    groups <- lapply(sort(unique(ld_bins)), function(k) which(ld_bins == k))
    fits_bin <- lapply(groups, function(ix){
      Zk <- Z_hat[ix, , drop = FALSE]
      if(freeze_F){
        if(n_factors > 0){
          run(GFA::gfa_fit(Z_hat = Zk, R = R_Zhat, params = gfa_params, F_init = fit$F_hat, freeze_F = TRUE))
        }else{
          p0 <- gfa_params; p0$kmax <- 0
          run(GFA::gfa_fit(Z_hat = Zk, R = R_Zhat, params = p0))
        }
      }else{
        if(n_factors > 0){
          run(GFA::gfa_fit(Z_hat = Zk, R = R_Zhat, params = gfa_params, F_init = fit$F_hat))
        }else{
          run(GFA::gfa_fit(Z_hat = Zk, R = R_Zhat, params = gfa_params))
        }
      }
    })
  }else{
    groups <- list(seq_len(n))
    fits_bin <- list(fit)
  }

  ## ---- posterior of b/tau ----
  posts <- lapply(seq_along(groups), function(g){
    Yg <- Z_hat[groups[[g]], , drop = FALSE]
    if(whiten){
      run(posterior_whitened(Yg, fits_bin[[g]], reest_g = reest_posthoc_priors, tol = tol))
    }else{
      run(posterior_meanfield(Yg, fits_bin[[g]], tol = tol))
    }
  })
  h <- V_h <- matrix(0, n, nT)
  for(g in seq_along(groups)){
    h[groups[[g]], ] <- posts[[g]]$Y_pm
    V_h[groups[[g]], ] <- posts[[g]]$V_Y
  }

  ## ---- estimate and variance ----
  a <- 1 - alpha_star
  est <- beta_hat_b - alpha_star*b_hat - a*tau*h
  v_eps <- se_b^2 - (se_b^2 - cov_fp)^2/tau^2 # sigma^2 (1 - rho^2)
  v <- v_eps + a^2*tau^2*V_h
  sure_groups <- if(is.null(ld_bins)) rep(1L, n) else ld_bins
  k <- if(sure) sure_factor(Z_hat, h, V_h, sure_groups) else matrix(1, n, nT)
  v_sure <- v_eps + a^2*tau^2*k*V_h
  se <- sqrt(v_sure)
  p <- 2*stats::pnorm(-abs(est)/se)

  p_exact <- NULL
  if(exact_pval){
    p_exact <- matrix(NA_real_, n, nT)
    for(g in seq_along(groups)){
      ix <- groups[[g]]
      p_exact[ix, ] <- exact_pvalues(t = est[ix, , drop = FALSE], Y = Z_hat[ix, , drop = FALSE],
                                     post = posts[[g]], at = a[ix, , drop = FALSE]*tau[ix, , drop = FALSE],
                                     v_eps = v_eps[ix, , drop = FALSE], k = k[ix, , drop = FALSE], nsamp = nsamp)
    }
  }

  dn <- list(rownames(beta_hat_b), trait_names)
  setdn <- function(x) {if(!is.null(x)) dimnames(x) <- dn; x}
  structure(list(est = setdn(est), se = setdn(se), z = setdn(est/se), p = setdn(p), p_exact = setdn(p_exact),
                 se_nosure = setdn(sqrt(v)), sure_k = setdn(k),
                 alpha_star = alpha_star, tau = tau, h = h, V_h = V_h, Z_hat = Z_hat,
                 R = R, R_Zhat = R_Zhat, fit = fit, fits_bin = fits_bin, ld_bin = ld_bins,
                 n_factors = n_factors,
                 n_factors_bin = sapply(fits_bin, function(f) if(is.null(f$F_hat)) 0 else ncol(f$F_hat)),
                 beta_hat_ub = beta_hat_ub, se_ub = se_ub, se_b = se_b,
                 groups = groups, posts = posts,
                 settings = list(whiten = whiten, ld_bin_refit = ld_bin_refit, freeze_F = freeze_F,
                                 F_fixed = !is.null(F_fixed),
                                 reest_posthoc_priors = reest_posthoc_priors, sure = sure,
                                 exact_pval = exact_pval, nsamp = nsamp)),
            class = "bridge")
}

#' @export
print.bridge <- function(x, ...){
  s <- x$settings
  cat("BRIDGE fit:", nrow(x$est), "variants,", ncol(x$est), "traits\n")
  cat("  global GFA factors:", x$n_factors, "\n")
  if(s$ld_bin_refit) cat("  factors in LD-bin refits:", paste(x$n_factors_bin, collapse = ", "),
                         if(s$freeze_F) "(F frozen)" else "(F re-estimated)", "\n")
  cat("  posterior:", if(s$whiten) "whitened" else "mean-field",
      if(s$whiten && s$reest_posthoc_priors) "(priors re-estimated)" else "", "\n")
  cat("  SURE:", s$sure, "  exact p-values:", s$exact_pval, "\n")
  invisible(x)
}

## SURE factor for the posterior variance of b/tau, per trait and group (floored at 0.05).
## If the posterior variance is zero for every variant in a trait x group (prior variance of b estimated at zero),
## there is nothing to rescale and k = 1.
sure_factor <- function(Z, h, V, groups){
  s <- (Z - h)^2 + 2*V - 1
  k <- sapply(seq_len(ncol(Z)), function(j){
    sv <- tapply(V[, j], groups, sum)
    kj <- ifelse(sv > 0, tapply(s[, j], groups, sum)/sv, 1)
    kj[as.character(groups)]
  })
  pmax(matrix(k, nrow(Z)), 0.05)
}

## Correlation of the noise in Z_hat = (beta_hat_b - beta_hat_ub)/tau, averaged over variants.
## For variant i, Cov(Zhat_im, Zhat_ik) =
##   (s^b_m s^b_k Rpp_mk - s^b_m s^ub_k Rfp_km - s^ub_m s^b_k Rfp_mk + s^ub_m s^ub_k Rff_mk)/(tau_m tau_k).
zhat_correlation <- function(se_ub, se_b, tau, R_ff, R_fp, R_pp){
  nT <- ncol(se_ub)
  C <- matrix(0, nT, nT)
  a <- se_b/tau; c <- se_ub/tau
  for(m in 1:nT) for(k in m:nT){
    C[m, k] <- C[k, m] <- mean(a[, m]*a[, k]*R_pp[m, k] - a[, m]*c[, k]*R_fp[k, m] -
                                 c[, m]*a[, k]*R_fp[m, k] + c[, m]*c[, k]*R_ff[m, k])
  }
  stats::cov2cor(C)
}

## Estimate the 2T x 2T noise correlation of cbind(beta_hat_ub, beta_hat_b).
estimate_R <- function(beta_hat_ub, se_ub, beta_hat_b, se_b, ld_scores, ld_size, N_ub, N_b){
  nT <- ncol(beta_hat_ub)
  B <- cbind(beta_hat_ub, beta_hat_b); S <- cbind(se_ub, se_b)
  colnames(B) <- colnames(S) <- c(paste0("ub", 1:nT), paste0("b", 1:nT))
  if(!is.null(ld_scores)){
    if(is.null(ld_size)) ld_size <- nrow(B)
    N <- c(if(is.null(N_ub)) apply(1/se_ub^2, 2, stats::median) else N_ub,
           if(is.null(N_b)) apply(1/se_b^2, 2, stats::median) else N_b)
    Se <- suppressMessages(GFA::R_ldsc(Z_hat = B/S, ldscores = ld_scores, ld_size = ld_size, N = N))$Se
  }else{
    Se <- suppressMessages(GFA::R_pt(B_hat = B, S_hat = S))
  }
  R <- stats::cov2cor(Se)
  dimnames(R) <- NULL
  R
}
