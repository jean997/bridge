#' @title Debias population GWAS estimates with a mashr model for the bias (experimental)
#'
#' @description Experimental alternative to \code{\link{bridge}} in which the bias is modeled with
#' multivariate adaptive shrinkage (mashr) instead of GFA. The estimate is the same,
#' \deqn{\hat\theta = \hat\theta^b - \alpha^*\hat b - (1-\alpha^*)\tau h,}
#' with \eqn{h} the posterior mean of \eqn{b/\tau} under a mash prior fit to
#' \eqn{\hat Z = (\hat\theta^b - \hat\theta^{ub})/\tau} with standard errors 1 and noise correlation
#' \eqn{R_{\hat Z}}.
#'
#' @inheritParams bridge
#' @param ld_bin_refit If \code{TRUE}, the mash mixture proportions are re-estimated within each LD-score bin,
#' keeping the covariance matrices and grid from the global fit. Requires \code{ld_scores} or \code{ld_bins}.
#' Defaults to \code{TRUE} when \code{ld_prior = "none"} and must be \code{FALSE} otherwise.
#' @param bin_grid With \code{ld_bin_refit = TRUE}, \code{"bin"} (the default) fits mash once in each LD bin, with
#' the grid of scales chosen from the variants in that bin; \code{"global"} first fits mash to \code{fit_index}
#' and then re-estimates only the mixture proportions in each bin, keeping that fit's grid.
#' @param ld_prior How the prior depends on the LD score, instead of refitting in LD bins (see Details):
#' \code{"none"} (the default), \code{"scale"} (prior covariance proportional to the LD score) or
#' \code{"poisson"} (number of contributions Poisson with mean proportional to the LD score). The last two
#' require \code{ld_scores}.
#' @param poisson_control List of options for fitting the \code{"poisson"} prior by EM: \code{maxiter} (500),
#' \code{tol} (1e-6, change in the log likelihood per variant) and \code{m_max} (200, largest count).
#' @param data_driven If \code{TRUE} (the default), data-driven covariance matrices (PCA followed by extreme
#' deconvolution, fit to the "strong" variants among \code{fit_index}) are added to the canonical ones.
#' @param Ulist Optional named list of additional covariance matrices (traits by traits) for \eqn{b/\tau}, for
#' example \eqn{f_k f_k^T} for known factors \eqn{f_k}. They are added to the other covariance matrices.
#' @param canonical If \code{TRUE} (the default), all of mashr's canonical covariance matrices are used. If
#' \code{FALSE}, only the single-trait ("singletons") ones are.
#' @param strong_lfsr Variants among \code{fit_index} with local false sign rate below this value in at least
#' one trait in a condition-by-condition analysis (\code{mashr::mash_1by1}) are used to estimate the data-driven
#' covariance matrices.
#' @param npc Number of principal components for the data-driven covariance matrices.
#' @param pi_thresh Mixture components with fitted proportion below this value are dropped when computing the
#' posterior.
#'
#' @details
#' \strong{Fit.} The data-driven covariance matrices (if \code{data_driven = TRUE}) are estimated from the
#' strong variants among \code{fit_index}. With \code{ld_bin_refit = FALSE}, the grid of scales and the
#' mixture proportions are then estimated by \code{mashr::mash} from the variants in \code{fit_index}. With
#' \code{ld_bin_refit = TRUE}, mash is fit to all variants in each LD-score bin with the same covariance
#' matrices: with \code{bin_grid = "bin"} the grid and proportions are chosen in each bin; with
#' \code{bin_grid = "global"} the grid comes from a fit to \code{fit_index} and only the proportions are
#' re-estimated.
#'
#' \strong{LD-score-dependent priors.} With \code{ld_prior = "scale"}, the prior on \eqn{b_i/\tau_i} is
#' \eqn{\pi_0\delta_0 + \sum_{l,k}\pi_{lk}N(0, \omega_l^2 s_iU_k)} with \eqn{s_i = \ell_i/\bar\ell}
#' (\eqn{\bar\ell} the mean LD score of \code{fit_index}). It is fit by \code{mashr::mash} on
#' \eqn{\hat Z_i/\sqrt{s_i}} with standard errors \eqn{1/\sqrt{s_i}} (the data-driven covariance matrices are
#' also estimated on this scale). The mixture proportions are shared, so only the scale depends on the LD score.
#' With \code{ld_prior = "poisson"}, \eqn{b_i/\tau_i \mid k, m \sim N(0, m s^2_kU_k)},
#' \eqn{m \sim \mathrm{Poisson}(\lambda_k\ell_i)} and \eqn{P(k) = \pi_k}: each variant has one covariance type
#' and tags a number of contributions that grows with its LD score, so the proportion of zero effects
#' (\eqn{\sum_k\pi_ke^{-\lambda_k\ell_i}}) and the shape of the mixture also change with the LD score. The
#' covariance matrices are chosen as for \code{ld_prior = "none"}, and \eqn{(\pi_k, \lambda_k, s^2_k)} are fit
#' by EM on \code{fit_index}. In both cases the prior is fit once and applied to all variants; the posterior is
#' still an exact mixture of normals.
#'
#' \strong{Posterior.} The prior on \eqn{b_i/\tau_i} is \eqn{\sum_k \pi_k N(0, U_k)} and the noise is
#' \eqn{N(0, R_{\hat Z})}, so the posterior is a mixture of normals with weights
#' \eqn{w_{ik} \propto \pi_k N(\hat Z_i; 0, U_k + R_{\hat Z})}, means \eqn{A_k\hat Z_i} and covariances
#' \eqn{U_k - A_kU_k}, where \eqn{A_k = U_k(U_k + R_{\hat Z})^{-1}}. These are computed directly (and match
#' \code{mashr}'s posterior means). Because this is the exact posterior under the fitted prior, Tweedie's formula
#' holds, so the SURE factor and the Stein correction in \code{\link{bridge_ldsc}} use the posterior covariance.
#'
#' \strong{Exact p-values.} The estimate minus \eqn{\theta} is a mixture over components \eqn{k} of
#' \eqn{N((1-\alpha^*)\tau(m_{ijk} - h_{ij}), \sigma^2(1-\rho^2) + (1-\alpha^*)^2\tau^2 C_{k,jj})}, where
#' \eqn{m_{ijk}} and \eqn{C_k} are the component posterior mean and covariance. The p-value is the weighted sum of
#' the component tail probabilities, with no sampling. With SURE the components are scaled as in
#' \code{\link{bridge}}.
#'
#' @return An object of class \code{c("bridge_mash", "bridge")} with the same elements as \code{\link{bridge}}
#' (except \code{fit} and \code{fits_bin}, which are replaced by \code{mash_fit}, the global mash fit, and
#' \code{g_bin}, the fitted prior used in each LD bin; \code{mash_fit} is \code{NULL} with \code{ld_bin_refit = TRUE}
#' and \code{bin_grid = "bin"}), plus \code{Ulist}, the covariance matrices, and \code{ld_fit}, the fitted LD-score-dependent prior
#' (\code{NULL} if \code{ld_prior = "none"}; for \code{"poisson"}, \code{pi}, \code{lam} and \code{s2} for each
#' covariance matrix, and \code{mash_fit} is \code{NULL}).
#' @export
bridge_mash <- function(beta_hat_ub, se_ub, beta_hat_b, se_b,
                        R = NULL,
                        fit_index = NULL,
                        ld_scores = NULL,
                        ld_size = NULL,
                        N_ub = NULL, N_b = NULL,
                        ld_bin_refit = NULL,
                        bin_grid = c("bin", "global"),
                        ld_prior = c("none", "scale", "poisson"),
                        poisson_control = list(),
                        n_ld_bins = 5,
                        ld_bins = NULL,
                        data_driven = TRUE,
                        Ulist = NULL,
                        canonical = TRUE,
                        strong_lfsr = 0.05,
                        npc = 5,
                        pi_thresh = 1e-8,
                        sure = TRUE,
                        exact_pval = TRUE,
                        seed = NULL,
                        verbose = FALSE){
  if(!requireNamespace("mashr", quietly = TRUE)) stop("bridge_mash requires the mashr package.")
  beta_hat_ub <- as.matrix(beta_hat_ub); beta_hat_b <- as.matrix(beta_hat_b)
  se_ub <- as.matrix(se_ub); se_b <- as.matrix(se_b)
  n <- nrow(beta_hat_ub); nT <- ncol(beta_hat_ub)
  for(x in list(se_ub, beta_hat_b, se_b)){
    if(!all(dim(x) == c(n, nT))) stop("beta_hat_ub, se_ub, beta_hat_b and se_b must have the same dimensions.")
  }
  if(any(!is.finite(c(beta_hat_ub, beta_hat_b, se_ub, se_b)))) stop("Missing or infinite values are not supported.")
  if(!is.null(ld_scores) && length(ld_scores) != n) stop("ld_scores must have one value per variant.")
  ld_prior <- match.arg(ld_prior)
  bin_grid <- match.arg(bin_grid)
  if(is.null(ld_bin_refit)) ld_bin_refit <- ld_prior == "none"
  if(ld_bin_refit && ld_prior != "none") stop("ld_bin_refit = TRUE cannot be combined with ld_prior = '", ld_prior, "'.")
  if(ld_prior != "none" && is.null(ld_scores)) stop("ld_prior = '", ld_prior, "' requires ld_scores.")
  pc <- utils::modifyList(list(maxiter = 500, tol = 1e-6, m_max = 200), poisson_control)
  if(ld_bin_refit && is.null(ld_scores) && is.null(ld_bins)) stop("ld_bin_refit = TRUE requires ld_scores or ld_bins.")
  if(is.null(fit_index)){
    message("fit_index not given: all variants are used to fit the mash model. ",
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

  ## ---- noise correlation and quantities for each variant (as in bridge) ----
  if(is.null(R)){
    R <- estimate_R(beta_hat_ub, se_ub, beta_hat_b, se_b, ld_scores, ld_size, N_ub, N_b)
  }
  if(!all(dim(R) == 2*nT)) stop("R must be a ", 2*nT, " x ", 2*nT, " matrix.")
  R_ff <- R[1:nT, 1:nT]; R_fp <- R[1:nT, nT + (1:nT)]; R_pp <- R[nT + (1:nT), nT + (1:nT)]
  cov_fp <- sweep(se_ub*se_b, 2, diag(R_fp), "*")
  tau <- sqrt(se_b^2 + se_ub^2 - 2*cov_fp)
  alpha_star <- (se_b^2 - cov_fp)/tau^2
  b_hat <- beta_hat_b - beta_hat_ub
  Z_hat <- b_hat/tau
  colnames(Z_hat) <- trait_names
  R_Zhat <- zhat_correlation(se_ub, se_b, tau, R_ff, R_fp, R_pp)
  dimnames(R_Zhat) <- list(trait_names, trait_names)

  if(is.null(ld_bins) && !is.null(ld_scores)){
    ld_bins <- cut(ld_scores, unique(stats::quantile(ld_scores, 0:n_ld_bins/n_ld_bins)),
                   include.lowest = TRUE, labels = FALSE)
  }
  if(!is.null(ld_bins)){
    if(length(ld_bins) != n) stop("ld_bins must have one value per variant.")
    ld_bins <- as.integer(factor(ld_bins))
  }

  ## ---- mash fit on fit_index ----
  ## with ld_prior = "scale", mash is fit to Z_i/sqrt(s_i) with standard errors 1/sqrt(s_i), s_i = l_i/lbar
  ell_ref <- if(is.null(ld_scores)) NULL else mean(ld_scores[fit_index])
  mdat <- function(ix){
    if(ld_prior != "scale") return(mashr::mash_set_data(Bhat = Z_hat[ix, , drop = FALSE], Shat = 1, V = R_Zhat))
    sc <- sqrt(ld_scores[ix]/ell_ref)
    mashr::mash_set_data(Bhat = Z_hat[ix, , drop = FALSE]/sc, Shat = matrix(1/sc, length(ix), nT), V = R_Zhat)
  }
  data_fit <- mdat(fit_index)
  U_user <- Ulist
  if(!is.null(U_user)){
    if(is.null(names(U_user)) || any(names(U_user) == "")) names(U_user) <- paste0("user_", seq_along(U_user))
    for(U in U_user) if(!all(dim(U) == nT)) stop("Each matrix in Ulist must be ", nT, " x ", nT, ".")
  }
  Ulist <- if(canonical) mashr::cov_canonical(data_fit) else mashr::cov_canonical(data_fit, cov_methods = "singletons")
  Ulist <- c(Ulist, U_user)
  n_strong <- 0
  if(data_driven){
    m1 <- run(mashr::mash_1by1(data_fit))
    strong <- mashr::get_significant_results(m1, thresh = strong_lfsr)
    n_strong <- length(strong)
    if(n_strong >= 2*nT){
      data_strong <- mdat(fit_index[strong])
      U_pca <- run(mashr::cov_pca(data_strong, npc = min(npc, nT)))
      U_ed <- run(mashr::cov_ed(data_strong, U_pca))
      Ulist <- c(Ulist, U_ed)
    }else{
      message("Only ", n_strong, " strong variants; using canonical covariance matrices only.")
    }
  }
  ld_fit <- NULL; mash_fit <- NULL
  if(ld_prior == "poisson"){
    ld_fit <- run(fit_ld_poisson(Z_hat[fit_index, , drop = FALSE], ld_scores[fit_index], Ulist, R_Zhat,
                                 maxiter = pc$maxiter, tol = pc$tol, m_max = pc$m_max, pi_thresh = pi_thresh,
                                 verbose = verbose))
    if(!ld_fit$converged) warning("EM for the poisson prior did not converge in ", pc$maxiter, " iterations.")
  }else if(!(ld_bin_refit && bin_grid == "bin")){
    mash_fit <- run(mashr::mash(data_fit, Ulist = Ulist, outputlevel = 1, verbose = FALSE))
    g <- mash_fit$fitted_g
    if(ld_prior == "scale") ld_fit <- ldmix_scale_spec(g, R_Zhat, ell_ref, pi_thresh)
  }

  if(ld_prior != "none"){
    groups <- list(seq_len(n))
    g_bin <- list(if(ld_prior == "scale") g else NULL)
  }else if(ld_bin_refit){
    groups <- lapply(sort(unique(ld_bins)), function(k) which(ld_bins == k))
    g_bin <- lapply(groups, function(ix){
      if(bin_grid == "bin") return(run(mashr::mash(mdat(ix), Ulist = Ulist, outputlevel = 1, verbose = FALSE))$fitted_g)
      run(mashr::mash(mdat(ix), g = g, fixg = FALSE, outputlevel = 1, verbose = FALSE))$fitted_g
    })
  }else{
    groups <- list(seq_len(n))
    g_bin <- list(g)
  }

  ## ---- posterior of b/tau ----
  posts <- if(ld_prior != "none") list(ldmix_posterior(Z_hat, ld_fit, ld_scores)) else
    lapply(seq_along(groups), function(k){
      mash_posterior(Z_hat[groups[[k]], , drop = FALSE], g_bin[[k]], R_Zhat, pi_thresh = pi_thresh)
    })
  h <- V_h <- matrix(0, n, nT)
  for(k in seq_along(groups)){
    h[groups[[k]], ] <- posts[[k]]$Y_pm
    V_h[groups[[k]], ] <- posts[[k]]$V_Y
  }

  ## ---- estimate and variance (as in bridge) ----
  a <- 1 - alpha_star
  est <- beta_hat_b - alpha_star*b_hat - a*tau*h
  v_eps <- se_b^2 - (se_b^2 - cov_fp)^2/tau^2
  v <- v_eps + a^2*tau^2*V_h
  sure_groups <- if(is.null(ld_bins)) rep(1L, n) else ld_bins
  ksure <- if(sure) sure_factor(Z_hat, h, V_h, sure_groups) else matrix(1, n, nT)
  se <- sqrt(v_eps + a^2*tau^2*ksure*V_h)
  p <- 2*stats::pnorm(-abs(est)/se)

  p_exact <- NULL
  if(exact_pval){
    p_exact <- matrix(NA_real_, n, nT)
    for(k in seq_along(groups)){
      ix <- groups[[k]]
      pfun <- if(identical(posts[[k]]$type, "ldmix")) ldmix_exact_pvalues else exact_pvalues_mash
      p_exact[ix, ] <- pfun(t = est[ix, , drop = FALSE], post = posts[[k]],
                                          at = a[ix, , drop = FALSE]*tau[ix, , drop = FALSE],
                                          v_eps = v_eps[ix, , drop = FALSE], k = ksure[ix, , drop = FALSE])
    }
  }

  dn <- list(rownames(beta_hat_b), trait_names)
  setdn <- function(x) {if(!is.null(x)) dimnames(x) <- dn; x}
  structure(list(est = setdn(est), se = setdn(se), z = setdn(est/se), p = setdn(p), p_exact = setdn(p_exact),
                 se_nosure = setdn(sqrt(v)), sure_k = setdn(ksure),
                 alpha_star = alpha_star, tau = tau, h = h, V_h = V_h, Z_hat = Z_hat,
                 R = R, R_Zhat = R_Zhat, mash_fit = mash_fit, g_bin = g_bin, Ulist = Ulist, ld_fit = ld_fit, ld_bin = ld_bins,
                 n_strong = n_strong, n_components = sapply(posts, function(po) if(identical(po$type, "ldmix")) po$n_comp else length(po$mu)),
                 beta_hat_ub = beta_hat_ub, se_ub = se_ub, se_b = se_b,
                 groups = groups, posts = posts,
                 settings = list(bias_model = "mash", whiten = NA, ld_bin_refit = ld_bin_refit,
                                 bin_grid = if(ld_bin_refit) bin_grid else NA, ld_prior = ld_prior,
                                 data_driven = data_driven, canonical = canonical, n_user = length(U_user),
                                 sure = sure, exact_pval = exact_pval)),
            class = c("bridge_mash", "bridge"))
}

#' @export
print.bridge_mash <- function(x, ...){
  s <- x$settings
  cat("BRIDGE fit with a mash model for the bias (experimental):", nrow(x$est), "variants,", ncol(x$est), "traits\n")
  nU <- length(x$Ulist)
  cat("  covariance matrices:", nU,
      if(s$data_driven) paste0("(canonical + data-driven from ", x$n_strong, " strong variants)") else "(canonical)", "\n")
  cat("  mash refit in LD bins:", s$ld_bin_refit, if(isTRUE(s$ld_bin_refit)) paste0("(grid: ", s$bin_grid, ")"), "\n")
  if(!is.null(s$ld_prior) && s$ld_prior != "none") cat("  LD-score-dependent prior:", s$ld_prior, "\n")
  if(identical(s$ld_prior, "poisson")){
    kk <- which(x$ld_fit$pi > 0)
    cat("  poisson prior (pi, lam, s2) for", length(kk), "covariance matrices with non-zero weight\n")
  }
  cat("  posterior components kept:", paste(x$n_components, collapse = ", "), "\n")
  cat("  SURE:", s$sure, "  exact p-values:", s$exact_pval, "\n")
  invisible(x)
}

## Posterior of b/tau for the rows of Y under the mash prior g (from mashr's fitted_g) with noise N(0, V).
## Returns the posterior mean and variance, and the components: weights w (n x K), means mu (list of n x T)
## and covariances C (list of T x T).
mash_posterior <- function(Y, g, V, pi_thresh = 1e-8){
  U <- mashr:::expand_cov(g$Ulist, g$grid, g$usepointmass)
  stopifnot(length(U) == length(g$pi))
  keep <- which(g$pi > pi_thresh)
  U <- U[keep]; pik <- g$pi[keep]/sum(g$pi[keep])
  n <- nrow(Y); nT <- ncol(Y)
  logw <- matrix(0, n, length(U)); mu <- vector("list", length(U)); C <- vector("list", length(U))
  for(k in seq_along(U)){
    S <- U[[k]] + V
    cS <- chol(S)
    Sinv <- chol2inv(cS)
    logw[, k] <- log(pik[k]) - sum(log(diag(cS))) - 0.5*rowSums((Y %*% Sinv)*Y)
    A <- U[[k]] %*% Sinv
    mu[[k]] <- Y %*% t(A)
    C[[k]] <- U[[k]] - A %*% U[[k]]
  }
  w <- exp(logw - apply(logw, 1, max)); w <- w/rowSums(w)
  h <- 0; m2 <- 0
  for(k in seq_along(U)){
    h <- h + w[, k]*mu[[k]]
    m2 <- m2 + w[, k]*(mu[[k]]^2 + matrix(diag(C[[k]]), n, nT, byrow = TRUE))
  }
  list(Y_pm = h, V_Y = pmax(m2 - h^2, 0), w = w, mu = mu, C = C, type = "mash")
}

## Exact mixture p-values for one mash posterior: t estimates minus the null value; at = (1 - alpha*) tau;
## v_eps = sigma^2 (1 - rho^2); k = SURE factors.
exact_pvalues_mash <- function(t, post, at, v_eps, k){
  tail2 <- function(t, mu, s){ stats::pnorm(-abs(t), mu, s) + stats::pnorm(abs(t), mu, s, lower.tail = FALSE) }
  n <- nrow(t); nT <- ncol(t)
  sk <- sqrt(k)
  p <- 0
  for(j in seq_along(post$mu)){
    vc <- matrix(diag(post$C[[j]]), n, nT, byrow = TRUE)
    p <- p + post$w[, j]*tail2(t, sk*at*(post$mu[[j]] - post$Y_pm), sqrt(v_eps + k*at^2*vc))
  }
  p
}
