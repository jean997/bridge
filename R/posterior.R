## Posterior of the bias b (z-score scale) given a GFA fit.
##
## GFA models Y_i = F L_i + theta_i + F_err a_i + e_i, with theta_i ~ N(0, D_theta) and
## e_i ~ N(0, s_e^2 I). The signal is b_i = F L_i + theta_i.

## Noise model and factor roles of a GFA fit (as in GFA's internal posthoc_noise_model).
## Factors are ordered: estimated, single-trait, error.
## Omega = F_err F_err^T + s_e^2 I + D_theta.
noise_model <- function(fit){
  ff <- fit$fit$flash_fit
  ntrait <- nrow(fit$fit$F_pm)
  s2_error <- 1/flashier::flash_fit_get_fixed_tau(ff)
  s2_total <- 1/flashier::flash_fit_get_tau(ff)
  if(length(s2_error) != 1 || length(s2_total) != ntrait){
    stop("This function requires a GFA fit with scalar fixed S and var_type = 2.")
  }
  s2_theta <- pmax(s2_total - s2_error, 0)
  nfactor <- fit$fit$n_factors
  error_ix <- fit$error_ix
  n_est <- nfactor - fit$num_single - length(error_ix)
  sig_ix <- seq_len(n_est + fit$num_single)
  EF <- flashier::flash_fit_get_pm(ff, 2)
  F_err <- EF[, error_ix, drop = FALSE]
  Sigma_E <- F_err %*% t(F_err) + diag(s2_error, nrow = ntrait)
  list(s2_theta = s2_theta, sig_ix = sig_ix, Sigma_E = Sigma_E, EF = EF)
}

## ebnm function for the loadings of a factor with the prior fixed at g
fixed_ebnm <- function(g, i){
  if(inherits(g, "normalmix") && all(g$mean == 0)){
    fam <- if(length(g$mean) == 1) "normal" else "normal_scale_mixture"
    return(flashier::flash_ebnm(prior_family = fam, g_init = g, fix_g = TRUE))
  }
  stop("Prior for factor ", i, " has class ", paste(class(g), collapse = ", "),
       "; only zero-centered normal and normal mixture priors are supported.")
}

## Whitened posterior of b.
## Integrating out a_i, theta_i and e_i gives Y_i | L_i ~ N(F_sig L_i, Omega). The data and signal
## factors are whitened by Omega and flash is refit for the signal loadings with F fixed. The priors on
## the loadings are re-estimated (point-normal) if reest_g = TRUE, otherwise fixed at their values in fit.
## With theta_i | L_i, Y_i ~ N(G (Y_i - F L_i), D - G D), G = D Omega^{-1}, M = I - G:
##   E[b_i | Y] = M F E[L_i] + G Y_i,
##   Var[b_ij | Y] = (M F diag(Var(L_i)) F^T M^T)_jj + (uncertainty in F) + (D - G D)_jj.
## Returns the posterior mean and variance and the pieces used for exact p-values and the Stein correction.
posterior_whitened <- function(Y, fit, reest_g = TRUE, tol = 1e-8){
  nm <- noise_model(fit)
  ff <- fit$fit$flash_fit
  gL <- flashier::flash_fit_get_g(ff, 1)
  sig_ix <- nm$sig_ix
  ntrait <- ncol(Y); n <- nrow(Y)
  F_sig <- nm$EF[, sig_ix, drop = FALSE]
  V_F <- (fit$fit$F_psd^2)[, sig_ix, drop = FALSE]
  s2_theta <- nm$s2_theta
  Omega <- nm$Sigma_E + diag(s2_theta, ntrait)

  if(length(sig_ix) == 0){
    L_pm <- L_psd <- matrix(0, n, 0); fw <- NULL
  }else{
    U_inv <- backsolve(chol(Omega), diag(ntrait))
    Y_w <- Y %*% U_inv
    F_w <- t(U_inv) %*% F_sig
    fw <- flashier::flash_init(data = Y_w, S = 1, var_type = NULL)
    for(j in seq_along(sig_ix)){
      ebnm_j <- if(reest_g) flashier::flash_ebnm(prior_family = "point_normal") else fixed_ebnm(gL[[sig_ix[j]]], sig_ix[j])
      fw <- flashier::flash_factors_init(fw, init = list(matrix(0, n, 1), F_w[, j, drop = FALSE]), ebnm_fn = ebnm_j)
    }
    fw <- flashier::flash_factors_fix(fw, kset = seq_along(sig_ix), which_dim = "factors")
    fw <- flashier::flash_backfit(fw, tol = tol, verbose = 0)
    L_pm <- fw$L_pm; L_psd <- fw$L_psd
  }
  D <- diag(s2_theta, ntrait)
  G <- D %*% solve(Omega)
  M <- diag(ntrait) - G
  H <- L_pm %*% t(F_sig)
  Y_pm <- H + (Y - H) %*% t(G)
  MF <- M %*% F_sig
  v_cond <- diag(D - G %*% D)
  V_Y <- L_psd^2 %*% t(MF^2) + ((L_pm^2 + L_psd^2) %*% t(V_F)) %*% t(M^2) +
    matrix(v_cond, n, ntrait, byrow = TRUE)
  list(Y_pm = Y_pm, V_Y = V_Y, whiten = TRUE,
       flash = fw, F_sig = F_sig, G = G, M = M, s2_theta = s2_theta, v_cond = v_cond,
       L_var = L_psd^2)
}

## Mean-field posterior of b (signal and error loadings estimated together), from GFA.
posterior_meanfield <- function(Y, fit, tol = 1e-8){
  p <- suppressMessages(GFA::gfa_estL_theta_posthoc(Y, fit, tol = tol, whiten = FALSE))
  list(Y_pm = p$Y_pm, V_Y = p$V_Y, whiten = FALSE)
}
