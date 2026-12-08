## ---- LD-score-dependent mash priors (bridge_mash with ld_prior = "scale" or "poisson") ----
##
## Both priors for b_i/tau_i are mixtures whose components have covariance c U_k, where the scale c and the
## log prior weight of a component may depend on the LD score l_i of variant i:
##   "scale":   pi_0 delta_0 + sum_{l,k} pi_lk N(0, omega_l^2 s_i U_k),  s_i = l_i/lbar.
##              Fit by mash on Z_i/sqrt(s_i) with standard errors 1/sqrt(s_i); the mixture weights are shared by
##              all variants, so only the scale of the prior depends on the LD score.
##   "poisson": b_i/tau_i | k, m ~ N(0, m s2_k U_k), m ~ Poisson(lam_k l_i), k ~ pi_k.
##              One covariance type per variant; the number of contributions m it tags grows with l_i, so the
##              proportion of non-zero effects (1 - exp(-lam_k l_i)) and the shape of the mixture change with
##              the LD score. Parameters (pi_k, lam_k, s2_k) are fit by EM.
## With noise N(0, V) and V^{-1/2} U_k V^{-1/2} = Q diag(lambda) Q^T, W_k = V^{1/2} Q:
##   U_k = W_k diag(lambda) W_k^T, V = W_k W_k^T, c U_k + V = W_k diag(1 + c lambda) W_k^T,
## so with x_i = W_k^{-1} Z_i the component density, the posterior mean W_k diag(f) x_i and the posterior
## covariance W_k diag(f) W_k^T, f = c lambda/(1 + c lambda), are computed for all variants at once.
## Log densities below omit the constant -(T log(2 pi) + log det V)/2, which is shared by all components.

## eigen-decompositions of each U_k relative to V
ldmix_prep <- function(Ulist, V){
  eV <- eigen(V, symmetric = TRUE)
  Vh <- eV$vectors %*% (sqrt(eV$values)*t(eV$vectors))
  Vmh <- eV$vectors %*% (t(eV$vectors)/sqrt(eV$values))
  cov <- lapply(Ulist, function(U){
    e <- eigen(Vmh %*% U %*% Vmh, symmetric = TRUE)
    list(W = Vh %*% e$vectors, Winv = t(e$vectors) %*% Vmh, lam = pmax(e$values, 0))
  })
  list(cov = cov, Vinv = chol2inv(chol(V)), logdetV = sum(log(eV$values)), nT = nrow(V))
}

## Loop over the components of spec for the variants with z-scores Z and LD scores ell. For each component,
## calls FUN(lw, cv, X, f): lw = log prior weight + log density (n-vector), cv = the covariance type (NULL for
## the null component), X = Z W_k^{-1 T}, f = n x T shrinkage factors (NULL for the null component).
ldmix_loop <- function(spec, Z, ell, FUN){
  prep <- spec$prep; n <- nrow(Z); nT <- ncol(Z)
  q0 <- -0.5*rowSums((Z %*% prep$Vinv)*Z)
  dens <- function(cv, X, X2, cc){
    cl <- if(length(cc) == 1) matrix(cc*cv$lam, n, nT, byrow = TRUE) else outer(cc, cv$lam)
    D <- 1 + cl
    list(logd = -0.5*(rowSums(log(D)) + rowSums(X2/D)), f = cl/D)
  }
  K <- length(prep$cov)
  if(spec$type == "scale"){
    s <- ell/spec$ell_ref
    off <- if(spec$usepointmass) 1 else 0
    if(spec$usepointmass && spec$pi[1] > 0) FUN(log(spec$pi[1]) + q0, NULL, NULL, NULL)
    for(k in seq_len(K)){
      j <- off + (seq_along(spec$grid) - 1)*K + k
      if(!any(spec$pi[j] > 0)) next
      cv <- prep$cov[[k]]; X <- Z %*% t(cv$Winv); X2 <- X^2
      for(l in which(spec$pi[j] > 0)){
        dd <- dens(cv, X, X2, spec$grid[l]^2*s)
        FUN(log(spec$pi[j[l]]) + dd$logd, cv, X, dd$f)
      }
    }
  }else if(spec$type == "poisson"){
    kk <- which(spec$pi > 0)
    lp0 <- log(rowSums(sapply(kk, function(k) spec$pi[k]*exp(-spec$lam[k]*ell))))
    FUN(lp0 + q0, NULL, NULL, NULL)                                 # m = 0 for every k
    for(k in kk){
      cv <- prep$cov[[k]]; X <- Z %*% t(cv$Winv); X2 <- X^2
      for(m in seq_len(pois_mmax(spec$lam[k]*max(ell), spec$m_max))){
        dd <- dens(cv, X, X2, m*spec$s2[k])
        FUN(log(spec$pi[k]) + stats::dpois(m, spec$lam[k]*ell, log = TRUE) + dd$logd, cv, X, dd$f)
      }
    }
  }else stop("Unknown spec type.")
  invisible(NULL)
}
pois_mmax <- function(mu_max, m_max = 200) min(max(stats::qpois(1 - 1e-10, mu_max), 1), m_max)

## Posterior of b/tau under spec: posterior mean and variance, and what is needed for further passes
## (exact p-values, posterior covariance products in bridge_ldsc).
ldmix_posterior <- function(Z, spec, ell){
  n <- nrow(Z)
  mx <- rep(-Inf, n); acc <- rep(0, n); ncomp <- 0
  ldmix_loop(spec, Z, ell, function(lw, cv, X, f){
    nm <- pmax(mx, lw)
    acc <<- acc*exp(mx - nm) + exp(lw - nm); mx <<- nm; ncomp <<- ncomp + 1
  })
  lse <- mx + log(acc)
  post <- list(type = "ldmix", Z = Z, ell = ell, spec = spec, lse = lse, n_comp = ncomp,
               loglik = sum(lse) - 0.5*n*(ncol(Z)*log(2*pi) + spec$prep$logdetV))
  h <- 0; m2 <- 0
  ldmix_each(post, function(w, mu, vd, cv, f){
    h <<- h + w*mu; m2 <<- m2 + w*(mu^2 + vd)
  })
  post$Y_pm <- h; post$V_Y <- pmax(m2 - h^2, 0)
  post
}

## For each component: FUN(w, mu, vd, cv, f) with posterior weights w (n-vector), means mu and variances vd
## (n x T). For the null component mu = vd = 0 and cv = f = NULL.
ldmix_each <- function(post, FUN){
  Z <- post$Z; n <- nrow(Z); nT <- ncol(Z)
  zero <- matrix(0, n, nT)
  ldmix_loop(post$spec, Z, post$ell, function(lw, cv, X, f){
    w <- exp(lw - post$lse)
    if(is.null(cv)) return(FUN(w, zero, zero, NULL, NULL))
    FUN(w, (f*X) %*% t(cv$W), f %*% t(cv$W^2), cv, f)
  })
  invisible(NULL)
}

## Exact mixture p-values (see exact_pvalues_mash): t = estimates minus the null value, at = (1 - alpha*) tau,
## v_eps = sigma^2 (1 - rho^2), k = SURE factors.
ldmix_exact_pvalues <- function(t, post, at, v_eps, k){
  tail2 <- function(t, mu, s){ stats::pnorm(-abs(t), mu, s) + stats::pnorm(abs(t), mu, s, lower.tail = FALSE) }
  sk <- sqrt(k); p <- 0
  ldmix_each(post, function(w, mu, vd, cv, f){
    p <<- p + w*tail2(t, sk*at*(mu - post$Y_pm), sqrt(v_eps + k*at^2*vd))
  })
  p
}

## Column j of Cov(b_i/tau_i | Z_i) q_i for all variants i (rows of Q):
##   sum_c w_ic [(C_ic q_i)_j + mu_icj (mu_ic . q_i)] - h_ij (h_i . q_i), (C_ic q_i)_j = sum_t W_jt f_ict (W^T q_i)_t.
ldmix_cov_q <- function(post, Q, j){
  s <- -post$Y_pm[, j]*rowSums(post$Y_pm*Q)
  ldmix_each(post, function(w, mu, vd, cv, f){
    if(is.null(cv)) return(NULL)
    s <<- s + w*(drop((f*(Q %*% cv$W)) %*% cv$W[j, ]) + mu[, j]*rowSums(mu*Q))
  })
  s
}

## "scale" spec from a mash prior g fitted to Z_i/sqrt(s_i) with standard errors 1/sqrt(s_i).
ldmix_scale_spec <- function(g, V, ell_ref, pi_thresh = 1e-8){
  pi <- g$pi; pi[pi <= pi_thresh] <- 0; pi <- pi/sum(pi)
  list(type = "scale", Ulist = g$Ulist, prep = ldmix_prep(g$Ulist, V), grid = g$grid,
       usepointmass = g$usepointmass, pi = pi, ell_ref = ell_ref)
}

## Fit the "poisson" prior by EM to the variants with z-scores Z, LD scores ell and noise correlation V.
## The latent variables are the covariance type k and the count m. M-step: pi_k and lam_k in closed form,
## s2_k by a one-dimensional maximization. Covariance types whose weight falls below pi_thresh are dropped.
## Stops when the log likelihood increases by less than tol per variant.
fit_ld_poisson <- function(Z, ell, Ulist, V, maxiter = 500, tol = 1e-6, m_max = 200, pi_thresh = 1e-8,
                           verbose = FALSE){
  prep <- ldmix_prep(Ulist, V)
  K <- length(Ulist); n <- nrow(Z); nT <- ncol(Z)
  X2 <- lapply(prep$cov, function(cv) (Z %*% t(cv$Winv))^2)
  q0 <- -0.5*rowSums((Z %*% prep$Vinv)*Z)
  const <- -0.5*n*(nT*log(2*pi) + prep$logdetV)
  ## n x length(m) log densities for counts m >= 1 with scale s2
  logd <- function(k, s2, m){
    D <- 1 + outer(prep$cov[[k]]$lam, m*s2)
    -0.5*(X2[[k]] %*% (1/D) + matrix(colSums(log(D)), n, length(m), byrow = TRUE))
  }
  ell_max <- max(ell)
  v0 <- mean(pmax(apply(Z, 2, stats::var) - diag(V), 0.01))
  pik <- rep(1/K, K)
  lam <- rep(0.5/mean(ell), K)
  s2 <- sapply(Ulist, function(U) v0/(0.5*max(diag(U), 1e-8)))
  ll_trace <- numeric(0)
  for(it in seq_len(maxiter)){
    kk <- which(pik > 0)
    Ms <- sapply(lam, function(l) pois_mmax(l*ell_max, m_max))
    LJ <- lapply(seq_len(K), function(k){
      if(pik[k] == 0) return(NULL)
      m <- 0:Ms[k]
      log(pik[k]) + outer(lam[k]*ell, m, function(mu, mm) stats::dpois(mm, mu, log = TRUE)) +
        cbind(q0, logd(k, s2[k], m[-1]))
    })
    mx <- do.call(pmax, lapply(LJ[kk], function(L) apply(L, 1, max)))
    lse <- mx + log(Reduce(`+`, lapply(LJ[kk], function(L) rowSums(exp(L - mx)))))
    ll <- sum(lse) + const
    ll_trace <- c(ll_trace, ll)
    if(verbose && (it %% 10 == 1)) cat("EM iteration", it, "loglik", format(ll, nsmall = 3), "types", length(kk), "\n")
    if(it > 1 && ll - ll_trace[it - 1] < tol*n) break
    for(k in kk){
      m <- 0:Ms[k]
      r <- exp(LJ[[k]] - lse)
      Rk <- rowSums(r)
      pik[k] <- mean(Rk)
      if(sum(Rk) < 1e-10) next
      lam[k] <- sum(r %*% m)/sum(Rk*ell)
      r1 <- r[, -1, drop = FALSE]
      if(sum(r1) < 1e-10) next
      obj <- function(ls2) sum(r1*logd(k, exp(ls2), m[-1]))
      s2[k] <- exp(stats::optimize(obj, log(s2[k]) + c(-3, 3), maximum = TRUE, tol = 1e-4)$maximum)
    }
    pik[pik < pi_thresh] <- 0; pik <- pik/sum(pik)
  }
  names(pik) <- names(lam) <- names(s2) <- names(Ulist)
  list(type = "poisson", Ulist = Ulist, prep = prep, pi = pik, lam = lam, s2 = s2, m_max = m_max,
       ell_ref = mean(ell), loglik = ll, loglik_trace = ll_trace, niter = it,
       converged = it < maxiter)
}
