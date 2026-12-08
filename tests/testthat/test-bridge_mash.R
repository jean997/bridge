skip_if_not_installed("mashr")
dat <- sim_bridge_data()

run_mash <- function(...){
  suppressMessages(bridge_mash(dat$beta_hat_ub, dat$se_ub, dat$beta_hat_b, dat$se_b, R = dat$R,
                               ld_scores = dat$ld_scores, n_ld_bins = 2, seed = 1, ...))
}

test_that("bridge_mash posterior mean and sd match mashr", {
  f <- run_mash(ld_bin_refit = FALSE, data_driven = FALSE, sure = FALSE, exact_pval = FALSE, pi_thresh = 0)
  data <- mashr::mash_set_data(Bhat = f$Z_hat, Shat = 1, V = f$R_Zhat)
  m <- mashr::mash(data, g = f$mash_fit$fitted_g, fixg = TRUE, verbose = FALSE)
  expect_equal(unname(f$h), unname(m$result$PosteriorMean), tolerance = 1e-6)
  expect_equal(unname(sqrt(f$V_h)), unname(m$result$PosteriorSD), tolerance = 1e-6)
})

test_that("bridge_mash runs with and without LD bins and returns consistent output", {
  for(ldb in c(TRUE, FALSE)){
    f <- run_mash(ld_bin_refit = ldb)
    expect_s3_class(f, "bridge_mash")
    expect_equal(dim(f$est), dim(dat$beta_hat_b))
    expect_true(all(is.finite(f$est)) && all(f$se > 0))
    expect_true(all(f$p_exact >= 0 & f$p_exact <= 1 + 1e-12))
    expect_equal(length(f$g_bin), if(ldb) 2 else 1)
    expect_lt(mean((f$est - dat$theta)^2), mean((dat$beta_hat_b - dat$theta)^2))
  }
})

test_that("bin_grid = 'bin' chooses the grid in each LD bin and 'global' reuses the global grid", {
  fb <- run_mash(ld_bin_refit = TRUE, bin_grid = "bin", exact_pval = FALSE)
  fg <- run_mash(ld_bin_refit = TRUE, bin_grid = "global", exact_pval = FALSE)
  expect_null(fb$mash_fit)
  for(k in seq_along(fb$groups)){
    data_k <- mashr::mash_set_data(Bhat = fb$Z_hat[fb$groups[[k]], ], Shat = 1, V = fb$R_Zhat)
    expect_equal(fb$g_bin[[k]]$grid, mashr:::autoselect_grid(data_k, sqrt(2)))
    expect_equal(fg$g_bin[[k]]$grid, fg$mash_fit$fitted_g$grid)
    expect_equal(names(fb$g_bin[[k]]$Ulist), names(fb$Ulist))
  }
})

test_that("exact p-values for a single-component posterior equal the normal approximation", {
  f <- run_mash(ld_bin_refit = FALSE, sure = FALSE)
  po <- f$posts[[1]]
  one <- list(w = matrix(1, nrow(f$est), 1), mu = list(po$Y_pm), C = list(diag(0, ncol(f$est))), Y_pm = po$Y_pm)
  a <- 1 - f$alpha_star
  v_eps <- f$se_nosure^2 - a^2*f$tau^2*f$V_h
  p1 <- exact_pvalues_mash(f$est, one, a*f$tau, v_eps, matrix(1, nrow(f$est), ncol(f$est)))
  expect_equal(unname(p1), unname(2*pnorm(-abs(f$est)/sqrt(v_eps))), tolerance = 1e-10)
})

test_that("bridge_ldsc works with bridge_mash fits", {
  f <- run_mash(exact_pval = FALSE)
  for(m in c("cross_stein", "cross", "naive")){
    r <- bridge_ldsc(f, dat$ld_scores, method = m)
    expect_equal(dim(r$Sigma_G), c(ncol(f$est), ncol(f$est)))
    expect_true(all(is.finite(r$Sigma_G)))
  }
})

## ---- LD-score-dependent priors ----
test_that("ld_prior = 'scale' posterior matches mashr on the rescaled data", {
  f <- run_mash(ld_prior = "scale", data_driven = FALSE, sure = FALSE, exact_pval = FALSE, pi_thresh = 0)
  sc <- sqrt(dat$ld_scores/f$ld_fit$ell_ref)
  data <- mashr::mash_set_data(Bhat = f$Z_hat/sc, Shat = matrix(1/sc, nrow(f$Z_hat), ncol(f$Z_hat)), V = f$R_Zhat)
  m <- mashr::mash(data, g = f$mash_fit$fitted_g, fixg = TRUE, verbose = FALSE)
  expect_equal(unname(f$h), unname(m$result$PosteriorMean*sc), tolerance = 1e-6)
  expect_equal(unname(sqrt(f$V_h)), unname(m$result$PosteriorSD*sc), tolerance = 1e-6)
})

test_that("ldmix machinery reproduces the mash posterior and exact p-values when the LD score is constant", {
  f <- run_mash(ld_bin_refit = FALSE, sure = FALSE)
  g <- f$mash_fit$fitted_g
  spec <- ldmix_scale_spec(g, f$R_Zhat, ell_ref = 1, pi_thresh = 1e-8)
  ell <- rep(1, nrow(f$Z_hat))
  po <- ldmix_posterior(f$Z_hat, spec, ell)
  expect_equal(unname(po$Y_pm), unname(f$h), tolerance = 1e-8)
  expect_equal(unname(po$V_Y), unname(f$V_h), tolerance = 1e-8)
  a <- 1 - f$alpha_star
  v_eps <- f$se_nosure^2 - a^2*f$tau^2*f$V_h
  k1 <- matrix(1.3, nrow(f$est), ncol(f$est))
  p1 <- ldmix_exact_pvalues(f$est, po, a*f$tau, v_eps, k1)
  p2 <- exact_pvalues_mash(f$est, f$posts[[1]], a*f$tau, v_eps, k1)
  expect_equal(unname(p1), unname(p2), tolerance = 1e-8)
})

test_that("ld_prior = 'poisson': EM increases the likelihood and the posterior matches a direct calculation", {
  f <- run_mash(ld_prior = "poisson", data_driven = FALSE, sure = FALSE, exact_pval = FALSE)
  tr <- f$ld_fit$loglik_trace
  expect_true(all(diff(tr) > -1e-6))
  expect_equal(f$posts[[1]]$loglik, tail(tr, 1), tolerance = 1e-3)
  sp <- f$ld_fit; V <- f$R_Zhat
  for(i in c(1, 17, 500)){
    z <- f$Z_hat[i, ]; ell <- dat$ld_scores[i]
    lw <- c(); mus <- list(); vs <- list()
    for(k in which(sp$pi > 0)) for(m in 0:pois_mmax(sp$lam[k]*max(dat$ld_scores), sp$m_max)){
      U <- m*sp$s2[k]*sp$Ulist[[k]]; S <- U + V
      lw <- c(lw, log(sp$pi[k]) + dpois(m, sp$lam[k]*ell, log = TRUE) +
                mvtnorm_logd(z, S))
      A <- U %*% solve(S)
      mus[[length(mus) + 1]] <- drop(A %*% z); vs[[length(vs) + 1]] <- diag(U - A %*% U)
    }
    w <- exp(lw - max(lw)); w <- w/sum(w)
    h <- Reduce(`+`, Map(`*`, w, mus))
    m2 <- Reduce(`+`, Map(function(wc, mu, v) wc*(mu^2 + v), w, mus, vs))
    expect_equal(unname(f$h[i, ]), h, tolerance = 1e-6)
    expect_equal(unname(f$V_h[i, ]), m2 - h^2, tolerance = 1e-6)
  }
})

test_that("bridge_mash with LD-score-dependent priors runs end to end", {
  for(lp in c("scale", "poisson")){
    f <- run_mash(ld_prior = lp)
    expect_s3_class(f, "bridge_mash")
    expect_equal(f$settings$ld_prior, lp)
    expect_true(all(is.finite(f$est)) && all(f$se > 0))
    expect_true(all(f$p_exact >= 0 & f$p_exact <= 1 + 1e-12))
    expect_lt(mean((f$est - dat$theta)^2), mean((dat$beta_hat_b - dat$theta)^2))
    r <- bridge_ldsc(f, dat$ld_scores, method = "cross_stein")
    expect_true(all(is.finite(r$Sigma_G)))
  }
  expect_error(run_mash(ld_prior = "scale", ld_bin_refit = TRUE), "cannot be combined")
})
