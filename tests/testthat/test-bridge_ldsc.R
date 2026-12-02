dat <- sim_bridge_data()
fit <- suppressMessages(bridge(dat$beta_hat_ub, dat$se_ub, dat$beta_hat_b, dat$se_b, R = dat$R,
                               ld_scores = dat$ld_scores, n_ld_bins = 2, exact_pval = FALSE))

test_that("cross_gencov with no offset reproduces GFA::ldsc_rg", {
  z1 <- fit$est[, 1]/fit$se_nosure[, 1]; z2 <- dat$beta_hat_ub[, 2]/dat$se_ub[, 2]
  N1 <- 1/fit$se_nosure[, 1]^2; N2 <- 1/dat$se_ub[, 2]^2
  l <- dat$ld_scores; M <- length(l)
  h1 <- GFA::snp_ldsc(l, M, z1^2, N1, blocks = NULL, chi2_thr1 = 30)
  h2 <- GFA::snp_ldsc(l, M, z2^2, N2, blocks = NULL, chi2_thr1 = 30)
  ref <- suppressMessages(GFA::ldsc_rg(l, M, z1, z2, N1, N2, h2_1 = h1, h2_2 = h2))[["gencov"]]
  expect_equal(cross_gencov(l, M, z1, z2, N1, N2, h1, h2), unname(ref))
})

test_that("Tweedie Jacobian used by the Stein correction matches finite differences", {
  ## priors fixed (reest_g = FALSE), so h for one variant depends only on that variant's Z_hat
  g <- 1
  ix <- fit$groups[[g]][1:20]
  Y <- fit$Z_hat[ix, , drop = FALSE]
  fb <- fit$fits_bin[[g]]
  p0 <- suppressMessages(posterior_whitened(Y, fb, reest_g = FALSE))
  nT <- ncol(Y); Rinv <- solve(fit$R_Zhat)
  MF <- p0$M %*% p0$F_sig; D <- diag(p0$s2_theta, nT)
  eps <- 1e-4
  J_fd <- J_tw <- array(0, c(length(ix), nT, nT))
  for(m in 1:nT){
    Yp <- Y; Yp[, m] <- Yp[, m] + eps
    Ym <- Y; Ym[, m] <- Ym[, m] - eps
    J_fd[, , m] <- (suppressMessages(posterior_whitened(Yp, fb, reest_g = FALSE))$Y_pm -
                      suppressMessages(posterior_whitened(Ym, fb, reest_g = FALSE))$Y_pm)/(2*eps)
  }
  for(i in seq_along(ix)){
    C <- MF %*% diag(p0$L_var[i, ], nrow = ncol(MF)) %*% t(MF) + D - p0$G %*% D
    J_tw[i, , ] <- C %*% Rinv
  }
  expect_gt(cor(c(J_fd), c(J_tw)), 0.99)
})

test_that("bridge_ldsc returns symmetric matrices for each method", {
  for(m in c("cross_stein", "cross", "naive", "unbiased")){
    L <- suppressWarnings(bridge_ldsc(fit, dat$ld_scores, method = m))
    expect_equal(dim(L$Sigma_G), c(4, 4))
    expect_equal(L$Sigma_G, t(L$Sigma_G))
    expect_equal(unname(L$h2), unname(diag(L$Sigma_G)))
  }
  fmf <- suppressMessages(bridge(dat$beta_hat_ub, dat$se_ub, dat$beta_hat_b, dat$se_b, R = dat$R,
                                 ld_scores = dat$ld_scores, whiten = FALSE, exact_pval = FALSE))
  expect_error(bridge_ldsc(fmf, dat$ld_scores), "whiten")
})
