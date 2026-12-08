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

