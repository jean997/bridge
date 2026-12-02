dat <- sim_bridge_data()
run_bridge <- function(...){
  suppressMessages(bridge(dat$beta_hat_ub, dat$se_ub, dat$beta_hat_b, dat$se_b, R = dat$R,
                          ld_scores = dat$ld_scores, n_ld_bins = 2, nsamp = 20, seed = 1, ...))
}

test_that("noise correlation of Z_hat is R_E when all variants have the same standard errors", {
  nT <- ncol(dat$se_ub)
  tau <- sqrt(dat$se_b^2 + dat$se_ub^2 - 2*dat$se_b*dat$se_ub*0.1)
  Rz <- zhat_correlation(dat$se_ub, dat$se_b, tau, dat$R[1:nT, 1:nT], dat$R[1:nT, nT + (1:nT)],
                         dat$R[nT + (1:nT), nT + (1:nT)])
  expect_equal(Rz, dat$R_E, tolerance = 1e-10)
})

test_that("bridge runs with each combination of options and returns consistent output", {
  opts <- expand.grid(whiten = c(TRUE, FALSE), ld_bin_refit = c(TRUE, FALSE), freeze_F = c(TRUE, FALSE))
  for(i in seq_len(nrow(opts))){
    o <- opts[i, ]
    f <- run_bridge(whiten = o$whiten, ld_bin_refit = o$ld_bin_refit, freeze_F = o$freeze_F,
                    exact_pval = o$whiten)
    expect_s3_class(f, "bridge")
    expect_equal(dim(f$est), dim(dat$beta_hat_b))
    expect_true(all(is.finite(f$est)) && all(f$se > 0))
    expect_equal(f$z, f$est/f$se)
    if(o$whiten) expect_true(all(f$p_exact >= 0 & f$p_exact <= 1))
    expect_equal(length(f$fits_bin), if(o$ld_bin_refit) 2 else 1)
  }
})

test_that("without SURE, se equals se_nosure and the debiased estimate improves on the biased one", {
  f <- run_bridge(sure = FALSE, exact_pval = FALSE)
  expect_equal(f$se, f$se_nosure)
  expect_true(all(f$sure_k == 1))
  expect_lt(mean((f$est - dat$theta)^2), mean((dat$beta_hat_b - dat$theta)^2))
})

test_that("bad input is rejected", {
  expect_error(run_bridge(whiten = FALSE, exact_pval = TRUE), "whiten")
  expect_error(suppressMessages(bridge(dat$beta_hat_ub, dat$se_ub[, -1], dat$beta_hat_b, dat$se_b, R = dat$R,
                                       ld_bin_refit = FALSE)), "same dimensions")
  expect_error(suppressMessages(bridge(dat$beta_hat_ub, dat$se_ub, dat$beta_hat_b, dat$se_b, R = dat$R)),
               "ld_scores")
})
