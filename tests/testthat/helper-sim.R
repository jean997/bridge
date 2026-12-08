## Small simulation with independent variants for tests.
## theta: sparse effects; b: one shared bias factor plus sparse trait-specific bias.
## Errors of (beta_hat_ub, beta_hat_b) have correlation R = kronecker(matrix(c(1, r_fp, r_fp, 1), 2), R_E).
sim_bridge_data <- function(n = 2000, nT = 4, seed = 1, s_ub = 0.02, s_b = 0.01, r_fp = 0.1){
  set.seed(seed)
  R_E <- diag(nT)*0.7 + 0.3
  R <- kronecker(matrix(c(1, r_fp, r_fp, 1), 2), R_E)
  theta <- matrix(rnorm(n*nT, 0, 0.03)*rbinom(n*nT, 1, 0.1), n, nT)
  f_b <- runif(nT, 0.5, 1)
  l_b <- rnorm(n, 0, 0.03)*rbinom(n, 1, 0.2)
  b <- outer(l_b, f_b) + matrix(rnorm(n*nT, 0, 0.01)*rbinom(n*nT, 1, 0.05), n, nT)
  S <- matrix(rep(c(rep(s_ub, nT), rep(s_b, nT)), each = n), n, 2*nT)
  E <- MASS::mvrnorm(n, rep(0, 2*nT), R)*S
  list(beta_hat_ub = theta + E[, 1:nT], se_ub = S[, 1:nT],
       beta_hat_b = theta + b + E[, nT + (1:nT)], se_b = S[, nT + (1:nT)],
       theta = theta, b = b, R = R, R_E = R_E, ld_scores = runif(n, 1, 100))
}

## log density of N(0, S) at z
mvtnorm_logd <- function(z, S){
  cS <- chol(S)
  -0.5*length(z)*log(2*pi) - sum(log(diag(cS))) - 0.5*sum(backsolve(cS, z, transpose = TRUE)^2)
}
