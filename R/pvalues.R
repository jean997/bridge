## Exact mixture p-values for H0: theta = 0, for the variants of one whitened posterior.
## t: estimates; Y: Zhat; at: (1 - alpha*) tau; v_eps: sigma^2 (1 - rho^2); k: SURE factors.
## Given a draw L_s of the signal loadings, b/tau has conditional mean mu_s = M F L_s + G Y and variance
## v_cond, and the estimate minus theta is N(at (mu_s - h), v_eps + at^2 v_cond). With SURE the draws are
## scaled: mean sqrt(k) at (mu_s - h), variance v_eps + k at^2 v_cond.
exact_pvalues <- function(t, Y, post, at, v_eps, k, nsamp = 200, batch = 20){
  n <- nrow(t); nT <- ncol(t)
  tail2 <- function(t, mu, s){ stats::pnorm(-abs(t), mu, s) + stats::pnorm(abs(t), mu, s, lower.tail = FALSE) }
  vc <- matrix(post$v_cond, n, nT, byrow = TRUE)
  GY <- Y %*% t(post$G)
  h <- post$Y_pm
  sk <- sqrt(k)
  sdv <- sqrt(v_eps + k*at^2*vc)
  if(is.null(post$flash)){
    return(tail2(t, sk*at*(GY - h), sdv))
  }
  MFt <- t(post$F_sig) %*% t(post$M)
  acc <- 0; ndraw <- 0; left <- nsamp
  while(left > 0){
    draws <- post$flash$sampler(min(batch, left)); left <- left - length(draws)
    for(s in draws){
      acc <- acc + tail2(t, sk*at*(s$L %*% MFt + GY - h), sdv)
      ndraw <- ndraw + 1
    }
  }
  acc/ndraw
}
