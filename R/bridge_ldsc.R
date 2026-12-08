#' @title Genetic covariance, heritability and genetic correlation from BRIDGE estimates
#'
#' @description LD score regression for the genetic covariance \eqn{\Sigma^\theta} of the effects estimated by
#' \code{\link{bridge}}, corrected for the residual bias in the debiased estimates.
#'
#' @param fit A \code{bridge} object.
#' @param ld_scores Vector of LD scores, one per variant (in the same order as the data given to \code{bridge}).
#' @param ld_size Number of variants used to compute the LD scores (\eqn{M}). Defaults to the number of variants.
#' @param method One of \code{"cross_stein"} (the default), \code{"cross"}, \code{"naive"} or \code{"unbiased"}.
#' See Details.
#' @param chi2_max Variants with \eqn{\chi^2} at or above this value are excluded when estimating the intercept.
#'
#' @details
#' Write \eqn{X = \theta + \varepsilon + r} for the debiased estimates, where \eqn{\varepsilon} is noise and
#' \eqn{r = (1-\alpha^*)(b - \tau h)} is the residual bias, and \eqn{U = \theta + e^{ub}} for the unbiased
#' estimates. For estimates \eqn{A} and \eqn{B} with standard errors \eqn{s^A}, \eqn{s^B}, let
#' \eqn{\hat G(A_j, B_k)} be the slope of cross-trait LD score regression of \eqn{z^A_{ij} z^B_{ik}} on
#' \eqn{\ell_i\sqrt{N^A_{ij}N^B_{ik}}/M}, with \eqn{z^A = A/s^A} and \eqn{N^A = 1/(s^A)^2}, as in
#' \code{\link[GFA]{ldsc_rg}}. The methods are
#' \describe{
#' \item{\code{naive}}{\eqn{\hat\Sigma_{jk} = \hat G(X_j, X_k)}. Biased by the genetic covariance of \eqn{r}.}
#' \item{\code{cross}}{\eqn{\hat\Sigma_{jk} = \frac12[\hat G(X_j, U_k) + \hat G(X_k, U_j)]}. Has no
#' \eqn{E[r_{ij}r_{ik}]} term, but is biased by \eqn{E[r_{ij}e^{ub}_{ik}] \neq 0}, because \eqn{r} depends on the
#' noise in \eqn{U} through \eqn{h}.}
#' \item{\code{cross_stein}}{As \code{cross}, with \eqn{z^X_{ij}z^U_{ik}} replaced by
#' \eqn{z^X_{ij}z^U_{ik} - \lambda_{ijk}/(s^X_{ij}s^U_{ik})}, where \eqn{\lambda_{ijk}} estimates
#' \eqn{E[r_{ij}e^{ub}_{ik}]} by Stein's lemma:
#' \deqn{\lambda_{ijk} = -(1-\alpha^*_{ij})\tau_{ij}\sum_m \mathrm{Cov}(e^{ub}_{ik}, \hat Z_{im})\,
#' \frac{\partial h_{ij}}{\partial \hat Z_{im}}.}
#' The Jacobian of \eqn{h} is computed by Tweedie's formula,
#' \eqn{J_i = \mathrm{Cov}(b_i/\tau_i \mid \hat Z_i)R_{\hat Z}^{-1}}, with
#' \eqn{\mathrm{Cov}(b_i/\tau_i \mid \hat Z_i) = MF\,\mathrm{diag}(\mathrm{Var}(L_i))F^\top M^\top + D - GD}
#' from the whitened posterior. This ignores uncertainty in \eqn{F} and in the estimated priors.
#' Requires \code{bridge(..., whiten = TRUE)}. For a \code{\link{bridge_mash}} fit,
#' \eqn{\mathrm{Cov}(b_i/\tau_i \mid \hat Z_i)} is the covariance of the mash mixture posterior.}
#' \item{\code{unbiased}}{\eqn{\hat\Sigma_{jk} = \hat G(U_j, U_k)}, for reference.}
#' }
#' The standard errors of \eqn{X} are the standard errors before the SURE correction (\code{fit$se_nosure}).
#' Cross-trait estimates are symmetrized, \eqn{\hat\Sigma = (C + C^\top)/2}. Heritability is
#' \eqn{\hat h^2_j = \hat\Sigma_{jj}} and genetic correlation is
#' \eqn{\hat r_{g,jk} = \hat\Sigma_{jk}/\sqrt{\hat\Sigma_{jj}\hat\Sigma_{kk}}}.
#' Standard errors are not yet computed.
#'
#' @return A list with \code{Sigma_G} (genetic covariance matrix), \code{h2}, \code{rg} and \code{method}.
#' @export
bridge_ldsc <- function(fit, ld_scores, ld_size = NULL, method = c("cross_stein", "cross", "naive", "unbiased"),
                        chi2_max = 30){
  method <- match.arg(method)
  if(!inherits(fit, "bridge")) stop("fit must be a bridge object.")
  n <- nrow(fit$est); nT <- ncol(fit$est)
  if(length(ld_scores) != n) stop("ld_scores must have one value per variant.")
  if(is.null(ld_size)) ld_size <- n
  if(method == "cross_stein" && !inherits(fit, "bridge_mash") && !fit$settings$whiten){
    stop("method = 'cross_stein' requires a bridge fit with whiten = TRUE (or a bridge_mash fit).")
  }
  X <- unname(fit$est); sX <- unname(fit$se_nosure)
  U <- unname(fit$beta_hat_ub); sU <- unname(fit$se_ub)

  if(method %in% c("naive", "unbiased")){
    A <- if(method == "naive") X/sX else U/sU
    N <- if(method == "naive") 1/sX^2 else 1/sU^2
    colnames(A) <- colnames(N) <- paste0("t", 1:nT)
    S <- suppressMessages(GFA::R_ldsc(Z_hat = A, ldscores = ld_scores, ld_size = ld_size, N = N,
                                      return_gencov = TRUE, make_well_conditioned = FALSE))$Sg
    S <- unname(as.matrix(S))
  }else{
    h2fit <- function(z, N){
      suppressMessages(GFA::snp_ldsc(ld_scores, ld_size, z^2, N, blocks = NULL, chi2_thr1 = chi2_max))
    }
    hX <- lapply(1:nT, function(j) h2fit(X[, j]/sX[, j], 1/sX[, j]^2))
    hU <- lapply(1:nT, function(k) h2fit(U[, k]/sU[, k], 1/sU[, k]^2))
    leak <- if(method == "cross_stein") stein_leak_fun(fit) else NULL
    C <- matrix(NA_real_, nT, nT)
    for(j in 1:nT) for(k in 1:nT){
      o <- if(is.null(leak)) 0 else leak(j, k)/(sX[, j]*sU[, k])
      C[j, k] <- cross_gencov(ld_scores, ld_size, X[, j]/sX[, j], U[, k]/sU[, k], 1/sX[, j]^2, 1/sU[, k]^2,
                              hX[[j]], hU[[k]], offset = o, chi2_max = chi2_max)
    }
    S <- (C + t(C))/2
  }
  nm <- colnames(fit$est)
  dimnames(S) <- list(nm, nm)
  h2 <- diag(S)
  rg <- suppressWarnings(S/sqrt(outer(h2, h2)))
  list(Sigma_G = S, h2 = h2, rg = rg, method = method)
}

## Cross-trait LDSC genetic covariance as in GFA::ldsc_rg (no jackknife), with an offset subtracted from the
## products z1 z2 before the regression. h2_1, h2_2: univariate snp_ldsc fits, used for the weights.
cross_gencov <- function(ld_score, ld_size, z1, z2, N1, N2, h2_1, h2_2, offset = 0, chi2_max = 30){
  pred1 <- h2_1[["int"]] + h2_1[["h2"]]*N1*ld_score/ld_size
  pred2 <- h2_2[["int"]] + h2_2[["h2"]]*N2*ld_score/ld_size
  step1_index <- which(z1^2 < chi2_max & z2^2 < chi2_max)
  res <- GFA::snp_ldsc(ld_score, ld_size, z1*z2 - offset, sample_size = sqrt(N1*N2), blocks = NULL,
                       intercept = NULL, chi2_thr2 = Inf, step1_index = step1_index,
                       w0 = pred1*pred2, type = "rg")
  res[["h2"]]
}

## Returns a function leak(j, k) giving lambda_ijk = E[r_ij e^ub_ik] for all variants i (see bridge_ldsc).
## With J_i = C0R + MF diag(VL_i) P^T (C0R = (D - G D) R^{-1}, P = R^{-1} M F) and
## Cov(e^ub_ik, Zhat_im) = s^ub_ik W^k_im, W^k_im = (s^b_im Rfp[k, m] - s^ub_im Rff[k, m])/tau_im,
##   sum_m J_i[j, m] W^k_im = (W^k C0R^T)_ij + sum_f VL_if MF[j, f] (W^k P)_if.
stein_leak_fun <- function(fit){
  nT <- ncol(fit$est)
  R <- fit$R
  Rff <- R[1:nT, 1:nT]; Rfp <- R[1:nT, nT + (1:nT)]
  Rinv <- solve(fit$R_Zhat)
  a_b <- fit$se_b/fit$tau; a_ub <- fit$se_ub/fit$tau
  pieces <- lapply(fit$posts, function(po){
    if(identical(po$type, "mash") || identical(po$type, "ldmix")) return(po) # mixture posteriors from bridge_mash
    MF <- po$M %*% po$F_sig
    D <- diag(po$s2_theta, nrow = nT)
    list(MF = MF, P = Rinv %*% MF, C0R = (D - po$G %*% D) %*% Rinv, VL = po$L_var)
  })
  pre <- -(1 - fit$alpha_star)*fit$tau
  function(j, k){
    W <- sweep(a_b, 2, Rfp[k, ], "*") - sweep(a_ub, 2, Rff[k, ], "*")
    S <- numeric(nrow(W))
    for(g in seq_along(pieces)){
      ix <- fit$groups[[g]]; pc <- pieces[[g]]
      Wg <- W[ix, , drop = FALSE]
      if(identical(pc$type, "ldmix")){
        S[ix] <- ldmix_cov_q(pc, Wg %*% Rinv, j)
        next
      }
      if(identical(pc$type, "mash")){
        ## J_i = Cov(b_i | Zhat_i) R^{-1}; with Q = W R^{-1}, (Cov_i q_i)_j =
        ## sum_c w_ic [(C_c q_i)_j + mu_icj (mu_ic . q_i)] - h_ij (h_i . q_i)
        Q <- Wg %*% Rinv
        s <- -pc$Y_pm[, j]*rowSums(pc$Y_pm*Q)
        for(cc in seq_along(pc$mu)){
          s <- s + pc$w[, cc]*(drop(Q %*% pc$C[[cc]][, j]) + pc$mu[[cc]][, j]*rowSums(pc$mu[[cc]]*Q))
        }
        S[ix] <- s
        next
      }
      s <- drop(Wg %*% pc$C0R[j, ])
      if(ncol(pc$VL) > 0) s <- s + rowSums(pc$VL * sweep(Wg %*% pc$P, 2, pc$MF[j, ], "*"))
      S[ix] <- s
    }
    pre[, j]*fit$se_ub[, k]*S
  }
}
