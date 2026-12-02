# BRIDGE

Empirical Bayes debiasing of biased (for example, population) GWAS estimates using unbiased
(for example, family-based) estimates of the same effects. The bias is modeled with
[GFA](https://github.com/jean997/GFA).

```r
# remotes::install_github("jean997/GFA@singletrait")  # needs kmax = 0 support
library(BRIDGE)
fit <- bridge(beta_hat_ub, se_ub, beta_hat_b, se_b,
              R = R,                    # 2T x 2T noise correlation of cbind(beta_hat_ub, beta_hat_b); estimated if NULL
              fit_index = pruned,       # LD-pruned variants used to fit the GFA factors
              ld_scores = l2)           # LD scores, for LD-bin refits and SURE groups
fit$est; fit$se; fit$p; fit$p_exact

ld <- bridge_ldsc(fit, ld_scores = l2, ld_size = M)   # Stein-corrected cross-LDSC by default
ld$h2; ld$rg
```

Options of `bridge()`: `whiten`, `ld_bin_refit` (with `n_ld_bins` or `ld_bins`), `freeze_F`,
`reest_posthoc_priors`, `sure`, `exact_pval`. See `?bridge` and `?bridge_ldsc`.
