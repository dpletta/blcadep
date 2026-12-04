# blcadep

**Bayesian latent class analysis with within-class dependence, for binary and ordinal items, in R.**

> **Status: idea and design only.** There is no working package yet. This repository
> records what the package is for, how the model is meant to work, and how it will be
> validated. The design is in [`docs/design.md`](docs/design.md).

## What it is

Latent class analysis (LCA) assumes that, within a class, the observed items are
independent of each other (local independence). Real item sets often break that
assumption: two items that measure nearly the same thing, or that share a cause outside
the latent classes, stay associated after conditioning on class. When the model is not
allowed to represent that leftover association, it tends to add classes or bend the
class profiles to absorb it.

blcadep will fit Bayesian LCA by Markov chain Monte Carlo (MCMC) with three ways of
handling within-class dependence:

| Mode | What it does | When to use it |
|---|---|---|
| `independence` | Standard Bayesian LCA (local independence). | Baseline; every analysis should fit it. |
| `pairs` | Chosen item pairs keep a within-class association (a pairwise log odds ratio); every other pair stays independent. | You know, or have tested, which pairs are locally dependent. |
| `approximate` | Every pair gets a residual correlation with a small-variance prior centred on zero ("approximate local independence", after Asparouhov and Muthén, 2011). | You want to relax independence everywhere a little, without choosing pairs. |

It will handle binary and ordinal items, treat missing item responses as missing at
random (summed over in the likelihood, never imputed), align class labels across draws
and chains, and report the diagnostics a methods reviewer will ask for: convergence,
posterior predictive checks of every pairwise association, and the widely applicable
information criterion (WAIC).

## Why

- **The gap.** In R, BayesLCA (White and Murphy, 2014) fits Bayesian LCA for binary items
  under local independence. randomLCA (Beath, 2017) relaxes local independence with random
  effects, by maximum likelihood. poLCA (Linzer and Lewis, 2011) fits polytomous LCA by
  maximum likelihood under local independence. We have not found an R package that fits
  Bayesian LCA with explicit within-class dependence and ordinal items; a formal search of
  CRAN, Bioconductor and GitHub is still to do (see the open questions in the design note).
- **Mplus is the usual route** for approximate local independence, and it is commercial and
  closed. An open implementation can be inspected, extended and cited.
- **The pieces exist.** The package generalizes a sampler written for one of our lab's
  cohort analyses (paper in preparation), plus an exploratory sampler for the approximate
  independence model. Both have synthetic-data checks.

## Planned interface (sketch, will change)

```r
library(blcadep)

# y: data frame or integer matrix, items coded 0, 1, ... (ordinal) with NA for missing

# 1. Baseline: local independence
fit0 <- blca(y, k = 4, chains = 4, burn_in = 6000, iter = 24000, thin = 12, seed = 1)

# 2. Chosen dependent pairs, one shared log odds ratio per pair
fit_p <- blca(
  y, k = 4,
  dependence = dep_pairs(list(c("item_a", "item_b"), c("item_c", "item_d")),
                         effect = "shared"),          # or "class_specific"
  priors = blca_priors(pair_sd = 2.5),
  chains = 4, seed = 1
)

# 3. Approximate local independence: small-variance priors on every residual correlation
fit_a <- blca(
  y, k = 4,
  dependence = dep_approx(correlation_sd = 0.05,
                          structure = "shared"),      # or "class_specific"
  chains = 4, seed = 1
)

diagnose(fit_p)          # R-hat, effective sample size, acceptance, label switching
summary(fit_p)           # class shares, item profiles, pair effects with credible intervals
ppc(fit_p)               # posterior predictive checks of margins and all pairwise log odds ratios
waic(fit0, fit_p)        # WAIC with standard errors of differences
class_probs(fit_p)       # posterior class membership probabilities
class_draws(fit_p, 10)   # draws of class membership for downstream models

# Choosing pairs with a rule written down before fitting
select_pairs(y, k = 4, candidates = my_candidate_groups, base = my_priority_pairs)
```

## Validation plan (summary)

1. **Sampler correctness:** prior-only runs reproduce the prior; simulation-based
   calibration (Talts et al., 2018) for small models.
2. **Recovery:** simulations across sample size, number of classes, number of items,
   strength and pattern of dependence, and a misspecified-dependence arm.
3. **Agreement with existing software:** BayesLCA and poLCA under independence; Mplus
   Bayesian mixture estimation for the approximate independence mode, on the same data.
4. **Prior sensitivity:** how much the correlation prior, not the data, decides class
   meaning in the approximate mode.

Details are in [`docs/design.md`](docs/design.md). A methods paper (Journal of
Statistical Software or The R Journal) is the intended output once the package is
validated.

## Contributing

Not open for contributions yet. Issues with design comments are welcome.

## References

- Asparouhov T, Muthén B. Using Bayesian priors for more flexible latent class analysis.
  In: *Proceedings of the Joint Statistical Meeting*, Section on Government Statistics.
  2011:4979–4993.
- Beath KJ. randomLCA: an R package for latent class with random effects analysis.
  *J Stat Softw*. 2017;81(13). doi:10.18637/jss.v081.i13
- Linzer DA, Lewis JB. poLCA: an R package for polytomous variable latent class analysis.
  *J Stat Softw*. 2011;42(10). doi:10.18637/jss.v042.i10
- Talts S, Betancourt M, Simpson D, Vehtari A, Gelman A. Validating Bayesian inference
  algorithms with simulation-based calibration. arXiv:1804.06788. 2018.
  doi:10.48550/arXiv.1804.06788
- White A, Murphy TB. BayesLCA: an R package for Bayesian latent class analysis.
  *J Stat Softw*. 2014;61(13). doi:10.18637/jss.v061.i13
