# blcadep

**Bayesian latent class analysis with within-class dependence, for binary and ordinal items, in R.**

**Development version.** `blca()` fits the shared-correlation probit model explored in
the ENCORE syndemics analysis and a matched strict-independence baseline. It accepts
binary and three-category ordinal items with missing responses. The final ENCORE
analysis used a selected-pair log-linear model. That model is on the package roadmap.

## Fit the same items under both assumptions

From the repository root, install the dependencies and the package.

```sh
Rscript -e 'install.packages(c("clue", "posterior", "truncnorm", "withr"), repos = "https://cloud.r-project.org")'
R CMD INSTALL .
```

```r
library(blcadep)

# Synthetic participants in two classes. The first two items share residual variation.
set.seed(204)
n <- 300
z <- sample.int(2, n, replace = TRUE, prob = c(0.65, 0.35))
mu <- rbind(c(-1, -1, -1,  1, -0.8), c(1, 1, 1, -1, 0.8))
R <- diag(5)
R[1, 2] <- R[2, 1] <- 0.4
latent <- mu[z, ] + matrix(rnorm(n * 5), n) %*% chol(R)
y <- 1L * (latent > 0)
y[, 5] <- y[, 5] + (latent[, 5] > 0.8)
y[1:10, 3] <- NA_integer_
colnames(y) <- paste0("item", 1:5)

strict <- blca(y, k = 2, seed = 8)
approx <- blca(y, k = 2, dependence = dep_approx(correlation_sd = 0.10), seed = 8)

summary(strict)$shares
s <- summary(approx)
s$shares
s$profiles                        # P(response >= category | class)
subset(s$correlations, item1 == "item1" & item2 == "item2")
head(class_probs(approx))          # aligned membership draws averaged per participant
```

`correlation_sd` sets the marginal prior SD for each correlation between latent
item responses within a class. A smaller value pulls correlations closer to zero.
Both fits have identical priors on class shares, latent means, and ordinal thresholds.
For a sensitivity check, repeat the approximate fit at SDs such as 0.02 and 0.05
and compare profiles and shares alongside R-hat and effective sample sizes. Each
fit orders its aligned classes by average share, so use profiles to match classes
across fits if the share ordering changes.

`NA` leaves a latent response unconstrained. Rows missing every item are dropped,
with original row positions in `fit$rows`. Numeric items use codes 0/1 or 0/1/2.
An ordered factor with three declared levels preserves an unobserved top category.

## Development checks

From the repository root, `testthat::test_local()` runs the unit tests, including
an analytic one-class posterior check, a prior-only check of the correlation
sampler, and checks that the ordinal cutpoint update draws from its target, uses
the conditional mean and variance of an item that is correlated with another, and
mixes when the correlation matrix is fixed. After installation,
`Rscript --vanilla tools/check-recovery.R` fits a two-class synthetic example with
a known residual correlation, an ordinal item, and missing responses.
Prior reproduction, simulation-based calibration, parameter recovery, prior
sensitivity, and agreement with BayesLCA and poLCA are reported, with Monte Carlo
standard errors, in the [validation results](docs/validation-results.md); the
validation plan is in the [design note](docs/design.md). The
[getting-started vignette](vignettes/blcadep.Rmd) works through a simulated example.

## What it is

Latent class analysis (LCA) assumes that, within a class, the observed items are
independent of each other (local independence). Real item sets often break that
assumption: two items that measure nearly the same thing, or that share a cause outside
the latent classes, stay associated after conditioning on class. When the model is not
allowed to represent that leftover association, it tends to add classes or bend the
class profiles to absorb it.

The design covers three ways of handling within-class dependence by Markov chain
Monte Carlo (MCMC).

| Mode | What it does | When to use it |
|---|---|---|
| `independence` | Strict local independence, currently using the matched probit model. | Baseline for the correlation sensitivity check. |
| `pairs` (planned) | Chosen pairs have direct log-linear interaction terms. | You know, or have tested, which pairs are locally dependent. |
| `approximate` | Every pair gets a residual correlation with a small-variance prior centred on zero ("approximate local independence", after Asparouhov and Muthén, 2011). | You want to relax independence everywhere a little, without choosing pairs. |

Posterior predictive checks of pairwise associations and the widely applicable
information criterion (WAIC) are planned additions.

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

## Full interface proposed in the design note

The sketch below includes planned functions and arguments. The example above
uses the current exported interface.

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

- Asparouhov T, Muthén B. [Using Bayesian priors for more flexible latent class analysis](https://www.statmodel.com/download/BayesLCA%20-%20official%20version.pdf).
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
