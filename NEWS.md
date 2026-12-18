# blcadep 0.0.0.9000

* `blca()` fits a Bayesian probit latent class model to binary and three-category ordinal
  items by Markov chain Monte Carlo (MCMC), with missing responses treated as ignorable.
* `dep_independence()` fixes every residual correlation at zero; `dep_approx()` estimates
  one residual correlation matrix, shared across classes, under a prior with a chosen
  marginal standard deviation for each correlation.
* Draws are aligned across chains by matching response profiles, and classes are ordered
  by decreasing posterior mean share. `summary()` reports posterior means, 95% credible
  intervals, rank-normalized split R-hat, and bulk and tail effective sample sizes;
  `class_probs()` returns posterior class membership probabilities.
* The second cutpoint of a three-category item is drawn by slice sampling with the item's
  latent responses integrated out, rather than given them; in the parameter recovery
  simulations, the share of `dep_independence()` fits meeting the convergence criteria
  (R-hat <= 1.05 and bulk effective sample size >= 200 for every sampled quantity) rose
  from 0.000 to 0.997 (2,600 fits in each run).
* Added a getting-started vignette, examples for `class_probs()` and `summary()`, and an
  R CMD check workflow on GitHub Actions.
