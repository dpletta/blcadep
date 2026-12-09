# blcadep design note

Original design, December 3, 2026. The sections below describe the intended package.

The first development version implements the shared residual correlation sampler
for binary and three-category ordinal items. Its strict comparison fixes the
correlation matrix to the identity in the same probit model, retaining the shared
ordinal thresholds. The unrestricted categorical model in §2.1 and the selected-pair
sampler in §2.2 are future work. The current sampler initializes each chain from
a multi-start independence EM fit and draws each free ordinal threshold in one block with
that item's latent responses (§2.3). The [README](../README.md) shows the
working API and synthetic checks.

This note describes the model, the two ways of relaxing local independence, priors,
ordinal items, missing data, label switching, diagnostics, the validation plan and the open
questions. It describes the method only; no study data or results.

## 1. Starting point

Two samplers already exist in a lab analysis repository and are the basis for the package:

- **Pairwise log-linear sampler (used in a completed analysis).** Bayesian latent class
  analysis (LCA) in which chosen item pairs keep a within-class association. Gibbs
  sampling with Metropolis steps; synthetic-data checks of recovery.
- **Approximate local independence sampler (explored, not used).** Probit latent-response
  LCA with small-variance priors on every residual correlation, after Asparouhov and
  Muthén (2011). Gibbs sampling with parameter-expanded data augmentation; checks that it
  reproduces its prior and recovers known classes and correlations in simulation.

The package merges them behind one interface, adds ordinal items where the first sampler
allows only binary ones, and adds the tests, documentation and validation a released
package needs.

## 2. Model

For participant *i* = 1, …, *n* and item *j* = 1, …, *p*, with item *j* taking values
0, …, *C_j* − 1:

- Class membership: *z_i* ~ Categorical(**π**), **π** ~ Dirichlet(*a*, …, *a*), default *a* = 1.
- Items are split into **independent items** and **dependence structures** (blocks of
  linked items in the `pairs` mode, or the full latent-response vector in the
  `approximate` mode). Given class, independent items are independent of each other and
  of the blocks.

### 2.1 Independent items

*y_ij* | *z_i* = *k* ~ Categorical(**θ**_kj), **θ**_kj ~ Dirichlet(*b*, …, *b*), default
*b* = 1 (uniform). Conjugate Gibbs updates. This is the whole model in `independence` mode
and matches standard Bayesian LCA (as in BayesLCA for binary items, extended to
polytomous items).

### 2.2 `pairs` mode: log-linear blocks

The user lists item pairs that may stay associated within class. Pairs that share an item
are joined into a block (connected components of the pair graph). Within a block *b* with
items *y_b*, the class-conditional distribution over the joint cells is log-linear:

    log P(y_b | z = k) = Σ_j α_kj y_j + Σ_(j,l) ∈ pairs(b) γ_jl y_j y_l − log Z_k(α, γ)

- **α_kj**: class-specific main effects. Prior Logistic(0, 1), which makes the item
  probability uniform on (0, 1) when the item has no pair effect.
- **γ_jl**: pair effects, the conditional log odds ratio of items *j* and *l* given class
  and the other items in the block. For a block of exactly two items it is the
  within-class log odds ratio. Prior Normal(0, *s*²), default *s* = 2.5.
- **Class-invariant (`effect = "shared"`, the current sampler)**: one γ per pair across
  classes. **Class-specific (`effect = "class_specific"`, new)**: γ_kjl per class, more
  flexible and harder to identify; it needs its own simulation work before it is offered.
- *Z_k* is computed exactly by enumerating the block's cells. This is the main scaling
  limit: a block of *m* binary items has 2^*m* cells. The package should warn above about
  12 items per block and refuse above a hard cap, and the docs should explain that
  chaining many pairs through shared items builds large blocks.
- With no pairs the model reduces to §2.1.

**Sampling (current sampler).** (1) Draw classes from their exact conditional given the
observed responses, summing over missing ones. (2) Draw independent-item probabilities
from their Dirichlet conditionals. (3) For each block, draw each participant's full block
cell given class and the observed block items (data augmentation over missing block
items), then update α and γ by adaptive one-at-a-time random-walk Metropolis on the
block's class-by-cell counts (several sweeps per iteration, proposal scales tuned during
burn-in toward about 40% acceptance and then frozen). (4) Draw **π** from its Dirichlet
conditional.

### 2.3 `approximate` mode: probit latent responses with small-variance correlation priors

    y*_i | z_i = k ~ N(μ_k, R)        (or R_k, class-specific)
    binary item:   y = 1 if y* > 0
    ordinal item:  y = c if τ_j,c < y* ≤ τ_j,c+1, with τ_j,0 = −∞, τ_j,1 = 0, τ_j,C = ∞

- **μ_kj**: class-specific latent means. Prior N(0, 1), which makes Φ(μ_kj), the
  probability of a response above the first threshold, uniform on (0, 1).
- **Thresholds** τ_j,2, … for ordinal items, shared across classes (class differences
  live in μ). Ordered; prior uniform on a bounded interval in the current sampler.
- **R**: residual correlation matrix. Prior: the correlation matrix implied by
  Σ ~ inverse-Wishart(ν₀, I). Each marginal correlation then has variance 1/(ν₀ − *p* + 2),
  so a target prior standard deviation *s_r* gives ν₀ = *p* − 2 + 1/*s_r*². The user sets
  `correlation_sd`; the package reports the implied ν₀.
- **Shared versus class-specific R.** Asparouhov and Muthén (2011) let the correlation
  matrix vary by class. The lab's exploratory sampler used one matrix shared by the
  classes, which has far fewer parameters. The package should offer both
  (`structure = "shared"` or `"class_specific"`) and say clearly which one Mplus fits when
  the two are compared.
- **Sampling.** Latent responses drawn from truncated normals given class and thresholds
  (Albert and Chib, 1993); classes from their conditional given *y**; μ from its normal
  conditional; R by parameter-expanded data augmentation (Liu and Wu, 1999;
  Talhouk, Doucet and Murphy, 2012): latent responses, means and thresholds are rescaled
  jointly, Σ is drawn from its inverse-Wishart conditional, and a Metropolis-Hastings step
  corrects for the priors on the rescaled means and thresholds.
- **Thresholds.** Given the latent responses, a free threshold is uniform between the
  largest response in the category below it and the smallest in the category above. That
  gap shrinks like 1/*n*, so a draw from it barely moves the threshold, and the item's
  means, which move with the threshold, mix as slowly. The rescaling step for R moves the
  threshold further, but only a little under a tight correlation prior and not at all when
  R is fixed at the identity. The sampler therefore draws each free threshold in one block
  with its item's latent responses, as Cowles (1996) proposed for cumulative-link models:
  the threshold first, with those responses integrated out, then the responses given the
  threshold. With the other items' latent responses held fixed, a response of the item is
  N(*c_i*, σ²), and for a three-category item the density of τ on its prior interval is
  proportional to

      ∏ over middle responses [Φ((τ − c_i)/σ) − Φ(−c_i/σ)] × ∏ over top responses Φ((c_i − τ)/σ).

  This density is log-concave in τ, so a slice sampler (Neal, 2003) draws from it without
  tuning. The same step is used in both dependence settings.
- This is the same idea as small-variance priors in Bayesian structural equation modeling
  (Muthén and Asparouhov, 2012), applied to the residual associations of an LCA.

### 2.4 How the two dependence modes relate

They are different models, not two settings of one. `pairs` uses a logit log-linear
parameterization and frees a few associations fully; `approximate` uses probit
tetrachoric-type residual correlations and frees every association a little. Their
dependence parameters are not on the same scale. To compare them, the package should
report a common quantity: the posterior predictive within-class log odds ratio for each
pair, computed from replicated data.

## 3. Priors (defaults)

| Parameter | Mode | Default prior |
|---|---|---|
| Class shares **π** | all | Dirichlet(1, …, 1) |
| Independent item probabilities **θ**_kj | all | Dirichlet(1, …, 1) |
| Block main effects α_kj | `pairs` | Logistic(0, 1) |
| Pair effects γ_jl | `pairs` | Normal(0, 2.5²) |
| Latent means μ_kj | `approximate` | Normal(0, 1) |
| Ordinal thresholds | `approximate` | Uniform on a bounded interval, ordered |
| Residual correlations | `approximate` | Inverse-Wishart-implied, SD set by `correlation_sd` |

Every default is overridable through `blca_priors()`. The docs should explain what each
default implies on the probability scale.

## 4. Ordinal items

- **Independent ordinal items:** already supported (Dirichlet over categories; no order
  constraint is imposed, so an ordinal item is treated as nominal here). An option to
  impose order (cumulative logit with class-specific location and shared thresholds) is a
  candidate addition.
- **`approximate` mode:** supported through thresholds (§2.3). The exploratory sampler
  handles up to three categories; the package generalizes to *C_j* categories.
- **`pairs` mode:** the current sampler requires binary items in blocks. Options for
  ordinal items in blocks, to choose between in simulation:
  1. Linear-by-linear association: one γ per pair on the integer scores (parsimonious,
     assumes a monotone association).
  2. Category-by-category interactions: (*C_j* − 1)(*C_l* − 1) parameters per pair
     (flexible, more parameters).
  3. Dichotomize for the dependence term only (keeps the item's full distribution in the
     main effects).
  The cell enumeration grows with ∏ *C_j*, which tightens the block-size cap.

## 5. Missing data

Item responses are assumed missing at random. Nothing is imputed for class estimation:

- independent items with a missing response contribute nothing to the likelihood;
- in a block, the likelihood sums over every cell compatible with the observed block
  items (the sampler augments the missing block items each iteration);
- in the `approximate` mode, a missing response leaves *y** unconstrained.

Participants with every item missing are dropped with a message. The docs should say
plainly that missingness that depends on class or on the unobserved response is not
handled.

## 6. Starting values and label switching

- **Starts:** each chain starts from a maximum-likelihood local-independence solution
  (multiple random starts, as in poLCA; Linzer and Lewis, 2011), jittered per chain. Open
  question: depend on poLCA or write a small internal EM.
- **Label switching:** classes are aligned across draws and chains by matching each draw's
  class profiles to a reference with the Hungarian algorithm (Kuhn, 1955), updating the
  reference until assignments are stable. The package reports the number of distinct
  permutations within each chain; more than one means the chain switched labels and the
  fit should be treated with care. Stephens (2000) relabelling is a possible alternative;
  Celeux, Hurn and Robert (2000) describe why switching matters for inference.
- **Class order:** after alignment, classes are ordered by a user-supplied function of
  the profiles (default: by class share, largest first), so labels are stable across runs
  and across *K*.

## 7. Diagnostics and output

- **Convergence:** rank-normalized split R-hat and bulk and tail effective sample size
  (Vehtari et al., 2021) for every class share, response probability and dependence
  parameter; Metropolis acceptance rates; within-chain label switches. A
  `diagnose()` verdict against user thresholds (defaults R-hat ≤ 1.01, ESS ≥ 400).
- **Fit:** WAIC (Watanabe, 2010) from the exact observed-data likelihood, with standard
  errors of differences between models; posterior predictive checks of every item margin
  and every pairwise log odds ratio, with posterior predictive p-values and a
  standardized discrepancy (replicated data keep the observed missingness pattern). The
  pairwise checks are the main tool for finding residual dependence (in the spirit of
  Garrett and Zeger, 2000).
- **Classification:** Rao-Blackwellized posterior class probabilities, relative entropy,
  average posterior probabilities by modal class, and saved draws of class membership for
  downstream models that need to carry classification uncertainty.
- **Influence (optional):** importance-sampling leave-group-out checks for a grouping
  variable (for example, site).

## 8. Choosing pairs

`select_pairs()` will implement a nested search whose rule is fixed before fitting: start
from a priority set, add candidate groups in order of their largest posterior predictive
discrepancy under the base model, and keep the lowest-WAIC candidate among those that
converge and keep every class above a minimum share. The function records the rule and
every candidate fitted. Documentation must warn that data-driven pair selection inflates
apparent fit and that the rule should be written down before the search.

## 9. Validation plan

1. **Unit tests:** likelihood pieces against brute-force enumeration on tiny problems;
   the block normalizer; missing-data summation; label alignment on permuted inputs.
2. **Sampler correctness:** prior-only runs (no data) reproduce every prior, including the
   implied correlation prior in the `approximate` mode; simulation-based calibration
   (Talts et al., 2018) on small models for both dependence modes.
3. **Recovery simulations:** grid over sample size (about 300 to 5,000), *K* (2 to 5),
   number of items (10 to 40), share of ordinal items, number and strength of dependent
   pairs, and missingness rate. Arms where the fitted dependence matches the truth, where
   it is omitted (independence fitted to dependent data), and where it is over-specified.
   Measures: bias and coverage of class shares, profiles and pair effects; correct *K*
   recovery by WAIC; classification accuracy.
4. **Agreement with existing software on the same data:**
   - `independence`: BayesLCA (binary) and poLCA maximum likelihood.
   - `approximate`: Mplus Bayesian mixture estimation with the same correlation prior,
     with the shared-versus-class-specific correlation structure matched.
   - `pairs`: a direct-effects LCA by maximum likelihood (local dependence models in the
     sense of Hagenaars, 1988) where one is available, or a general-purpose MCMC
     implementation (for example, Stan with classes marginalized) on small problems.
5. **Prior sensitivity in the `approximate` mode:** Lee, Jung and Park (2020) found that
   the prior variance on residual correlations changes both the power to detect dependence
   and model fit. A planned check: across correlation prior SDs and sample sizes, measure
   how much the class structure itself moves (class shares, profiles, whether a class
   collapses). The hypothesis to test is that, with many items, a wider correlation prior
   lets the residual correlations absorb structure that belongs to the classes. The docs
   should show users how to run this check on their own data.
6. **Performance:** time per iteration against *n*, *p*, *K* and block size; decide on
   C++ (Rcpp) for the inner loops from this.

## 10. Open questions

1. **Prior art.** Do a formal search (CRAN, Bioconductor, GitHub, Stan and NIMBLE
   examples) for Bayesian LCA with within-class dependence before claiming a gap in the
   paper.
2. **Name.** Confirm `blcadep` is free on CRAN (`available::available("blcadep")`).
3. **Default for `approximate`:** shared or class-specific correlation matrix.
4. **Class-specific pair effects:** offer now or after simulation shows they are
   identifiable.
5. **Ordinal items in blocks:** which of the three options in §4.
6. **Covariates:** class membership regressed on covariates inside the sampler (one-step)
   is out of scope for the first release; class draws support the three-step route.
7. **Dependencies:** poLCA for starts, clue for the Hungarian algorithm, posterior or coda
   for diagnostics; or internal versions to keep the dependency list short.
8. **Speed:** pure R first, then Rcpp for the class and block updates if profiling says so.
9. **Licence:** the repository uses MIT. Check that every dependency's licence allows it.
10. **Paper:** Journal of Statistical Software versus The R Journal; timing after the
    analysis paper that first used the sampler is published, so it can be cited.

## References

- Albert JH, Chib S. Bayesian analysis of binary and polychotomous response data.
  *J Am Stat Assoc*. 1993;88(422):669–679. doi:10.1080/01621459.1993.10476321
- Asparouhov T, Muthén B. Using Bayesian priors for more flexible latent class analysis.
  In: *Proceedings of the Joint Statistical Meeting*, Section on Government Statistics.
  2011:4979–4993.
- Celeux G, Hurn M, Robert CP. Computational and inferential difficulties with mixture
  posterior distributions. *J Am Stat Assoc*. 2000;95(451):957–970.
  doi:10.1080/01621459.2000.10474285
- Cowles MK. Accelerating Monte Carlo Markov chain convergence for cumulative-link
  generalized linear models. *Stat Comput*. 1996;6(2):101–111. doi:10.1007/BF00162520
- Garrett ES, Zeger SL. Latent class model diagnosis. *Biometrics*. 2000;56(4):1055–1067.
  doi:10.1111/j.0006-341x.2000.01055.x
- Hagenaars JA. Latent structure models with direct effects between indicators: local
  dependence models. *Sociol Methods Res*. 1988;16(3):379–405.
  doi:10.1177/0049124188016003002
- Kuhn HW. The Hungarian method for the assignment problem. *Nav Res Logist Q*.
  1955;2(1–2):83–97. doi:10.1002/nav.3800020109
- Lee J, Jung K, Park J. Detecting conditional dependence using flexible Bayesian latent
  class analysis. *Front Psychol*. 2020. doi:10.3389/fpsyg.2020.01987
- Linzer DA, Lewis JB. poLCA: an R package for polytomous variable latent class analysis.
  *J Stat Softw*. 2011;42(10). doi:10.18637/jss.v042.i10
- Liu JS, Wu YN. Parameter expansion for data augmentation. *J Am Stat Assoc*.
  1999;94(448):1264–1274. doi:10.1080/01621459.1999.10473879
- Muthén B, Asparouhov T. Bayesian structural equation modeling: a more flexible
  representation of substantive theory. *Psychol Methods*. 2012;17(3):313–335.
  doi:10.1037/a0026802
- Neal RM. Slice sampling. *Ann Stat*. 2003;31(3):705–767. doi:10.1214/aos/1056562461
- Stephens M. Dealing with label switching in mixture models. *J R Stat Soc Series B Stat
  Methodol*. 2000;62(4):795–809. doi:10.1111/1467-9868.00265
- Talhouk A, Doucet A, Murphy K. Efficient Bayesian inference for multivariate probit
  models with sparse inverse correlation matrices. *J Comput Graph Stat*.
  2012;21(3):739–757. doi:10.1080/10618600.2012.679239
- Talts S, Betancourt M, Simpson D, Vehtari A, Gelman A. Validating Bayesian inference
  algorithms with simulation-based calibration. arXiv:1804.06788. 2018.
  doi:10.48550/arXiv.1804.06788
- Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner PC. Rank-normalization, folding,
  and localization: an improved R-hat for assessing convergence of MCMC. *Bayesian Anal*.
  2021;16(2):667–718. doi:10.1214/20-BA1221
- Watanabe S. Asymptotic equivalence of Bayes cross validation and widely applicable
  information criterion in singular learning theory. *J Mach Learn Res*.
  2010;11:3571–3594.
- White A, Murphy TB. BayesLCA: an R package for Bayesian latent class analysis.
  *J Stat Softw*. 2014;61(13). doi:10.18637/jss.v061.i13
