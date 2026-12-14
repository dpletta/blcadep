#' Fit a Bayesian probit latent class model
#'
#' Conditional on class, latent item responses follow a multivariate normal
#' distribution with unit marginal variances. Zero is the first threshold for
#' each item. Three-category items have a second, shared threshold with a
#' Uniform(0, 10) prior. Class means have independent standard normal priors
#' and class shares have a Dirichlet(1, ..., 1) prior.
#'
#' @param y Data frame or matrix with participants in rows and items in columns.
#'   Supply 0/1, 0/1/2, logical, or ordered factors with two or three levels.
#'   For numeric items a 2 in any row indicates a three-category item. Use
#'   an ordered factor to declare an unobserved top category. NA leaves the
#'   latent response unconstrained under ignorable missingness. Rows missing
#'   all items are dropped, and entirely missing columns give an error.
#' @param k Number of latent classes.
#' @param dependence Specification from [dep_approx()] or [dep_independence()].
#'   The latter provides a matched strict-independence probit baseline,
#'   including the same class-invariant ordinal thresholds.
#' @param chains Number of sequential chains with randomized starting means.
#' @param burn_in Number of warmup iterations discarded per chain.
#' @param iter Number of post-warmup iterations per chain.
#' @param thin Keep every `thin`-th post-warmup iteration.
#' @param seed Optional integer seed for reproducible chains.
#' @return A `blca_fit`. Each element of `chains` contains draws of `shares`
#'   (draw by class), `mu` (draw by class by item), `threshold` (draw by ordinal
#'   item), `correlation` (draw by item pair, in upper-triangle column order),
#'   `membership` (draw by retained participant) and the post-warmup
#'   `correlation_acceptance` rate. `rows` maps participants to original rows.
#'   `prior_df` is the implied inverse-Wishart degrees of freedom (infinite for
#'   strict independence). Draws are aligned by matching response profiles across
#'   chains, then ordered by decreasing posterior mean class share.
#'   `permutations_per_chain` counts distinct label permutations per chain.
#' @seealso [class_probs()], [summary.blca_fit()]
#' @examples
#' set.seed(25)
#' y <- matrix(rbinom(90, 1, 0.5), ncol = 3)
#' fit <- blca(y, k = 2, dependence = dep_approx(0.05),
#'             chains = 2, burn_in = 10, iter = 20, seed = 7)
#' summary(fit)$correlations
#' @export
blca <- function(y, k, dependence = dep_independence(), chains = 4L,
                 burn_in = 500L, iter = 1000L, thin = 1L, seed = NULL) {
  data <- prepare_items(y)
  check_count(k, "k")
  check_count(chains, "chains")
  check_count(burn_in, "burn_in", 0L)
  check_count(iter, "iter")
  check_count(thin, "thin")
  if (k > nrow(data$y)) stop("k exceeds the number of retained rows.", call. = FALSE)
  if (thin > iter) stop("thin must retain at least one draw per chain.", call. = FALSE)
  if (as.double(burn_in) + iter > .Machine$integer.max) stop("Too many iterations.")
  if (is.list(dependence) && identical(dependence$mode, "approximate")) {
    dependence <- dep_approx(dependence$correlation_sd, dependence$structure)
    df <- ncol(data$y) - 2 + 1 / dependence$correlation_sd^2
  } else if (identical(dependence, dep_independence())) {
    df <- Inf
  } else {
    stop("Use dep_independence() or dep_approx() to specify dependence.", call. = FALSE)
  }
  if (!is.null(seed)) {
    check_count(seed, "seed", 0L)
    withr::local_seed(seed)
  }
  draws <- lapply(seq_len(chains), function(i) {
    sample_chain(data$y, data$categories, k, df, burn_in, iter, thin)
  })
  aligned <- align_chains(draws)
  structure(list(chains = aligned$chains, permutations_per_chain = aligned$counts,
                 k = k, categories = data$categories, rows = data$rows,
                 dependence = dependence, prior_df = df,
                 settings = list(chains = chains, burn_in = burn_in, iter = iter,
                                 thin = thin, seed = seed)), class = "blca_fit")
}

#' Posterior class membership probabilities
#'
#' @param fit A fitted [blca()] model.
#' @return A matrix with one row per retained participant, in input order, and
#'   one column per aligned class. Each entry is the fraction of sampled class
#'   memberships assigned to that class. Use `fit$rows` for original positions.
#' @examples
#' set.seed(25)
#' y <- matrix(rbinom(90, 1, 0.5), ncol = 3)
#' fit <- blca(y, k = 2, chains = 2, burn_in = 10, iter = 20, seed = 7)
#' probs <- class_probs(fit)
#' head(probs)
#' table(modal_class = max.col(probs, ties.method = "first"))
#' @export
class_probs <- function(fit) {
  if (!inherits(fit, "blca_fit")) stop("fit must be a blca_fit.", call. = FALSE)
  counts <- matrix(0, length(fit$rows), fit$k,
                   dimnames = list(colnames(fit$chains[[1L]]$membership),
                                   colnames(fit$chains[[1L]]$shares)))
  for (ch in fit$chains) {
    for (h in seq_len(fit$k)) counts[, h] <- counts[, h] + colSums(ch$membership == h)
  }
  counts / sum(vapply(fit$chains, function(ch) nrow(ch$membership), integer(1)))
}

#' @export
print.blca_fit <- function(x, ...) {
  label <- if (x$dependence$mode == "independence") "strict" else "approximate"
  cat(sprintf("Bayesian LCA with %s local independence\n", label),
      sprintf("%d participants, %d items, %d class(es)\n",
              length(x$rows), length(x$categories), x$k),
      sprintf("%d chain(s), %d retained draws per chain\n",
              length(x$chains), nrow(x$chains[[1L]]$shares)), sep = "")
  invisible(x)
}
