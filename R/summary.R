#' Summarize aligned posterior draws
#'
#' @param object A fit from [blca()].
#' @param ... Reserved for S3 compatibility.
#' @return A list of data frames for class shares, cumulative item response
#'   probabilities (at or above the indicated category), shared residual
#'   correlations, and free ordinal thresholds. Intervals are equal-tailed
#'   95 percent credible intervals. Rank-normalized split R-hat and bulk and
#'   tail ESS use the aligned chains. Diagnostics are NA for fixed quantities,
#'   fewer than two chains, or fewer than four retained iterations per chain.
#' @examples
#' set.seed(25)
#' y <- matrix(rbinom(90, 1, 0.5), ncol = 3)
#' fit <- blca(y, k = 2, chains = 2, burn_in = 10, iter = 20, seed = 7)
#' post <- summary(fit)
#' names(post)
#' post$shares
#' subset(post$profiles, at_least == 1)
#' @export
summary.blca_fit <- function(object, ...) {
  chains <- object$chains
  summarize <- function(extract) {
    draws <- do.call(cbind, lapply(chains, extract))
    interval <- stats::quantile(draws, c(0.025, 0.975), names = FALSE)
    diagnostics <- rep(NA_real_, 3L)
    if (ncol(draws) >= 2 && nrow(draws) >= 4 && diff(range(draws)) > 0) {
      diagnostics <- c(posterior::rhat(draws), posterior::ess_bulk(draws),
                       posterior::ess_tail(draws))
    }
    data.frame(mean = mean(draws), lower = interval[1], upper = interval[2],
               rhat = diagnostics[1], ess_bulk = diagnostics[2], ess_tail = diagnostics[3])
  }
  items <- names(object$categories)
  classes <- seq_len(object$k)
  shares <- do.call(rbind, lapply(classes, function(h) {
    cbind(class = h, summarize(function(x) x$shares[, h]))
  }))
  profiles <- list()
  for (j in seq_along(items)) {
    for (cut in seq_len(object$categories[j] - 1L)) {
      for (h in classes) {
        values <- summarize(function(x) {
          threshold <- if (cut == 1L) 0 else x$threshold[, items[j]]
          stats::pnorm(x$mu[, h, j] - threshold)
        })
        profiles[[length(profiles) + 1L]] <- cbind(item = items[j], at_least = cut,
                                                   class = h, values)
      }
    }
  }
  pairs <- which(upper.tri(diag(length(items))), arr.ind = TRUE)
  correlations <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(j) {
    cbind(item1 = items[pairs[j, 1]], item2 = items[pairs[j, 2]],
          summarize(function(x) x$correlation[, j]))
  }))
  ordinal <- items[object$categories == 3L]
  thresholds <- lapply(ordinal, function(item) {
    cbind(item = item, summarize(function(x) x$threshold[, item]))
  })
  list(shares = shares, profiles = do.call(rbind, profiles), correlations = correlations,
       thresholds = if (length(ordinal)) do.call(rbind, thresholds) else data.frame())
}
