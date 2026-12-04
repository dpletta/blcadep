# Short multi-start categorical independence EM fits give each chain an
# observed-data starting partition, including participants missing some items.
# Half a count per cell keeps starts finite for empty classes or categories.
initial_partition <- function(y, categories, k) {
  n <- nrow(y)
  p <- ncol(y)
  indicators <- lapply(seq_len(p), function(j) {
    result <- outer(y[, j], seq_len(categories[j]) - 1L, "==")
    result[is.na(result)] <- FALSE
    result
  })
  best <- -Inf
  for (start in seq_len(if (k == 1L) 1L else 3L)) {
    weights <- matrix(stats::rexp(n * k), n, k)
    weights <- weights / rowSums(weights)
    previous <- -Inf
    for (iteration in seq_len(200L)) {
      shares <- colSums(weights) + 0.5
      logp <- matrix(log(shares / sum(shares)), n, k, byrow = TRUE)
      probs <- vector("list", p)
      for (j in seq_len(p)) {
        counts <- crossprod(weights, indicators[[j]]) + 0.5
        probs[[j]] <- counts / rowSums(counts)
        logp <- logp + tcrossprod(indicators[[j]], log(probs[[j]]))
      }
      shift <- do.call(pmax, as.data.frame(logp))
      unscaled <- exp(logp - shift)
      normalizer <- rowSums(unscaled)
      likelihood <- sum(shift + log(normalizer))
      weights <- unscaled / normalizer
      if (abs(likelihood - previous) < 1e-5) break
      previous <- likelihood
    }
    if (likelihood > best) {
      best <- likelihood
      mu <- matrix(0, k, p)
      threshold <- rep(NA_real_, p)
      for (j in seq_len(p)) {
        mu[, j] <- stats::qnorm(probs[[j]][, 1L], lower.tail = FALSE)
        if (categories[j] == 3L) {
          gap <- mu[, j] - stats::qnorm(probs[[j]][, 3L])
          threshold[j] <- max(0.1, min(9, stats::weighted.mean(gap, shares)))
        }
      }
      init <- list(mu = mu, threshold = threshold, log_weights = logp)
    }
  }
  init
}
