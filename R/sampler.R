# Adapted from blca/explored/approximate-independence-sampler.R in the
# ENCORE syndemics analysis (David Pletta and the ENCORE Study Team, MIT).

item_bounds <- function(y, threshold) {
  cuts <- c(-Inf, 0, threshold[!is.na(threshold)], Inf)
  lower <- upper <- numeric(length(y))
  seen <- !is.na(y)
  lower[seen] <- cuts[y[seen] + 1L]
  upper[seen] <- cuts[y[seen] + 2L]
  lower[!seen] <- -Inf
  upper[!seen] <- Inf
  list(lower = lower, upper = upper)
}

sample_classes <- function(log_weights) {
  k <- ncol(log_weights)
  if (k == 1L) return(rep.int(1L, nrow(log_weights)))
  weights <- exp(log_weights - do.call(pmax, as.data.frame(log_weights)))
  cutoff <- stats::runif(nrow(weights)) * rowSums(weights)
  cumulative <- weights[, 1L]
  z <- rep.int(1L, nrow(weights))
  for (h in 2:k) {
    z <- z + (cutoff > cumulative)
    cumulative <- cumulative + weights[, h]
  }
  z
}

# Jointly rescale responses, means and ordinal cutpoints. The proposal is
# conjugate on the covariance scale. The MH correction restores the specified
# normal mean priors and uniform cutpoint priors on the correlation scale.
update_correlation <- function(latent, mu, threshold, z, precision, df, threshold_max) {
  p <- ncol(latent)
  scale <- sqrt(diag(precision) / (2 * stats::rgamma(p, shape = df / 2)))
  errors <- sweep(latent - mu[z, , drop = FALSE], 2, scale, "*")
  iw_scale <- diag(p) + crossprod(errors)
  proposal_precision <- stats::rWishart(1L, df + nrow(latent),
                                        chol2inv(chol(iw_scale)))[, , 1L]
  covariance <- chol2inv(chol(proposal_precision))
  new_scale <- sqrt(diag(covariance))
  ratio <- scale / new_scale
  new_mu <- sweep(mu, 2, ratio, "*")
  new_threshold <- threshold * ratio
  ordinal <- !is.na(threshold)
  # Jacobians: one factor per class mean and one per free threshold.
  log_ratio <- 0.5 * sum(mu^2 - new_mu^2) +
    nrow(mu) * sum(log(ratio)) + sum(log(ratio[ordinal]))
  if (any(new_threshold[ordinal] >= threshold_max) || log(stats::runif(1)) >= log_ratio) {
    return(NULL)
  }
  list(correlation = stats::cov2cor(covariance), mu = new_mu, threshold = new_threshold,
       latent = sweep(latent, 2, ratio, "*"))
}

sample_chain <- function(y, categories, k, df, burn_in, iter, thin) {
  n <- nrow(y)
  p <- ncol(y)
  items <- colnames(y)
  ordinal <- which(categories == 3L)
  pairs <- which(upper.tri(diag(p)), arr.ind = TRUE)
  upper <- upper.tri(diag(p))
  threshold_max <- 10
  init <- initial_partition(y, categories, k)
  mu <- init$mu + matrix(stats::rnorm(k * p, sd = 0.1), k, p)
  threshold <- init$threshold
  z <- sample_classes(init$log_weights)
  shares <- (tabulate(z, k) + 1) / (n + k)
  correlation <- diag(p)
  latent <- mu[z, , drop = FALSE]
  kept <- iter %/% thin
  classes <- paste0("class", seq_len(k))
  draws <- list(
    shares = matrix(NA_real_, kept, k, dimnames = list(NULL, classes)),
    mu = array(NA_real_, c(kept, k, p), dimnames = list(NULL, classes, items)),
    threshold = matrix(NA_real_, kept, length(ordinal), dimnames = list(NULL, items[ordinal])),
    correlation = matrix(0, kept, nrow(pairs),
                         dimnames = list(NULL, paste(items[pairs[, 1]], items[pairs[, 2]], sep = " / "))),
    membership = matrix(NA_integer_, kept, n, dimnames = list(NULL, rownames(y)))
  )
  accepted <- 0L
  for (i in seq_len(burn_in + iter)) {
    precision <- chol2inv(chol(correlation))
    errors <- latent - mu[z, , drop = FALSE]
    for (j in seq_len(p)) {
      qjj <- precision[j, j]
      center <- mu[z, j] + errors[, j] - drop(errors %*% precision[, j]) / qjj
      sd <- 1 / sqrt(qjj)
      b <- item_bounds(y[, j], threshold[j])
      latent[, j] <- truncnorm::rtruncnorm(n, b$lower, b$upper, center, sd)
      errors[, j] <- latent[, j] - mu[z, j]
    }
    # Conditional on the augmented responses the bounded uniform prior is
    # uniform between the largest middle response and the smallest top response.
    for (j in ordinal) {
      lower <- max(c(0, latent[which(y[, j] == 1L), j]))
      upper_bound <- min(c(threshold_max, latent[which(y[, j] == 2L), j]))
      threshold[j] <- stats::runif(1, lower, upper_bound)
    }
    projected <- precision %*% t(mu)
    log_weights <- sweep(latent %*% projected, 2,
                         log(shares) - 0.5 * colSums(t(mu) * projected), "+")
    z <- sample_classes(log_weights)
    counts <- tabulate(z, k)
    g <- stats::rgamma(k, shape = 1 + counts)
    shares <- g / sum(g)
    for (h in seq_len(k)) {
      total <- colSums(latent[z == h, , drop = FALSE])
      U <- chol(counts[h] * precision + diag(p))
      center <- backsolve(U, forwardsolve(t(U), precision %*% total))
      mu[h, ] <- center + backsolve(U, stats::rnorm(p))
    }
    if (is.finite(df)) {
      step <- update_correlation(latent, mu, threshold, z, precision, df, threshold_max)
      if (!is.null(step)) {
        correlation <- step$correlation
        latent <- step$latent
        mu <- step$mu
        threshold <- step$threshold
        if (i > burn_in) accepted <- accepted + 1L
      }
    }
    if (i > burn_in && (i - burn_in) %% thin == 0L) {
      s <- (i - burn_in) %/% thin
      draws$shares[s, ] <- shares
      draws$mu[s, , ] <- mu
      draws$threshold[s, ] <- threshold[ordinal]
      draws$correlation[s, ] <- correlation[upper]
      draws$membership[s, ] <- z
    }
  }
  draws$correlation_acceptance <- if (is.finite(df)) accepted / iter else NA_real_
  draws
}
