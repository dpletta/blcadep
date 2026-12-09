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

# Draw the free cutpoint of a three-category item with that item's latent
# responses integrated out. Given everything else a latent response is
# N(center, sd^2), so a middle response has probability
# pnorm((tau - center) / sd) - pnorm(-center / sd) and a top response has
# probability pnorm((center - tau) / sd). `middle` and `top` hold the centers
# of the participants observed in those categories. The product is log-concave
# in tau, so every slice is one interval and stepping out always covers it.
draw_threshold <- function(threshold, middle, top, sd, threshold_max) {
  if (length(middle) + length(top) == 0L) {
    return(stats::runif(1, 0, threshold_max))
  }
  # A middle probability is a difference of two normal probabilities. When the
  # fixed limit is positive both limits are reflected about zero, so that two
  # probabilities close to one are never subtracted.
  lower <- -middle / sd
  side <- 1 - 2 * (lower > 0)
  fixed <- stats::pnorm(side * lower)
  log_density <- function(tau) {
    moving <- stats::pnorm(side * (lower + tau / sd))
    sum(log(side * (moving - fixed))) +
      sum(stats::pnorm((top - tau) / sd, log.p = TRUE))
  }
  level <- log_density(threshold) - stats::rexp(1)
  # A density that rounds to zero at the current cutpoint leaves the slice
  # without a level, and a draw from it would not follow the target.
  if (!is.finite(level)) {
    stop(
      "The ordinal cutpoint density is numerically zero at the current cutpoint.",
      call. = FALSE
    )
  }
  width <- 4 * sd / sqrt(length(middle) + length(top))
  left <- threshold - width * stats::runif(1)
  right <- left + width
  step <- width
  while (left > 0 && log_density(left) > level) {
    left <- left - step
    step <- 2 * step
  }
  step <- width
  while (right < threshold_max && log_density(right) > level) {
    right <- right + step
    step <- 2 * step
  }
  left <- max(left, 0)
  right <- min(right, threshold_max)
  for (attempt in seq_len(1000L)) {
    proposal <- stats::runif(1, left, right)
    if (log_density(proposal) > level) {
      return(proposal)
    }
    if (proposal < threshold) left <- proposal else right <- proposal
  }
  stop(
    "The ordinal cutpoint update found no draw inside its slice.",
    call. = FALSE
  )
}

sample_classes <- function(log_weights) {
  k <- ncol(log_weights)
  if (k == 1L) {
    return(rep.int(1L, nrow(log_weights)))
  }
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
update_correlation <- function(
  latent,
  mu,
  threshold,
  z,
  precision,
  df,
  threshold_max
) {
  p <- ncol(latent)
  scale <- sqrt(diag(precision) / (2 * stats::rgamma(p, shape = df / 2)))
  errors <- sweep(latent - mu[z, , drop = FALSE], 2, scale, "*")
  iw_scale <- diag(p) + crossprod(errors)
  proposal_precision <- stats::rWishart(
    1L,
    df + nrow(latent),
    chol2inv(chol(iw_scale))
  )[,, 1L]
  covariance <- chol2inv(chol(proposal_precision))
  new_scale <- sqrt(diag(covariance))
  ratio <- scale / new_scale
  new_mu <- sweep(mu, 2, ratio, "*")
  new_threshold <- threshold * ratio
  ordinal <- !is.na(threshold)
  # Jacobians: one factor per class mean and one per free threshold.
  log_ratio <- 0.5 *
    sum(mu^2 - new_mu^2) +
    nrow(mu) * sum(log(ratio)) +
    sum(log(ratio[ordinal]))
  if (
    any(new_threshold[ordinal] >= threshold_max) ||
      log(stats::runif(1)) >= log_ratio
  ) {
    return(NULL)
  }
  list(
    correlation = stats::cov2cor(covariance),
    mu = new_mu,
    threshold = new_threshold,
    latent = sweep(latent, 2, ratio, "*")
  )
}

sample_chain <- function(y, categories, k, df, burn_in, iter, thin) {
  n <- nrow(y)
  p <- ncol(y)
  items <- colnames(y)
  ordinal <- which(categories == 3L)
  middle <- lapply(seq_len(p), function(j) which(y[, j] == 1L))
  top <- lapply(seq_len(p), function(j) which(y[, j] == 2L))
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
    threshold = matrix(
      NA_real_,
      kept,
      length(ordinal),
      dimnames = list(NULL, items[ordinal])
    ),
    correlation = matrix(
      0,
      kept,
      nrow(pairs),
      dimnames = list(
        NULL,
        paste(items[pairs[, 1]], items[pairs[, 2]], sep = " / ")
      )
    ),
    membership = matrix(
      NA_integer_,
      kept,
      n,
      dimnames = list(NULL, rownames(y))
    )
  )
  accepted <- 0L
  for (i in seq_len(burn_in + iter)) {
    precision <- chol2inv(chol(correlation))
    errors <- latent - mu[z, , drop = FALSE]
    for (j in seq_len(p)) {
      qjj <- precision[j, j]
      center <- mu[z, j] + errors[, j] - drop(errors %*% precision[, j]) / qjj
      sd <- 1 / sqrt(qjj)
      # The cutpoint and the item's latent responses are drawn as one block:
      # the cutpoint first, with those responses integrated out. Given the
      # responses the cutpoint could move only between the largest middle and
      # the smallest top response, a gap that shrinks like 1/n.
      if (categories[j] == 3L) {
        threshold[j] <- draw_threshold(
          threshold[j],
          center[middle[[j]]],
          center[top[[j]]],
          sd,
          threshold_max
        )
      }
      b <- item_bounds(y[, j], threshold[j])
      latent[, j] <- truncnorm::rtruncnorm(n, b$lower, b$upper, center, sd)
      errors[, j] <- latent[, j] - mu[z, j]
    }
    projected <- precision %*% t(mu)
    log_weights <- sweep(
      latent %*% projected,
      2,
      log(shares) - 0.5 * colSums(t(mu) * projected),
      "+"
    )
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
      step <- update_correlation(
        latent,
        mu,
        threshold,
        z,
        precision,
        df,
        threshold_max
      )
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
  draws$correlation_acceptance <- if (is.finite(df)) {
    accepted / iter
  } else {
    NA_real_
  }
  draws
}
