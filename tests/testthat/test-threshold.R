# Mean and standard deviation of the cutpoint density on (0, 10) with the
# latent responses integrated out. A latent response that is N(m, sd^2) given
# everything else falls in the middle category with probability
# pnorm((tau - m) / sd) - pnorm(-m / sd) and in the top category with
# probability pnorm((m - tau) / sd). The density is the product over
# participants. Each middle probability is formed on the log scale from the
# tail in which both of its terms are small, which stays accurate for latent
# means far from the cutpoint.
cutpoint_moments <- function(middle, top, sd) {
  tau <- seq(0.00025, 9.99975, by = 0.0005)
  reflect <- ifelse(middle < 0, -1, 1)
  log_fixed <- pnorm(reflect * -middle / sd, log.p = TRUE)
  log_density <- vapply(
    tau,
    function(t) {
      log_moving <- pnorm(reflect * (t - middle) / sd, log.p = TRUE)
      larger <- pmax(log_fixed, log_moving)
      smaller <- pmin(log_fixed, log_moving)
      sum(larger + log1p(-exp(smaller - larger))) +
        sum(pnorm((top - t) / sd, log.p = TRUE))
    },
    numeric(1)
  )
  weight <- exp(log_density - max(log_density))
  weight <- weight / sum(weight)
  center <- sum(weight * tau)
  c(mean = center, sd = sqrt(sum(weight * (tau - center)^2)))
}

# Exact posterior summaries of (mu, tau) for a one-class three-category item
# with `counts` responses in its categories. The posterior is proportional to
# dnorm(mu) * P(y = 0)^counts[1] * P(y = 1)^counts[2] * P(y = 2)^counts[3] on
# 0 < tau < 10, with P(y = 0) = pnorm(-mu) and P(y = 2) = pnorm(mu - tau).
# Missing responses contribute nothing.
one_class_ordinal_posterior <- function(counts) {
  grid <- expand.grid(
    mu = seq(-5, 5, by = 0.02),
    tau = seq(0.005, 9.995, by = 0.01)
  )
  top <- pnorm(grid$mu - grid$tau)
  weight <- dnorm(grid$mu) *
    pnorm(-grid$mu)^counts[1] *
    (pnorm(grid$mu) - top)^counts[2] *
    top^counts[3]
  weight <- weight / sum(weight)
  mean_tau <- sum(weight * grid$tau)
  mean_mu <- sum(weight * grid$mu)
  sd_tau <- sqrt(sum(weight * (grid$tau - mean_tau)^2))
  sd_mu <- sqrt(sum(weight * (grid$mu - mean_mu)^2))
  list(
    mean_tau = mean_tau,
    sd_tau = sd_tau,
    correlation = sum(weight * (grid$tau - mean_tau) * (grid$mu - mean_mu)) /
      (sd_tau * sd_mu),
    top = sum(weight * top)
  )
}

# Moments of repeated cutpoint draws against `cutpoint_moments()`.
expect_cutpoint_target <- function(middle, top, sd, label) {
  draws <- numeric(20000)
  tau <- 1
  for (s in seq_along(draws)) {
    tau <- draw_threshold(tau, middle, top, sd, 10)
    draws[s] <- tau
  }
  target <- cutpoint_moments(middle, top, sd)
  expect_true(all(draws > 0 & draws < 10), info = label)
  expect_lt(
    abs(mean(draws) - target[["mean"]]),
    0.06 * target[["sd"]],
    label = label
  )
  expect_lt(
    abs(sd(draws) - target[["sd"]]),
    0.06 * target[["sd"]],
    label = label
  )
}

test_that("ordinal cutpoints mix when the correlation matrix is fixed", {
  # A cutpoint drawn given the latent responses is confined between the largest
  # middle and the smallest top latent response, a gap of order 1/n. Its
  # effective sample size then falls as n grows, as in the Stage B run.
  withr::local_seed(417)
  n <- 500
  latent <- rnorm(n, 0.3)
  y <- cbind(
    a = rbinom(n, 1, 0.5),
    b = rbinom(n, 1, 0.4),
    c = (latent > 0) + (latent > 0.9)
  )
  fit <- blca(y, 1, chains = 2, burn_in = 200, iter = 2000, seed = 52)
  cutpoint <- summary(fit)$thresholds
  expect_gt(cutpoint$ess_bulk, 400)
  expect_lt(cutpoint$rhat, 1.05)
})

test_that("the cutpoint draw targets the density with latent responses integrated out", {
  cases <- list(
    both = list(
      middle = c(-0.4, 0.2, 0.9, 1.3, 0.1),
      top = c(1.5, 0.7, 2.2),
      sd = 0.8
    ),
    no_top = list(middle = c(0.5, -0.2, 1.1), top = numeric(0), sd = 1.25),
    no_middle = list(middle = numeric(0), top = c(0.3, 1.0), sd = 0.6),
    # Middle responses with negative latent means take the reflected form of
    # the probability difference.
    negative = list(middle = c(-1.5, -0.6, -2), top = c(-0.3, 0.4), sd = 0.9)
  )
  withr::local_seed(88)
  for (name in names(cases)) {
    case <- cases[[name]]
    expect_cutpoint_target(case$middle, case$top, case$sd, name)
  }
})

test_that("the cutpoint draw is uniform when no response constrains it", {
  withr::local_seed(12)
  draws <- replicate(4000, draw_threshold(3, numeric(0), numeric(0), 1, 10))
  expect_gt(suppressWarnings(ks.test(draws, "punif", 0, 10))$p.value, 0.001)
})

test_that("the cutpoint draw keeps its target for latent means far from the cutpoints", {
  # Three of these probabilities are differences of values that round to 1, or
  # to 0, unless they are evaluated in the tail.
  withr::local_seed(5)
  expect_cutpoint_target(c(-12, 14, 0.2), c(-13, 15), 1, "far")
})

test_that("the cutpoint draw stops when its density is numerically zero at the current cutpoint", {
  # A middle response centered 60 standard deviations below zero has a
  # probability that double precision rounds to zero for every cutpoint.
  expect_error(
    draw_threshold(1, -60, numeric(0), 1, 10),
    "numerically zero"
  )
  # One centered 40 standard deviations above zero rounds to zero at the
  # current cutpoint but not at larger ones. A slice at that level would hold
  # every cutpoint with a nonzero rounded density.
  expect_error(
    draw_threshold(0.5, 40, numeric(0), 1, 10),
    "numerically zero"
  )
})

test_that("a one-class ordinal item reproduces its exact posterior", {
  ordinal <- c(rep(0, 12), rep(1, 9), rep(2, 5), NA, NA)
  y <- data.frame(a = rep(0:1, 14), b = ordered(ordinal, levels = 0:2))
  exact <- one_class_ordinal_posterior(c(12, 9, 5))

  fit <- blca(y, 1, burn_in = 300, iter = 4000, chains = 2, seed = 64)
  tau <- unlist(lapply(fit$chains, function(ch) ch$threshold[, "b"]))
  mu <- unlist(lapply(fit$chains, function(ch) ch$mu[, 1, "b"]))
  expect_lt(abs(mean(tau) - exact$mean_tau), 0.04)
  expect_lt(abs(sd(tau) - exact$sd_tau), 0.04)
  expect_lt(abs(mean(pnorm(mu - tau)) - exact$top), 0.01)
  # A cutpoint drawn after its item's latent responses, and so not as one
  # block with them, leaves the margins nearly right and this correlation
  # near 0.13.
  expect_lt(abs(cor(mu, tau) - exact$correlation), 0.06)
})

test_that("the cutpoint update conditions on a correlated latent response", {
  # Item `a` is never observed, so the posterior of (mu, tau) for item `b` is
  # the one-item posterior of the previous test whatever the residual
  # correlation. The sampler still draws a latent response for `a`, so the
  # cutpoint update for `b` has to use the mean and standard deviation of each
  # latent response given the one for `a`. The interface rejects an unobserved
  # item, so the transition kernel is called directly.
  y <- cbind(a = NA_integer_, b = rep(c(0L, 1L, 2L, NA), c(12, 9, 5, 2)))
  exact <- one_class_ordinal_posterior(c(12, 9, 5))

  withr::local_seed(29)
  # Two items and a prior correlation standard deviation of 0.5 give 4 degrees
  # of freedom.
  chains <- lapply(1:2, function(i) {
    sample_chain(y, c(2L, 3L), 1, 4, 300, 4000, 1)
  })
  tau <- unlist(lapply(chains, function(ch) ch$threshold[, "b"]))
  mu <- unlist(lapply(chains, function(ch) ch$mu[, 1, "b"]))
  expect_lt(abs(mean(tau) - exact$mean_tau), 0.04)
  expect_lt(abs(sd(tau) - exact$sd_tau), 0.04)
  expect_lt(abs(cor(mu, tau) - exact$correlation), 0.06)
})
