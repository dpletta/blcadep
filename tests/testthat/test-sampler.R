test_that("strict binary model agrees with its analytic one-class posterior", {
  # With a standard normal mean prior, Phi(mu) is uniform. The nine observed
  # positives and three negatives thus give Beta(10, 4), even with missing items.
  y <- cbind(a = c(rep(1, 9), rep(0, 3), NA, NA), b = rep(0:1, 7))
  fit <- blca(y, 1, burn_in = 200, iter = 1800, chains = 2, seed = 91)
  prob <- unlist(lapply(fit$chains, function(ch) pnorm(ch$mu[, 1, "a"])))
  expect_lt(abs(mean(prob) - 10 / 14), 0.025)
  expect_lt(abs(sd(prob) - sqrt(40 / (14^2 * 15))), 0.015)
  expect_true(all(summary(fit)$correlations$mean == 0))
  expect_true(all(class_probs(fit) == 1))
})

test_that("the expanded sampler reproduces the residual prior with no observed items", {
  # Exercise the transition kernel directly because the interface drops empty rows.
  withr::local_seed(351)
  p <- 3
  y <- matrix(NA_integer_, 3, p, dimnames = list(NULL, letters[1:p]))
  target <- 0.25
  ch <- sample_chain(y, c(2L, 2L, 3L), 1, p - 2 + target^-2, 200, 2800, 1)
  expect_lt(max(abs(colMeans(ch$correlation))), 0.045)
  expect_lt(max(abs(apply(ch$correlation, 2, sd) - target)), 0.035)
  expect_lt(abs(mean(pnorm(ch$mu)) - 0.5), 0.04)
  expect_lt(abs(mean(ch$threshold) - 5), 0.5)
})

test_that("mixed fits keep positive definite correlations and valid ordinal probabilities", {
  y <- data.frame(a = rep(c(NA, 0, 1, 1), 5), b = rep(0:1, 10),
                  c = ordered(rep(c(0, 1, NA, 2), 5), levels = 0:2))
  fit <- blca(y, 2, dep_approx(0.1), burn_in = 15, iter = 25,
              thin = 2, chains = 1, seed = 18)
  ch <- fit$chains[[1]]
  expect_equal(fit$prior_df, 101)
  expect_equal(dim(ch$mu), c(12, 2, 3))
  expect_equal(rowSums(ch$shares), rep(1, 12))
  expect_true(all(ch$threshold > 0 & ch$threshold < 10))
  for (s in seq_len(nrow(ch$correlation))) {
    R <- diag(3)
    R[upper.tri(R)] <- ch$correlation[s, ]
    R[lower.tri(R)] <- t(R)[lower.tri(R)]
    expect_true(all(eigen(R, symmetric = TRUE, only.values = TRUE)$values > 0))
  }
  s <- summary(fit)
  expect_equal(s$profiles$at_least, c(rep(1L, 6), 2L, 2L))
  expect_true(all(tail(s$profiles$mean, 2) <= s$profiles$mean[5:6]))
  expect_equal(unname(rowSums(class_probs(fit))), rep(1, nrow(y)))
  expect_identical(fit, blca(y, 2, dep_approx(0.1), burn_in = 15, iter = 25,
                             thin = 2, chains = 1, seed = 18))
})

test_that("matching switches shares, means and membership labels together", {
  ch <- list(shares = rbind(c(.7, .3), c(.3, .7)), mu = array(0, c(2, 2, 3)),
             membership = rbind(c(1L, 1L, 2L), c(2L, 2L, 1L)))
  ch$mu[1, , ] <- matrix(c(1, -1), 2, 3)
  ch$mu[2, , ] <- ch$mu[1, 2:1, ]
  result <- align_chains(list(ch))
  expect_equal(result$counts, 2L)
  x <- result$chains[[1]]
  expect_equal(x$shares[, 1], c(.7, .7))
  expect_identical(x$mu[1, , ], x$mu[2, , ])
  expect_identical(x$membership[1, ], x$membership[2, ])
})
