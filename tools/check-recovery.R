# Run against an installed development build: Rscript --vanilla tools/check-recovery.R
library(blcadep)
set.seed(806)
n <- 800
items <- paste0("item", 1:7)
share <- c(0.65, 0.35)
mu <- rbind(c(-1, -0.8, -1.2, 1, -1, 1, -0.6), c(1, 0.8, 1.2, -1, 1, -1, 0.8))
correlation <- diag(length(items))
correlation[1, 2] <- correlation[2, 1] <- 0.5
z <- sample.int(2, n, replace = TRUE, prob = share)
latent <- mu[z, ] + matrix(rnorm(n * length(items)), n) %*% chol(correlation)
y <- (latent > 0) * 1L
y[, 7] <- y[, 7] + (latent[, 7] > 0.85)
y[matrix(runif(length(y)), n) < 0.04] <- NA_integer_
colnames(y) <- items

# At 6,500 iterations 1 of 24 fit seeds gave a largest R-hat above 1.01. At
# 13,000 none did, and the largest was 1.005.
fit <- blca(
  y,
  2,
  dep_approx(0.2),
  chains = 4,
  burn_in = 1500,
  iter = 13000,
  thin = 5,
  seed = 942
)
post <- summary(fit)
pair <- subset(post$correlations, item1 == "item1" & item2 == "item2")
profiles <- subset(post$profiles, at_least == 1)
profile_error <- max(abs(matrix(profiles$mean, 2) - pnorm(mu)))
accuracy <- mean(max.col(class_probs(fit)) == z[fit$rows])
diagnostics <- do.call(
  rbind,
  lapply(post, function(x) x[c("rhat", "ess_bulk", "ess_tail")])
)

print(post$shares)
print(pair)
cat(sprintf(
  "Largest item profile error %.3f\nClassification accuracy %.3f\n",
  profile_error,
  accuracy
))
cat(sprintf(
  "Maximum R-hat %.3f, minimum bulk ESS %.0f, minimum tail ESS %.0f\n",
  max(diagnostics$rhat),
  min(diagnostics$ess_bulk),
  min(diagnostics$ess_tail)
))
stopifnot(
  max(abs(post$shares$mean - share)) < 0.08,
  profile_error < 0.12,
  pair$lower > 0,
  abs(pair$mean - 0.5) < 0.2,
  accuracy > 0.85,
  max(diagnostics$rhat) <= 1.01,
  min(diagnostics$ess_bulk) >= 400,
  min(diagnostics$ess_tail) >= 400
)
