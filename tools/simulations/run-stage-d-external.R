# Stage D: External Software Agreement (BayesLCA & poLCA)
# Run with: VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript --vanilla tools/simulations/run-stage-d-external.R

library(blcadep)
source("tools/simulations/lib-dgm.R")
source("tools/simulations/lib-metrics.R")

dir.create("tools/simulations/results", recursive = TRUE, showWarnings = FALSE)
mc_cores <- min(12L, max(1L, parallel::detectCores() - 2L))
R_sim <- 30L

cat("=== Stage D1: Exact Binary Posterior Agreement with BayesLCA ===\n")
t0 <- proc.time()[3]
d1_rows <- list()

for (k in c(2L, 3L)) {
  params_base <- make_dgm_params(k, 8L, "null")
  params_bin <- params_base
  params_bin$categories <- stats::setNames(rep(2L, 8L), names(params_base$categories))
  params_bin$ordinal_idx <- integer(0)
  params_bin$thresholds <- numeric(0)

  reps <- parallel::mclapply(seq_len(R_sim), function(r) {
    seed_r <- 40000L + 1000L * k + r
    sim <- simulate_blca_data(500L, params_bin, mar_rate = 0, seed = seed_r)
    y_mat <- as.matrix(sim$y)
    storage.mode(y_mat) <- "integer"

    fit_b <- blca(y_mat, k = k, dependence = dep_independence(),
                  chains = 4L, burn_in = 1000L, iter = 3000L, thin = 2L, seed = seed_r + 100L)
    post_b <- summary(fit_b)
    perm_b <- match_fit_to_truth(post_b, params_bin)

    b_shares_mean <- post_b$shares$mean[perm_b]
    b_shares_sd <- vapply(perm_b, function(h) {
      stats::sd(unlist(lapply(fit_b$chains, function(ch) ch$shares[, h])))
    }, numeric(1))

    b_prob_mean <- matrix(0, k, 8L)
    b_prob_sd <- matrix(0, k, 8L)
    for (j in seq_len(8L)) {
      for (idx in seq_len(k)) {
        h <- perm_b[idx]
        draws_hj <- unlist(lapply(fit_b$chains, function(ch) stats::pnorm(ch$mu[, h, j])))
        b_prob_mean[idx, j] <- mean(draws_hj)
        b_prob_sd[idx, j] <- stats::sd(draws_hj)
      }
    }

    fit_blca <- withr::with_seed(seed_r + 200L, {
      suppressWarnings(BayesLCA::blca.gibbs(
        y_mat, G = k, alpha = 1, beta = 1, delta = 1,
        start.vals = "across", burn.in = 1500, iter = 6000, thin = 1,
        relabel = TRUE, verbose = FALSE
      ))
    })
    true_mat <- stats::pnorm(params_bin$mu)
    est_blca <- fit_blca$itemprob
    cost <- outer(rowSums(true_mat^2), rowSums(est_blca^2), "+") - 2 * tcrossprod(true_mat, est_blca)
    perm_blca <- as.integer(clue::solve_LSAP(pmax(cost, 0)))

    blca_shares_mean <- as.numeric(fit_blca$classprob[perm_blca])
    blca_shares_sd <- as.numeric(fit_blca$classprob.sd[perm_blca])
    blca_prob_mean <- fit_blca$itemprob[perm_blca, , drop = FALSE]
    blca_prob_sd <- fit_blca$itemprob.sd[perm_blca, , drop = FALSE]

    pred_b <- max.col(class_probs(fit_b)[, perm_b, drop = FALSE], ties.method = "first")
    pat <- apply(y_mat, 1L, paste0, collapse = "")
    z_blca <- fit_blca$Z[match(pat, rownames(fit_blca$Z)), perm_blca, drop = FALSE]
    pred_blca <- max.col(z_blca, ties.method = "first")

    data.frame(
      k = k,
      rep = r,
      share_mean_max_diff = max(abs(b_shares_mean - blca_shares_mean)),
      share_mean_mad = mean(abs(b_shares_mean - blca_shares_mean)),
      share_sd_max_diff = max(abs(b_shares_sd - blca_shares_sd)),
      prob_mean_max_diff = max(abs(b_prob_mean - blca_prob_mean)),
      prob_mean_mad = mean(abs(b_prob_mean - blca_prob_mean)),
      prob_sd_max_diff = max(abs(b_prob_sd - blca_prob_sd)),
      modal_ari_between = adj_rand_index(pred_b, pred_blca),
      stringsAsFactors = FALSE
    )
  }, mc.cores = mc_cores)

  if (any(vapply(reps, inherits, logical(1), "try-error"))) stop("Worker error in Stage D1.")
  d1_rows[[length(d1_rows) + 1L]] <- do.call(rbind, reps)
}
d1_df <- do.call(rbind, d1_rows)

cat("\n=== Stage D2: Mixed Binary + Ordinal Agreement with poLCA ===\n")
d2_rows <- list()
for (k in c(2L, 3L)) {
  params <- make_dgm_params(k, 8L, "null")
  reps <- parallel::mclapply(seq_len(R_sim), function(r) {
    seed_r <- 45000L + 1000L * k + r
    sim <- simulate_blca_data(1000L, params, mar_rate = 0.05, seed = seed_r)

    fit_b <- blca(sim$y, k = k, dependence = dep_independence(),
                  chains = 4L, burn_in = 1000L, iter = 3000L, thin = 2L, seed = seed_r + 100L)
    post_b <- summary(fit_b)
    perm_b <- match_fit_to_truth(post_b, params)

    b_shares <- post_b$shares$mean[perm_b]
    b_p1 <- matrix(0, k, 8L)
    items <- names(params$categories)
    for (j in seq_len(8L)) {
      sub <- post_b$profiles[post_b$profiles$item == items[j] & post_b$profiles$at_least == 1L, ]
      sub <- sub[match(perm_b, sub$class), ]
      b_p1[, j] <- sub$mean
    }

    # Convert to 1-based integers for poLCA
    df_polca <- as.data.frame(lapply(sim$y, function(col) {
      if (is.ordered(col)) as.integer(col) else as.integer(col) + 1L
    }))
    f_polca <- stats::as.formula(paste0("cbind(", paste(items, collapse = ", "), ") ~ 1"))
    fit_p <- withr::with_seed(seed_r + 200L, {
      poLCA::poLCA(f_polca, data = df_polca, nclass = k, nrep = 5L,
                   na.rm = FALSE, verbose = FALSE)
    })

    # Extract P(Y >= 1) from poLCA: sum of cols 2..C_j
    p_p1_raw <- matrix(0, k, 8L)
    for (j in seq_len(8L)) {
      pr_j <- fit_p$probs[[items[j]]]
      p_p1_raw[, j] <- rowSums(pr_j[, 2:ncol(pr_j), drop = FALSE])
    }
    true_mat <- stats::pnorm(params$mu)
    cost <- outer(rowSums(true_mat^2), rowSums(p_p1_raw^2), "+") - 2 * tcrossprod(true_mat, p_p1_raw)
    perm_p <- as.integer(clue::solve_LSAP(pmax(cost, 0)))

    p_shares <- fit_p$P[perm_p]
    p_p1 <- p_p1_raw[perm_p, , drop = FALSE]

    # Also check ordinal top category P(Y == 2) on items 4 and 8
    b_p2 <- numeric(0)
    p_p2 <- numeric(0)
    for (j in params$ordinal_idx) {
      sub2 <- post_b$profiles[post_b$profiles$item == items[j] & post_b$profiles$at_least == 2L, ]
      sub2 <- sub2[match(perm_b, sub2$class), ]
      b_p2 <- c(b_p2, sub2$mean)
      p_p2 <- c(p_p2, fit_p$probs[[items[j]]][perm_p, 3L])
    }

    pred_b <- max.col(class_probs(fit_b)[, perm_b, drop = FALSE], ties.method = "first")
    pred_p <- match(fit_p$predclass, perm_p)

    data.frame(
      k = k,
      rep = r,
      share_mean_mad = mean(abs(b_shares - p_shares)),
      share_mean_max_diff = max(abs(b_shares - p_shares)),
      p1_mad = mean(abs(b_p1 - p_p1)),
      p1_max_diff = max(abs(b_p1 - p_p1)),
      p2_ordinal_mad = mean(abs(b_p2 - p_p2)),
      modal_ari_between = adj_rand_index(pred_b, pred_p),
      stringsAsFactors = FALSE
    )
  }, mc.cores = mc_cores)

  if (any(vapply(reps, inherits, logical(1), "try-error"))) stop("Worker error in Stage D2.")
  d2_rows[[length(d2_rows) + 1L]] <- do.call(rbind, reps)
}
d2_df <- do.call(rbind, d2_rows)

agg_d1 <- stats::aggregate(. ~ k, data = d1_df[, setdiff(names(d1_df), "rep")], FUN = mean)
agg_d1$comparator <- "BayesLCA"
agg_d2 <- stats::aggregate(. ~ k, data = d2_df[, setdiff(names(d2_df), "rep")], FUN = mean)
agg_d2$comparator <- "poLCA"

utils::write.csv(d1_df, "tools/simulations/results/stage-d1-bayeslca-reps.csv", row.names = FALSE)
utils::write.csv(d2_df, "tools/simulations/results/stage-d2-polca-reps.csv", row.names = FALSE)

# Combined tidy summary for reporting
summary_d <- rbind(
  data.frame(comparator = "BayesLCA", k = agg_d1$k, share_mad = agg_d1$share_mean_mad,
             share_max_diff = agg_d1$share_mean_max_diff, share_sd_max_diff = agg_d1$share_sd_max_diff,
             prob_mad = agg_d1$prob_mean_mad, prob_max_diff = agg_d1$prob_mean_max_diff,
             prob_sd_max_diff = agg_d1$prob_sd_max_diff, ord_p2_mad = NA_real_,
             modal_ari_between = agg_d1$modal_ari_between, stringsAsFactors = FALSE),
  data.frame(comparator = "poLCA", k = agg_d2$k, share_mad = agg_d2$share_mean_mad,
             share_max_diff = agg_d2$share_mean_max_diff, share_sd_max_diff = NA_real_,
             prob_mad = agg_d2$p1_mad, prob_max_diff = agg_d2$p1_max_diff,
             prob_sd_max_diff = NA_real_, ord_p2_mad = agg_d2$p2_ordinal_mad,
             modal_ari_between = agg_d2$modal_ari_between, stringsAsFactors = FALSE)
)
utils::write.csv(summary_d, "tools/simulations/results/stage-d-external.csv", row.names = FALSE)
print(summary_d)
cat(sprintf("Stage D done in %.1fs\n", proc.time()[3] - t0))
