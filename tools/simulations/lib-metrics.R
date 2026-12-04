adj_rand_index <- function(c1, c2) {
  n <- length(c1)
  if (n < 2L) return(NA_real_)
  tab <- table(c1, c2)
  sum_comb <- sum(choose(tab, 2))
  sum_rows <- sum(choose(rowSums(tab), 2))
  sum_cols <- sum(choose(colSums(tab), 2))
  total_comb <- choose(n, 2)
  expected <- (sum_rows * sum_cols) / total_comb
  max_idx <- 0.5 * (sum_rows + sum_cols)
  denom <- max_idx - expected
  if (denom <= 0) return(1)
  (sum_comb - expected) / denom
}

match_fit_to_truth <- function(post, params) {
  k <- params$k
  p <- params$p
  p1 <- subset(post$profiles, at_least == 1L)
  est_mat <- matrix(0, k, p)
  items <- names(params$categories)
  for (j in seq_len(p)) {
    sub_j <- p1[p1$item == items[j], , drop = FALSE]
    est_mat[sub_j$class, j] <- sub_j$mean
  }
  true_mat <- stats::pnorm(params$mu)
  cost <- outer(rowSums(true_mat^2), rowSums(est_mat^2), "+") - 2 * tcrossprod(true_mat, est_mat)
  as.integer(clue::solve_LSAP(pmax(cost, 0)))
}

eval_blca_fit <- function(fit, sim, params, elapsed_sec) {
  post <- summary(fit)
  perm <- match_fit_to_truth(post, params)

  diag_df <- do.call(rbind, lapply(post, function(x) {
    if (!is.data.frame(x) || nrow(x) == 0L) return(NULL)
    x[, c("rhat", "ess_bulk", "ess_tail"), drop = FALSE]
  }))
  max_rhat <- max(diag_df$rhat, na.rm = TRUE)
  min_ess_bulk <- min(diag_df$ess_bulk, na.rm = TRUE)
  min_ess_tail <- min(diag_df$ess_tail, na.rm = TRUE)

  core_list <- list(
    post$shares[, c("rhat", "ess_bulk"), drop = FALSE],
    subset(post$profiles, at_least == 1L)[, c("rhat", "ess_bulk"), drop = FALSE],
    post$correlations[, c("rhat", "ess_bulk"), drop = FALSE]
  )
  core_df <- do.call(rbind, core_list)
  rhat_core_vals <- core_df$rhat[!is.na(core_df$rhat)]
  ess_core_vals <- core_df$ess_bulk[!is.na(core_df$ess_bulk)]
  max_rhat_core <- if (length(rhat_core_vals)) max(rhat_core_vals) else NA_real_
  min_ess_core <- if (length(ess_core_vals)) min(ess_core_vals) else NA_real_

  shares <- post$shares[match(perm, post$shares$class), , drop = FALSE]
  share_err <- shares$mean - params$shares
  share_cov <- mean(shares$lower <= params$shares & params$shares <= shares$upper)
  share_width <- mean(shares$upper - shares$lower)

  items <- names(params$categories)
  prof_err <- numeric(0)
  prof_cov <- logical(0)
  prof_width <- numeric(0)
  for (j in seq_len(params$p)) {
    for (cut in seq_len(params$categories[j] - 1L)) {
      sub <- post$profiles[post$profiles$item == items[j] & post$profiles$at_least == cut, , drop = FALSE]
      sub <- sub[match(perm, sub$class), , drop = FALSE]
      thresh_true <- if (cut == 1L) 0 else unname(params$thresholds[items[j]])
      p_true <- stats::pnorm(params$mu[, j] - thresh_true)
      prof_err <- c(prof_err, sub$mean - p_true)
      prof_cov <- c(prof_cov, sub$lower <= p_true & p_true <= sub$upper)
      prof_width <- c(prof_width, sub$upper - sub$lower)
    }
  }

  if (nrow(post$thresholds) > 0L) {
    th_true <- unname(params$thresholds[post$thresholds$item])
    thresh_rmse <- sqrt(mean((post$thresholds$mean - th_true)^2))
    thresh_cov95 <- mean(post$thresholds$lower <= th_true & th_true <= post$thresholds$upper)
  } else {
    thresh_rmse <- NA_real_
    thresh_cov95 <- NA_real_
  }

  true_r <- params$R[upper.tri(params$R)]
  active <- true_r != 0
  null_idx <- !active
  corr_df <- post$correlations
  if (any(active)) {
    active_corr_mean <- mean(corr_df$mean[active])
    active_corr_bias <- mean(corr_df$mean[active] - true_r[active])
    active_corr_rmse <- sqrt(mean((corr_df$mean[active] - true_r[active])^2))
    active_corr_cov95 <- mean(corr_df$lower[active] <= true_r[active] & true_r[active] <= corr_df$upper[active])
    active_corr_power <- mean(corr_df$lower[active] > 0)
  } else {
    active_corr_mean <- NA_real_
    active_corr_bias <- NA_real_
    active_corr_rmse <- NA_real_
    active_corr_cov95 <- NA_real_
    active_corr_power <- NA_real_
  }
  if (any(null_idx)) {
    null_corr_rmse <- sqrt(mean((corr_df$mean[null_idx] - true_r[null_idx])^2))
    null_corr_fpr <- mean(corr_df$lower[null_idx] > 0 | corr_df$upper[null_idx] < 0)
  } else {
    null_corr_rmse <- NA_real_
    null_corr_fpr <- NA_real_
  }

  probs <- blcadep::class_probs(fit)[, perm, drop = FALSE]
  pred_z <- max.col(probs, ties.method = "first")
  true_z <- sim$z[fit$rows]

  mh_rates <- vapply(fit$chains, function(ch) ch$correlation_acceptance, numeric(1))

  data.frame(
    max_rhat = max_rhat,
    min_ess_bulk = min_ess_bulk,
    min_ess_tail = min_ess_tail,
    max_rhat_core = max_rhat_core,
    min_ess_core = min_ess_core,
    converged_strict = is.finite(max_rhat) && max_rhat <= 1.01 && min_ess_bulk >= 400,
    converged_std = is.finite(max_rhat) && max_rhat <= 1.05 && min_ess_bulk >= 200,
    converged_core = is.finite(max_rhat_core) && max_rhat_core <= 1.05 && min_ess_core >= 200,
    mh_accept = if (all(is.na(mh_rates))) NA_real_ else mean(mh_rates),
    label_switched = any(fit$permutations_per_chain > 1L),
    min_share_est = min(shares$mean),
    class_collapsed = min(shares$mean) < 0.05,
    elapsed_sec = elapsed_sec,
    share_bias_abs_max = max(abs(share_err)),
    share_rmse = sqrt(mean(share_err^2)),
    share_cov95 = share_cov,
    share_ci_width = share_width,
    profile_bias_abs_mean = mean(abs(prof_err)),
    profile_rmse = sqrt(mean(prof_err^2)),
    profile_cov95 = mean(prof_cov),
    profile_ci_width = mean(prof_width),
    thresh_rmse = thresh_rmse,
    thresh_cov95 = thresh_cov95,
    active_corr_mean = active_corr_mean,
    active_corr_bias = active_corr_bias,
    active_corr_rmse = active_corr_rmse,
    active_corr_cov95 = active_corr_cov95,
    active_corr_power = active_corr_power,
    null_corr_rmse = null_corr_rmse,
    null_corr_fpr = null_corr_fpr,
    class_acc = mean(pred_z == true_z),
    class_ari = adj_rand_index(pred_z, true_z),
    stringsAsFactors = FALSE
  )
}
