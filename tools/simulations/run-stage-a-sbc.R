# Stage A: Analytical prior reproduction (A1) and Simulation-Based Calibration (A2)
# Run with: VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript --vanilla tools/simulations/run-stage-a-sbc.R

library(blcadep)
dir.create("tools/simulations/results", recursive = TRUE, showWarnings = FALSE)
mc_cores <- min(12L, max(1L, parallel::detectCores() - 2L))

cat("=== Stage A1: Analytical Prior Reproduction ===\n")
t0 <- proc.time()[3]
p_a1 <- 5L
cats_a1 <- c(2L, 2L, 2L, 3L, 3L)
k_a1 <- 2L
y_empty <- matrix(NA_integer_, 3L, p_a1, dimnames = list(NULL, paste0("item", seq_len(p_a1))))
sr_grid <- c(0.05, 0.15, 0.25)

a1_rows <- list()
for (sr in sr_grid) {
  df <- p_a1 - 2 + 1 / sr^2
  nu2 <- 1 / sr^2
  shape <- (nu2 - 1) / 2
  chains <- parallel::mclapply(seq_len(4L), function(ch) {
    withr::with_seed(1000L + as.integer(round(sr * 1000)) + ch, {
      blcadep:::sample_chain(y_empty, cats_a1, k_a1, df, burn_in = 1000L, iter = 5000L, thin = 2L)
    })
  }, mc.cores = min(4L, mc_cores))
  if (any(vapply(chains, inherits, logical(1), "try-error"))) stop("Worker error in Stage A1.")

  corr_all <- do.call(rbind, lapply(chains, function(x) x$correlation))
  mu_all <- unlist(lapply(chains, function(x) stats::pnorm(x$mu[, 1L, 1L])))
  thresh_all <- unlist(lapply(chains, function(x) x$threshold[, 1L]))
  share_all <- unlist(lapply(chains, function(x) x$shares[, 1L]))

  r12 <- corr_all[, 1L]
  ks_corr <- suppressWarnings(stats::ks.test((r12 + 1) / 2, "pbeta", shape1 = shape, shape2 = shape))
  ks_mu <- suppressWarnings(stats::ks.test(mu_all, "punif", min = 0, max = 1))
  ks_tau <- suppressWarnings(stats::ks.test(thresh_all, "punif", min = 0, max = 10))
  ks_pi <- suppressWarnings(stats::ks.test(share_all, "punif", min = 0, max = 1))

  mh_accept <- mean(vapply(chains, function(x) x$correlation_acceptance, numeric(1)))
  a1_rows[[length(a1_rows) + 1L]] <- data.frame(
    correlation_sd = sr,
    prior_df = df,
    corr_mean_pooled = mean(corr_all),
    corr_sd_pooled = stats::sd(corr_all),
    corr_sd_err = stats::sd(corr_all) - sr,
    corr_pair12_ks_p = ks_corr$p.value,
    probit_mu_mean = mean(mu_all),
    probit_mu_ks_p = ks_mu$p.value,
    thresh_mean = mean(thresh_all),
    thresh_sd = stats::sd(thresh_all),
    thresh_ks_p = ks_tau$p.value,
    share1_mean = mean(share_all),
    share1_ks_p = ks_pi$p.value,
    mh_accept = mh_accept,
    stringsAsFactors = FALSE
  )
}
a1_df <- do.call(rbind, a1_rows)
utils::write.csv(a1_df, "tools/simulations/results/stage-a-prior.csv", row.names = FALSE)
print(a1_df)
cat(sprintf("Stage A1 done in %.1fs\n", proc.time()[3] - t0))

cat("\n=== Stage A2: Simulation-Based Calibration (Talts et al., 2018) ===\n")
t1 <- proc.time()[3]
M_sbc <- 256L
L_sbc <- 63L
thin_sbc <- 30L
iter_sbc <- L_sbc * thin_sbc

run_sbc_arm <- function(arm_name, n, p, categories, k, sr, burn_in, base_seed) {
  independent <- !is.finite(sr)
  df <- if (independent) Inf else p - 2 + 1 / sr^2
  items <- paste0("item", seq_len(p))
  ord_idx <- which(categories == 3L)

  res_list <- parallel::mclapply(seq_len(M_sbc), function(m) {
    seed_m <- base_seed + m
    withr::with_seed(seed_m, {
      R <- if (independent) {
        diag(p)
      } else {
        Sigma <- chol2inv(chol(stats::rWishart(1L, df, diag(p))[, , 1L]))
        stats::cov2cor(Sigma)
      }
      mu <- matrix(stats::rnorm(k * p), k, p)
      shares <- stats::rgamma(k, shape = 1)
      shares <- shares / sum(shares)
      tau <- stats::runif(length(ord_idx), 0, 10)

      z <- sample.int(k, n, replace = TRUE, prob = shares)
      latent <- mu[z, , drop = FALSE] + matrix(stats::rnorm(n * p), n, p) %*% chol(R)
      y_mat <- (latent > 0) * 1L
      for (idx in seq_along(ord_idx)) {
        j <- ord_idx[idx]
        y_mat[, j] <- y_mat[, j] + (latent[, j] > tau[idx]) * 1L
      }
      # 5% conditional MAR on items 2:p given item1
      x1 <- y_mat[, 1L]
      a0 <- stats::uniroot(function(a) mean(stats::plogis(a + 0.8 * x1)) - 0.05 * p / (p - 1),
                           c(-15, 15))$root
      p_miss <- stats::plogis(a0 + 0.8 * x1)
      for (j in 2:p) {
        y_mat[stats::rbinom(n, 1L, p_miss) == 1L, j] <- NA_integer_
      }
      df_y <- as.data.frame(y_mat)
      colnames(df_y) <- items
      for (j in ord_idx) df_y[[j]] <- ordered(df_y[[j]], levels = 0:2)

      dep_spec <- if (independent) dep_independence() else dep_approx(sr)
      fit <- blca(df_y, k = k, dependence = dep_spec, chains = 1L,
                  burn_in = burn_in, iter = iter_sbc, thin = thin_sbc, seed = seed_m + 50000L)
      ch <- fit$chains[[1L]]

      ranks_r <- if (independent) {
        integer(0)
      } else {
        true_r <- R[upper.tri(R)]
        out <- vapply(seq_along(true_r), function(idx) {
          sum(ch$correlation[, idx] < true_r[idx])
        }, integer(1))
        names(out) <- paste0("r_", seq_along(true_r))
        out
      }

      ranks_tau <- vapply(seq_along(ord_idx), function(idx) {
        sum(ch$threshold[, idx] < tau[idx])
      }, integer(1))
      names(ranks_tau) <- paste0("tau_", items[ord_idx])

      if (k == 1L) {
        ranks_mu <- vapply(seq_len(p), function(j) {
          sum(ch$mu[, 1L, j] < mu[1L, j])
        }, integer(1))
        names(ranks_mu) <- paste0("mu_", items)
        c(ranks_mu, ranks_tau, ranks_r, mh_accept = ch$correlation_acceptance)
      } else {
        true_max_share <- max(shares)
        draw_max_share <- apply(ch$shares, 1L, max)
        rank_share <- c(max_share = sum(draw_max_share < true_max_share))

        ranks_marg <- vapply(seq_len(p), function(j) {
          true_mj <- sum(shares * stats::pnorm(mu[, j]))
          draw_mj <- rowSums(ch$shares * stats::pnorm(ch$mu[, , j]))
          sum(draw_mj < true_mj)
        }, integer(1))
        names(ranks_marg) <- paste0("marg_p_", items)

        ranks_top <- vapply(seq_along(ord_idx), function(idx) {
          j <- ord_idx[idx]
          true_top <- sum(shares * stats::pnorm(mu[, j] - tau[idx]))
          draw_top <- rowSums(ch$shares * stats::pnorm(ch$mu[, , j] - ch$threshold[, idx]))
          sum(draw_top < true_top)
        }, integer(1))
        names(ranks_top) <- paste0("top_p_", items[ord_idx])

        c(rank_share, ranks_marg, ranks_top, ranks_tau, ranks_r,
          mh_accept = ch$correlation_acceptance)
      }
    })
  }, mc.cores = mc_cores)

  if (any(vapply(res_list, inherits, logical(1), "try-error"))) {
    stop("Worker error in SBC arm ", arm_name)
  }
  mat <- do.call(rbind, res_list)
  mh_vals <- mat[, "mh_accept"]
  mh_mean <- if (all(is.na(mh_vals))) NA_real_ else mean(mh_vals, na.rm = TRUE)
  rank_mat <- mat[, colnames(mat) != "mh_accept", drop = FALSE]

  # Group ranks 0..63 into 16 bins of width 4 (expected count = M_sbc / 16 = 16)
  rows <- lapply(colnames(rank_mat), function(nm) {
    r <- rank_mat[, nm]
    bins <- tabulate(floor(r / 4) + 1L, nbins = 16L)
    chisq <- stats::chisq.test(bins)
    # Max absolute ECDF deviation across all 63 interior cutpoints
    ecdf_vals <- vapply(seq_len(L_sbc), function(b) mean(r < b), numeric(1))
    unif_vals <- seq_len(L_sbc) / (L_sbc + 1)
    max_ecdf_dev <- max(abs(ecdf_vals - unif_vals))
    data.frame(
      arm = arm_name,
      parameter = nm,
      M = M_sbc,
      L = L_sbc,
      rank_mean = mean(r),
      expected_mean = L_sbc / 2,
      rank_sd = stats::sd(r),
      expected_sd = sqrt(((L_sbc + 1)^2 - 1) / 12),
      chisq_stat = unname(chisq$statistic),
      chisq_p = chisq$p.value,
      max_ecdf_dev = max_ecdf_dev,
      approx_ks_d_crit_99 = 1.628 / sqrt(M_sbc),
      mh_accept_mean = mh_mean,
      stringsAsFactors = FALSE
    )
  })
  list(summary = do.call(rbind, rows), ranks = rank_mat)
}

sbc_k1 <- run_sbc_arm("K1_full", n = 150L, p = 4L, categories = c(2L, 2L, 2L, 3L),
                      k = 1L, sr = 0.20, burn_in = 800L, base_seed = 20000L)
sbc_k2 <- run_sbc_arm("K2_invariant", n = 200L, p = 5L, categories = c(2L, 2L, 2L, 2L, 3L),
                      k = 2L, sr = 0.15, burn_in = 1000L, base_seed = 30000L)
sbc_k1_indep <- run_sbc_arm("K1_indep", n = 150L, p = 4L, categories = c(2L, 2L, 2L, 3L),
                            k = 1L, sr = Inf, burn_in = 800L, base_seed = 40000L)
sbc_k2_indep <- run_sbc_arm("K2_indep", n = 200L, p = 5L, categories = c(2L, 2L, 2L, 2L, 3L),
                            k = 2L, sr = Inf, burn_in = 1000L, base_seed = 50000L)

sbc_df <- rbind(sbc_k1$summary, sbc_k2$summary, sbc_k1_indep$summary, sbc_k2_indep$summary)
sbc_df$chisq_p_fdr <- stats::p.adjust(sbc_df$chisq_p, method = "BH")
utils::write.csv(sbc_df, "tools/simulations/results/stage-a-sbc.csv", row.names = FALSE)
saveRDS(
  list(
    k1_full = sbc_k1$ranks,
    k2_invariant = sbc_k2$ranks,
    k1_indep = sbc_k1_indep$ranks,
    k2_indep = sbc_k2_indep$ranks
  ),
  "tools/simulations/results/stage-a-sbc-ranks.rds"
)

print(sbc_df[, c("arm", "parameter", "rank_mean", "rank_sd", "chisq_p", "chisq_p_fdr", "max_ecdf_dev")])
cat(sprintf("Stage A2 done in %.1fs | min FDR p-value = %.4f | max ECDF dev = %.4f (99%% KS crit = %.4f)\n",
            proc.time()[3] - t1, min(sbc_df$chisq_p_fdr), max(sbc_df$max_ecdf_dev),
            1.628 / sqrt(M_sbc)))
