# Stage C: Prior Variance Sensitivity & Class-Absorption Stress Test
# Run with:
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript --vanilla tools/simulations/run-stage-c-sensitivity.R

library(blcadep)
source("tools/simulations/lib-dgm.R")
source("tools/simulations/lib-metrics.R")

R_sim <- 50L
mc_cores <- max(1L, parallel::detectCores(logical = FALSE))
ckpt_dir <- "tools/simulations/results/stage-c-cells"
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)

grid <- expand.grid(
  n = c(300L, 1000L),
  p = c(8L, 16L),
  correlation_sd = c(0.02, 0.05, 0.10, 0.20, 0.35),
  stringsAsFactors = FALSE
)
grid$cell_id <- sprintf("sc%02d_n%d_p%d_sr%02d",
                        seq_len(nrow(grid)), grid$n, grid$p,
                        as.integer(round(grid$correlation_sd * 100)))

cat(sprintf("=== Stage C: %d cells x %d reps (K=3 focal) on %d cores ===\n",
            nrow(grid), R_sim, mc_cores))
t_global <- proc.time()[3]

for (idx in seq_len(nrow(grid))) {
  cell <- grid[idx, ]
  ckpt_file <- file.path(ckpt_dir, paste0(cell$cell_id, ".rds"))
  if (file.exists(ckpt_file)) {
    cat(sprintf("[%s] Skipping %s (checkpoint exists)\n", format(Sys.time(), "%H:%M:%S"), cell$cell_id))
    next
  }

  t_cell <- proc.time()[3]
  params <- make_dgm_params(3L, cell$p, "focal")
  base_seed <- 300000L + idx * 1000L

  rep_rows <- parallel::mclapply(seq_len(R_sim), function(r) {
    seed_r <- base_seed + r
    sim <- simulate_blca_data(cell$n, params, mar_rate = 0.05, seed = seed_r)
    t0 <- proc.time()[3]
    fit <- blca(sim$y, k = 3L, dependence = dep_approx(cell$correlation_sd),
                chains = 4L, burn_in = 1000L, iter = 3000L, thin = 2L,
                seed = seed_r + 10000L)
    el <- proc.time()[3] - t0
    met <- eval_blca_fit(fit, sim, params, el)
    cbind(
      data.frame(
        cell_id = cell$cell_id,
        n = cell$n,
        k = 3L,
        p = cell$p,
        correlation_sd = cell$correlation_sd,
        prior_df = fit$prior_df,
        rep = r,
        stringsAsFactors = FALSE
      ),
      met
    )
  }, mc.cores = mc_cores)

  if (any(vapply(rep_rows, inherits, logical(1), "try-error"))) {
    stop("Worker error in Stage C cell ", cell$cell_id)
  }
  cell_df <- do.call(rbind, rep_rows)
  saveRDS(cell_df, ckpt_file)

  cat(sprintf("[%s] (%02d/%02d) %s done in %.1fs | collapse=%.2f | share_rmse=%.3f | act_r=%.3f | mh=%.2f\n",
              format(Sys.time(), "%H:%M:%S"), idx, nrow(grid), cell$cell_id,
              proc.time()[3] - t_cell,
              mean(cell_df$class_collapsed), mean(cell_df$share_rmse),
              mean(cell_df$active_corr_mean), mean(cell_df$mh_accept)))
  flush.console()
}

all_cells <- lapply(file.path(ckpt_dir, paste0(grid$cell_id, ".rds")), readRDS)
reps_df <- do.call(rbind, all_cells)
utils::write.csv(reps_df, "tools/simulations/results/stage-c-reps.csv", row.names = FALSE)

id_cols <- c("cell_id", "n", "k", "p", "correlation_sd", "prior_df")
metric_cols <- setdiff(names(reps_df), c(id_cols, "rep"))
agg_mean <- stats::aggregate(reps_df[, metric_cols], by = reps_df[, id_cols],
                             FUN = function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
agg_mcse <- stats::aggregate(reps_df[, metric_cols], by = reps_df[, id_cols],
                             FUN = function(x) {
                               v <- x[!is.na(x)]
                               if (length(v) < 2L) NA_real_ else stats::sd(v) / sqrt(length(v))
                             })
names(agg_mcse)[-(seq_along(id_cols))] <- paste0(metric_cols, "_mcse")
summary_df <- merge(agg_mean, agg_mcse, by = id_cols, sort = FALSE)
summary_df$n_reps <- R_sim

utils::write.csv(summary_df, "tools/simulations/results/stage-c-summary.csv", row.names = FALSE)
cat(sprintf("Stage C finished in %.1fs total.\n", proc.time()[3] - t_global))
