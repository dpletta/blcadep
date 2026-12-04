# Stage B: Factorial Parameter Recovery and Misspecification Trial
# Run with:
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript --vanilla tools/simulations/run-stage-b-recovery.R --mode=pilot
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript --vanilla tools/simulations/run-stage-b-recovery.R --mode=full

library(blcadep)
source("tools/simulations/lib-dgm.R")
source("tools/simulations/lib-metrics.R")

args <- commandArgs(trailingOnly = TRUE)
mode_arg <- args[grepl("^--mode=", args)]
mode <- if (length(mode_arg)) sub("^--mode=", "", mode_arg[1L]) else "pilot"
if (!mode %in% c("pilot", "full")) stop("Use --mode=pilot or --mode=full.")

R_sim <- if (mode == "pilot") 20L else 100L
mc_cores <- max(1L, parallel::detectCores(logical = FALSE))

ckpt_dir <- sprintf("tools/simulations/results/stage-b-%s-cells", mode)
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)

# 24 full-factorial cells at 5% conditional MAR + 2 MAR sensitivity cells at (n=500, k=2, p=8, focal)
grid_main <- expand.grid(
  n = c(300L, 1000L),
  k = c(2L, 3L),
  p = c(8L, 12L),
  corr_type = c("null", "focal", "block"),
  mar_rate = 0.05,
  arm = "factorial",
  stringsAsFactors = FALSE
)
grid_mar <- data.frame(
  n = c(500L, 500L),
  k = c(2L, 2L),
  p = c(8L, 8L),
  corr_type = c("focal", "focal"),
  mar_rate = c(0.00, 0.15),
  arm = c("mar_sensitivity", "mar_sensitivity"),
  stringsAsFactors = FALSE
)
grid <- rbind(grid_main, grid_mar)
grid$cell_id <- sprintf("c%02d_n%d_k%d_p%d_%s_mar%02d",
                        seq_len(nrow(grid)), grid$n, grid$k, grid$p,
                        grid$corr_type, as.integer(round(grid$mar_rate * 100)))

methods <- list(
  independence = dep_independence(),
  approx_005 = dep_approx(0.05),
  approx_010 = dep_approx(0.10)
)

cat(sprintf("=== Stage B (%s): %d cells x %d reps x 3 methods on %d cores ===\n",
            mode, nrow(grid), R_sim, mc_cores))
t_global <- proc.time()[3]

for (idx in seq_len(nrow(grid))) {
  cell <- grid[idx, ]
  ckpt_file <- file.path(ckpt_dir, paste0(cell$cell_id, ".rds"))
  if (file.exists(ckpt_file)) {
    cat(sprintf("[%s] Skipping %s (checkpoint exists)\n", format(Sys.time(), "%H:%M:%S"), cell$cell_id))
    next
  }

  t_cell <- proc.time()[3]
  params <- make_dgm_params(cell$k, cell$p, cell$corr_type)
  base_seed <- (if (mode == "pilot") 100000L else 200000L) + idx * 1000L

  rep_rows <- parallel::mclapply(seq_len(R_sim), function(r) {
    seed_r <- base_seed + r
    sim <- simulate_blca_data(cell$n, params, mar_rate = cell$mar_rate, seed = seed_r)

    out_m <- lapply(names(methods), function(m_name) {
      t0 <- proc.time()[3]
      fit <- blca(sim$y, k = cell$k, dependence = methods[[m_name]],
                  chains = 4L, burn_in = 1000L, iter = 3000L, thin = 2L,
                  seed = seed_r + 10000L + match(m_name, names(methods)) * 100L)
      el <- proc.time()[3] - t0
      met <- eval_blca_fit(fit, sim, params, el)
      cbind(
        data.frame(
          cell_id = cell$cell_id,
          arm = cell$arm,
          n = cell$n,
          k = cell$k,
          p = cell$p,
          corr_type = cell$corr_type,
          mar_rate = cell$mar_rate,
          rep = r,
          method = m_name,
          stringsAsFactors = FALSE
        ),
        met
      )
    })
    do.call(rbind, out_m)
  }, mc.cores = mc_cores)

  if (any(vapply(rep_rows, inherits, logical(1), "try-error"))) {
    stop("Worker error in cell ", cell$cell_id)
  }
  cell_df <- do.call(rbind, rep_rows)
  saveRDS(cell_df, ckpt_file)

  conv_rate <- tapply(cell_df$converged_std, cell_df$method, mean)
  cat(sprintf("[%s] (%02d/%02d) %s done in %.1fs | conv_std: indep=%.2f a05=%.2f a10=%.2f\n",
              format(Sys.time(), "%H:%M:%S"), idx, nrow(grid), cell$cell_id,
              proc.time()[3] - t_cell,
              conv_rate["independence"], conv_rate["approx_005"], conv_rate["approx_010"]))
  flush.console()
}

all_cells <- lapply(file.path(ckpt_dir, paste0(grid$cell_id, ".rds")), readRDS)
reps_df <- do.call(rbind, all_cells)
utils::write.csv(reps_df, sprintf("tools/simulations/results/stage-b-%s-reps.csv", mode),
                 row.names = FALSE)

# Aggregate per (cell, method) across all replicates and across converged_std replicates
id_cols <- c("cell_id", "arm", "n", "k", "p", "corr_type", "mar_rate", "method")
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

utils::write.csv(summary_df, sprintf("tools/simulations/results/stage-b-%s-summary.csv", mode),
                 row.names = FALSE)
cat(sprintf("Stage B (%s) finished in %.1fs total.\n", mode, proc.time()[3] - t_global))
