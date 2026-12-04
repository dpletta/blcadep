# Aggregate all 260 Stage B Slurm task files into stage-b-full-{reps,summary}.csv
# Run with: pixi run collect-slurm

grid_path <- "tools/simulations/results/stage-b-grid.rds"
if (!file.exists(grid_path)) {
  stop("Missing ", grid_path, ". Run tools/slurm/make-stage-b-grid.R first.")
}
grid <- readRDS(grid_path)
expected <- sprintf("tools/simulations/results/stage-b-array/task_%04d.rds", grid$task_id)
missing_idx <- grid$task_id[!file.exists(expected)]

if (length(missing_idx) > 0L) {
  cat("Missing", length(missing_idx), "of", nrow(grid), "tasks.\n")
  cat("Resubmit missing tasks with:\n")
  cat(sprintf("  sbatch --account=<YOUR_UMICH_ACCOUNT> --array=%s tools/slurm/stage-b-array.sbatch\n",
              paste(missing_idx, collapse = ",")))
  stop("Incomplete Stage B array outputs.", call. = FALSE)
}

reps_list <- lapply(expected, readRDS)
reps_df <- do.call(rbind, reps_list)
reps_df <- reps_df[order(reps_df$cell_id, reps_df$rep, reps_df$method), ]
utils::write.csv(reps_df, "tools/simulations/results/stage-b-full-reps.csv", row.names = FALSE)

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
summary_df <- summary_df[order(summary_df$cell_id, summary_df$method), ]
summary_df$n_reps <- 100L

utils::write.csv(summary_df, "tools/simulations/results/stage-b-full-summary.csv", row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()),
           "tools/simulations/results/stage-b-sessionInfo.txt")

cat(sprintf("Collected %d rows (%d cells x 100 reps x 3 methods) -> stage-b-full-summary.csv\n",
            nrow(reps_df), length(unique(reps_df$cell_id))))

req_csv <- c(
  "tools/simulations/results/stage-a-prior.csv",
  "tools/simulations/results/stage-a-sbc.csv",
  "tools/simulations/results/stage-c-summary.csv",
  "tools/simulations/results/stage-d-external.csv"
)
if (all(file.exists(req_csv))) {
  source("tools/simulations/build-report.R")
}
