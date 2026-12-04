# Execute one 10-replicate Slurm array task from tools/simulations/results/stage-b-grid.rds
# Called by tools/slurm/stage-b-array.sbatch via:
#   pixi run --frozen Rscript --vanilla tools/slurm/run-stage-b-task.R

library(blcadep)
source("tools/simulations/lib-dgm.R")
source("tools/simulations/lib-metrics.R")

args <- commandArgs(trailingOnly = TRUE)
task_arg <- args[grepl("^--task=", args)]
task_id <- if (length(task_arg)) {
  as.integer(sub("^--task=", "", task_arg[1L]))
} else {
  as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
}

grid_path <- "tools/simulations/results/stage-b-grid.rds"
if (!file.exists(grid_path)) {
  stop("Missing ", grid_path, ". Run tools/slurm/make-stage-b-grid.R first.")
}
grid <- readRDS(grid_path)
if (is.na(task_id) || task_id < 1L || task_id > nrow(grid)) {
  stop("Invalid task_id: ", task_id, " (expected 1..", nrow(grid), ").")
}

out_dir <- "tools/simulations/results/stage-b-array"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- sprintf("%s/task_%04d.rds", out_dir, task_id)
if (file.exists(out_file)) {
  cat(sprintf("Task %04d already exists (%s); skipping.\n", task_id, out_file))
  quit(save = "no", status = 0L)
}

row <- grid[task_id, ]
params <- make_dgm_params(row$k, row$p, row$corr_type)
methods <- list(
  independence = dep_independence(),
  approx_005 = dep_approx(0.05),
  approx_010 = dep_approx(0.10)
)

t_start <- proc.time()[3]
cat(sprintf("Starting task %04d: %s reps %d..%d\n",
            task_id, row$cell_id, row$rep_start, row$rep_end))

rep_rows <- vector("list", row$rep_end - row$rep_start + 1L)
idx <- 0L
for (r in seq.int(row$rep_start, row$rep_end)) {
  idx <- idx + 1L
  seed_r <- row$base_seed + r
  sim <- simulate_blca_data(row$n, params, mar_rate = row$mar_rate, seed = seed_r)

  out_m <- lapply(names(methods), function(m_name) {
    t0 <- proc.time()[3]
    fit <- blca(sim$y, k = row$k, dependence = methods[[m_name]],
                chains = 4L, burn_in = 1000L, iter = 3000L, thin = 2L,
                seed = seed_r + 10000L + match(m_name, names(methods)) * 100L)
    el <- proc.time()[3] - t0
    met <- eval_blca_fit(fit, sim, params, el)
    cbind(
      data.frame(
        cell_id = row$cell_id,
        arm = row$arm,
        n = row$n,
        k = row$k,
        p = row$p,
        corr_type = row$corr_type,
        mar_rate = row$mar_rate,
        rep = r,
        method = m_name,
        stringsAsFactors = FALSE
      ),
      met
    )
  })
  rep_rows[[idx]] <- do.call(rbind, out_m)
}

task_df <- do.call(rbind, rep_rows)
tmp_file <- paste0(out_file, ".tmp.", Sys.getpid())
saveRDS(task_df, tmp_file)
if (!file.rename(tmp_file, out_file)) {
  stop("Failed to rename ", tmp_file, " to ", out_file)
}
cat(sprintf("Completed task %04d (%d rows) in %.1fs\n",
            task_id, nrow(task_df), proc.time()[3] - t_start))
