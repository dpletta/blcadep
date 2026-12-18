# Execute one Stage E Slurm array task: a block of replicates of one cell, each fitted with
# the three Stage B methods. Called by tools/slurm/stage-e-array.sbatch via:
#   STAGE_E_MODE=<pilot|full> pixi run --frozen Rscript --vanilla tools/slurm/run-stage-e-task.R
# Locally: STAGE_E_MODE=smoke Rscript --vanilla tools/slurm/run-stage-e-task.R --task=1

library(blcadep)
source("tools/simulations/lib-dgm.R")
source("tools/simulations/lib-metrics.R")
source("tools/slurm/stage-e-config.R")

settings <- stage_e_settings()

args <- commandArgs(trailingOnly = TRUE)
task_arg <- args[grepl("^--task=", args)]
task_id <- if (length(task_arg)) {
  as.integer(sub("^--task=", "", task_arg[1L]))
} else {
  as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA))
}

if (!file.exists(settings$grid_path)) {
  stop(
    "Missing ",
    settings$grid_path,
    ". Run STAGE_E_MODE=",
    settings$mode,
    " Rscript --vanilla tools/slurm/make-stage-e-grid.R first.",
    call. = FALSE
  )
}
grid <- readRDS(settings$grid_path)
# Check: the grid was built for this mode.
if (!identical(attr(grid, "stage_e_mode"), settings$mode)) {
  stop(
    "Grid ",
    settings$grid_path,
    " was not built for mode ",
    settings$mode,
    "."
  )
}
if (is.na(task_id) || task_id < 1L || task_id > nrow(grid)) {
  stop("Invalid task_id: ", task_id, " (expected 1..", nrow(grid), ").")
}

dir.create(settings$out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- sprintf("%s/task_%04d.rds", settings$out_dir, task_id)
if (file.exists(out_file)) {
  cat(sprintf("Task %04d already exists (%s); skipping.\n", task_id, out_file))
  quit(save = "no", status = 0L)
}

row <- grid[task_id, ]
params <- make_dgm_params(
  row$k,
  row$p,
  row$corr_type,
  corr_strength = if (is.na(row$corr_strength)) NULL else row$corr_strength,
  n_pairs = row$n_pairs,
  ordinal_share = row$ordinal_share
)
methods <- stage_e_methods()

t_start <- proc.time()[["elapsed"]]
cat(sprintf(
  "Starting %s task %04d: %s reps %d..%d\n",
  settings$mode,
  task_id,
  row$cell_id,
  row$rep_start,
  row$rep_end
))

rep_rows <- vector("list", row$rep_end - row$rep_start + 1L)
idx <- 0L
for (r in seq.int(row$rep_start, row$rep_end)) {
  idx <- idx + 1L
  seed_r <- row$base_seed + r
  sim <- simulate_blca_data(
    row$n,
    params,
    mar_rate = row$mar_rate,
    seed = seed_r
  )

  out_m <- lapply(names(methods), function(m_name) {
    t0 <- proc.time()[["elapsed"]]
    fit <- blca(
      sim$y,
      k = row$k,
      dependence = methods[[m_name]],
      chains = settings$chains,
      burn_in = settings$burn_in,
      iter = settings$iter,
      thin = settings$thin,
      seed = seed_r + 10000L + match(m_name, names(methods)) * 100L
    )
    el <- proc.time()[["elapsed"]] - t0
    met <- eval_blca_fit(fit, sim, params, el)
    return(cbind(
      data.frame(
        cell_id = row$cell_id,
        factor = row$factor,
        n = row$n,
        k = row$k,
        p = row$p,
        corr_type = row$corr_type,
        corr_strength = params$corr_strength,
        n_pairs = params$n_pairs,
        ordinal_share = row$ordinal_share,
        mar_rate = row$mar_rate,
        rep = r,
        method = m_name,
        stringsAsFactors = FALSE
      ),
      met
    ))
  })
  rep_rows[[idx]] <- do.call(rbind, out_m)
  cat(sprintf(
    "  rep %d done (%.0f s elapsed)\n",
    r,
    proc.time()[["elapsed"]] - t_start
  ))
}

task_df <- do.call(rbind, rep_rows)
task_df$mode <- settings$mode
tmp_file <- paste0(out_file, ".tmp.", Sys.getpid())
saveRDS(task_df, tmp_file)
if (!file.rename(tmp_file, out_file)) {
  stop("Failed to rename ", tmp_file, " to ", out_file)
}
cat(sprintf(
  "Completed %s task %04d (%d rows) in %.1f s\n",
  settings$mode,
  task_id,
  nrow(task_df),
  proc.time()[["elapsed"]] - t_start
))
