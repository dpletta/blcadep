# Build the 100-task Slurm array grid for Stage C (20 cells x 5 chunks of 10 replicates)
# Run with: pixi run prep-slurm-c

dir.create("tools/simulations/results", recursive = TRUE, showWarnings = FALSE)
dir.create("tools/simulations/results/stage-c-array", recursive = TRUE, showWarnings = FALSE)

cells <- expand.grid(
  n = c(300L, 1000L),
  p = c(8L, 16L),
  correlation_sd = c(0.02, 0.05, 0.10, 0.20, 0.35),
  stringsAsFactors = FALSE
)
cells$cell_idx <- seq_len(nrow(cells))
cells$cell_id <- sprintf("sc%02d_n%d_p%d_sr%02d",
                         cells$cell_idx, cells$n, cells$p,
                         as.integer(round(cells$correlation_sd * 100)))
cells$base_seed <- 300000L + cells$cell_idx * 1000L

chunks <- expand.grid(
  cell_idx = cells$cell_idx,
  chunk = seq_len(5L),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
chunks <- chunks[order(chunks$cell_idx, chunks$chunk), ]
chunks$rep_start <- (chunks$chunk - 1L) * 10L + 1L
chunks$rep_end <- chunks$chunk * 10L

grid <- merge(cells, chunks, by = "cell_idx", sort = FALSE)
grid <- grid[order(grid$cell_idx, grid$chunk), ]
rownames(grid) <- NULL
grid$task_id <- seq_len(nrow(grid))

out_path <- "tools/simulations/results/stage-c-grid.rds"
saveRDS(grid, out_path)
cat(sprintf("Saved %d Slurm array tasks (%d cells x 5 chunks) to %s\n",
            nrow(grid), nrow(cells), out_path))
