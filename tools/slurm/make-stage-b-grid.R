# Build the 260-task Slurm array grid for Stage B (26 cells x 10 chunks of 10 replicates)
# Run with: pixi run prep-slurm

dir.create("tools/simulations/results", recursive = TRUE, showWarnings = FALSE)
dir.create("tools/simulations/results/stage-b-array", recursive = TRUE, showWarnings = FALSE)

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

cells <- rbind(grid_main, grid_mar)
cells$cell_idx <- seq_len(nrow(cells))
cells$cell_id <- sprintf("c%02d_n%d_k%d_p%d_%s_mar%02d",
                         cells$cell_idx, cells$n, cells$k, cells$p,
                         cells$corr_type, as.integer(round(cells$mar_rate * 100)))
cells$base_seed <- 200000L + cells$cell_idx * 1000L

chunks <- expand.grid(
  cell_idx = cells$cell_idx,
  chunk = seq_len(10L),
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

out_path <- "tools/simulations/results/stage-b-grid.rds"
saveRDS(grid, out_path)
cat(sprintf("Saved %d Slurm array tasks (%d cells x 10 chunks) to %s\n",
            nrow(grid), nrow(cells), out_path))
