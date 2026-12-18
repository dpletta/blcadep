# Build the Stage E Slurm array grid: an extended parameter recovery study that changes one
# factor at a time from the Stage B hub cell (n = 1000, K = 3, p = 12, two focal pairs at
# r = 0.40, 25% ordinal items, 5% missingness), which Stage B already ran.
# Run with: STAGE_E_MODE=<smoke|pilot|full> Rscript --vanilla tools/slurm/make-stage-e-grid.R
# (or STAGE_E_MODE=... pixi run --frozen prep-slurm-e on Great Lakes).

source("tools/slurm/stage-e-config.R")
settings <- stage_e_settings()

hub <- list(
  n = 1000L,
  k = 3L,
  p = 12L,
  corr_strength = 0.40,
  n_pairs = 2L,
  ordinal_share = 0.25,
  mar_rate = 0.05
)

cell <- function(factor, corr_type, est_rep_sec, ...) {
  s <- utils::modifyList(hub, list(...))
  return(data.frame(
    factor = factor,
    n = s$n,
    k = s$k,
    p = s$p,
    corr_type = corr_type,
    corr_strength = if (corr_type == "null") NA_real_ else s$corr_strength,
    n_pairs = s$n_pairs,
    ordinal_share = s$ordinal_share,
    mar_rate = s$mar_rate,
    est_rep_sec = est_rep_sec,
    stringsAsFactors = FALSE
  ))
}

# est_rep_sec: estimated Great Lakes seconds for one replicate (three fits). From local
# timings of 200 sweeps on 2026-12-11, times 16,000 sweeps per fit (4 chains x 4,000) and
# a factor of 3.0 for Great Lakes; the factor reproduced the Stage B hub cell's recorded
# 95 s (dep_approx) and 83 s (dep_independence) per fit to within 10%.
cells <- rbind(
  cell("sample_size", "null", 446, n = 2000L),
  cell("sample_size", "focal", 446, n = 2000L),
  cell("sample_size", "null", 1053, n = 5000L),
  cell("sample_size", "focal", 1053, n = 5000L),
  cell("classes", "null", 271, k = 4L),
  cell("classes", "focal", 271, k = 4L),
  cell("classes", "null", 291, k = 5L),
  cell("classes", "focal", 291, k = 5L),
  cell("items", "null", 315, p = 16L),
  cell("items", "focal", 315, p = 16L),
  cell("items", "null", 466, p = 24L),
  cell("items", "focal", 466, p = 24L),
  cell("items", "null", 833, p = 40L),
  cell("items", "focal", 833, p = 40L),
  cell("dependence", "focal", 288, corr_strength = 0.20),
  cell("dependence", "focal", 288, corr_strength = 0.60),
  cell("dependence", "focal", 288, n_pairs = 6L),
  cell("ordinal_share", "focal", 258, ordinal_share = 0),
  cell("ordinal_share", "focal", 281, ordinal_share = 0.5),
  cell("ordinal_share", "focal", 355, ordinal_share = 1),
  cell("missingness", "focal", 268, mar_rate = 0.30)
)
cells$cell_idx <- seq_len(nrow(cells))
corr_label <- ifelse(
  cells$corr_type == "null",
  "null",
  sprintf(
    "focal%03dx%d",
    as.integer(round(cells$corr_strength * 100)),
    cells$n_pairs
  )
)
cells$cell_id <- sprintf(
  "e%02d_n%d_k%d_p%d_%s_ord%03d_mar%02d",
  cells$cell_idx,
  cells$n,
  cells$k,
  cells$p,
  corr_label,
  as.integer(round(cells$ordinal_share * 100)),
  as.integer(round(cells$mar_rate * 100))
)
# Data seeds 500000 + 1000 * cell + replicate are disjoint from Stage B (200000+) and
# Stage C (300000+).
cells$base_seed <- 500000L + cells$cell_idx * 1000L

# Check: every cell is a valid data-generating setting.
source("tools/simulations/lib-dgm.R")
for (i in seq_len(nrow(cells))) {
  invisible(make_dgm_params(
    cells$k[i],
    cells$p[i],
    cells$corr_type[i],
    corr_strength = if (is.na(cells$corr_strength[i])) {
      NULL
    } else {
      cells$corr_strength[i]
    },
    n_pairs = cells$n_pairs[i],
    ordinal_share = cells$ordinal_share[i]
  ))
}
# Check: cell IDs are unique.
stopifnot(!anyDuplicated(cells$cell_id))

# Replicates per task: in the full run, the largest divisor of 100 whose estimated time
# stays within 90 minutes; pilot and smoke runs put all of a cell's replicates in one task.
r_sim <- settings$r_sim
cells$reps_per_task <- if (settings$mode == "full") {
  divisors <- c(20L, 10L, 5L, 4L, 2L, 1L)
  vapply(
    cells$est_rep_sec,
    function(s) divisors[which(divisors * s <= 5400)[1L]],
    integer(1)
  )
} else {
  rep(r_sim, nrow(cells))
}
# Check: replicates divide evenly into tasks.
stopifnot(all(r_sim %% cells$reps_per_task == 0L))

grid <- do.call(
  rbind,
  lapply(seq_len(nrow(cells)), function(i) {
    starts <- seq.int(1L, r_sim, by = cells$reps_per_task[i])
    return(data.frame(
      cells[rep(i, length(starts)), ],
      rep_start = starts,
      rep_end = starts + cells$reps_per_task[i] - 1L,
      row.names = NULL
    ))
  })
)
grid$task_id <- seq_len(nrow(grid))
attr(grid, "stage_e_mode") <- settings$mode

dir.create(dirname(settings$grid_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(grid, settings$grid_path)

task_sec <- (grid$rep_end - grid$rep_start + 1L) * grid$est_rep_sec
cat(sprintf(
  "Saved %d %s tasks (%d cells x %d replicates x 3 methods) to %s\n",
  nrow(grid),
  settings$mode,
  nrow(cells),
  r_sim,
  settings$grid_path
))
# The estimates assume full-length chains, so they do not apply to smoke runs.
if (settings$mode != "smoke") {
  cat(sprintf(
    "Estimated Great Lakes cost: %.1f core-hours; longest task %.0f min.\n",
    sum(task_sec) / 3600,
    max(task_sec) / 60
  ))
  cat(sprintf(
    "Submit with:\n  sbatch --account=<YOUR_UMICH_ACCOUNT> --array=1-%d%%100 --export=ALL,STAGE_E_MODE=%s tools/slurm/stage-e-array.sbatch\n",
    nrow(grid),
    settings$mode
  ))
} else {
  cat("Run locally: STAGE_E_MODE=smoke Rscript --vanilla tools/slurm/run-stage-e-task.R --task=<id>\n")
}
