# Aggregate Stage E Slurm task files into stage-e[-<mode>]-{reps,summary}.csv.
# Run with: STAGE_E_MODE=<smoke|pilot|full> Rscript --vanilla tools/slurm/collect-stage-e.R
# (or STAGE_E_MODE=... pixi run --frozen collect-slurm-e on Great Lakes).

source("tools/slurm/stage-e-config.R")
settings <- stage_e_settings()

if (!file.exists(settings$grid_path)) {
  stop(
    "Missing ",
    settings$grid_path,
    ". Run tools/slurm/make-stage-e-grid.R first."
  )
}
grid <- readRDS(settings$grid_path)
# Check: the grid was built for this mode.
stopifnot(identical(attr(grid, "stage_e_mode"), settings$mode))
expected <- sprintf("%s/task_%04d.rds", settings$out_dir, grid$task_id)
missing_idx <- grid$task_id[!file.exists(expected)]

if (length(missing_idx) > 0L) {
  cat("Missing", length(missing_idx), "of", nrow(grid), "tasks.\n")
  cat("Resubmit missing tasks with:\n")
  cat(sprintf(
    "  sbatch --account=<YOUR_UMICH_ACCOUNT> --array=%s --export=ALL,STAGE_E_MODE=%s tools/slurm/stage-e-array.sbatch\n",
    paste(missing_idx, collapse = ","),
    settings$mode
  ))
  stop("Incomplete Stage E array outputs.", call. = FALSE)
}

reps_df <- do.call(rbind, lapply(expected, readRDS))
# Check: every task was run in this mode, and every cell has r_sim replicates per method.
stopifnot(all(reps_df$mode == settings$mode))
reps_per_cell <- table(reps_df$cell_id, reps_df$method)
if (any(reps_per_cell != settings$r_sim)) {
  stop(
    "Some cells do not have ",
    settings$r_sim,
    " replicates per method.",
    call. = FALSE
  )
}
reps_df <- reps_df[order(reps_df$cell_id, reps_df$rep, reps_df$method), ]
utils::write.csv(reps_df, settings$reps_csv, row.names = FALSE)

id_cols <- c(
  "cell_id",
  "factor",
  "n",
  "k",
  "p",
  "corr_type",
  "corr_strength",
  "n_pairs",
  "ordinal_share",
  "mar_rate",
  "method",
  "mode"
)
metric_cols <- setdiff(names(reps_df), c(id_cols, "rep"))

# `aggregate()` drops rows with NA in a grouping column, and n_pairs is NA for null cells,
# so group on a key and attach the identifying columns afterwards.
key <- interaction(
  reps_df$cell_id,
  reps_df$method,
  drop = TRUE,
  lex.order = TRUE
)
summarise_by <- function(f) {
  return(do.call(
    rbind,
    lapply(split(reps_df[, metric_cols], key), function(d) {
      return(as.data.frame(lapply(d, f)))
    })
  ))
}
agg_mean <- summarise_by(function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
})
# MCSE of a mean over replicates: SD / sqrt(non-missing replicates), as in Stages B and C.
agg_mcse <- summarise_by(function(x) {
  v <- x[!is.na(x)]
  if (length(v) < 2L) NA_real_ else stats::sd(v) / sqrt(length(v))
})
names(agg_mcse) <- paste0(metric_cols, "_mcse")
ids <- reps_df[!duplicated(key), id_cols]
ids <- ids[
  order(interaction(ids$cell_id, ids$method, drop = TRUE, lex.order = TRUE)),
]
# Check: summary rows and identifying columns refer to the same cell and method.
stopifnot(identical(
  rownames(agg_mean),
  as.character(interaction(ids$cell_id, ids$method, drop = TRUE, lex.order = TRUE))
))
summary_df <- cbind(ids, agg_mean, agg_mcse, n_reps = settings$r_sim)
rownames(summary_df) <- NULL
# Check: one summary row per cell and method.
stopifnot(nrow(summary_df) == nrow(unique(reps_df[, c("cell_id", "method")])))

utils::write.csv(summary_df, settings$summary_csv, row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()), settings$session_txt)

cat(sprintf(
  "Collected %d rows (%d cells x %d replicates x 3 methods) -> %s%s\n",
  nrow(reps_df),
  length(unique(reps_df$cell_id)),
  settings$r_sim,
  settings$summary_csv,
  if (settings$reporting) "" else " (NOT FOR REPORTING)"
))
