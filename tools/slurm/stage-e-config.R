# Settings shared by the Stage E scripts. STAGE_E_MODE is the one setting that selects the
# grid, output paths, replicate count, and chain lengths, so a smoke or pilot run can never
# write to, or be collected as, the reported results.
#   smoke: local test of the scripts; short chains, 1 replicate per cell. Not for reporting.
#   pilot: Great Lakes; full chains, 2 replicates per cell, to measure run time, memory,
#          and convergence before the full run. Not for reporting.
#   full:  Great Lakes; full chains, 100 replicates per cell. The reported results.

stage_e_mode <- function() {
  mode <- Sys.getenv("STAGE_E_MODE", unset = "")
  if (!mode %in% c("smoke", "pilot", "full")) {
    stop(
      "Set STAGE_E_MODE to smoke, pilot, or full (got '",
      mode,
      "').",
      call. = FALSE
    )
  }
  return(mode)
}

stage_e_settings <- function(mode = stage_e_mode()) {
  res_dir <- "tools/simulations/results"
  prefix <- if (mode == "full") "stage-e" else paste0("stage-e-", mode)
  settings <- list(
    mode = mode,
    reporting = mode == "full",
    grid_path = file.path(res_dir, paste0(prefix, "-grid.rds")),
    out_dir = file.path(res_dir, paste0(prefix, "-array")),
    reps_csv = file.path(res_dir, paste0(prefix, "-reps.csv")),
    summary_csv = file.path(res_dir, paste0(prefix, "-summary.csv")),
    session_txt = file.path(res_dir, paste0(prefix, "-sessionInfo.txt")),
    r_sim = switch(mode, smoke = 1L, pilot = 2L, full = 100L),
    # Chain settings match Stage B so that the hub cells are comparable.
    chains = if (mode == "smoke") 2L else 4L,
    burn_in = if (mode == "smoke") 20L else 1000L,
    iter = if (mode == "smoke") 40L else 3000L,
    thin = if (mode == "smoke") 1L else 2L
  )
  return(settings)
}

stage_e_methods <- function() {
  return(list(
    independence = blcadep::dep_independence(),
    approx_005 = blcadep::dep_approx(0.05),
    approx_010 = blcadep::dep_approx(0.10)
  ))
}
