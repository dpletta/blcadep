# Check that make_dgm_params() with its default arguments reproduces the Stage B and C
# data-generating parameters and data of an earlier commit exactly.
# Run from the repository root: Rscript --vanilla tools/simulations/check-dgm-compat.R [ref]
# `ref` defaults to 3e83c26, the last commit before the Stage E arguments were added.

args <- commandArgs(trailingOnly = TRUE)
ref <- if (length(args)) args[1L] else "3e83c26"

# The earlier lib-dgm.R comes from this repository's own history (git show), not from
# outside input; it is written to a temporary file and sourced like the current one.
old_src <- system2(
  "git",
  c("show", paste0(ref, ":tools/simulations/lib-dgm.R")),
  stdout = TRUE
)
old_file <- tempfile(fileext = ".R")
writeLines(old_src, old_file)
old_env <- new.env()
sys.source(old_file, envir = old_env)
new_env <- new.env()
sys.source("tools/simulations/lib-dgm.R", envir = new_env)

settings <- expand.grid(
  k = 2:3,
  p = c(8L, 12L, 16L),
  corr_type = c("null", "focal", "block"),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(settings))) {
  s <- settings[i, ]
  old <- old_env$make_dgm_params(s$k, s$p, s$corr_type)
  new <- new_env$make_dgm_params(s$k, s$p, s$corr_type)
  # Check: every field of the old parameter list is identical in the new one.
  if (!identical(old, new[names(old)])) {
    stop(sprintf(
      "Parameters differ for k = %d, p = %d, %s.",
      s$k,
      s$p,
      s$corr_type
    ))
  }
  for (mar_rate in c(0, 0.05, 0.15)) {
    old_sim <- old_env$simulate_blca_data(
      300L,
      old,
      mar_rate = mar_rate,
      seed = 1000L + i
    )
    new_sim <- new_env$simulate_blca_data(
      300L,
      new,
      mar_rate = mar_rate,
      seed = 1000L + i
    )
    # Check: simulated responses, classes, and latent values are identical.
    if (!identical(old_sim, new_sim)) {
      stop(sprintf(
        "Simulated data differ for k = %d, p = %d, %s, mar_rate = %.2f.",
        s$k,
        s$p,
        s$corr_type,
        mar_rate
      ))
    }
  }
}
cat(sprintf(
  "make_dgm_params() and simulate_blca_data() match %s for all %d Stage B/C settings x 3 missingness rates.\n",
  ref,
  nrow(settings)
))
