# Programmatically build docs/validation-results.md from saved simulation CSV outputs
# Run with: Rscript --vanilla tools/simulations/build-report.R

res_dir <- "tools/simulations/results"
a1 <- utils::read.csv(
  file.path(res_dir, "stage-a-prior.csv"),
  stringsAsFactors = FALSE
)
a2 <- utils::read.csv(
  file.path(res_dir, "stage-a-sbc.csv"),
  stringsAsFactors = FALSE
)
d_ext <- utils::read.csv(
  file.path(res_dir, "stage-d-external.csv"),
  stringsAsFactors = FALSE
)
full_b_path <- file.path(res_dir, "stage-b-full-summary.csv")
pilot_b_path <- file.path(res_dir, "stage-b-pilot-summary.csv")
b_is_full <- file.exists(full_b_path)
b_sum <- utils::read.csv(
  if (b_is_full) full_b_path else pilot_b_path,
  stringsAsFactors = FALSE
)
if (!"converged_core" %in% names(b_sum)) {
  b_sum$converged_core <- NA_real_
}
c_sum <- utils::read.csv(
  file.path(res_dir, "stage-c-summary.csv"),
  stringsAsFactors = FALSE
)

fmt <- function(x, digits = 3L) {
  ifelse(is.na(x), "—", formatC(x, format = "f", digits = digits))
}

md_table <- function(df) {
  hdr <- paste("|", paste(names(df), collapse = " | "), "|")
  sep <- paste("|", paste(rep("---", ncol(df)), collapse = " | "), "|")
  rows <- apply(df, 1L, function(r) paste("|", paste(r, collapse = " | "), "|"))
  c(hdr, sep, rows)
}

# Monte Carlo standard errors (MCSE; Morris, White & Crowther, 2019, doi:10.1002/sim.8086).
# tools/slurm/collect-stage-{b,c}.R store each metric's MCSE as `<metric>_mcse`: the SD of the
# metric across replicates divided by the square root of the number of non-missing replicates.
mcse_values <- function(df, metric) {
  col <- paste0(metric, "_mcse")
  if (!col %in% names(df)) {
    return(rep(NA_real_, nrow(df)))
  }
  return(df[[col]])
}

# A row that averages m cells has MCSE sqrt(sum(MCSE_i^2)) / m when the cells are
# independent; each cell has its own data seeds (tools/slurm/make-stage-b-grid.R).
pooled_mcse <- function(se) {
  if (anyNA(se)) {
    return(NA_real_)
  }
  return(sqrt(sum(se^2)) / length(se))
}

# Final table row: the largest MCSE in each metric column, one decimal place finer than the
# estimates. `mcse` is a named list of numeric vectors keyed by table column.
max_mcse_row <- function(tbl, label_col, mcse, digits) {
  row <- stats::setNames(as.list(rep("", ncol(tbl))), names(tbl))
  # Check: every MCSE vector names a table column and has a digits entry.
  stopifnot(
    label_col %in% names(tbl),
    all(names(mcse) %in% names(tbl)),
    all(names(mcse) %in% names(digits))
  )
  row[[label_col]] <- "*max MCSE*"
  for (nm in names(mcse)) {
    v <- mcse[[nm]]
    row[[nm]] <- if (all(is.na(v))) {
      "—"
    } else {
      fmt(max(v, na.rm = TRUE), digits[[nm]] + 1L)
    }
  }
  return(as.data.frame(row, stringsAsFactors = FALSE))
}

# Check: for a 0/1 metric, SD / sqrt(R) equals sqrt(p (1 - p) / (R - 1)). Recompute the
# stored MCSE of `converged_std` from its mean and the replicate count.
check_binary_mcse <- function(df, metric, stage) {
  col <- paste0(metric, "_mcse")
  if (!col %in% names(df)) {
    return(invisible(FALSE))
  }
  p_hat <- df[[metric]]
  expected <- sqrt(p_hat * (1 - p_hat) / (df$n_reps - 1))
  if (!isTRUE(all.equal(df[[col]], expected, tolerance = 1e-8))) {
    stop(
      stage,
      ": stored ",
      col,
      " does not match sqrt(p (1 - p) / (R - 1)).",
      call. = FALSE
    )
  }
  return(invisible(TRUE))
}

b_has_mcse <- check_binary_mcse(b_sum, "converged_std", "Stage B")
c_has_mcse <- check_binary_mcse(c_sum, "converged_std", "Stage C")

lines <- c(
  "# `blcadep` Formal Verification & Simulation Validation Results",
  "",
  "Generated programmatically by `tools/simulations/build-report.R` from saved simulation CSV outputs.",
  "",
  "## 1. Formal Verification Summary (Lean 4 + Mathlib4)",
  "",
  "All core mathematical identities underlying `blcadep` are machine-checked under `formal/` (`leanprover/lean4:v4.36.0` and Mathlib4 `v4.36.0`) with zero `sorry`s and only standard Lean foundational axioms (`propext`, `Classical.choice`, `Quot.sound`):",
  "",
  "- **`BlcadepFormal/Thresholds.lean`**: Binary and 3-category interval partitions of $\\mathbb{R}$; concrete standard-normal `ProbitCDF` instance; `1 - Phi(c - mu) = Phi(mu - c)`; valid ordinal category probabilities; standard-normal pushforward equivalence with `BayesLCA`'s `Beta(1,1)` prior; exact EM initialization inversion (`q0 - q2 > 0`); scale invariance of truncation constraints; and the support of an ordinal cutpoint given the latent responses, with its non-emptiness.",
  "- **`BlcadepFormal/SliceSampler.lean`**: For a slice that is an interval, coverage of the slice by the stepped-out and shrunk bracket, and uniformity on the slice of the point that the shrinkage loop returns; the log-scale level `log f(x) - Exp(1)`; the slice sampler's transition density, its detailed balance, its normalization, and invariance of the target density; and invariance of a joint density under a blocked update.",
  "- **`BlcadepFormal/CollapsedThreshold.lean`**: Category probabilities of a 3-category item with its latent response integrated out, `Phi((tau - c)/sigma) - Phi(-c/sigma)` and `Phi((c - tau)/sigma)`; the Mills ratio bound `phi(u) + u Phi(u) >= 0`; log-concavity of the collapsed cutpoint density on `(0, Inf)`, so that every slice is an interval; invariance of that density under the slice sampler; the product over participants that gives the item's marginal likelihood, in which bottom and missing responses are free of `tau`; and invariance of the joint density of the cutpoint and the latent responses under the blocked update.",
  "- **`BlcadepFormal/GaussianConditionals.lean`**: Positive precision diagonals; cancellation of `e_j` in single-site latent conditionals and square completion; class log-weight factorization and log-sum-exp shift invariance; positive definiteness of `n_h Q + I` (including `n_h = 0`); posterior mean square completion; and upper-Cholesky solve/covariance identities.",
  "- **`BlcadepFormal/CorrelationPrior.lean`**: Inverse-Wishart propriety (`df = p - 2 + 1/s_r^2 > p - 1`); 2x2 Bartlett inverse correlation formula; and Fundamental Theorem of Calculus proof of marginal density normalization (`1`), zero mean (`0`), and exact variance (`1 / (df - p + 2) = s_r^2`).",
  "- **`BlcadepFormal/ParameterExpansion.lean`**: Positive definiteness, diagonal, `cov2cor`, determinant, and inverse trace of `Sigma = D R D`; Jacobian product `2^p * prod d_j^p`; `Gamma(df/2, 1)` scale transformation; scaled residual invariance; proposal cancellation and exact MH log-ratio; pointwise detailed balance on `{tau_j < threshold_max}`; and stationary derivative at `ratio = 1`.",
  "- **`BlcadepFormal/LabelAlignment.lean`**: LSAP squared Euclidean cost identity and simultaneous relabeling invariance of per-participant parameters and complete-data log-likelihood.",
  "",
  "## 2. Stage A: Prior Reproduction & Simulation-Based Calibration",
  "",
  "### A1. Prior-Only Sampler Reproduction ($p = 5$, $K = 2$, 4 chains $\\times$ 5,000 iter, thin = 2)",
  ""
)

a1_tbl <- data.frame(
  correlation_sd = fmt(a1$correlation_sd, 2L),
  prior_df = fmt(a1$prior_df, 2L),
  corr_mean = fmt(a1$corr_mean_pooled, 4L),
  corr_sd = fmt(a1$corr_sd_pooled, 4L),
  sd_err = fmt(a1$corr_sd_err, 4L),
  corr_ks_p = fmt(a1$corr_pair12_ks_p, 3L),
  mu_prob_mean = fmt(a1$probit_mu_mean, 3L),
  thresh_mean = fmt(a1$thresh_mean, 3L),
  mh_accept = fmt(a1$mh_accept, 3L),
  stringsAsFactors = FALSE
)
lines <- c(lines, md_table(a1_tbl), "")

a2_arms <- split(a2, factor(a2$arm, levels = unique(a2$arm)))
lines <- c(
  lines,
  "### A2. Simulation-Based Calibration ($M = 256$ prior-predictive datasets, $L = 63$ retained draws)",
  ""
)
a2_summary <- do.call(
  rbind,
  lapply(names(a2_arms), function(nm) {
    sub <- a2_arms[[nm]]
    data.frame(
      arm = nm,
      n_params = nrow(sub),
      min_chisq_p = fmt(min(sub$chisq_p), 4L),
      min_chisq_fdr_p = fmt(min(sub$chisq_p_fdr), 4L),
      max_ecdf_dev = fmt(max(sub$max_ecdf_dev), 4L),
      ks_99_crit = fmt(sub$approx_ks_d_crit_99[1L], 4L),
      mean_mh_accept = fmt(mean(sub$mh_accept_mean), 3L),
      stringsAsFactors = FALSE
    )
  })
)
lines <- c(
  lines,
  md_table(a2_summary),
  "",
  "## 3. Stage D: External Software Agreement (`BayesLCA` & `poLCA`)",
  ""
)
d_tbl <- data.frame(
  comparator = d_ext$comparator,
  k = d_ext$k,
  share_mad = fmt(d_ext$share_mad, 4L),
  share_max_diff = fmt(d_ext$share_max_diff, 4L),
  share_sd_max_diff = fmt(d_ext$share_sd_max_diff, 4L),
  prob_mad = fmt(d_ext$prob_mad, 4L),
  prob_max_diff = fmt(d_ext$prob_max_diff, 4L),
  ord_p2_mad = fmt(d_ext$ord_p2_mad, 4L),
  modal_ari = fmt(d_ext$modal_ari_between, 4L),
  stringsAsFactors = FALSE
)
lines <- c(lines, md_table(d_tbl), "")

b_title <- if (b_is_full) {
  "## 4. Stage B: Factorial Parameter Recovery ($R_{\\text{sim}} = 100$ per cell, 26 cells)"
} else {
  sprintf(
    "## 4. Stage B: Pilot Parameter Recovery (%d completed pilot cells, $R_{\\text{sim}} = 20$ per cell; full 260-task Slurm array ready in `tools/slurm/`)",
    length(unique(b_sum$cell_id))
  )
}

lines <- c(
  lines,
  b_title,
  "",
  "### Method Comparison Across Factorial Cells",
  ""
)

b_fact <- b_sum[b_sum$arm == "factorial", , drop = FALSE]
agg_b <- do.call(
  rbind,
  lapply(
    split(b_fact, list(b_fact$corr_type, b_fact$method), drop = TRUE),
    function(sub) {
      data.frame(
        corr_type = sub$corr_type[1L],
        method = sub$method[1L],
        conv_std = fmt(mean(sub$converged_std), 3L),
        conv_core = fmt(mean(sub$converged_core), 3L),
        share_rmse = fmt(mean(sub$share_rmse), 3L),
        share_cov95 = fmt(mean(sub$share_cov95), 3L),
        prof_rmse = fmt(mean(sub$profile_rmse), 3L),
        prof_cov95 = fmt(mean(sub$profile_cov95), 3L),
        act_r_mean = fmt(mean(sub$active_corr_mean), 3L),
        act_power = fmt(mean(sub$active_corr_power), 3L),
        null_fpr = fmt(mean(sub$null_corr_fpr), 3L),
        class_acc = fmt(mean(sub$class_acc), 3L),
        class_ari = fmt(mean(sub$class_ari), 3L),
        stringsAsFactors = FALSE
      )
    }
  )
)
agg_b <- agg_b[order(agg_b$corr_type, agg_b$method), ]

mcse_note <- character(0)
if (b_has_mcse) {
  agg_b_metrics <- c(
    conv_std = "converged_std",
    conv_core = "converged_core",
    share_rmse = "share_rmse",
    share_cov95 = "share_cov95",
    prof_rmse = "profile_rmse",
    prof_cov95 = "profile_cov95",
    act_r_mean = "active_corr_mean",
    act_power = "active_corr_power",
    null_fpr = "null_corr_fpr",
    class_acc = "class_acc",
    class_ari = "class_ari"
  )
  agg_groups <- split(
    b_fact,
    list(b_fact$corr_type, b_fact$method),
    drop = TRUE
  )
  cells_per_row <- unique(vapply(agg_groups, nrow, integer(1)))
  # Check: every method-comparison row averages the same number of cells.
  stopifnot(length(cells_per_row) == 1L)
  agg_b_mcse <- lapply(agg_b_metrics, function(m) {
    vapply(
      agg_groups,
      function(sub) pooled_mcse(mcse_values(sub, m)),
      numeric(1)
    )
  })
  agg_b <- rbind(
    agg_b,
    max_mcse_row(
      agg_b,
      "corr_type",
      agg_b_mcse,
      stats::setNames(rep(3L, length(agg_b_metrics)), names(agg_b_metrics))
    )
  )
  r_b <- unique(b_sum$n_reps)
  stopifnot(length(r_b) == 1L)
  mcse_note <- c(
    "",
    sprintf(
      "The last row of each Stage B and Stage C table is the largest Monte Carlo standard error (MCSE) in its column, shown to one more decimal place than the estimates. A cell's MCSE is the standard deviation of the metric across the cell's replicates divided by the square root of the number of replicates (Morris, White & Crowther, 2019, doi:10.1002/sim.8086). Each row of the method comparison averages %d cells with separate data seeds, so its MCSE is the square root of the summed squared cell MCSEs, divided by %d. For a 0/1 measure such as convergence, %d replicates give an MCSE of %.3f at a rate of 0.95 and %.3f at a rate of 0.50.",
      cells_per_row,
      cells_per_row,
      r_b,
      sqrt(0.95 * 0.05 / (r_b - 1)),
      sqrt(0.25 / (r_b - 1))
    )
  )
}

lines <- c(
  lines,
  md_table(agg_b),
  "",
  "`conv_std` is the share of fits with rank-normalized split R-hat <= 1.05 and bulk ESS >= 200 across all sampled parameters (including 3-category ordinal cutpoints); `conv_core` applies the same thresholds to class shares, `at_least == 1` profile probabilities, and correlations.",
  mcse_note,
  "",
  "### Per-Cell Results (Factorial + MAR Sensitivity)",
  ""
)

b_sum <- b_sum[order(b_sum$cell_id, b_sum$method), ]
b_tbl <- data.frame(
  cell = b_sum$cell_id,
  method = b_sum$method,
  conv_std = fmt(b_sum$converged_std, 2L),
  conv_core = fmt(b_sum$converged_core, 2L),
  max_rhat = fmt(b_sum$max_rhat, 3L),
  min_ess = fmt(b_sum$min_ess_bulk, 0L),
  share_rmse = fmt(b_sum$share_rmse, 3L),
  share_cov95 = fmt(b_sum$share_cov95, 2L),
  prof_rmse = fmt(b_sum$profile_rmse, 3L),
  prof_cov95 = fmt(b_sum$profile_cov95, 2L),
  act_r = fmt(b_sum$active_corr_mean, 3L),
  act_pwr = fmt(b_sum$active_corr_power, 2L),
  null_fpr = fmt(b_sum$null_corr_fpr, 3L),
  acc = fmt(b_sum$class_acc, 3L),
  stringsAsFactors = FALSE
)
if (b_has_mcse) {
  b_cell_metrics <- c(
    conv_std = "converged_std",
    conv_core = "converged_core",
    max_rhat = "max_rhat",
    min_ess = "min_ess_bulk",
    share_rmse = "share_rmse",
    share_cov95 = "share_cov95",
    prof_rmse = "profile_rmse",
    prof_cov95 = "profile_cov95",
    act_r = "active_corr_mean",
    act_pwr = "active_corr_power",
    null_fpr = "null_corr_fpr",
    acc = "class_acc"
  )
  b_cell_digits <- c(
    conv_std = 2L,
    conv_core = 2L,
    max_rhat = 3L,
    min_ess = 0L,
    share_rmse = 3L,
    share_cov95 = 2L,
    prof_rmse = 3L,
    prof_cov95 = 2L,
    act_r = 3L,
    act_pwr = 2L,
    null_fpr = 3L,
    acc = 3L
  )
  b_tbl <- rbind(
    b_tbl,
    max_mcse_row(
      b_tbl,
      "cell",
      lapply(b_cell_metrics, function(m) mcse_values(b_sum, m)),
      b_cell_digits
    )
  )
}
lines <- c(lines, md_table(b_tbl), "")

lines <- c(
  lines,
  "## 5. Stage C: Prior Sensitivity & Class-Absorption Stress Test ($K = 3$ Focal, $R_{\\text{sim}} = 50$)",
  ""
)
c_ord <- c_sum[order(c_sum$n, c_sum$p, c_sum$correlation_sd), ]
c_tbl <- data.frame(
  n = c_ord$n,
  p = c_ord$p,
  sr = fmt(c_ord$correlation_sd, 2L),
  df = fmt(c_ord$prior_df, 1L),
  conv_std = fmt(c_ord$converged_std, 2L),
  collapse = fmt(c_ord$class_collapsed, 2L),
  switch_rate = fmt(c_ord$label_switched, 2L),
  mh_accept = fmt(c_ord$mh_accept, 2L),
  share_rmse = fmt(c_ord$share_rmse, 3L),
  prof_rmse = fmt(c_ord$profile_rmse, 3L),
  act_r = fmt(c_ord$active_corr_mean, 3L),
  act_pwr = fmt(c_ord$active_corr_power, 2L),
  null_fpr = fmt(c_ord$null_corr_fpr, 3L),
  class_acc = fmt(c_ord$class_acc, 3L),
  stringsAsFactors = FALSE
)
c_note <- character(0)
if (c_has_mcse) {
  c_metrics <- c(
    conv_std = "converged_std",
    collapse = "class_collapsed",
    switch_rate = "label_switched",
    mh_accept = "mh_accept",
    share_rmse = "share_rmse",
    prof_rmse = "profile_rmse",
    act_r = "active_corr_mean",
    act_pwr = "active_corr_power",
    null_fpr = "null_corr_fpr",
    class_acc = "class_acc"
  )
  c_digits <- c(
    conv_std = 2L,
    collapse = 2L,
    switch_rate = 2L,
    mh_accept = 2L,
    share_rmse = 3L,
    prof_rmse = 3L,
    act_r = 3L,
    act_pwr = 2L,
    null_fpr = 3L,
    class_acc = 3L
  )
  # Pad n and p as md_table() pads numeric columns, so the existing rows render unchanged
  # once the MCSE label turns these columns into character.
  c_tbl$n <- format(c_tbl$n)
  c_tbl$p <- format(c_tbl$p)
  c_tbl <- rbind(
    c_tbl,
    max_mcse_row(
      c_tbl,
      "n",
      lapply(c_metrics, function(m) mcse_values(c_ord, m)),
      c_digits
    )
  )
  r_c <- unique(c_sum$n_reps)
  stopifnot(length(r_c) == 1L)
  c_note <- c(
    sprintf(
      "The last row is the largest MCSE in each column (%d replicates per cell; see Section 4).",
      r_c
    ),
    ""
  )
}
lines <- c(lines, md_table(c_tbl), "", c_note)

writeLines(lines, "docs/validation-results.md")
cat("Wrote docs/validation-results.md\n")
