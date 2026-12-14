# Data-generating parameters for the simulation stages. The defaults reproduce Stages B
# and C exactly (k in 2:3, p in c(8, 12, 16), two focal pairs at 0.40 or a 3-item block at
# 0.35, every fourth item ordinal); tools/simulations/check-dgm-compat.R checks this. The
# extra arguments open the Stage E settings: k up to 5, any p that is a multiple of 4,
# focal pairs of other strengths and numbers, and other shares of ordinal items.
make_dgm_params <- function(k, p, corr_type = c("null", "focal", "block"),
                            corr_strength = NULL, n_pairs = 2L,
                            ordinal_share = 0.25) {
  corr_type <- match.arg(corr_type)
  k <- as.integer(k)
  p <- as.integer(p)
  n_pairs <- as.integer(n_pairs)
  if (!k %in% 2:5) stop("k must be between 2 and 5.")
  if (p < 8L || p %% 4L != 0L) stop("p must be a multiple of 4 and at least 8.")
  if (!ordinal_share %in% c(0, 0.25, 0.5, 1)) {
    stop("ordinal_share must be 0, 0.25, 0.5, or 1.")
  }

  shares <- switch(as.character(k),
    "2" = c(0.65, 0.35),
    "3" = c(0.50, 0.30, 0.20),
    "4" = c(0.40, 0.25, 0.20, 0.15),
    "5" = c(0.35, 0.25, 0.18, 0.12, 0.10)
  )

  ordinal_idx <- switch(as.character(ordinal_share),
    "0" = integer(0),
    "0.25" = seq.int(4L, p, by = 4L),
    "0.5" = seq.int(2L, p, by = 2L),
    "1" = seq_len(p)
  )
  # Stage B and C thresholds are kept as literals so they stay bit-identical.
  thresholds <- if (ordinal_share == 0.25 && p == 8L) {
    c(0.8, 1.2)
  } else if (ordinal_share == 0.25 && p == 12L) {
    c(0.7, 1.0, 1.3)
  } else if (ordinal_share == 0.25 && p == 16L) {
    c(0.7, 0.9, 1.1, 1.3)
  } else {
    seq(0.7, 1.3, length.out = length(ordinal_idx))
  }
  categories <- rep.int(2L, p)
  categories[ordinal_idx] <- 3L
  items <- paste0("item", seq_len(p))
  names(categories) <- items
  names(thresholds) <- items[ordinal_idx]

  mag <- seq(0.85, 1.15, length.out = p)
  rev_sign <- rep(1, p)
  rev_idx <- c(3L, 6L, if (p >= 10L) seq.int(10L, p, by = 4L))
  rev_sign[rev_idx] <- -1

  # Class mean patterns: all low, first half high, second half high, alternating, all
  # high. K = 2 uses low/high and K = 3 low/first-half/high, as in Stages B and C.
  half <- p %/% 2L
  first_half <- mag * c(rep(1, half), rep(-1, p - half)) * rev_sign
  patterns <- list(
    low = -mag * rev_sign,
    first_half = first_half,
    second_half = -first_half,
    alternating = mag * rep(c(1, -1), length.out = p) * rev_sign,
    high = mag * rev_sign
  )
  rows <- switch(as.character(k),
    "2" = c("low", "high"),
    "3" = c("low", "first_half", "high"),
    "4" = c("low", "first_half", "second_half", "high"),
    "5" = c("low", "first_half", "second_half", "alternating", "high")
  )
  mu <- do.call(rbind, unname(patterns[rows]))
  colnames(mu) <- items

  R <- diag(p)
  if (corr_type == "focal") {
    r <- if (is.null(corr_strength)) 0.40 else corr_strength
    if (n_pairs < 1L || 2L * n_pairs > p) stop("n_pairs must be between 1 and p / 2.")
    for (q in seq_len(n_pairs)) {
      R[2L * q - 1L, 2L * q] <- R[2L * q, 2L * q - 1L] <- r
    }
  } else if (corr_type == "block") {
    r <- if (is.null(corr_strength)) 0.35 else corr_strength
    R[1:3, 1:3] <- r
    diag(R) <- 1
  }
  dimnames(R) <- list(items, items)
  # Check: the residual correlation matrix is positive definite.
  if (min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    stop("Residual correlation matrix is not positive definite.")
  }

  return(list(
    k = k,
    p = p,
    corr_type = corr_type,
    shares = shares,
    categories = categories,
    ordinal_idx = ordinal_idx,
    thresholds = thresholds,
    mu = mu,
    R = R,
    corr_strength = if (corr_type == "null") 0 else R[1L, 2L],
    n_pairs = if (corr_type == "focal") n_pairs else NA_integer_,
    ordinal_share = ordinal_share
  ))
}

simulate_blca_data <- function(n, params, mar_rate = 0.05, seed = 1L) {
  withr::with_seed(seed, {
    p <- params$p
    z <- sample.int(params$k, n, replace = TRUE, prob = params$shares)
    latent <- params$mu[z, , drop = FALSE] +
      matrix(stats::rnorm(n * p), n, p) %*% chol(params$R)

    y_mat <- (latent > 0) * 1L
    for (idx in seq_along(params$ordinal_idx)) {
      j <- params$ordinal_idx[idx]
      y_mat[, j] <- y_mat[, j] + (latent[, j] > params$thresholds[idx]) * 1L
    }

    if (mar_rate > 0) {
      target_col_rate <- mar_rate * p / (p - 1)
      if (target_col_rate >= 1) stop("mar_rate too large for keeping item1 observed.")
      x1 <- y_mat[, 1L]
      alpha0 <- stats::uniroot(
        function(a) mean(stats::plogis(a + 0.8 * x1)) - target_col_rate,
        interval = c(-15, 15)
      )$root
      p_miss <- stats::plogis(alpha0 + 0.8 * x1)
      for (j in 2:p) {
        miss <- stats::rbinom(n, 1L, p_miss) == 1L
        y_mat[miss, j] <- NA_integer_
      }
    }

    df <- as.data.frame(y_mat)
    colnames(df) <- names(params$categories)
    for (j in params$ordinal_idx) {
      df[[j]] <- ordered(df[[j]], levels = 0:2)
    }

    list(y = df, z = z, latent = latent)
  })
}
