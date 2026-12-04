make_dgm_params <- function(k, p, corr_type = c("null", "focal", "block")) {
  corr_type <- match.arg(corr_type)
  k <- as.integer(k)
  p <- as.integer(p)
  if (!k %in% c(2L, 3L)) stop("k must be 2 or 3.")
  if (!p %in% c(8L, 12L, 16L)) stop("p must be 8, 12, or 16.")

  shares <- if (k == 2L) c(0.65, 0.35) else c(0.50, 0.30, 0.20)

  ordinal_idx <- switch(as.character(p),
    "8" = c(4L, 8L),
    "12" = c(4L, 8L, 12L),
    "16" = c(4L, 8L, 12L, 16L)
  )
  thresholds <- switch(as.character(p),
    "8" = c(0.8, 1.2),
    "12" = c(0.7, 1.0, 1.3),
    "16" = c(0.7, 0.9, 1.1, 1.3)
  )
  categories <- rep.int(2L, p)
  categories[ordinal_idx] <- 3L
  items <- paste0("item", seq_len(p))
  names(categories) <- items
  names(thresholds) <- items[ordinal_idx]

  mag <- seq(0.85, 1.15, length.out = p)
  rev_sign <- rep(1, p)
  rev_idx <- c(3L, 6L, if (p >= 12L) 10L, if (p >= 16L) 14L)
  rev_sign[rev_idx] <- -1

  if (k == 2L) {
    mu <- rbind(-mag * rev_sign, mag * rev_sign)
  } else {
    half <- p %/% 2L
    mid_pattern <- c(rep(1, half), rep(-1, p - half))
    mu <- rbind(
      -mag * rev_sign,
      mag * mid_pattern * rev_sign,
      mag * rev_sign
    )
  }
  colnames(mu) <- items

  R <- diag(p)
  if (corr_type == "focal") {
    R[1L, 2L] <- R[2L, 1L] <- 0.40
    R[3L, 4L] <- R[4L, 3L] <- 0.40
  } else if (corr_type == "block") {
    R[1:3, 1:3] <- 0.35
    diag(R) <- 1
  }
  dimnames(R) <- list(items, items)

  list(
    k = k,
    p = p,
    corr_type = corr_type,
    shares = shares,
    categories = categories,
    ordinal_idx = ordinal_idx,
    thresholds = thresholds,
    mu = mu,
    R = R
  )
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
