# Iterative profile matching as in the ENCORE sampler. The first retained draw
# gives a reference with distinct labels even when the first chain switched.
align_chains <- function(chains) {
  k <- ncol(chains[[1L]]$shares)
  if (k == 1L) return(list(chains = chains, counts = rep(1L, length(chains))))
  profiles <- lapply(chains, function(ch) stats::pnorm(ch$mu))
  reference <- profiles[[1L]][1L, , ]
  iterations <- nrow(chains[[1L]]$shares)
  old <- NULL
  for (round in seq_len(20L)) {
    total <- reference * 0
    permutations <- vector("list", length(chains))
    for (ch in seq_along(chains)) {
      perm <- matrix(0L, iterations, k)
      for (s in seq_len(iterations)) {
        profile <- profiles[[ch]][s, , ]
        cost <- outer(rowSums(reference^2), rowSums(profile^2), "+") -
          2 * tcrossprod(reference, profile)
        perm[s, ] <- as.integer(clue::solve_LSAP(pmax(cost, 0)))
        total <- total + profile[perm[s, ], , drop = FALSE]
      }
      permutations[[ch]] <- perm
    }
    if (identical(old, permutations)) break
    reference <- total / (iterations * length(chains))
    old <- permutations
    if (round == 20L) warning("Class profile matching reached its iteration limit.")
  }
  for (ch in seq_along(chains)) {
    x <- chains[[ch]]
    for (s in seq_len(iterations)) {
      perm <- permutations[[ch]][s, ]
      x$shares[s, ] <- x$shares[s, perm]
      x$mu[s, , ] <- x$mu[s, perm, ]
      x$membership[s, ] <- match(x$membership[s, ], perm)
    }
    chains[[ch]] <- x
  }
  share_order <- order(Reduce(`+`, lapply(chains, function(x) colMeans(x$shares))),
                       decreasing = TRUE)
  chains <- lapply(chains, function(x) {
    x$shares[,] <- x$shares[, share_order, drop = FALSE]
    x$mu[] <- x$mu[, share_order, , drop = FALSE]
    x$membership[] <- match(x$membership, share_order)
    x
  })
  list(chains = chains, counts = vapply(permutations, function(p) nrow(unique(p)), integer(1)))
}
