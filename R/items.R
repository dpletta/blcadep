prepare_items <- function(y) {
  if (!(is.matrix(y) || is.data.frame(y)) || nrow(y) < 1L || ncol(y) < 2L) {
    stop("Supply a matrix or data frame with at least one row and two items.", call. = FALSE)
  }
  items <- colnames(y)
  if (is.null(items)) items <- paste0("item", seq_len(ncol(y)))
  if (anyNA(items) || any(!nzchar(items)) || anyDuplicated(items)) {
    stop("Item names must be nonempty and unique.", call. = FALSE)
  }
  codes <- matrix(NA_integer_, nrow(y), ncol(y), dimnames = list(rownames(y), items))
  categories <- stats::setNames(integer(ncol(y)), items)
  for (j in seq_along(items)) {
    x <- if (is.data.frame(y)) y[[j]] else y[, j]
    if (all(is.na(x))) stop("Item '", items[j], "' has no observed responses.", call. = FALSE)
    if (is.ordered(x) && nlevels(x) %in% 2:3) {
      categories[j] <- nlevels(x)
      codes[, j] <- as.integer(x) - 1L
    } else if ((is.numeric(x) || is.logical(x)) && !is.object(x) && is.null(dim(x)) &&
               all(x[!is.na(x)] %in% 0:2)) {
      codes[, j] <- as.integer(x)
      categories[j] <- max(2L, max(codes[, j], na.rm = TRUE) + 1L)
    } else {
      stop("Item '", items[j], "' must have codes 0/1 or 0/1/2, or be an ordered ",
           "factor with two or three levels.", call. = FALSE)
    }
  }
  rows <- which(rowSums(!is.na(codes)) > 0L)
  if (length(rows) < nrow(codes)) {
    message("Dropped ", nrow(codes) - length(rows), " row(s) with all items missing.")
  }
  list(y = codes[rows, , drop = FALSE], categories = categories, rows = unname(rows))
}

check_count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < min || x > .Machine$integer.max || x != floor(x)) {
    stop(name, " must be a whole number of at least ", min, ".", call. = FALSE)
  }
}
